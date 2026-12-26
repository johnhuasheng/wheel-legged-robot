#include "VMC_calc.h"

/*
 * 改动说明（毕设第①层：腿部状态估计改进）
 * 1. 杆长由 leg_config.h 的 LEG_GEOMETRY 统一配置；
 * 2. d_phi0、d_L0 可用雅可比解析计算：[d_L0; d_phi0] = J * [d_phi1; d_phi4]，
 *    d_phi1、d_phi4 取自关节电机反馈角速度，不再对位置做 3 ms 差分（LEG_VEL_ANALYTIC）；
 *    差分结果仍保存在 *_diff 字段，便于同一次实验对比；
 * 3. 左右腿运动学合并为 VMC_calc_1()，两侧只差 pitch 与陀螺仪的符号。
 * 推导见 建模推导/建模推导.md 第 2.3、2.4 节。
 */

void VMC_init(vmc_leg_t *vmc)//给杆长赋值，见 leg_config.h
{
	vmc->l5=LEG_L5;//AE长度 //单位为m
	vmc->l1=LEG_L1;//单位为m
	vmc->l2=LEG_L2;//单位为m
	vmc->l3=LEG_L2;//单位为m
	vmc->l4=LEG_L1;//单位为m
}

/*
 * 雅可比系数，公式与原 VMC_calc_2() 完全相同：
 *   速度映射 [d_L0; d_phi0] = [j11 j21; j12 j22] * [d_phi1; d_phi4]
 *   力矩映射 [T1; T4]       = [j11 j12; j21 j22] * [F0; Tp]
 */
static void VMC_jacobian(vmc_leg_t *vmc)
{
	float s32=arm_sin_f32(vmc->phi3-vmc->phi2);
	float s12=arm_sin_f32(vmc->phi1-vmc->phi2);
	float s34=arm_sin_f32(vmc->phi3-vmc->phi4);

	vmc->j11=(vmc->l1*arm_sin_f32(vmc->phi0-vmc->phi3)*s12)/s32;
	vmc->j12=(vmc->l1*arm_cos_f32(vmc->phi0-vmc->phi3)*s12)/(vmc->L0*s32);
	vmc->j21=(vmc->l4*arm_sin_f32(vmc->phi0-vmc->phi2)*s34)/s32;
	vmc->j22=(vmc->l4*arm_cos_f32(vmc->phi0-vmc->phi2)*s34)/(vmc->L0*s32);
}

//计算theta和d_theta给lqr用，同时也计算腿长L0；pitch、pitch_gyro 已按左右腿取好符号
static void VMC_calc_1(vmc_leg_t *vmc,float pitch,float pitch_gyro,float dt)
{
	float d_L0_a,d_phi0_a;

	vmc->YD = vmc->l4*arm_sin_f32(vmc->phi4);//D的y坐标
	vmc->YB = vmc->l1*arm_sin_f32(vmc->phi1);//B的y坐标
	vmc->XD = vmc->l5 + vmc->l4*arm_cos_f32(vmc->phi4);//D的x坐标
	vmc->XB = vmc->l1*arm_cos_f32(vmc->phi1); //B的x坐标

	vmc->lBD = sqrt((vmc->XD - vmc->XB)*(vmc->XD - vmc->XB) + (vmc->YD - vmc->YB)*(vmc->YD - vmc->YB));

	vmc->A0 = 2*vmc->l2*(vmc->XD - vmc->XB);
	vmc->B0 = 2*vmc->l2*(vmc->YD - vmc->YB);
	vmc->C0 = vmc->l2*vmc->l2 + vmc->lBD*vmc->lBD - vmc->l3*vmc->l3;
	vmc->phi2 = 2*atan2f((vmc->B0 + sqrt(vmc->A0*vmc->A0 + vmc->B0*vmc->B0 - vmc->C0*vmc->C0)),vmc->A0 + vmc->C0);
	vmc->phi3 = atan2f(vmc->YB-vmc->YD+vmc->l2*arm_sin_f32(vmc->phi2),vmc->XB-vmc->XD+vmc->l2*arm_cos_f32(vmc->phi2));
	//C点直角坐标
	vmc->XC = vmc->l1*arm_cos_f32(vmc->phi1) + vmc->l2*arm_cos_f32(vmc->phi2);
	vmc->YC = vmc->l1*arm_sin_f32(vmc->phi1) + vmc->l2*arm_sin_f32(vmc->phi2);
	//C点极坐标
	vmc->L0 = sqrt((vmc->XC - vmc->l5/2.0f)*(vmc->XC - vmc->l5/2.0f) + vmc->YC*vmc->YC);
	vmc->phi0 = atan2f(vmc->YC,(vmc->XC - vmc->l5/2.0f));//phi0用于计算lqr需要的theta
	vmc->alpha=pi/2.0f-vmc->phi0;

	VMC_jacobian(vmc);

	if(vmc->first_flag==0)
	{//第一次进入，用当前值初始化，避免差分出现尖峰
		vmc->last_phi0=vmc->phi0;
		vmc->last_L0=vmc->L0;
		vmc->first_flag=1;
	}

	//原方法：3 ms 差分
	vmc->d_phi0_diff=(vmc->phi0-vmc->last_phi0)/dt;
	vmc->d_L0_diff=(vmc->L0-vmc->last_L0)/dt;
	vmc->last_phi0=vmc->phi0;
	vmc->last_L0=vmc->L0;

	//新方法：雅可比解析 + 可选一阶低通
	d_L0_a  =vmc->j11*vmc->d_phi1+vmc->j21*vmc->d_phi4;
	d_phi0_a=vmc->j12*vmc->d_phi1+vmc->j22*vmc->d_phi4;
	vmc->d_L0_ana  +=LEG_VEL_LPF_ALPHA*(d_L0_a  -vmc->d_L0_ana);
	vmc->d_phi0_ana+=LEG_VEL_LPF_ALPHA*(d_phi0_a-vmc->d_phi0_ana);

#if LEG_VEL_ANALYTIC
	vmc->d_phi0=vmc->d_phi0_ana;
	vmc->d_L0=vmc->d_L0_ana;
#else
	vmc->d_phi0=vmc->d_phi0_diff;
	vmc->d_L0=vmc->d_L0_diff;
#endif
	vmc->d_alpha=0.0f-vmc->d_phi0;

	vmc->theta=pi/2.0f-pitch-vmc->phi0;//得到状态变量1
	vmc->d_theta=(-pitch_gyro-vmc->d_phi0);//得到状态变量2

	vmc->dd_L0=(vmc->d_L0-vmc->last_d_L0)/dt;//腿长L0的二阶导数
	vmc->last_d_L0=vmc->d_L0;

	vmc->dd_theta=(vmc->d_theta-vmc->last_d_theta)/dt;
	vmc->last_d_theta=vmc->d_theta;
}

void VMC_calc_1_right(vmc_leg_t *vmc,INS_t *ins,float dt)//计算theta和d_theta给lqr用，同时也计算腿长L0
{
	VMC_calc_1(vmc,ins->Pitch,ins->Gyro[0],dt);
}

void VMC_calc_1_left(vmc_leg_t *vmc,INS_t *ins,float dt)//计算theta和d_theta给lqr用，同时也计算腿长L0
{
	VMC_calc_1(vmc,0.0f-ins->Pitch,0.0f-ins->Gyro[0],dt);
}

void VMC_calc_2(vmc_leg_t *vmc)//计算期望的关节输出力矩
{
	VMC_jacobian(vmc);

	vmc->torque_set[0]=vmc->j11*vmc->F0+vmc->j12*vmc->Tp;//得到RightFront的输出轴期望力矩，F0为五连杆机构末端沿腿的推力
	vmc->torque_set[1]=vmc->j21*vmc->F0+vmc->j22*vmc->Tp;//得到RightBack的输出轴期望力矩，Tp为沿中心轴的力矩
}

uint8_t ground_detectionR(vmc_leg_t *vmc,INS_t *ins)
{
	vmc->FN=vmc->F0*arm_cos_f32(vmc->theta)+vmc->Tp*arm_sin_f32(vmc->theta)/vmc->L0+6.0f;//腿部机构的力+轮子重力，这里忽略了轮子质量*驱动轮竖直方向运动加速度
//	vmc->FN=vmc->F0*arm_cos_f32(vmc->theta)+vmc->Tp*arm_sin_f32(vmc->theta)/vmc->L0
//+0.6f*(ins->MotionAccel_n[2]-vmc->dd_L0*arm_cos_f32(vmc->theta)+2.0f*vmc->d_L0*vmc->d_theta*arm_sin_f32(vmc->theta)+vmc->L0*vmc->dd_theta*arm_sin_f32(vmc->theta)+vmc->L0*vmc->d_theta*vmc->d_theta*arm_cos_f32(vmc->theta));
 
	if(vmc->FN<5.0f)
	{//离地了

	  return 1;
	}
	else
	{
	  return 0;	
	}
}

uint8_t ground_detectionL(vmc_leg_t *vmc,INS_t *ins)
{
	vmc->FN=vmc->F0*arm_cos_f32(vmc->theta)+vmc->Tp*arm_sin_f32(vmc->theta)/vmc->L0+6.0f;//腿部机构的力+轮子重力，这里忽略了轮子质量*驱动轮竖直方向运动加速度
//	vmc->FN=vmc->F0*arm_cos_f32(vmc->theta)+vmc->Tp*arm_sin_f32(vmc->theta)/vmc->L0
//+0.6f*(ins->MotionAccel_n[2]-vmc->dd_L0*arm_cos_f32(vmc->theta)+2.0f*vmc->d_L0*vmc->d_theta*arm_sin_f32(vmc->theta)+vmc->L0*vmc->dd_theta*arm_sin_f32(vmc->theta)+vmc->L0*vmc->d_theta*vmc->d_theta*arm_cos_f32(vmc->theta));
 
	if(vmc->FN<5.0f)
	{//离地了
	  return 1;
	}
	else
	{
	  return 0;	
	}
}

float LQR_K_calc(float *coe,float len)
{
   
  return coe[0]*len*len*len+coe[1]*len*len+coe[2]*len+coe[3];
}


