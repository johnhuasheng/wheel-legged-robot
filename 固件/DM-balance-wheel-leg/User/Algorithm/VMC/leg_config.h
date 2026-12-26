#ifndef __LEG_CONFIG_H
#define __LEG_CONFIG_H

/*
 * 毕设固件配置开关（只改这里即可切换对比实验的两种方案）
 *
 * LEG_GEOMETRY      腿部杆长
 *                     0 = 原杆长：大腿 75 mm / 小腿 140 mm（达妙打印件版，基线）
 *                     1 = 优化杆长：大腿 96 mm / 小腿 164 mm（杆长优化/compare_sizes.m 选定）
 *                   切换后 VMC 杆长与 LQR 多项式系数（chassisR_task.c）一起切换。
 *
 * LEG_VEL_ANALYTIC  腿部速度 d_phi0、d_L0 的计算方法
 *                     0 = 原方法：对 phi0、L0 做 3 ms 差分
 *                     1 = 新方法：关节电机反馈角速度经雅可比解析计算（建模推导.md 2.4 节）
 *                   两种结果始终都会算出，分别存在 vmc_leg_t 的 *_diff 与 *_ana 字段，
 *                   这里只决定哪一个送给 LQR，便于同一次实验中同时记录两条曲线。
 *
 * LEG_VEL_LPF_ALPHA 解析速度的一阶低通系数，取值 (0, 1]，1 = 不滤波
 */
#define LEG_GEOMETRY        0
#define LEG_VEL_ANALYTIC    1
#define LEG_VEL_LPF_ALPHA   1.0f

#if LEG_GEOMETRY == 0
  #define LEG_L1  0.075f   /* 大腿 l1 = l4 [m] */
  #define LEG_L2  0.140f   /* 小腿 l2 = l3 [m] */
  #define LEG_L5  0.080f   /* 两关节电机间距 [m] */
#elif LEG_GEOMETRY == 1
  #define LEG_L1  0.096f
  #define LEG_L2  0.164f
  #define LEG_L5  0.080f
#else
  #error "LEG_GEOMETRY 只能取 0 或 1"
#endif

#if (LEG_VEL_ANALYTIC != 0) && (LEG_VEL_ANALYTIC != 1)
  #error "LEG_VEL_ANALYTIC 只能取 0 或 1"
#endif

#endif
