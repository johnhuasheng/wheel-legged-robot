# 毕设固件：DM-balance-wheel-leg

基于达妙开源仓 `打印件版/代码/DM-balance打印件版本（群友）`（打印件结构，带跳跃和 roll 补偿）复制修改。原仓库文件没有改动，可以随时对照。

- 工程：`DM-balance-wheel-leg/MDK-ARM/CtrlBoard-H7_IMU.uvprojx`（Keil MDK，ARMCC V5.06）
- 版本管理：`DM-balance-wheel-leg/` 是一个本地 git 仓库，第一个提交是原样基线，用 `git diff` 能看到全部改动
- 编译验证：4 种配置组合都已在本机 Keil 编译通过（0 错误；唯一的 1 个警告是原版就有的 `user_lib.c` 末尾缺换行）

## 配置开关：`User/Algorithm/VMC/leg_config.h`

| 宏 | 取值 | 含义 |
|---|---|---|
| `LEG_GEOMETRY` | **0**（默认）/ 1 | 0 = 原杆长 75/140 mm；1 = 优化杆长 96/164 mm。VMC 杆长和 LQR 多项式系数一起切换 |
| `LEG_VEL_ANALYTIC` | 0 / **1**（默认） | 腿部速度送给 LQR 的方法：0 = 原 3 ms 差分；1 = 雅可比解析 |
| `LEG_VEL_LPF_ALPHA` | (0, 1]，默认 1.0 | 解析速度的一阶低通系数，1 = 不滤波 |

**先用默认配置 `LEG_GEOMETRY = 0` 搭原杆长整车**，站稳之后再换腿、改成 1。

## 改了什么

| 文件 | 改动 |
|---|---|
| `User/Algorithm/VMC/leg_config.h` | 新增，上面三个开关 |
| `User/Algorithm/VMC/VMC_calc.c` | 杆长改从 `leg_config.h` 读取；左右腿运动学合并为 `VMC_calc_1()`；新增 `VMC_jacobian()`；`d_phi0`、`d_L0` 可用雅可比解析计算；第一次进入时初始化 `last_L0`，消除原来第一拍的差分尖峰。离地检测和 `LQR_K_calc()` 没动 |
| `User/Algorithm/VMC/VMC_calc.h` | `vmc_leg_t` 新增 `d_phi1/d_phi4`（电机角速度）、`d_phi0_diff/d_L0_diff`（差分结果）、`d_phi0_ana/d_L0_ana`（解析结果） |
| `User/APP/chassisR_task.c`、`chassisL_task.c` | 把关节电机反馈的 `para.vel` 传给 VMC；`Poly_Coefficient` 按 `LEG_GEOMETRY` 切换 |

两种速度在每个控制周期都会算出来。`LEG_VEL_ANALYTIC` 只决定哪一个送进 LQR，所以**同一次实验里可以同时记录两条曲线**做对比。

## 第①层对比实验怎么做
1. 在 Keil Watch 或 VOFA+ 里同时观察 `right.d_phi0_diff`、`right.d_phi0_ana`、`right.d_L0_diff`、`right.d_L0_ana`；
2. 静止平衡 30 s：比较两条曲线的标准差（理想值为 0，所以标准差就是噪声）；
3. 推车或上下变腿长：比较两条曲线的平滑度和相位；
4. 分别用 `LEG_VEL_ANALYTIC = 0 / 1` 跑静态平衡，比较俯仰角 RMS，看估计改进有没有带来控制效果的提升。

**离线仿真结果**（`建模推导/leg_velocity_sim.m`，把固件两种算法原样搬到 MATLAB，只考虑电机位置、速度反馈的量化和控制周期抖动）：

| 条件 | d_phi0 RMS 误差：差分 → 解析 | d_L0 RMS 误差：差分 → 解析 |
|---|---|---|
| 周期无抖动 | 0.037 → 0.0023 rad/s（−94%） | 0.0058 → 0.0004 m/s（−93%） |
| 周期 ±0.5 ms 抖动（假设值） | 0.124 → 0.0023 rad/s（−98%） | 0.0198 → 0.0004 m/s（−98%） |

> **注意**：仿真把电机速度反馈当成“真值 + 量化”。实际上这个速度是驱动器内部估计出来的，有自己的噪声和延迟，所以实物上的改进幅度会比仿真小。论文要以实物数据为准，仿真结果只能作为“理论上限”或“机理说明”。

## 换优化腿（`LEG_GEOMETRY = 1`）之前必须做
1. 整车称重，修改 `建模推导/derive_model.m` 第 0 节的质量参数，重跑后替换 `chassisR_task.c` 中 `#else` 分支的 `Poly_Coefficient`；
2. 新腿的电机零点仍是“大腿竖直向下”，换腿后重新标定；
3. 检查 `chassisR_task.c` 和 `chassisL_task.c` 里的重力前馈常数，以及跳跃状态机里的腿长阈值。这些是按原杆长调的，新腿行程到 0.255 m，阈值要相应调整。
