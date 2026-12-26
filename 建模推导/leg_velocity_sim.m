%% 腿部速度估计：3 ms 差分 vs 雅可比解析（固件算法的离线对比，毕设第①层）
% 把固件 VMC_calc.c 中两种算法原样移植到 MATLAB，用同一段已知的腿部运动做输入：
%   原方法  d_phi0 = (phi0_k - phi0_{k-1}) / dt，dt 固定取 3 ms（固件写死）
%   新方法  [d_L0; d_phi0] = J(phi1, phi4) * [d_phi1; d_phi4]，角速度取自电机反馈
% 误差来源（都按 DM4310 MIT 协议和固件实际情况设定）：
%   1) 位置反馈 16 bit 量化，量程 ±P_MAX = ±12.5 rad；
%   2) 速度反馈 12 bit 量化，量程 ±V_MAX = ±30 rad/s；
%   3) 控制周期抖动：固件用 3 个 osDelay(1) 凑 3 ms，实际间隔有波动，但差分时 dt 固定为 3 ms。
% 注意：实物上编码器噪声、CAN 延迟等会使两种方法都更差，最终以实物实验为准。

clearvars -except jitter; clc; close all;
here = fileparts(mfilename('fullpath'));
outdir = fullfile(here, 'results'); if ~exist(outdir, 'dir'); mkdir(outdir); end
rng(2026);

leg = struct('a', 0.096, 'b', 0.164, 'l5', 0.080);   % 新腿；改成 0.075/0.140 可看原腿
T_end = 4; dt_nom = 0.003;
if ~exist('jitter', 'var'); jitter = 0.0005; end       % 周期抖动 ±0.5 ms（均匀分布，假设值）；可在运行前设 jitter = 0
Pq = 25 / (2^16 - 1);  Vq = 60 / (2^12 - 1);           % 位置、速度量化步长

% —— 真实运动：腿长 0.12~0.18 m（1.5 Hz），腿角 ±8°（2 Hz），类似行走中的上下颠簸与摆动 ——
Lf  = @(t) 0.15 + 0.03*sin(2*pi*1.5*t);       dLf = @(t) 0.03*2*pi*1.5*cos(2*pi*1.5*t);
Pf  = @(t) pi/2 + deg2rad(8)*sin(2*pi*2*t);   dPf = @(t) deg2rad(8)*2*pi*2*cos(2*pi*2*t);

% —— 采样时刻（带抖动）——
t = 0; while t(end) < T_end; t(end+1) = t(end) + dt_nom + jitter*(2*rand - 1); end %#ok<SAGROW>
n = numel(t);
q1 = zeros(1, n); q4 = q1; w1 = q1; w4 = q1;
for k = 1:n
    [p1, p4] = ik_general(Lf(t(k)), Pf(t(k)), leg);
    h = 1e-6;                                            % 真实关节角速度（数值求导，h 很小）
    [p1a, p4a] = ik_general(Lf(t(k) + h), Pf(t(k) + h), leg);
    [p1b, p4b] = ik_general(Lf(t(k) - h), Pf(t(k) - h), leg);
    q1(k) = round((p1 - pi/2)/Pq)*Pq;  q4(k) = round((p4 - pi/2)/Pq)*Pq;     % 电机位置读数（已量化）
    w1(k) = round((p1a - p1b)/(2*h)/Vq)*Vq;  w4(k) = round((p4a - p4b)/(2*h)/Vq)*Vq;  % 电机速度读数
end

% —— 按固件 VMC_calc_1() 逐拍计算 ——
dphi0_diff = zeros(1, n); dL0_diff = dphi0_diff; dphi0_ana = dphi0_diff; dL0_ana = dphi0_diff;
last_phi0 = NaN; last_L0 = NaN;
for k = 1:n
    phi1 = pi/2 + q1(k); phi4 = pi/2 + q4(k);
    [L0, phi0, J] = vmc_firmware(phi1, phi4, leg);
    if isnan(last_phi0); last_phi0 = phi0; last_L0 = L0; end
    dphi0_diff(k) = (phi0 - last_phi0) / dt_nom;  dL0_diff(k) = (L0 - last_L0) / dt_nom;
    last_phi0 = phi0; last_L0 = L0;
    v = J * [w1(k); w4(k)];  dL0_ana(k) = v(1);  dphi0_ana(k) = v(2);
end

% —— 误差统计（去掉第 1 拍）——
idx = 2:n;
eP_d = dphi0_diff(idx) - dPf(t(idx));  eP_a = dphi0_ana(idx) - dPf(t(idx));
eL_d = dL0_diff(idx)   - dLf(t(idx));  eL_a = dL0_ana(idx)   - dLf(t(idx));
rms = @(e) sqrt(mean(e.^2));
fprintf('腿 a=%.0f mm, b=%.0f mm；周期 3 ms ± %.1f ms；位置 16 bit、速度 12 bit 量化\n', leg.a*1e3, leg.b*1e3, jitter*1e3);
fprintf('                     差分法        雅可比解析     误差降低\n');
fprintf('d_phi0 RMS [rad/s]  %10.4f    %10.4f     %5.1f%%\n', rms(eP_d), rms(eP_a), (1 - rms(eP_a)/rms(eP_d))*100);
fprintf('d_L0   RMS [m/s]    %10.5f    %10.5f     %5.1f%%\n', rms(eL_d), rms(eL_a), (1 - rms(eL_a)/rms(eL_d))*100);
fprintf('（d_theta = -陀螺仪 - d_phi0，所以 d_theta 的误差与 d_phi0 相同）\n');


% —— 作图 ——
w = t >= 1 & t <= 1.5;
f = figure('Position', [100 100 1000 620]);
subplot(2,1,1); plot(t(w), dPf(t(w)), 'k-', t(w), dphi0_diff(w), '.-', t(w), dphi0_ana(w), '.-', 'LineWidth', 1.1); grid on;
ylabel('d\phi_0 [rad/s]'); legend({'真实值', '3 ms 差分', '雅可比解析'}, 'Location', 'best');
title(sprintf('腿角速度：RMS 误差 差分 %.3f vs 解析 %.3f rad/s', rms(eP_d), rms(eP_a)));
subplot(2,1,2); plot(t(w), dLf(t(w)), 'k-', t(w), dL0_diff(w), '.-', t(w), dL0_ana(w), '.-', 'LineWidth', 1.1); grid on;
ylabel('dL_0 [m/s]'); xlabel('t [s]');
title(sprintf('腿长变化率：RMS 误差 差分 %.4f vs 解析 %.4f m/s', rms(eL_d), rms(eL_a)));
fn = fullfile(outdir, sprintf('leg_velocity_compare_jitter%.1fms.png', jitter*1e3));
exportgraphics(f, fn, 'Resolution', 200);
fprintf('\n图已保存到 %s\n', fn);


%% ===== 局部函数：与固件 VMC_calc.c 相同的计算 =====
function [L0, phi0, J] = vmc_firmware(phi1, phi4, leg)
    l1 = leg.a; l2 = leg.b; l3 = leg.b; l4 = leg.a; l5 = leg.l5;
    YD = l4*sin(phi4); YB = l1*sin(phi1); XD = l5 + l4*cos(phi4); XB = l1*cos(phi1);
    lBD = sqrt((XD - XB)^2 + (YD - YB)^2);
    A0 = 2*l2*(XD - XB); B0 = 2*l2*(YD - YB); C0 = l2^2 + lBD^2 - l3^2;
    phi2 = 2*atan2(B0 + sqrt(A0^2 + B0^2 - C0^2), A0 + C0);
    phi3 = atan2(YB - YD + l2*sin(phi2), XB - XD + l2*cos(phi2));
    XC = l1*cos(phi1) + l2*cos(phi2); YC = l1*sin(phi1) + l2*sin(phi2);
    L0 = sqrt((XC - l5/2)^2 + YC^2); phi0 = atan2(YC, XC - l5/2);
    s32 = sin(phi3 - phi2); s12 = sin(phi1 - phi2); s34 = sin(phi3 - phi4);
    j11 = l1*sin(phi0 - phi3)*s12/s32;      j12 = l1*cos(phi0 - phi3)*s12/(L0*s32);
    j21 = l4*sin(phi0 - phi2)*s34/s32;      j22 = l4*cos(phi0 - phi2)*s34/(L0*s32);
    J = [j11 j21; j12 j22];                  % [dL0; dphi0] = J [dphi1; dphi4]
end

function [phi1, phi4] = ik_general(L0, phi0, leg)
    C = [leg.l5/2 + L0*cos(phi0), L0*sin(phi0)];
    dA = norm(C);  phi1 = atan2(C(2), C(1)) + acos((leg.a^2 + dA^2 - leg.b^2) / (2*leg.a*dA));
    CE = C - [leg.l5 0];
    dE = norm(CE); phi4 = atan2(CE(2), CE(1)) - acos((leg.a^2 + dE^2 - leg.b^2) / (2*leg.a*dE));
end
