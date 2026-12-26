%% 轮腿机器人建模推导与交叉验证  derive_model.m
% 环境：MATLAB R2020b 及以上，需要 Symbolic Math Toolbox + Control System Toolbox
% 配套文档：建模推导.md（每一部分对应文档的章节）
%
% 第 1 部分  五连杆：手推的解析雅可比 vs 数值差分（验证第 2 章推导）
% 第 2 部分  动力学：牛顿-欧拉 vs 拉格朗日，两种方法独立推导，比较 q̈ 和 A、B（验证第 4、5 章）
% 第 3 部分  复现开源 get_k_length.m 的 LQR 增益（证明与开源模型一致）
% 第 4 部分  新腿 96/164：逐腿长求 A、B、可控性、LQR、闭环极点，三次多项式拟合 → 固件数组
% 第 5 部分  非线性闭环仿真：线性化 LQR 作用在非线性模型上，初始倾角 5°/10°/15°
%
% 输出：results/ 下的图和 model_result.mat；命令行打印可粘贴进固件的 Poly_Coefficient

clear; clc; close all;
here   = fileparts(mfilename('fullpath'));
outdir = fullfile(here, 'results'); if ~exist(outdir, 'dir'); mkdir(outdir); end

%% 0. 参数（新腿方案；质量类参数暂沿用开源值，整车装好称重后务必更新！）
leg.a  = 0.096;  leg.b = 0.164;  leg.l5 = 0.080;     % 大腿 / 小腿 / 电机间距 [m]

par.R  = 0.0603;                    % 轮半径 [m]
par.mw = 0.60;                      % 轮 + 轮毂电机质量 [kg]
par.mp = 0.045 * (leg.a + leg.b) / 0.215;   % 虚拟腿(摆杆)质量 [kg]：开源 0.045 按杆长比例放大
par.M  = 1.44;                      % 半车机体质量 [kg]
par.l  = 0.011;                     % 机体质心到髋关节转轴距离 [m]
par.Iw = 0.5 * par.mw * par.R^2;    % 轮转动惯量（实心圆盘近似）
par.IM = par.M * (0.135^2 + 0.066^2) / 12;   % 机体绕质心转动惯量（长方体近似）
par.g  = 9.8;

Q = diag([1 0.07 10 5 300 0.6]);    % 状态权重 [θ θ̇ x ẋ φ φ̇]（沿用开源 get_k_length.m）
Rw = diag([20 1]);                  % 输入权重 [T Tp]
Lfit = 0.10:0.01:0.25;              % LQR 拟合腿长范围（新腿可达 0.080~0.255 m）

%% 1. 五连杆：解析雅可比 vs 数值雅可比
fprintf('===== 第 1 部分：五连杆雅可比 =====\n');
rng(1); err = 0;
for k = 1:200
    L0t  = 0.10 + 0.14 * rand;                         % 随机腿长
    dphi = deg2rad(20) * (2*rand - 1);                 % 随机腿角偏离竖直 ±20°
    [p1, p4] = ik_general(L0t, pi/2 + dphi, leg);
    Ja = jac_analytic(p1, p4, leg);
    Jn = jac_numeric(p1, p4, leg);
    err = max(err, max(abs(Ja(:) - Jn(:)) ./ max(abs(Jn(:)), 1e-6)));
end
fprintf('200 个随机构型：解析雅可比与数值雅可比最大相对误差 %.2e\n', err);
assert(err < 1e-6, '解析雅可比推导有误');

%% 2. 动力学：牛顿-欧拉 vs 拉格朗日
fprintf('\n===== 第 2 部分：牛顿-欧拉 vs 拉格朗日 =====\n');
syms x th ph dx dth dph ddx ddth ddph T Tp real
syms R L LM l mw mp M Iw Ip IM g positive
q = [x; th; ph]; qd = [dx; dth; dph]; qdd = [ddx; ddth; ddph];
dd = @(f) jacobian(f, q) * qdd + jacobian(jacobian(f, q) * qd, q) * qd;   % 对时间求二阶导

% —— 2.1 牛顿-欧拉（与文档 4.3 节、开源 get_k_length.m 相同）——
NM = M * dd(x + (L + LM)*sin(th) - l*sin(ph));          % 摆杆对机体的水平力
N  = NM + mp * dd(x + L*sin(th));                       % 轮对摆杆的水平力
PM = M*g + M * dd((L + LM)*cos(th) + l*cos(ph));        % 摆杆对机体的竖直力
P  = PM + mp*g + mp * dd(L*cos(th));                    % 轮对摆杆的竖直力
eNE = [ (Iw/R + mw*R) * ddx - (T - N*R);
        Ip * ddth - ((P*L + PM*LM)*sin(th) - (N*L + NM*LM)*cos(th) - T + Tp);
        IM * ddph - (Tp + NM*l*cos(ph) + PM*l*sin(ph)) ];
[Mne, bne] = equationsToMatrix(eNE == 0, qdd);

% —— 2.2 拉格朗日（文档 4.4 节）——
pw = [x; 0];                                            % 轮心（高度不变，取 0）
pp = [x + L*sin(th); L*cos(th)];                        % 摆杆质心
pb = [x + (L + LM)*sin(th) - l*sin(ph); (L + LM)*cos(th) + l*cos(ph)];   % 机体质心
v2 = @(p) sum((jacobian(p, q) * qd).^2);
Tk = mw/2*v2(pw) + Iw/2*(dx/R)^2 + mp/2*v2(pp) + Ip/2*dth^2 + M/2*v2(pb) + IM/2*dph^2;
V  = mp*g*pp(2) + M*g*pb(2);
Lg = Tk - V;
Qgen = [T/R; -T + Tp; Tp];                              % 广义力（由虚功得到，见文档 4.4 节）
dLdqd = jacobian(Lg, qd).';
eLA = jacobian(dLdqd, q)*qd + jacobian(dLdqd, qd)*qdd - jacobian(Lg, q).' - Qgen;
[Mla, bla] = equationsToMatrix(eLA == 0, qdd);

% —— 2.3 数值比较：随机状态、随机参数下两种方法的 q̈ ——
syms_all = [x th ph dx dth dph T Tp R L LM l mw mp M Iw Ip IM g];
fNE = matlabFunction(Mne \ bne, 'Vars', {syms_all});
fLA = matlabFunction(Mla \ bla, 'Vars', {syms_all});
err = 0;
for k = 1:200
    v = [randn(1,8), 0.03+0.05*rand, 0.05+0.1*rand, 0.05+0.1*rand, 0.02*rand, ...
         0.3+rand, 0.02+0.1*rand, 1+rand, 1e-3*rand, 1e-3*rand, 1e-2*rand, 9.8];
    a1 = fNE(v); a2 = fLA(v);
    err = max(err, norm(a1 - a2) / max(norm(a2), 1e-9));
end
fprintf('200 组随机状态与参数：两种方法 q̈ 最大相对误差 %.2e\n', err);
assert(err < 1e-9, '牛顿-欧拉与拉格朗日结果不一致');

% —— 2.4 线性化 ——
X = [th; dth; x; dx; ph; dph]; U = [T; Tp];
qddLA = Mla \ bla;
f = [dth; qddLA(2); dx; qddLA(1); dph; qddLA(3)];
eq0 = [th dth x dx ph dph T Tp];
Asym = subs(jacobian(f, X), eq0, zeros(1, 8));
Bsym = subs(jacobian(f, U), eq0, zeros(1, 8));
fprintf('A 的结构（非零元素位置）：\n'); disp(double(Asym ~= 0 & ~isAlways(Asym == 0, 'Unknown', 'false')));
fprintf('B 的结构（非零元素位置）：\n'); disp(double(Bsym ~= 0 & ~isAlways(Bsym == 0, 'Unknown', 'false')));

pnames = [R L LM l mw mp M Iw Ip IM g];
Afun = matlabFunction(Asym, 'Vars', {pnames});
Bfun = matlabFunction(Bsym, 'Vars', {pnames});
fdyn = matlabFunction(f, 'Vars', {X, U, pnames});       % 非线性模型 Ẋ = f(X, U)

%% 3. 复现开源 get_k_length.m
fprintf('\n===== 第 3 部分：与开源 get_k_length.m 对比 =====\n');
simdir = fullfile(here, '..', 'wheel-legged-master', '硬件', '打印件版', '仿真', 'simulation');
po = struct('R', 0.0603, 'mw', 0.6, 'mp', 0.045, 'M', 1.44, 'l', 0.011, 'g', 9.8);
po.Iw = 0.5*po.mw*po.R^2; po.IM = po.M*(0.135^2 + 0.066^2)/12;
Ltest = 0.15;
[Ao, Bo] = model_AB(Afun, Bfun, po, Ltest, 0.048);
Kmine = lqr(Ao, Bo, Q, Rw);
if exist(fullfile(simdir, 'get_k_length.m'), 'file')
    addpath(simdir);
    Kopen = get_k_length(Ltest);
    rmpath(simdir);
    fprintf('L0 = %.2f m 时：本脚本 K 与开源 K 最大相对误差 %.2e\n', Ltest, max(abs(Kmine(:) - Kopen(:)) ./ abs(Kopen(:))));
    disp('开源 K ='); disp(Kopen); disp('本脚本 K ='); disp(Kmine);
else
    fprintf('未找到开源 get_k_length.m，跳过对比\n');
end

%% 4. 新腿：逐腿长 LQR + 三次多项式拟合
fprintf('\n===== 第 4 部分：新腿 a=%.0f mm, b=%.0f mm 的变腿长 LQR =====\n', leg.a*1e3, leg.b*1e3);
nL = numel(Lfit); Kall = zeros(2, 6, nL); maxeig = zeros(1, nL); rk = zeros(1, nL);
for k = 1:nL
    [A, B] = model_AB(Afun, Bfun, par, Lfit(k), 0.048);
    rk(k) = rank(ctrb(A, B));
    Kall(:,:,k) = lqr(A, B, Q, Rw);
    maxeig(k) = max(real(eig(A - B*Kall(:,:,k))));
end
fprintf('可控性矩阵秩：%s（全为 6 才可控）\n', mat2str(rk));
fprintf('闭环极点最大实部：%.2f ~ %.2f（全部 < 0 才稳定）\n', min(maxeig), max(maxeig));

coef = zeros(12, 4); fit_err = zeros(12, 1);
names = {'θ','dθ','x','dx','φ','dφ'}; unames = {'T','Tp'};
f4 = figure('Name', 'K 随腿长变化', 'Position', [60 60 1200 700]);
for r = 1:2
    for c = 1:6
        i = (r-1)*6 + c;
        kk = squeeze(Kall(r, c, :))';
        coef(i,:) = polyfit(Lfit, kk, 3);
        Lf = linspace(Lfit(1), Lfit(end), 100);
        fit_err(i) = max(abs(polyval(coef(i,:), Lfit) - kk)) / max(max(abs(kk)), 1e-9);
        subplot(2, 6, i); plot(Lfit*1e3, kk, 'o', Lf*1e3, polyval(coef(i,:), Lf), 'r-'); grid on;
        title(sprintf('K%d%d（%s→%s）', r, c, names{c}, unames{r}));
        xlabel('L0 [mm]');
    end
end
sgtitle(f4, '各 LQR 增益随腿长变化（圆点：LQR 结果，红线：三次拟合）');
exportgraphics(f4, fullfile(outdir, 'K_vs_leg_length.png'), 'Resolution', 200);
fprintf('三次多项式拟合最大相对误差：%.2f%%\n', max(fit_err)*100);

fprintf('\n—— 粘贴到固件 chassisR_task.c / chassisL_task.c 的 Poly_Coefficient ——\n');
fprintf('float Poly_Coefficient[12][4]={');
for i = 1:12
    fprintf('{%.6f, %.6f, %.6f, %.6f}', coef(i,:));
    if i < 12; fprintf(',\n'); else; fprintf('};\n'); end
end
fprintf('（K 的符号约定与开源 get_k.m 完全一致：固件直接使用 lqr() 的 K，不取负号）\n');

%% 5. 非线性闭环仿真
fprintf('\n===== 第 5 部分：非线性闭环仿真（L0 = 0.15 m）=====\n');
Lsim = 0.15; pv = param_vec(par, Lsim, 0.048);
[A, B] = model_AB(Afun, Bfun, par, Lsim, 0.048); K = lqr(A, B, Q, Rw);
Tmax = 2.0; Tpmax = 3.0;                     % 轮力矩、髋力矩限幅 [N·m]（近似，按固件和电机改）
sat = @(u) [max(-Tmax, min(Tmax, u(1))); max(-Tpmax, min(Tpmax, u(2)))];
th0s = [5 10 15];
f5 = figure('Name', '非线性闭环仿真', 'Position', [100 100 1100 650]); cols = lines(3); hh = gobjects(1, 3);
for k = 1:numel(th0s)
    X0 = [deg2rad(th0s(k)); 0; 0; 0; 0; 0];
    [t, Xn] = ode45(@(t, X) fdyn(X, sat(-K*X), pv), [0 3], X0);
    [tl, Xl] = ode45(@(t, X) (A - B*K)*X, [0 3], X0);
    un = zeros(numel(t), 2); for j = 1:numel(t); un(j,:) = sat(-K*Xn(j,:)')'; end
    col = cols(k,:);
    subplot(2,2,1); hold on; hh(k) = plot(t, rad2deg(Xn(:,1)), '-', 'Color', col, 'LineWidth', 1.4);
                             plot(tl, rad2deg(Xl(:,1)), '--', 'Color', col, 'LineWidth', 1.2);
    subplot(2,2,2); hold on; plot(t, Xn(:,3), '-', tl, Xl(:,3), '--', 'Color', col, 'LineWidth', 1.2);
    subplot(2,2,3); hold on; plot(t, rad2deg(Xn(:,5)), '-', tl, rad2deg(Xl(:,5)), '--', 'Color', col, 'LineWidth', 1.2);
    subplot(2,2,4); hold on; plot(t, un(:,1), '-', t, un(:,2), ':', 'Color', col, 'LineWidth', 1.2);
    fprintf('初始 θ = %2d°：非线性模型 3 s 末 |θ| = %.3f°，|φ| = %.3f°，最大轮力矩 %.2f N·m\n', ...
        th0s(k), abs(rad2deg(Xn(end,1))), abs(rad2deg(Xn(end,5))), max(abs(un(:,1))));
end
subplot(2,2,1); grid on; ylabel('摆角 θ [°]'); title('实线：非线性模型；虚线：线性模型');
subplot(2,2,2); grid on; ylabel('位移 x [m]');
subplot(2,2,3); grid on; ylabel('机体俯仰 φ [°]'); xlabel('t [s]');
subplot(2,2,4); grid on; ylabel('力矩 [N·m]'); xlabel('t [s]'); title('实线：轮力矩 T；点线：髋力矩 Tp');
legend(hh, compose('初始 θ0 = %d°', th0s), 'Location', 'northeast');
exportgraphics(f5, fullfile(outdir, 'closed_loop_sim.png'), 'Resolution', 200);

save(fullfile(outdir, 'model_result.mat'), 'leg', 'par', 'Q', 'Rw', 'Lfit', 'Kall', 'coef', 'Asym', 'Bsym');
fprintf('\n结果已保存到 %s\n', outdir);


%% ======================= 局部函数 =======================

function pv = param_vec(p, Lleg, w)
% 参数向量顺序：[R L LM l mw mp M Iw Ip IM g]；虚拟腿质心取在中点：L = LM = Lleg/2
% Ip 按开源做法：细长板绕质心 mp*(长^2 + 宽^2)/12，宽 w
    Ip = p.mp * (Lleg^2 + w^2) / 12;
    pv = [p.R, Lleg/2, Lleg/2, p.l, p.mw, p.mp, p.M, p.Iw, Ip, p.IM, p.g];
end

function [A, B] = model_AB(Afun, Bfun, p, Lleg, w)
    pv = param_vec(p, Lleg, w);
    A = double(Afun(pv)); B = double(Bfun(pv));
end

function [L0, phi0, s] = fk(phi1, phi4, leg)
% 与达妙固件 VMC_calc_1_right() 相同的正运动学
    l1 = leg.a; l2 = leg.b; l3 = leg.b; l4 = leg.a; l5 = leg.l5;
    YD = l4*sin(phi4); YB = l1*sin(phi1); XD = l5 + l4*cos(phi4); XB = l1*cos(phi1);
    lBD = hypot(XD - XB, YD - YB);
    A0 = 2*l2*(XD - XB); B0 = 2*l2*(YD - YB); C0 = l2^2 + lBD^2 - l3^2;
    phi2 = 2*atan2(B0 + sqrt(max(0, A0^2 + B0^2 - C0^2)), A0 + C0);
    phi3 = atan2(YB - YD + l2*sin(phi2), XB - XD + l2*cos(phi2));
    XC = XB + l2*cos(phi2); YC = YB + l2*sin(phi2);
    L0 = hypot(XC - l5/2, YC); phi0 = atan2(YC, XC - l5/2);
    s = struct('phi2', phi2, 'phi3', phi3);
end

function J = jac_analytic(phi1, phi4, leg)
% 文档 2.3 节手推结果：[L̇0; φ̇0] = J [φ̇1; φ̇4]，J = [j11 j21; j12 j22]（j 的命名同固件）
    [L0, phi0, s] = fk(phi1, phi4, leg); p2 = s.phi2; p3 = s.phi3;
    l1 = leg.a; l4 = leg.a; den = sin(p3 - p2);
    j11 = l1*sin(phi0 - p3)*sin(phi1 - p2)/den;
    j12 = l1*cos(phi0 - p3)*sin(phi1 - p2)/(L0*den);
    j21 = l4*sin(phi0 - p2)*sin(p3 - phi4)/den;
    j22 = l4*cos(phi0 - p2)*sin(p3 - phi4)/(L0*den);
    J = [j11 j21; j12 j22];
end

function J = jac_numeric(phi1, phi4, leg)
    h = 1e-7; J = zeros(2);
    [a1, b1] = fk(phi1 + h, phi4, leg); [a2, b2] = fk(phi1 - h, phi4, leg); J(:,1) = [a1 - a2; b1 - b2]/(2*h);
    [a1, b1] = fk(phi1, phi4 + h, leg); [a2, b2] = fk(phi1, phi4 - h, leg); J(:,2) = [a1 - a2; b1 - b2]/(2*h);
end

function [phi1, phi4] = ik_general(L0, phi0, leg)
% 一般逆解：已知足端极坐标 (L0, φ0)，左右两条支链各解一个三角形（膝关节外八构型）
    C = [leg.l5/2 + L0*cos(phi0), L0*sin(phi0)];
    dA = norm(C);              aA = atan2(C(2), C(1));
    phi1 = aA + acos((leg.a^2 + dA^2 - leg.b^2) / (2*leg.a*dA));
    CE = C - [leg.l5 0];
    dE = norm(CE);             aE = atan2(CE(2), CE(1));
    phi4 = aE - acos((leg.a^2 + dE^2 - leg.b^2) / (2*leg.a*dE));
end
