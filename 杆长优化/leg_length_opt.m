%% 五连杆轮腿 —— 面向跳跃性能的杆长优化
% 文件：leg_length_opt.m        环境：MATLAB R2020b 及以上（无需任何工具箱）
%
% 设计变量：大腿 a = l1 = l4，小腿 b = l2 = l3（左右对称）；电机间距 l5 固定（底盘不用改）
% 坐标系与达妙固件 VMC_calc.c 完全一致：A(0,0)、E(l5,0) 为两个关节电机，y 轴向下为正，
%           C 为足端(轮轴)，虚拟腿长 L0 = |C - AE中点|，站立时 phi0 = pi/2
%
% 评价指标（每组 a,b 都算）：
%   1) h_jump    起跳高度：关节电机以峰值力矩(含转速下降)从蹲姿蹬到最长，积分腿伸展 ODE
%   2) tau_nom   常用腿长站立时单个关节电机力矩（越小越省电、越不易过热）
%   3) stroke    可用腿长行程
%   4) h_wheel   腾空后收腿，轮子离地高度（≈ 能跳上的台阶高度，仅作参考）
%   5) kappa_max 必需腿长范围内归一化雅可比条件数的最大值（越小越远离奇异，仅作参考）
% 约束：必需腿长范围内全部可达；膝角 / 足端夹角留安全裕度；膝点不撞机体；
%       站立力矩不超额定；a+b 不超上限
%
% 输出：results/ 文件夹下 4 张图 + opt_result.mat；命令行打印原方案与推荐方案对比，以及可直接
%       粘贴进固件的 VMC_init() 代码
%
% 用法：把本文件所在文件夹设为当前文件夹，直接运行。先改第 1 节的参数为你自己车的数据！
%       也可以在运行前定义结构体 P_user 覆盖任意参数，例如：
%       P_user = struct('sum_max', 0.216, 'tag', 'same_size'); leg_length_opt

clearvars -except P_user; clc; close all;

%% 1. 参数（按你的车修改）
P.l5        = 0.080;                 % 电机间距 [m]，打印件版 0.08，机加版 0.088
P.a_range   = 0.050:0.002:0.120;     % 大腿长度扫描范围 [m]
P.b_range   = 0.100:0.002:0.220;     % 小腿长度扫描范围 [m]
P.orig      = [0.075 0.140];         % 原方案 [a b]（达妙打印件版），用于对比

P.Lreq      = [0.10 0.20];           % 必须覆盖的腿长范围 [m]（下限要大于轮半径+间隙）
P.L_nom     = 0.15;                  % 常用站立腿长 [m]
P.knee_lim  = [20 170];              % 膝角(大腿-小腿夹角)允许范围 [deg]，170 防止伸直奇异
P.foot_lim  = [20 160];              % 足端两小腿夹角允许范围 [deg]，160 防止 B-C-D 共线奇异
P.knee_y_min= -0.03;                 % 膝点最高位置（y 向下为正，-0.03 即最多高出电机轴 3 cm）
P.sum_max   = 0.30;                  % a+b 上限 [m]，限制整机高度和重心
P.Lscan     = 0.08:0.0005:0.40;      % 腿长采样；起点 = 轮半径 60 mm + 20 mm 间隙（再短轮子会撞底盘）

P.m_body    = 1.44;                  % 半车机体质量 [kg]（与 get_k_length.m 一致，按实车改）
P.m_wheel   = 0.60;                  % 单侧轮+轮毂电机质量 [kg]
P.m_leg     = 0.10;                  % 单侧四根连杆质量 [kg]（估计值）
P.g         = 9.8;

P.tau_peak  = 6.0;                   % 关节电机跳跃时力矩上限 [N·m]（固件跳跃限幅 6；DM4310 V1.1 峰值 7）
P.tau_rated = 3.0;                   % 额定力矩 [N·m]
P.omega_nl  = 200*2*pi/60;           % 空载转速 [rad/s]，DM4310 24V 约 200 rpm（以手册为准）
P.eta       = 1/1.3;                 % 摩擦与惯性损失系数（沿用 v_angle_FixedTorque.m 的 1.3）

P.w         = [0.5 0.3 0.2];         % 综合评分权重 [跳跃高度, 站立力矩, 行程]
P.tag       = '';                    % 结果文件夹后缀，results 或 results_<tag>

if exist('P_user', 'var')            % 外部覆盖参数
    fn = fieldnames(P_user);
    for k = 1:numel(fn); P.(fn{k}) = P_user.(fn{k}); end
end

if isempty(P.tag); sub = 'results'; else; sub = ['results_' P.tag]; end
outdir = fullfile(fileparts(mfilename('fullpath')), sub);
if ~exist(outdir, 'dir'); mkdir(outdir); end

%% 2. 自检：解析逆解 + 固件正解 + 雅可比是否自洽（防止公式写错）
self_check(P.orig(1), P.orig(2), P);

%% 3. 网格扫描
na = numel(P.a_range); nb = numel(P.b_range);
fields = {'feasible','h_jump','h_wheel','v_takeoff','t_push','tau_nom','tau_max','stroke','Lmin','Lmax','kappa_max'};
for k = 1:numel(fields); R.(fields{k}) = nan(nb, na); end
R.reason = strings(nb, na);

fprintf('开始扫描 %d x %d = %d 组杆长 ...\n', na, nb, na*nb);
tic;
for i = 1:na
    for j = 1:nb
        r = evaluate_design(P.a_range(i), P.b_range(j), P);
        R.feasible(j,i) = r.feasible;  R.reason(j,i) = r.reason;
        if r.feasible
            for k = 2:numel(fields); R.(fields{k})(j,i) = r.(fields{k}); end
        end
    end
end
fprintf('扫描完成，用时 %.1f s，可行方案 %d 组\n', toc, nnz(R.feasible==1));
if ~any(R.feasible(:)==1)
    error('没有可行方案：请放宽约束（Lreq、knee_lim、knee_y_min、sum_max 等）或扩大扫描范围');
end

%% 4. 帕累托前沿 + 综合评分
[A, B] = meshgrid(P.a_range, P.b_range);
idx = find(R.feasible==1);
obj = [-R.h_jump(idx), R.tau_nom(idx), -R.stroke(idx)];     % 全部转成“越小越好”
isPareto = pareto_front(obj);

nrm = @(x) (x - min(x)) ./ max(max(x) - min(x), eps);
score = P.w(1)*nrm(R.h_jump(idx)) + P.w(2)*(1 - nrm(R.tau_nom(idx))) + P.w(3)*nrm(R.stroke(idx));
score(~isPareto) = -inf;                                     % 只在帕累托解里选
[~, best] = max(score);
rec = [A(idx(best)), B(idx(best))];

r_orig = evaluate_design(P.orig(1), P.orig(2), P);
r_rec  = evaluate_design(rec(1), rec(2), P);

%% 5. 打印结果
fprintf('\n================ 结果对比 ================\n');
print_cmp('大腿 a = l1 = l4 [mm]',  P.orig(1)*1e3,        rec(1)*1e3,        '%.0f');
print_cmp('小腿 b = l2 = l3 [mm]',  P.orig(2)*1e3,        rec(2)*1e3,        '%.0f');
print_cmp('是否满足全部约束',        r_orig.feasible,      r_rec.feasible,    '%d');
print_cmp('可达腿长下限 [mm]',      r_orig.Lmin*1e3,      r_rec.Lmin*1e3,    '%.0f');
print_cmp('可达腿长上限 [mm]',      r_orig.Lmax*1e3,      r_rec.Lmax*1e3,    '%.0f');
print_cmp('腿长行程 [mm]',          r_orig.stroke*1e3,    r_rec.stroke*1e3,  '%.0f');
print_cmp('常用腿长站立力矩 [N·m]', r_orig.tau_nom,       r_rec.tau_nom,     '%.3f');
print_cmp('必需范围最大站立力矩',   r_orig.tau_max,       r_rec.tau_max,     '%.3f');
print_cmp('离地速度 [m/s]',         r_orig.v_takeoff,     r_rec.v_takeoff,   '%.2f');
print_cmp('质心跳跃高度 [cm]',      r_orig.h_jump*100,    r_rec.h_jump*100,  '%.1f');
print_cmp('收腿后轮子离地 [cm]',    r_orig.h_wheel*100,   r_rec.h_wheel*100, '%.1f');
print_cmp('蹬伸时间 [ms]',          r_orig.t_push*1e3,    r_rec.t_push*1e3,  '%.0f');
print_cmp('最大条件数',             r_orig.kappa_max,     r_rec.kappa_max,   '%.2f');
if ~r_orig.feasible; fprintf('  原方案不满足约束的原因：%s\n', r_orig.reason); end

% 帕累托解中综合评分前 10
[ss, ord] = sort(score, 'descend'); ord = ord(isfinite(ss)); ord = ord(1:min(10, end));
fprintf('\n帕累托解综合评分前 %d（权重 跳跃/力矩/行程 = %.1f/%.1f/%.1f）：\n', numel(ord), P.w);
fprintf('  a[mm]  b[mm]  跳高[cm]  站立力矩[N·m]  行程[mm]  评分\n');
for k = ord'
    fprintf('  %5.0f  %5.0f  %8.1f  %13.3f  %8.0f  %.3f\n', A(idx(k))*1e3, B(idx(k))*1e3, ...
        R.h_jump(idx(k))*100, R.tau_nom(idx(k)), R.stroke(idx(k))*1e3, score(k));
end

fprintf('\n—— 粘贴到固件 User/Algorithm/VMC/VMC_calc.c 的 VMC_init() ——\n');
fprintf('\tvmc->l5=%.4ff;\n\tvmc->l1=%.4ff;\n\tvmc->l2=%.4ff;\n\tvmc->l3=%.4ff;\n\tvmc->l4=%.4ff;\n', ...
    P.l5, rec(1), rec(2), rec(2), rec(1));
fprintf('—— 同时把 get_k.m 中 leg 的范围改为 %.2f:0.01:%.2f 并更新质量参数，重新拟合 LQR ——\n', ...
    ceil(r_rec.Lmin*100)/100, floor(r_rec.Lmax*100)/100);

%% 6. 作图
mk = @(ax) [plot(ax, P.orig(1)*1e3, P.orig(2)*1e3, 'wo', 'MarkerSize', 9, 'LineWidth', 2), ...
            plot(ax, rec(1)*1e3,    rec(2)*1e3,    'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r')];

% 图1：指标热力图
f1 = figure('Name', '指标热力图', 'Position', [60 60 1100 820]);
maps  = {R.h_jump*100, R.tau_nom, R.stroke*1e3, R.h_wheel*100};
names = {'质心跳跃高度 [cm]', '常用腿长站立力矩 [N·m]', '腿长行程 [mm]', '收腿后轮子离地高度 [cm]'};
for k = 1:4
    ax = subplot(2, 2, k); hold(ax, 'on');
    im = imagesc(ax, P.a_range*1e3, P.b_range*1e3, maps{k});
    set(im, 'AlphaData', ~isnan(maps{k}));
    set(ax, 'YDir', 'normal', 'Color', [0.85 0.85 0.85]); axis(ax, 'tight'); colorbar(ax);
    h = mk(ax);
    xlabel(ax, '大腿 a [mm]'); ylabel(ax, '小腿 b [mm]'); title(ax, names{k});
    if k == 1; legend(ax, h, {'原方案', '推荐方案'}, 'Location', 'northeast'); end
end
sgtitle(f1, '五连杆杆长扫描（灰色 = 不满足约束）');
exportgraphics(f1, fullfile(outdir, '1_heatmap.png'), 'Resolution', 200);

% 图2：帕累托前沿
f2 = figure('Name', '帕累托前沿', 'Position', [100 100 760 560]); hold on; grid on;
scatter(R.tau_nom(idx), R.h_jump(idx)*100, 14, R.stroke(idx)*1e3, 'filled', 'MarkerFaceAlpha', 0.5);
cb = colorbar; cb.Label.String = '腿长行程 [mm]';
pf = idx(isPareto);
[~, o] = sort(R.tau_nom(pf));
plot(R.tau_nom(pf(o)), R.h_jump(pf(o))*100, 'k.-', 'MarkerSize', 12);
plot(r_orig.tau_nom, r_orig.h_jump*100, 'bo', 'MarkerSize', 10, 'LineWidth', 2);
plot(r_rec.tau_nom,  r_rec.h_jump*100,  'rp', 'MarkerSize', 16, 'MarkerFaceColor', 'r');
xlabel('常用腿长站立力矩 [N·m]（越小越好）'); ylabel('质心跳跃高度 [cm]（越大越好）');
legend({'可行方案', '帕累托前沿', '原方案', '推荐方案'}, 'Location', 'southeast');
title('跳跃高度 - 站立力矩 权衡');
exportgraphics(f2, fullfile(outdir, '2_pareto.png'), 'Resolution', 200);

% 图3：腿部构型简图
f3 = figure('Name', '构型对比', 'Position', [140 140 1100 460]);
designs = {P.orig, rec}; dname = {'原方案', '推荐方案'}; rr = {r_orig, r_rec};
for d = 1:2
    ax = subplot(1, 2, d); hold(ax, 'on'); axis(ax, 'equal'); grid(ax, 'on');
    Ls = [max(P.Lreq(1), rr{d}.Lmin), P.L_nom, rr{d}.Lmax];
    cols = lines(3);
    for k = 1:3
        draw_leg(ax, designs{d}(1), designs{d}(2), P.l5, Ls(k), cols(k,:));
    end
    set(ax, 'YDir', 'reverse');
    xlabel(ax, 'x [m]'); ylabel(ax, 'y [m]（向下）');
    title(ax, sprintf('%s  a=%.0f mm, b=%.0f mm', dname{d}, designs{d}(1)*1e3, designs{d}(2)*1e3));
    legend(ax, findobj(ax, 'Tag', 'leg'), compose('L0 = %.0f mm', fliplr(Ls)*1e3), 'Location', 'southoutside', 'Orientation', 'horizontal');
end
exportgraphics(f3, fullfile(outdir, '3_configuration.png'), 'Resolution', 200);

% 图4：随腿长变化的力矩/推力曲线 + 起跳过程
f4 = figure('Name', '曲线对比', 'Position', [180 180 1150 760]);
sty = {'b-', 'r-'};
ax1 = subplot(2,2,1); hold on; grid on; ax2 = subplot(2,2,2); hold on; grid on;
ax3 = subplot(2,2,3); hold on; grid on; ax4 = subplot(2,2,4); hold on; grid on;
for d = 1:2
    c = rr{d}.curve;
    plot(ax1, c.L*1e3, c.tau_stand, sty{d}, 'LineWidth', 1.5);
    plot(ax2, c.L*1e3, c.F0max, sty{d}, 'LineWidth', 1.5);
    plot(ax3, rr{d}.traj.t*1e3, rr{d}.traj.L*1e3, sty{d}, 'LineWidth', 1.5);
    plot(ax4, rr{d}.traj.t*1e3, rr{d}.traj.v, sty{d}, 'LineWidth', 1.5);
end
yline(ax1, P.tau_rated, 'k--', '额定力矩'); xline(ax1, P.L_nom*1e3, 'k:');
yline(ax2, P.m_body*P.g, 'k--', '半车重力');
xlabel(ax1, '腿长 L0 [mm]'); ylabel(ax1, '站立时单电机力矩 [N·m]'); title(ax1, '站立力矩 - 腿长');
xlabel(ax2, '腿长 L0 [mm]'); ylabel(ax2, '最大静态推力 F0 [N]');  title(ax2, '峰值力矩下可提供的沿腿推力');
xlabel(ax3, '时间 [ms]'); ylabel(ax3, '腿长 [mm]');  title(ax3, '蹬伸过程腿长');
xlabel(ax4, '时间 [ms]'); ylabel(ax4, '伸腿速度 [m/s]'); title(ax4, '蹬伸过程速度（末端即离地前速度）');
legend(ax1, dname, 'Location', 'best');
exportgraphics(f4, fullfile(outdir, '4_curves.png'), 'Resolution', 200);

% 图5：腿总长 a+b 与最优性能的关系（帮助决定 sum_max 取多少）
S = round((A + B) * 1e3);                       % 总长 [mm]
s_list = unique(S(idx)); s_list = s_list(:)';
best_h = nan(size(s_list)); best_hw = best_h; best_tau = best_h; best_ab = nan(numel(s_list), 2);
for k = 1:numel(s_list)
    m = idx(S(idx) == s_list(k));
    [best_h(k), ii] = max(R.h_jump(m));
    best_hw(k) = R.h_wheel(m(ii)); best_tau(k) = R.tau_nom(m(ii)); best_ab(k,:) = [A(m(ii)) B(m(ii))];
end
f5 = figure('Name', '总长-性能', 'Position', [220 220 900 520]);
yyaxis left;  plot(s_list, best_h*100, 'b-', s_list, best_hw*100, 'b--', 'LineWidth', 1.5);
ylabel('高度 [cm]');
yyaxis right; plot(s_list, best_tau, 'r-', 'LineWidth', 1.5); ylabel('该方案站立力矩 [N·m]');
xline(sum(P.orig)*1e3, 'k:', '原方案总长', 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off'); grid on;
xlabel('腿总长 a + b [mm]');
legend({'质心跳跃高度（同总长下最优）', '收腿后轮子离地', '站立力矩（网格离散导致锯齿）'}, 'Location', 'southeast');
title('腿越长跳得越高，但站立力矩和整机高度也随之增加');
exportgraphics(f5, fullfile(outdir, '5_total_length.png'), 'Resolution', 200);

save(fullfile(outdir, 'opt_result.mat'), 'P', 'R', 'rec', 'r_orig', 'r_rec');
fprintf('\n图和数据已保存到 %s\n', outdir);


%% ======================= 以下为局部函数 =======================

function r = evaluate_design(a, b, P)
% 评价一组杆长
    r = struct('feasible', 0, 'reason', "", 'h_jump', NaN, 'h_wheel', NaN, 'v_takeoff', NaN, 't_push', NaN, ...
               'tau_nom', NaN, 'tau_max', NaN, 'stroke', NaN, 'Lmin', NaN, 'Lmax', NaN, ...
               'kappa_max', NaN, 'knee_ext', NaN, 'shank_F_max', NaN, 'curve', [], 'traj', []);
    if a + b > P.sum_max; r.reason = "a+b 超过上限"; return; end

    L = P.Lscan;
    ok = false(size(L));
    for k = 1:numel(L)
        [phi1, valid] = ik_sym(L(k), a, b, P.l5);
        if ~valid; continue; end
        gm = leg_geometry(phi1, pi - phi1, a, b, P.l5);
        ok(k) = gm.knee >= P.knee_lim(1) && gm.knee <= P.knee_lim(2) && ...
                gm.foot >= P.foot_lim(1) && gm.foot <= P.foot_lim(2) && ...
                gm.yB >= P.knee_y_min;
    end
    % 包含必需范围下限的连续可行区间
    k0 = find(L >= P.Lreq(1), 1);
    if ~ok(k0); r.reason = "必需腿长下限不可达或违反约束"; return; end
    k1 = k0; while k1 > 1 && ok(k1-1); k1 = k1 - 1; end
    k2 = k0; while k2 < numel(L) && ok(k2+1); k2 = k2 + 1; end
    r.Lmin = L(k1); r.Lmax = L(k2); r.stroke = r.Lmax - r.Lmin;
    if r.Lmax < P.Lreq(2); r.reason = "必需腿长上限不可达或违反约束"; return; end

    % 沿可行区间计算雅可比、站立力矩、条件数
    Lc = L(k1:k2);
    F0s = P.m_body * P.g;
    tau_stand = zeros(size(Lc)); gL = zeros(size(Lc)); kap = zeros(size(Lc));
    foot = zeros(size(Lc)); kext = zeros(size(Lc));
    for k = 1:numel(Lc)
        phi1 = ik_sym(Lc(k), a, b, P.l5);
        J = jacobian_num(phi1, pi - phi1, a, b, P.l5);       % d[L0; phi0]/d[phi1; phi4]
        tau = J.' * [F0s; 0];                                  % tau = J^T * [F0; Tp]
        tau_stand(k) = max(abs(tau));
        gL(k) = abs(J(1,1) - J(1,2));                          % 对称运动 dphi4 = -dphi1 时的 dL0/dphi1
        kap(k) = cond([J(1,:); Lc(k) * J(2,:)]);               % 量纲统一后的条件数
        gm = leg_geometry(phi1, pi - phi1, a, b, P.l5);
        foot(k) = gm.foot; kext(k) = gm.x_ext;
    end
    inreq = Lc >= P.Lreq(1) - 1e-9 & Lc <= P.Lreq(2) + 1e-9;
    r.tau_nom   = interp1(Lc, tau_stand, P.L_nom);
    r.tau_max   = max(tau_stand(inreq));
    r.kappa_max = max(kap(inreq));
    r.knee_ext  = max(kext(inreq));                           % 膝点离腿中心线的最大水平距离
    r.curve = struct('L', Lc, 'tau_stand', tau_stand, 'F0max', 2 * P.eta * P.tau_peak ./ gL, 'foot', foot);
    if r.tau_max > P.tau_rated; r.reason = "站立力矩超过额定"; return; end

    % 起跳仿真：从必需范围下限蹬到可达上限
    gI = griddedInterpolant(Lc, gL, 'pchip');
    [r.h_jump, r.v_takeoff, r.t_push, r.traj] = jump_sim(gI, P.Lreq(1), r.Lmax, P);
    % 腾空后收腿到必需下限：轮子相对整体质心再抬高 ΔL * m_body / m_total（固件跳跃第 3 阶段就是收腿）
    r.h_wheel = r.h_jump + (r.Lmax - P.Lreq(1)) * P.m_body / (P.m_body + P.m_wheel + P.m_leg);
    % 蹬伸时小腿轴向力（小腿两端铰接，是二力杆）：S = F0 / (2 cos(足端夹角/2))
    gam = interp1(Lc, foot, r.traj.L, 'linear', 'extrap');
    r.shank_F_max = max(r.traj.F0 ./ (2 * cosd(gam / 2)));
    r.feasible = 1;
end

function [h, v_end, t_end, traj] = jump_sim(gI, Lstart, Lend, P)
% 腿伸展动力学：m*L'' = F0 - m*g，F0 = 2*tau/|dL/dphi1|，tau 随电机转速线性下降
% 离地瞬间轮子和连杆被带起，按动量守恒折算整体速度，再算抛体高度
    m = P.m_body;
    acc = @(L, Ld) 2 * P.eta * P.tau_peak * max(0, 1 - max(Ld, 0) / gI(L) / P.omega_nl) / gI(L) / m - P.g;
    traj = struct('t', 0, 'L', Lstart, 'v', 0, 'F0', 0);
    if acc(Lstart, 0) <= 0; h = 0; v_end = 0; t_end = 0; return; end
    opts = odeset('Events', @(t, x) jump_events(t, x, Lend), ...
                  'RelTol', 1e-6, 'AbsTol', 1e-8, 'MaxStep', 2e-3);
    [t, x] = ode45(@(t, x) [x(2); acc(x(1), x(2))], [0 1], [Lstart; 0], opts);
    v_end = max(x(end, 2), 0); t_end = t(end);
    v_sys = m * v_end / (m + P.m_wheel + P.m_leg);
    h = v_sys^2 / (2 * P.g);
    F0 = m * (arrayfun(acc, x(:,1), x(:,2)) + P.g);            % 沿腿推力
    traj = struct('t', t, 'L', x(:,1), 'v', x(:,2), 'F0', F0);
end

function [value, isterminal, direction] = jump_events(~, x, Lend)
% 事件：腿伸到可达上限（离地），或伸腿速度降为 0（推不动）
    value      = [x(1) - Lend; x(2) + 1e-6];
    isterminal = [1; 1];
    direction  = [1; -1];
end

function [phi1, valid] = ik_sym(L, a, b, l5)
% 对称站姿（足端在 AE 中点正下方）的解析逆解，膝关节外八构型
    d = hypot(l5/2, L);
    valid = d < a + b && d > abs(a - b);
    if ~valid; phi1 = NaN; return; end
    alpha = atan2(L, l5/2);
    beta  = acos((a^2 + d^2 - b^2) / (2*a*d));
    phi1  = alpha + beta;
end

function [L0, phi0, s] = fk_firmware(phi1, phi4, a, b, l5)
% 与达妙固件 VMC_calc_1_right() 完全相同的正运动学
    l1 = a; l2 = b; l3 = b; l4 = a;
    YD = l4*sin(phi4); YB = l1*sin(phi1);
    XD = l5 + l4*cos(phi4); XB = l1*cos(phi1);
    lBD = sqrt((XD - XB)^2 + (YD - YB)^2);
    A0 = 2*l2*(XD - XB); B0 = 2*l2*(YD - YB);
    C0 = l2^2 + lBD^2 - l3^2;
    phi2 = 2*atan2(B0 + sqrt(max(0, A0^2 + B0^2 - C0^2)), A0 + C0);   % max 防止 B-C-D 共线时舍入成负数
    phi3 = atan2(YB - YD + l2*sin(phi2), XB - XD + l2*cos(phi2));
    XC = l1*cos(phi1) + l2*cos(phi2); YC = l1*sin(phi1) + l2*sin(phi2);
    L0 = sqrt((XC - l5/2)^2 + YC^2);
    phi0 = atan2(YC, XC - l5/2);
    s = struct('phi2', phi2, 'phi3', phi3, 'XB', XB, 'YB', YB, 'XC', XC, 'YC', YC, 'XD', XD, 'YD', YD);
end

function J = jacobian_num(phi1, phi4, a, b, l5)
% 数值雅可比 d[L0; phi0]/d[phi1; phi4]（中心差分）
    h = 1e-6; J = zeros(2);
    [Lp, pp] = fk_firmware(phi1 + h, phi4, a, b, l5); [Lm, pm] = fk_firmware(phi1 - h, phi4, a, b, l5);
    J(:,1) = [Lp - Lm; pp - pm] / (2*h);
    [Lp, pp] = fk_firmware(phi1, phi4 + h, a, b, l5); [Lm, pm] = fk_firmware(phi1, phi4 - h, a, b, l5);
    J(:,2) = [Lp - Lm; pp - pm] / (2*h);
end

function gm = leg_geometry(phi1, phi4, a, b, l5)
% 膝角、足端夹角、膝点高度
    [~, ~, s] = fk_firmware(phi1, phi4, a, b, l5);
    A = [0 0]; Bp = [s.XB s.YB]; C = [s.XC s.YC]; D = [s.XD s.YD];
    ang = @(u, v) acosd(max(-1, min(1, dot(u, v) / (norm(u) * norm(v)))));
    gm.knee = ang(A - Bp, C - Bp);
    gm.foot = ang(Bp - C, D - C);
    gm.yB = min(s.YB, s.YD);
    gm.x_ext = max(abs([s.XB s.XD] - l5/2));                % 膝点离腿中心线的水平距离
end

function self_check(a, b, P)
% 1) 逆解 -> 固件正解 能否回到同一腿长、phi0 = pi/2
% 2) 数值雅可比与固件 VMC_calc_2() 的解析 j11/j12 是否一致
    Ls = linspace(P.Lreq(1), P.Lreq(2), 11);
    eL = 0; ep = 0; eJ = 0;
    for L = Ls
        phi1 = ik_sym(L, a, b, P.l5); phi4 = pi - phi1;
        [L0, phi0, s] = fk_firmware(phi1, phi4, a, b, P.l5);
        eL = max(eL, abs(L0 - L)); ep = max(ep, abs(phi0 - pi/2));
        J = jacobian_num(phi1, phi4, a, b, P.l5);
        j11 = a*sin(phi0 - s.phi3)*sin(phi1 - s.phi2)/sin(s.phi3 - s.phi2);
        j12 = a*cos(phi0 - s.phi3)*sin(phi1 - s.phi2)/(L0*sin(s.phi3 - s.phi2));
        eJ = max([eJ, abs(abs(j11) - abs(J(1,1))) / abs(J(1,1)), abs(abs(j12) - abs(J(2,1))) / abs(J(2,1))]);
    end
    fprintf('自检（a=%.0f mm, b=%.0f mm）：腿长误差 %.2e m，phi0 误差 %.2e rad，雅可比与固件解析式相对误差 %.2e\n', ...
        a*1e3, b*1e3, eL, ep, eJ);
    if eL > 1e-9 || ep > 1e-9 || eJ > 1e-4
        error('自检失败：逆解与固件正解不一致，请检查坐标系或构型分支');
    end
end

function isP = pareto_front(obj)
% 非支配解（所有目标越小越好）
    n = size(obj, 1); isP = true(n, 1);
    for i = 1:n
        if ~isP(i); continue; end
        dom = all(obj <= obj(i,:), 2) & any(obj < obj(i,:), 2);
        if any(dom); isP(i) = false; end
    end
end

function draw_leg(ax, a, b, l5, L, col)
    phi1 = ik_sym(L, a, b, l5);
    [~, ~, s] = fk_firmware(phi1, pi - phi1, a, b, l5);
    plot(ax, [0 s.XB s.XC s.XD l5], [0 s.YB s.YC s.YD 0], '-o', 'Color', col, 'LineWidth', 2, ...
         'MarkerFaceColor', col, 'Tag', 'leg');
    plot(ax, [0 l5], [0 0], 'k-', 'LineWidth', 4);
    rectangle(ax, 'Position', [s.XC - 0.0603, s.YC - 0.0603, 2*0.0603, 2*0.0603], 'Curvature', 1, ...
              'EdgeColor', [col 0.35], 'LineStyle', '--');
end

function print_cmp(name, v1, v2, fmt)
    fprintf(['  %-22s  原方案 ' fmt '    推荐 ' fmt '\n'], name, v1, v2);
end
