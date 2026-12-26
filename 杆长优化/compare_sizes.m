function compare_sizes()
%% 不同腿总长 a+b 上限下的最优方案对比 —— 用来决定腿总长取多少
% 对每个总长上限调用 leg_length_opt，取推荐方案，再补充结构与尺寸方面的估算：
%   小腿屈曲安全系数（打印件二力杆，弱轴欧拉屈曲）、连杆实际打印长度、膝点前后伸出量
% 结果打印成表，并保存 results_sizes/size_tradeoff.png

caps = [0.2151 0.230 0.250 0.260 0.280 0.300];

% —— 打印件参数（按你的切片设置和材料改）——
S.E        = 1.5e9;          % FDM 打印 PETG 等效弹性模量 [Pa]（偏保守，PA-CF 约 3~5 GPa）
S.w        = 0.034;          % 小腿截面宽 [m]（达妙打印件 连杆1/2 宽 34 mm）
S.t        = 0.008;          % 小腿截面厚 [m]（取较薄的连杆2：8 mm）
S.boss     = 0.012;          % 孔端凸台半径 [m]，打印长度 = 孔距 + 2*boss
S.bed      = 0.220;          % 打印机平台边长 [m]（Ender-3 为 220，拓竹 A1/X1 为 256）
S.chassis  = 0.144;          % 底盘前后长度 [m]（达妙打印件底盘 144 mm）

rows = struct([]);
for k = 1:numel(caps)
    tag = sprintf('sum%d', round(caps(k)*1e3));
    run_case(struct('sum_max', caps(k), 'tag', tag));
    d = load(fullfile(fileparts(mfilename('fullpath')), ['results_' tag], 'opt_result.mat'));
    if k == 1; rows = add_row(rows, '原方案', d.P.orig, d.r_orig, S, d.P); end
    rows = add_row(rows, sprintf('≤%d', round(caps(k)*1e3)), d.rec, d.r_rec, S, d.P);
end

%% 打印对比表
base = rows(1);
fprintf('\n=========================== 腿总长取舍对比 ===========================\n');
fprintf('%-7s %4s %4s %5s | %6s %6s %6s | %6s %6s %6s %7s %6s\n', '方案', 'a', 'b', 'a+b', ...
    '质心跳', '轮离地', '站立τ', '小腿力', '屈曲K', '小腿件', '膝伸出', '前后宽');
fprintf('%-7s %4s %4s %5s | %6s %6s %6s | %6s %6s %6s %7s %6s\n', '', 'mm', 'mm', 'mm', ...
    'cm', 'cm', 'N·m', 'N', '倍', 'mm', 'mm', 'mm');
for r = rows
    fprintf('%-7s %4.0f %4.0f %5.0f | %6.1f %6.1f %6.2f | %6.0f %6.1f %6.0f %7.0f %6.0f\n', r.name, ...
        r.a*1e3, r.b*1e3, (r.a+r.b)*1e3, r.h*100, r.hw*100, r.tau, r.SF, r.buckle_K, ...
        r.print_len*1e3, r.knee_ext*1e3, r.span*1e3);
end
fprintf('\n说明：屈曲K = 小腿欧拉临界载荷 / 蹬伸时最大小腿轴力（不含落地冲击）；小腿件 = 打印长度（平台 %d mm）；\n', round(S.bed*1e3));
fprintf('      前后宽 = 蹲姿时两膝点的前后跨度（底盘 %d mm）。大腿根部弯矩由电机力矩封顶，与杆长无关：\n', round(S.chassis*1e3));
fprintf('      τ=%.0f N·m、截面 35×8 mm 时 σ = %.1f MPa，远低于打印 PETG 约 30 MPa 的强度。\n', ...
    d.P.tau_peak, d.P.tau_peak / (0.008*0.035^2/6) / 1e6);

%% 收益-代价图（相对原方案的百分比）
outdir = fullfile(fileparts(mfilename('fullpath')), 'results_sizes');
if ~exist(outdir, 'dir'); mkdir(outdir); end
L = [rows.a] + [rows.b];
pct = @(v, v0) (v ./ v0 - 1) * 100;
f = figure('Position', [100 100 900 540]); hold on; grid on;
plot(L(2:end)*1e3, pct([rows(2:end).h],  base.h),  'b-o',  'LineWidth', 1.8);
plot(L(2:end)*1e3, pct([rows(2:end).hw], base.hw), 'b--s', 'LineWidth', 1.5);
plot(L(2:end)*1e3, pct([rows(2:end).tau], base.tau), 'r-o', 'LineWidth', 1.8);
plot(L(2:end)*1e3, pct([rows(2:end).span], base.span), 'r--s', 'LineWidth', 1.5);
plot(L(2:end)*1e3, pct(base.buckle_K ./ [rows(2:end).buckle_K], 1), 'm-.^', 'LineWidth', 1.5);
yline(0, 'k-'); xline((base.a + base.b)*1e3, 'k:', '原方案', 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
xlabel('腿总长 a + b [mm]'); ylabel('相对原方案的变化 [%]');
legend({'质心跳跃高度（收益）', '收腿后轮子离地（收益）', '站立力矩（代价）', ...
        '蹲姿前后跨度（代价）', '小腿屈曲风险 1/K（代价）'}, 'Location', 'northwest');
title('腿总长的收益与代价');
exportgraphics(f, fullfile(outdir, 'size_tradeoff.png'), 'Resolution', 200);
save(fullfile(outdir, 'size_tradeoff.mat'), 'rows', 'S');
fprintf('\n图已保存到 %s\n', outdir);
end

function run_case(P_user) %#ok<INUSD>  P_user 被 leg_length_opt 读取
    leg_length_opt;          % 脚本在本函数工作区内运行，不会清掉调用者的变量
    close all;
end

function rows = add_row(rows, name, ab, r, S, P)
    a = ab(1); b = ab(2);
    I = S.w * S.t^3 / 12;
    Pcr = pi^2 * S.E * I / b^2;
    row = struct('name', name, 'a', a, 'b', b, 'h', r.h_jump, 'hw', r.h_wheel, 'tau', r.tau_nom, ...
        'SF', r.shank_F_max, 'buckle_K', Pcr / r.shank_F_max, 'print_len', b + 2*S.boss, ...
        'knee_ext', r.knee_ext, 'span', 2*r.knee_ext, 'Lmax', r.Lmax);   % 两膝关于腿中心线对称
    if isempty(rows); rows = row; else; rows(end+1) = row; end
end
