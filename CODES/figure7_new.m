%% ============================================================
% Figure 7 (Redesigned)
% Impact of CD8+ T-cell exhaustion coefficient p28 on tumor dynamics
% Multi-panel publication-style figure
%% ============================================================
%% ============================================================
clc; clear; close all;

%% =========================
immune_capacity = 0.1; %% 2 是正常状态
self_constant = 1;
% 参数定义
% =========================
par.p1  = 0;          % 这里改成 0
par.p2  = 0.5;
par.p3  = 0.05;
par.p4  = 10;
par.p5  = 1e20;% 
par.p6  = 1e-9*self_constant;% 5e-9
par.p7  = 1e8; %  1e10
par.p8  = 1e-12*self_constant;
par.p9  = 0.1;
par.p10 = 0.9;
par.p11 = 1e9;
par.p12 = 9*1.22e10;
par.p13 = 0.1;
par.p14 = 1e-9*self_constant;
par.p15 = 1.0;
par.p16 = 0.01;
par.p17 = 1e-10*self_constant;
par.p18 = 1;
par.p19 = 1e8;
par.p20 = 0.01;
par.p21 = 1e1*immune_capacity;
par.p22 = 1e1*immune_capacity;
par.p23 = 0.01;
par.p24 = 0.01;
par.p25 = 1e7;
par.p26 = 1e8;
par.p27 = 0.01;
par.p28 = 0.5;
par.p29 = 1e1*immune_capacity;
par.p30 = 1;% 8e-8
par.p31 = 1;
par.p32 = 1;
par.p33 = 0.1;
par.p34 = 1e4;
par.p35 = 1e9;
par.p36 = 9*1.22e10;
par.p37 = 1e-11*self_constant;
par.p38 = 1.1;
par.p39 = 1e-10*self_constant;
par.p40 = 2;
par.p41 = 0.01;
par.p42 = 1e12;
par.p43 = 0.01;
par.p44 = 0.01;
par.p45 = 0.9;
par.p46 = 0.01;
par.p47 = 1;
par.p48 = 0.01;
par.p49 = 1;
par.p50 = 1;
par.p51 = 1e5*immune_capacity;
par.p52 = 50;
par.p53 = 0.01;
par.p54 = 0;
par.p55 = 0;
par.p56 = 1e2; %% 转录系数
par.p57 = 1e2; %% 翻译系数

par.p58 = 1e20;
par.p59 = 1e2;
par.p60 = 0;

par.p61 = 1e8;



% 肿瘤清零阈值
par.Tu_cutoff = 1e-4;

%% =========================
% 初值
% 变量顺序：
% 1 Tu, 2 N, 3 C, 4 F1, 5 F2, 6 F3, 7 W, 8 Wp, 9 X, 10 A,
% 11 Tc, 12 Tc_non, 13 Tcp, 14 Z, 15 Zp, 16 R1 MHC-2, 17 R2 MHC-1,
% 18 F1p, 19 F2p, 20 F3p, 21 Y, 22 Yp, 23 B, 24 Bp, 25 P,
% 26 C1, 27 M1, 28 M2, 29 M3, 30 Xp 31 RNA  32 N_inside  33 complex_1
% 34 complex_2  35 tumor membrane protein 36 tumor MHC-1 complex
%% =========================
y0 = zeros(36,1);

y0(1)  = 100;
y0(2)  = 0;
y0(3)  = 0;
y0(4)  = 0;
y0(5)  = 1e10;
y0(6)  = 0;
y0(7)  = 1e6;
y0(8)  = 9999*1e6;
y0(9)  = 0;
y0(10) = 1e10;
y0(11) = 1e6;
y0(12) = 9999*1e6;
y0(13) = 0;
y0(14) = 0;
y0(15) = 0;
y0(16) = 0;
y0(17) = 0;
y0(18) = 0;
y0(19) = 1e10;
y0(20) = 0;
y0(21) = 0;
y0(22) = 0;
y0(23) = 1e10;
y0(24) = 9999*1e10;
y0(25) = 1e6;
y0(26) = 0;
y0(27) = 0;
y0(28) = 1e10;
y0(29) = 0;
y0(30) = 0;

y0(31) = 0;
y0(32) = 0;
y0(33) = 0;
y0(34) = 0;


y0(35) = 0; % tumor membrane protein
y0(36) = 0; % tumor MHC-1 complex

%% =========================
% Simulation settings
% =========================


%% ============================================================
% Redesigned Figure 7
% Clean Cell-style layout without nested tiledlayout
% Effect of CD8+ T-cell exhaustion coefficient p28 on tumor dynamics
%% ============================================================

% 设置不同的 CD8+ T-cell exhaustion coefficient p28
p28_values = [0 0.1 0.2 0.3 0.4 0.5];
tspan = [0 100];

nP = numel(p28_values);

% 预分配结果
T_all = cell(nP,1);
Tu_all = cell(nP,1);
Tu_plot_all = cell(nP,1);

finalTumor = zeros(nP,1);
timeToClear = nan(nP,1);
stateCode = zeros(nP,1); 
% stateCode: 0 = clearance, 1 = low-level persistence, 2 = escape

% 颜色：低 exhaustion 为蓝色，高 exhaustion 为红色
cmap = [
    49 130 189
    107 174 214
    158 202 225
    253 174 97
    244 109 67
    215 48 39
] / 255;

%% =========================
% Run simulations
% =========================
for i = 1:nP

    par_temp = par;
    par_temp.p28 = p28_values(i);

    opts = odeset('RelTol',1e-6,'AbsTol',1e-9);

    [t,y] = ode15s(@(t,y) tumor_immune_interaction(t,y,par_temp), ...
        tspan, y0, opts);

    Tu = y(:,1);

    % 将低于阈值的肿瘤细胞视为清除
    Tu(Tu < par_temp.Tu_cutoff) = 0;

    % log 坐标下不能显示 0，因此用于作图时替换为 cutoff
    Tu_plot = max(Tu, par_temp.Tu_cutoff);

    T_all{i} = t;
    Tu_all{i} = Tu;
    Tu_plot_all{i} = Tu_plot;

    finalTumor(i) = Tu(end);

    % 计算首次清除时间
    clear_idx = find(Tu <= par_temp.Tu_cutoff, 1, 'first');
    if ~isempty(clear_idx)
        timeToClear(i) = t(clear_idx);
    end

    % 状态分类
    if finalTumor(i) <= par_temp.Tu_cutoff
        stateCode(i) = 0;   % clearance
    elseif finalTumor(i) < 1e3
        stateCode(i) = 1;   % low-level persistence
    else
        stateCode(i) = 2;   % escape
    end

end

%% =========================
% Determine common y-limits for log plots
% =========================
allTuPlot = [];
for i = 1:nP
    allTuPlot = [allTuPlot; Tu_plot_all{i}(:)];
end

ymin = par.Tu_cutoff;
ymax = max(allTuPlot);
ymax = 10^ceil(log10(ymax));

%% ============================================================
% Create clean figure
%% ============================================================

fig = figure('Color','w','Units','centimeters','Position',[3 3 24 16]);

% 使用固定 axes 位置，避免 tiledlayout/subplot 混乱
axA = axes('Position',[0.08 0.34 0.58 0.56]);  % 主图
axB = axes('Position',[0.73 0.60 0.22 0.30]);  % 右上 summary
axC = axes('Position',[0.73 0.16 0.22 0.30]);  % 右下 summary

%% ------------------------------------------------------------
% Panel A: combined tumor dynamics
%% ------------------------------------------------------------
axes(axA);
hold on;

for i = 1:nP
    plot(T_all{i}, Tu_plot_all{i}, ...
        'LineWidth', 2.8, ...
        'Color', cmap(i,:));
end

set(axA, 'YScale','log');
ylim([ymin ymax]);
xlim(tspan);

% 阈值线
yline(par.Tu_cutoff, '--', ...
    'Color', [0.35 0.35 0.35], ...
    'LineWidth', 1.2);

text(2, par.Tu_cutoff*1.8, ...
    'Tumor eradication threshold', ...
    'FontSize', 9.5, ...
    'Color', [0.35 0.35 0.35]);

xlabel('Time', 'FontSize', 12);
ylabel('Tumor cells, T_u', 'FontSize', 12);

title('Tumor-cell dynamics under increasing CD8^+ T-cell exhaustion', ...
    'FontSize', 13.5, ...
    'FontWeight','bold');

legendText = arrayfun(@(x) sprintf('p_{28} = %.1f', x), ...
    p28_values, 'UniformOutput', false);

lgd = legend(legendText, ...
    'Location','southwest', ...
    'Box','off', ...
    'FontSize', 9.5);

grid on;
box off;

set(axA, ...
    'FontName','Arial', ...
    'FontSize', 11, ...
    'LineWidth', 1.2, ...
    'TickDir','out', ...
    'GridAlpha',0.12, ...
    'MinorGridAlpha',0.08);

% Panel label
text(axA, -0.12, 1.05, 'A', ...
    'Units','normalized', ...
    'FontSize', 18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Panel B: final tumor burden
%% ------------------------------------------------------------
axes(axB);
hold on;

finalTumorPlot = max(finalTumor, par.Tu_cutoff);

plot(p28_values, finalTumorPlot, '-', ...
    'Color', [0.15 0.15 0.15], ...
    'LineWidth', 1.6);

scatter(p28_values, finalTumorPlot, 65, cmap, ...
    'filled', ...
    'MarkerEdgeColor', [0.15 0.15 0.15], ...
    'LineWidth', 0.8);

set(axB, 'YScale','log');
ylim([ymin ymax]);
xlim([min(p28_values)-0.03 max(p28_values)+0.03]);

yline(par.Tu_cutoff, '--', ...
    'Color', [0.45 0.45 0.45], ...
    'LineWidth', 1.0);

xlabel('p_{28}', 'FontSize', 11);
ylabel('Final T_u', 'FontSize', 11);

title('Endpoint tumor burden', ...
    'FontSize', 12, ...
    'FontWeight','bold');

grid on;
box off;

set(axB, ...
    'FontName','Arial', ...
    'FontSize', 10.5, ...
    'LineWidth', 1.1, ...
    'TickDir','out', ...
    'GridAlpha',0.12);

text(axB, -0.25, 1.10, 'B', ...
    'Units','normalized', ...
    'FontSize', 18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Panel C: time to clearance
%% ------------------------------------------------------------
axes(axC);
hold on;

clearMask = ~isnan(timeToClear);
notClearMask = isnan(timeToClear);

% 已清除
scatter(p28_values(clearMask), timeToClear(clearMask), ...
    70, [0.10 0.55 0.25], ...
    'filled', ...
    'MarkerEdgeColor', [0.1 0.1 0.1], ...
    'LineWidth', 0.8);

% 未清除，放在 tspan 末端
scatter(p28_values(notClearMask), ...
    repmat(tspan(2), sum(notClearMask), 1), ...
    75, [0.80 0.20 0.15], ...
    'filled', ...
    'd', ...
    'MarkerEdgeColor', [0.1 0.1 0.1], ...
    'LineWidth', 0.8);

% 连接趋势线：仅连接已清除点
if sum(clearMask) >= 2
    plot(p28_values(clearMask), timeToClear(clearMask), '-', ...
        'Color', [0.10 0.45 0.20], ...
        'LineWidth', 1.5);
end

% 未清除参考线
yline(tspan(2), ':', ...
    'Color', [0.55 0.55 0.55], ...
    'LineWidth', 1.0);

text(min(p28_values)+0.02, tspan(2)-5, ...
    'Not cleared within simulation window', ...
    'FontSize', 8.5, ...
    'Color', [0.45 0.45 0.45]);

xlim([min(p28_values)-0.03 max(p28_values)+0.03]);
ylim([0 tspan(2)+8]);

xlabel('p_{28}', 'FontSize', 11);
ylabel('Time to clearance', 'FontSize', 11);

title('Tumor clearance time', ...
    'FontSize', 12, ...
    'FontWeight','bold');

grid on;
box off;

set(axC, ...
    'FontName','Arial', ...
    'FontSize', 10.5, ...
    'LineWidth', 1.1, ...
    'TickDir','out', ...
    'GridAlpha',0.12);

text(axC, -0.25, 1.10, 'C', ...
    'Units','normalized', ...
    'FontSize', 18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Global figure title
%% ------------------------------------------------------------


%% ------------------------------------------------------------
% Export high-resolution files
%% ------------------------------------------------------------
exportgraphics(fig, 'Figure7_clean_redesigned.png', 'Resolution', 600);
exportgraphics(fig, 'Figure7_clean_redesigned.pdf', 'ContentType', 'vector');