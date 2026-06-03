%% ============================================================
% Figure 3. Tumor-cell dynamics under different tumor proliferation rates
% Redesigned for publication-quality presentation
%% ============================================================
clc; clear; close all;

%% =========================
% Parameter setup
%% =========================
immune_capacity = 1; %% 2 是正常状态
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

par.p58 = 1e2;
par.p59 = 1e2;
par.p60 = 0;

par.p61 = 1e8;



% 肿瘤清零阈值
par.Tu_cutoff = 1e-4;

%% =========================
% Initial conditions
% =========================
y0 = zeros(36,1);

y0(1)  = 100;
y0(2)  = 0;
y0(3)  = 0;
y0(4)  = 1e6;
y0(5)  = 9999*1e6;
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
y0(35) = 0;
y0(36) = 0;

%% =========================
% Simulation settings
% =========================
p2_values = [0.25, 0.5, 0.75, 1.0];
tspan = [0 100];

% Colors: publication-style sequential palette
colors = [31,119,180;
          44,160,44;
          255,127,14;
          214,39,40] / 255;

nCase = numel(p2_values);
T_all = cell(nCase,1);
Tu_all = cell(nCase,1);
Tu_end = zeros(nCase,1);
Tu_max = zeros(nCase,1);
t_clear = nan(nCase,1);

%% =========================
% Solve ODEs
% =========================
for i = 1:nCase
    par_temp = par;
    par_temp.p2 = p2_values(i);

    [t, y] = ode15s(@(t,y) tumor_immune_interaction(t,y,par_temp), tspan, y0);

    Tu = y(:,1);
    Tu(Tu < par_temp.Tu_cutoff) = 0;
    Tu_plot = max(Tu, par_temp.Tu_cutoff);

    T_all{i} = t;
    Tu_all{i} = Tu_plot;

    Tu_end(i) = Tu(end);
    Tu_max(i) = max(Tu);

    idx_clear = find(Tu <= par_temp.Tu_cutoff, 1, 'first');
    if ~isempty(idx_clear)
        t_clear(i) = t(idx_clear);
    end
end

%% =========================
% Create figure layout
% =========================
fig = figure('Color','w','Position',[100 80 1400 820]);

tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

%% ============================================================
% Panel A: Overlay of all trajectories
%% ============================================================
axA = nexttile(tl,[1 2]);
hold(axA,'on');

for i = 1:nCase
    plot(T_all{i}, Tu_all{i}, 'LineWidth', 3.0, 'Color', colors(i,:));
end

yline(par.Tu_cutoff, '--', 'Clearance threshold', ...
    'LineWidth', 1.3, ...
    'Color', [0.4 0.4 0.4], ...
    'LabelHorizontalAlignment','left', ...
    'LabelVerticalAlignment','bottom');

set(axA, 'YScale', 'log', ...
    'FontName', 'Arial', ...
    'FontSize', 12, ...
    'LineWidth', 1.2, ...
    'Box', 'off');

xlabel(axA, 'Time', 'FontSize', 13, 'FontWeight', 'bold');
ylabel(axA, 'Tumor cells, T_u', 'FontSize', 13, 'FontWeight', 'bold');
title(axA, 'Global tumor-cell trajectories across p_2 conditions', ...
    'FontSize', 14, 'FontWeight', 'bold');

legend(arrayfun(@(x) sprintf('p_2 = %.2f',x), p2_values, 'UniformOutput', false), ...
    'Location','northwest', 'Box','off', 'FontSize',11);

grid(axA,'on');
axA.GridAlpha = 0.12;
axA.MinorGridAlpha = 0.08;
axA.YMinorGrid = 'on';

text(axA, -0.08, 1.05, 'A', 'Units','normalized', ...
    'FontSize', 20, 'FontWeight','bold');

%% ============================================================
% % Panel B: 2x2 faceted dynamics
% %% ============================================================
% subTL = tiledlayout(tl,2,2,'TileSpacing','compact','Padding','compact');
% subTL.Layout.Tile = 4;
% subTL.Layout.TileSpan = [2 1];
% 
% for i = 1:nCase
%     ax = nexttile(subTL);
%     hold(ax,'on');
% 
%     t = T_all{i};
%     Tu_plot = Tu_all{i};
% 
%     % light area fill
%     area(ax, t, Tu_plot, par.Tu_cutoff, ...
%         'FaceColor', colors(i,:), ...
%         'FaceAlpha', 0.10, ...
%         'EdgeColor', 'none');
% 
%     plot(ax, t, Tu_plot, 'LineWidth', 2.8, 'Color', colors(i,:));
% 
%     yline(ax, par.Tu_cutoff, '--', ...
%         'Color', [0.5 0.5 0.5], 'LineWidth', 1.0);
% 
%     scatter(ax, t(end), Tu_plot(end), 45, ...
%         'MarkerFaceColor', colors(i,:), ...
%         'MarkerEdgeColor', 'k', ...
%         'LineWidth', 0.6);
% 
%     set(ax, 'YScale', 'log', ...
%         'FontName', 'Arial', ...
%         'FontSize', 10.5, ...
%         'LineWidth', 1.0, ...
%         'Box', 'off');
% 
%     title(ax, sprintf('p_2 = %.2f', p2_values(i)), ...
%         'FontSize', 12, 'FontWeight', 'bold');
% 
%     xlabel(ax, 'Time', 'FontSize', 11);
%     ylabel(ax, 'T_u', 'FontSize', 11);
% 
%     grid(ax,'on');
%     ax.GridAlpha = 0.10;
%     ylim(ax,[par.Tu_cutoff, max(cellfun(@max,Tu_all))*1.15]);
%     xlim(ax,[tspan(1), tspan(2)]);
% end
% 
% % panel letter B
% tmpAx = nexttile(subTL,1);
% text(tmpAx, -0.42, 1.18, 'B', 'Units','normalized', ...
%     'FontSize', 20, 'FontWeight','bold');
% delete(tmpAx);

%% ============================================================
% Panel C: Quantitative endpoint summary
%% ============================================================
axC = nexttile(tl,3);
hold(axC,'on');

plot(axC, p2_values, max(Tu_end, par.Tu_cutoff), '-o', ...
    'LineWidth', 2.5, ...
    'Color', [0.15 0.15 0.15], ...
    'MarkerSize', 7, ...
    'MarkerFaceColor', [0.85 0.2 0.2]);

for i = 1:nCase
    scatter(axC, p2_values(i), max(Tu_end(i), par.Tu_cutoff), ...
        85, 'MarkerFaceColor', colors(i,:), ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.7);
end

set(axC, 'YScale', 'log', ...
    'FontName', 'Arial', ...
    'FontSize', 12, ...
    'LineWidth', 1.2, ...
    'Box', 'off');

xlabel(axC, 'Tumor proliferation coefficient p_2', ...
    'FontSize', 13, 'FontWeight', 'bold');
ylabel(axC, 'Final tumor burden at t = 100', ...
    'FontSize', 13, 'FontWeight', 'bold');
title(axC, 'Endpoint tumor burden increases with p_2', ...
    'FontSize', 14, 'FontWeight', 'bold');

grid(axC,'on');
axC.GridAlpha = 0.12;

text(axC, -0.20, 1.05, 'C', 'Units','normalized', ...
    'FontSize', 20, 'FontWeight','bold');

%% =========================
% Global title
% =========================
% sgtitle('Figure 3. Increasing tumor proliferative potential reshapes tumor-control dynamics', ...
%     'FontSize', 16, 'FontWeight', 'bold', 'FontName', 'Arial');

%% =========================
% Export
% =========================
exportgraphics(fig, 'Figure3_redesigned.png', 'Resolution', 600);
exportgraphics(fig, 'Figure3_redesigned.pdf', 'ContentType', 'vector');