clc; clear; close all;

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


% Figure 4 simulation setting
% =========================
tspan = [0 100];

% Immune-capacity scaling coefficients.
% These values correspond to different levels of effective immune response.
p0_set = [1e-2, 1e-1, 0.5, 1];

% Smooth color palette, Cell/Nature style.
color_set = [
    68,   1,  84;    % deep purple
    59,  82, 139;    % blue
    33, 145, 140;    % teal
    253, 174,  97    % orange
] ./ 255;

% ODE solver options
ode_opts = odeset( ...
    'RelTol', 1e-7, ...
    'AbsTol', 1e-10, ...
    'MaxStep', 0.2);

% Containers
Sim = struct();
endpoint_Tu    = zeros(numel(p0_set),1);
clearance_time = nan(numel(p0_set),1);

%% =========================
% Run simulations
% =========================
for i = 1:numel(p0_set)

    par_temp = par;

    % Immune-capacity modulation.
    % These parameters jointly tune immune recognition, killing,
    % antigen processing/presentation, and immune activation strength.
    par_temp.p21 = par.p21 * p0_set(i);
    par_temp.p22 = par.p22 * p0_set(i);
    par_temp.p29 = par.p29 * p0_set(i);
    par_temp.p51 = par.p51 * p0_set(i);

    [t, y] = ode15s(@(t,y) tumor_immune_interaction(t,y,par_temp), ...
                    tspan, y0, ode_opts);

    Tu     = y(:,1);
    Tc     = y(:,11);
    MHC_I  = y(:,36);

    % Apply cutoff for visual and biological interpretation
    Tu_clean = Tu;
    Tu_clean(Tu_clean < par_temp.Tu_cutoff) = 0;

    Tu_plot    = max(Tu_clean, par_temp.Tu_cutoff);
    Tc_plot    = max(Tc, 1);
    MHC_I_plot = max(MHC_I, 1);

    % Endpoint tumor burden
    endpoint_Tu(i) = Tu_plot(end);

    % Clearance time: first time when Tu reaches the eradication threshold
    idx_clear = find(Tu <= par_temp.Tu_cutoff, 1, 'first');
    if ~isempty(idx_clear)
        clearance_time(i) = t(idx_clear);
    end

    % Store simulation
    Sim(i).p0       = p0_set(i);
    Sim(i).t        = t;
    Sim(i).y        = y;
    Sim(i).Tu       = Tu_plot;
    Sim(i).Tc       = Tc_plot;
    Sim(i).MHC_I    = MHC_I_plot;
    Sim(i).Tu_raw   = Tu;
end

%% ============================================================
% Generate Cell-style Figure 4
%% ============================================================
fig = figure('Color','w', 'Units','centimeters', ...
             'Position',[2 2 24 17]);

tl = tiledlayout(fig, 2, 3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

%% -------------------------
% Panel A: Tumor burden over time
%% -------------------------
axA = nexttile(tl, 1);
hold(axA, 'on');

for i = 1:numel(p0_set)
    plot(axA, Sim(i).t, Sim(i).Tu, ...
        'LineWidth', 2.8, ...
        'Color', color_set(i,:));
end

yline(axA, par.Tu_cutoff, '--', ...
    'Color', [0.35 0.35 0.35], ...
    'LineWidth', 1.2);

set(axA, 'YScale','log');
xlabel(axA, 'Time');
ylabel(axA, 'Tumor burden, T_u');
title(axA, 'Tumor burden dynamics');

legend_labels = arrayfun(@(x) sprintf('p_0 = %.2g', x), ...
                         p0_set, 'UniformOutput', false);
lgd = legend(axA, legend_labels, ...
    'Location','southwest', ...
    'Box','off', ...
    'FontSize',8);
lgd.ItemTokenSize = [18 8];

beautify_axis(axA);
add_panel_label(axA, 'A');

%% -------------------------
% Panel B: Cytotoxic T-cell response
%% -------------------------
axB = nexttile(tl, 2);
hold(axB, 'on');

for i = 1:numel(p0_set)
    plot(axB, Sim(i).t, Sim(i).Tc, ...
        'LineWidth', 2.8, ...
        'Color', color_set(i,:));
end

set(axB, 'YScale','log');
xlabel(axB, 'Time');
ylabel(axB, 'Cytotoxic T cells, T_c');
title(axB, 'Effector T-cell response');

beautify_axis(axB);
add_panel_label(axB, 'B');

%% -------------------------
% Panel C: Tumor MHC-I complex dynamics
%% -------------------------
axC = nexttile(tl, 3);
hold(axC, 'on');

for i = 1:numel(p0_set)
    plot(axC, Sim(i).t, Sim(i).MHC_I, ...
        'LineWidth', 2.8, ...
        'Color', color_set(i,:));
end

set(axC, 'YScale','log');
xlabel(axC, 'Time');
ylabel(axC, 'Tumor MHC-I complex');
title(axC, 'Antigen-presentation-associated signal');

beautify_axis(axC);
add_panel_label(axC, 'C');

%% -------------------------
% Panel D: Tumor-immune phase portrait
%% -------------------------
axD = nexttile(tl, 4);
hold(axD, 'on');

for i = 1:numel(p0_set)

    Tu_phase = Sim(i).Tu;
    Tc_phase = Sim(i).Tc;

    plot(axD, Tu_phase, Tc_phase, ...
        'LineWidth', 2.5, ...
        'Color', color_set(i,:));

    % Mark initial and final states
    scatter(axD, Tu_phase(1), Tc_phase(1), ...
        32, color_set(i,:), 'filled', ...
        'MarkerEdgeColor','w', 'LineWidth',0.8);

    scatter(axD, Tu_phase(end), Tc_phase(end), ...
        58, color_set(i,:), 'filled', 'd', ...
        'MarkerEdgeColor','k', 'LineWidth',0.8);
end

set(axD, 'XScale','log', 'YScale','log');
xlabel(axD, 'Tumor burden, T_u');
ylabel(axD, 'Cytotoxic T cells, T_c');
title(axD, 'Tumor--immune phase portrait');

beautify_axis(axD);
add_panel_label(axD, 'D');

%% -------------------------
% Panel E: Endpoint tumor burden
%% -------------------------
axE = nexttile(tl, 5);
hold(axE, 'on');

b = bar(axE, 1:numel(p0_set), endpoint_Tu, 0.72, ...
    'FaceColor','flat', ...
    'EdgeColor','none');

for i = 1:numel(p0_set)
    b.CData(i,:) = color_set(i,:);
end

set(axE, 'YScale','log');
xticks(axE, 1:numel(p0_set));
xticklabels(axE, arrayfun(@(x) sprintf('%.2g', x), ...
    p0_set, 'UniformOutput', false));
xlabel(axE, 'Immune-capacity scaling, p_0');
ylabel(axE, 'Endpoint T_u');
title(axE, 'Final tumor burden');

yline(axE, par.Tu_cutoff, '--', ...
    'Color', [0.35 0.35 0.35], ...
    'LineWidth', 1.2);

beautify_axis(axE);
add_panel_label(axE, 'E');

%% -------------------------
% Panel F: Tumor clearance time
%% -------------------------
axF = nexttile(tl, 6);
hold(axF, 'on');

clearance_plot = clearance_time;

% For non-cleared tumors, assign tspan(end) and mark as censored
not_cleared = isnan(clearance_plot);
clearance_plot(not_cleared) = tspan(end);

b2 = bar(axF, 1:numel(p0_set), clearance_plot, 0.72, ...
    'FaceColor','flat', ...
    'EdgeColor','none');

for i = 1:numel(p0_set)
    if not_cleared(i)
        b2.CData(i,:) = [0.78 0.78 0.78];
    else
        b2.CData(i,:) = color_set(i,:);
    end
end

% Add censored labels for non-cleared cases
for i = 1:numel(p0_set)
    if not_cleared(i)
        text(axF, i, tspan(end)*0.96, 'not cleared', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','top', ...
            'FontSize',8, ...
            'Color',[0.25 0.25 0.25], ...
            'Rotation',90);
    end
end

xticks(axF, 1:numel(p0_set));
xticklabels(axF, arrayfun(@(x) sprintf('%.2g', x), ...
    p0_set, 'UniformOutput', false));
xlabel(axF, 'Immune-capacity scaling, p_0');
ylabel(axF, 'Clearance time');
title(axF, 'Time to tumor clearance');

ylim(axF, [0 tspan(end)*1.05]);

beautify_axis(axF);
add_panel_label(axF, 'F');

%% -------------------------
% Main title
%% -------------------------
sgtitle(tl, ...
    'Immune-capacity-dependent transition from tumor escape to immune-mediated clearance', ...
    'FontSize', 14, ...
    'FontWeight','bold', ...
    'FontName','Arial');

%% -------------------------
% Export high-resolution figures
%% -------------------------
exportgraphics(fig, 'Figure4_CellStyle_immune_capacity.png', ...
    'Resolution', 600);

exportgraphics(fig, 'Figure4_CellStyle_immune_capacity.pdf', ...
    'ContentType','vector');

disp('Figure 4 has been successfully generated and exported.');

%% ============================================================
% Local helper functions
%% ============================================================

function beautify_axis(ax)
    set(ax, ...
        'FontName','Arial', ...
        'FontSize',9.5, ...
        'LineWidth',1.05, ...
        'TickDir','out', ...
        'Box','off', ...
        'Layer','top', ...
        'XColor',[0.12 0.12 0.12], ...
        'YColor',[0.12 0.12 0.12]);

    grid(ax, 'on');
    ax.GridAlpha = 0.12;
    ax.MinorGridAlpha = 0.06;
    ax.TickLength = [0.018 0.018];
end

function add_panel_label(ax, label_text)
    text(ax, -0.16, 1.10, label_text, ...
        'Units','normalized', ...
        'FontName','Arial', ...
        'FontSize',13, ...
        'FontWeight','bold', ...
        'Color',[0 0 0]);
end