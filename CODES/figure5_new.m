%% ============================================================
% Figure 5 | Cell-style multi-panel visualization of the effect
% of transcription coefficient p56 on tumor-immune dynamics
%
% Required file:
%   tumor_immune_interaction.m
%
% This script redesigns Figure 5 into a publication-quality,
% mechanism-oriented multi-panel figure.
%% ============================================================
%% ============================================================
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

% 设置不同的肿瘤增殖系数 p2

%% =========================
% Simulation settings
% =========================
p56_values = [1, 10, 100, 1000];
tspan = [0 100];

color_set = [
    64,  84, 178;
    46, 125, 183;
    55, 184, 120;
    245, 166,  35
] ./ 255;

ode_opts = odeset( ...
    'RelTol', 1e-7, ...
    'AbsTol', 1e-10, ...
    'MaxStep', 0.2);

Sim = struct();
endpoint_Tu   = zeros(numel(p56_values),1);
endpoint_MHC  = zeros(numel(p56_values),1);

%% =========================
% Run simulations
% =========================
for i = 1:numel(p56_values)

    par_temp = par;
    par_temp.p56 = p56_values(i);

    [t, y] = ode15s(@(t,y) tumor_immune_interaction(t,y,par_temp), ...
                    tspan, y0, ode_opts);

    Tu   = y(:,1);
    RNA  = y(:,31);
    Nsur = y(:,35);
    MHC  = y(:,36);

    Tu_clean = Tu;
    Tu_clean(Tu_clean < par_temp.Tu_cutoff) = 0;

    Sim(i).p56      = p56_values(i);
    Sim(i).t        = t;
    Sim(i).Tu       = max(Tu_clean, par_temp.Tu_cutoff);
    Sim(i).Tu_raw   = Tu;
    Sim(i).RNA      = max(RNA, 1);
    Sim(i).Nsur     = max(Nsur, 1);
    Sim(i).MHC      = max(MHC, 1);

    endpoint_Tu(i)  = Sim(i).Tu(end);
    endpoint_MHC(i) = Sim(i).MHC(end);
end

%% ============================================================
% Create figure
%% ============================================================
fig = figure('Color','w', 'Units','centimeters', ...
             'Position',[2 2 25 17]);

tl = tiledlayout(fig, 2, 3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

%% -------------------------
% A. Tumor burden dynamics
%% -------------------------
axA = nexttile(tl,1); hold(axA,'on');
for i = 1:numel(p56_values)
    plot(axA, Sim(i).t, Sim(i).Tu, ...
        'LineWidth',2.8, 'Color',color_set(i,:));
end
yline(axA, par.Tu_cutoff, '--', 'Color',[0.4 0.4 0.4], 'LineWidth',1.2);
set(axA,'YScale','log');
xlabel(axA,'Time');
ylabel(axA,'Tumor burden, T_u');
title(axA,'Tumor burden dynamics');
beautify_axis(axA);
add_panel_label(axA,'A');

legend_labels = arrayfun(@(x) sprintf('p_{56} = %g', x), p56_values, 'UniformOutput', false);
lgd = legend(axA, legend_labels, 'Location','southwest', 'Box','off', 'FontSize',8);
lgd.ItemTokenSize = [18 8];

%% -------------------------
% B. RNA dynamics
%% -------------------------
axB = nexttile(tl,2); hold(axB,'on');
for i = 1:numel(p56_values)
    plot(axB, Sim(i).t, Sim(i).RNA, ...
        'LineWidth',2.8, 'Color',color_set(i,:));
end
set(axB,'YScale','log');
xlabel(axB,'Time');
ylabel(axB,'Tumor RNA');
title(axB,'Transcriptional output');
beautify_axis(axB);
add_panel_label(axB,'B');

%% -------------------------
% C. Tumor membrane protein
%% -------------------------
axC = nexttile(tl,3); hold(axC,'on');
for i = 1:numel(p56_values)
    plot(axC, Sim(i).t, Sim(i).Nsur, ...
        'LineWidth',2.8, 'Color',color_set(i,:));
end
set(axC,'YScale','log');
xlabel(axC,'Time');
ylabel(axC,'Membrane protein, N_{sur}');
title(axC,'Tumor membrane antigen expression');
beautify_axis(axC);
add_panel_label(axC,'C');

%% -------------------------
% D. Tumor MHC-I complex
%% -------------------------
axD = nexttile(tl,4); hold(axD,'on');
for i = 1:numel(p56_values)
    plot(axD, Sim(i).t, Sim(i).MHC, ...
        'LineWidth',2.8, 'Color',color_set(i,:));
end
set(axD,'YScale','log');
xlabel(axD,'Time');
ylabel(axD,'Tumor MHC-I complex');
title(axD,'Antigen presentation on tumor cells');
beautify_axis(axD);
add_panel_label(axD,'D');

%% -------------------------
% E. Phase portrait: Tu vs MHC-I complex
%% -------------------------
axE = nexttile(tl,5); hold(axE,'on');
for i = 1:numel(p56_values)
    plot(axE, Sim(i).Tu, Sim(i).MHC, ...
        'LineWidth',2.5, 'Color',color_set(i,:));

    scatter(axE, Sim(i).Tu(1), Sim(i).MHC(1), ...
        30, color_set(i,:), 'filled', ...
        'MarkerEdgeColor','w', 'LineWidth',0.8);

    scatter(axE, Sim(i).Tu(end), Sim(i).MHC(end), ...
        55, color_set(i,:), 'd', 'filled', ...
        'MarkerEdgeColor','k', 'LineWidth',0.8);
end
set(axE,'XScale','log','YScale','log');
xlabel(axE,'Tumor burden, T_u');
ylabel(axE,'Tumor MHC-I complex');
title(axE,'Coupled tumor--antigen-presentation trajectory');
beautify_axis(axE);
add_panel_label(axE,'E');

%% -------------------------
% F. Endpoint summary
%% -------------------------
axF = nexttile(tl,6); hold(axF,'on');

yyaxis(axF,'left');
b1 = bar(axF, (1:numel(p56_values))-0.18, endpoint_Tu, 0.35, ...
    'FaceColor','flat', 'EdgeColor','none');
for i = 1:numel(p56_values)
    b1.CData(i,:) = color_set(i,:);
end
set(axF,'YScale','log');
ylabel(axF,'Endpoint T_u');

yyaxis(axF,'right');
b2 = bar(axF, (1:numel(p56_values))+0.18, endpoint_MHC, 0.35, ...
    'FaceColor',[0.75 0.75 0.75], ...
    'EdgeColor','none');
ylabel(axF,'Endpoint MHC-I complex');

xticks(axF,1:numel(p56_values));
xticklabels(axF,arrayfun(@num2str,p56_values,'UniformOutput',false));
xlabel(axF,'Transcription coefficient, p_{56}');
title(axF,'Endpoint system state');

beautify_axis(axF);
add_panel_label(axF,'F');



%% Export
exportgraphics(fig, 'Figure5_p56_CellStyle.png', 'Resolution',600);
exportgraphics(fig, 'Figure5_p56_CellStyle.pdf', 'ContentType','vector');

disp('Figure 5 has been successfully generated.');

%% ============================================================
% Helper functions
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

    grid(ax,'on');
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