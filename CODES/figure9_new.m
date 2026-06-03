%% ============================================================
% Figure 9 Redesigned
% Nonlinear mapping between transcriptional upregulation and mRNA concentration
% This section replaces the original baseline/tumor simulation and plot section.
%% ============================================================
clc; clear; close all;

%% =========================  modeling normal cell, p2 is small number : 0.05 here
immune_capacity = 1; %% 2 是正常状态
self_constant = 1;
% 参数定义
% =========================
par.p1  = 0;          % 这里改成 0
par.p2  = 0.05;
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
par.p56 = 1e1; %% 转录系数
par.p57 = 1e2; %% 翻译系数

par.p58 = 1e50;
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

y0(1)  = 1e2;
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


%% 时间区间
tspan = [0 100];
%% -------------------------
% Global graphic settings
%% -------------------------
set(groot, 'DefaultAxesFontName', 'Arial');
set(groot, 'DefaultTextFontName', 'Arial');
set(groot, 'DefaultAxesLineWidth', 1.1);
set(groot, 'DefaultAxesTickDir', 'out');

%% -------------------------
% Define two conditions
%% -------------------------

% Baseline condition
par_base = par;
par_base.p2  = 0.05;
par_base.p56 = 1e1;     % transcription coefficient
y0_base = y0;
y0_base(1) = 1e2;

% Tumor-like condition
par_tumor = par;
par_tumor.p2  = 0.5;
par_tumor.p56 = 1e2;    % 10-fold increase in transcription coefficient
y0_tumor = y0;
y0_tumor(1) = 1e2;

% Solver options
opts = odeset('RelTol',1e-6,'AbsTol',1e-9,'NonNegative',1:36);

%% -------------------------
% Run simulations
%% -------------------------
[t1, y1] = ode15s(@(t,y) tumor_immune_interaction(t,y,par_base), ...
    tspan, y0_base, opts);

[t2, y2] = ode15s(@(t,y) tumor_immune_interaction(t,y,par_tumor), ...
    tspan, y0_tumor, opts);

%% -------------------------
% Extract key variables
%% -------------------------
Tu1  = y1(:,1);
Tu2  = y2(:,1);

RNA1 = y1(:,31);
RNA2 = y2(:,31);

% Avoid division by zero
conc1 = RNA1 ./ max(Tu1, eps);
conc2 = RNA2 ./ max(Tu2, eps);

% For log-scale plotting
Tu1_plot  = max(Tu1,  eps);
Tu2_plot  = max(Tu2,  eps);
RNA1_plot = max(RNA1, eps);
RNA2_plot = max(RNA2, eps);

%% -------------------------
% Endpoint/steady-state summaries
% Use terminal 10% of simulated time points to reduce numerical fluctuation
%% -------------------------
nTail1 = max(10, round(0.10 * numel(t1)));
nTail2 = max(10, round(0.10 * numel(t2)));

idxTail1 = (numel(t1)-nTail1+1):numel(t1);
idxTail2 = (numel(t2)-nTail2+1):numel(t2);

Tu1_mean   = mean(Tu1(idxTail1));
Tu2_mean   = mean(Tu2(idxTail2));

RNA1_mean  = mean(RNA1(idxTail1));
RNA2_mean  = mean(RNA2(idxTail2));

conc1_mean = mean(conc1(idxTail1));
conc2_mean = mean(conc2(idxTail2));

p56_fold  = par_tumor.p56 / par_base.p56;
p2_fold   = par_tumor.p2  / par_base.p2;

Tu_fold   = Tu2_mean   / max(Tu1_mean, eps);
RNA_fold  = RNA2_mean  / max(RNA1_mean, eps);
conc_fold = conc2_mean / max(conc1_mean, eps);

%% ============================================================
% Create publication-style multi-panel figure
%% ============================================================

fig = figure('Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 26 18]);

% Color palette
color_base  = [46 114 184] / 255;   % blue
color_tumor = [213 73 61]  / 255;   % red
color_gray  = [0.35 0.35 0.35];

% Manually positioned axes to avoid layout disorder
axA = axes('Position',[0.07 0.64 0.22 0.26]);
axB = axes('Position',[0.38 0.64 0.24 0.26]);
axC = axes('Position',[0.70 0.64 0.24 0.26]);
axD = axes('Position',[0.07 0.14 0.55 0.36]);
axE = axes('Position',[0.70 0.14 0.24 0.36]);

%% ------------------------------------------------------------
% Panel A: parameter perturbation design
%% ------------------------------------------------------------
axes(axA);
hold on;

barData = [
    par_base.p56,  par_tumor.p56;
    par_base.p2,   par_tumor.p2
];

b = bar(barData, 'grouped', 'LineWidth', 0.8);
b(1).FaceColor = color_base;
b(2).FaceColor = color_tumor;
b(1).EdgeColor = 'none';
b(2).EdgeColor = 'none';

set(gca, 'YScale','log');

xticks([1 2]);
xticklabels({'p_{56}', 'p_2'});
ylabel('Parameter value');
title('Perturbation design', 'FontWeight','bold');

legend({'Baseline', 'Tumor-like'}, ...
    'Location','northwest', ...
    'Box','off', ...
    'FontSize',9);

% Fold-change annotation
text(1, sqrt(par_base.p56 * par_tumor.p56), ...
    sprintf('%.0f-fold', p56_fold), ...
    'HorizontalAlignment','center', ...
    'FontSize',9.5, ...
    'FontWeight','bold', ...
    'Color', color_gray);

text(2, sqrt(par_base.p2 * par_tumor.p2), ...
    sprintf('%.0f-fold', p2_fold), ...
    'HorizontalAlignment','center', ...
    'FontSize',9.5, ...
    'FontWeight','bold', ...
    'Color', color_gray);

box off;
grid on;
set(gca, 'FontSize',10.5, 'GridAlpha',0.12);

text(axA, -0.22, 1.08, 'A', ...
    'Units','normalized', ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Panel B: tumor cell dynamics
%% ------------------------------------------------------------
axes(axB);
hold on;

plot(t1, Tu1_plot, '-', ...
    'Color', color_base, ...
    'LineWidth',2.4);

plot(t2, Tu2_plot, '-', ...
    'Color', color_tumor, ...
    'LineWidth',2.4);

set(gca, 'YScale','log');
xlabel('Time');
ylabel('Tumor cells, T_u');
title('Tumor-cell denominator', 'FontWeight','bold');

legend({'Baseline', 'Tumor-like'}, ...
    'Location','best', ...
    'Box','off', ...
    'FontSize',9);

box off;
grid on;
set(gca, 'FontSize',10.5, 'GridAlpha',0.12);

text(axB, -0.22, 1.08, 'B', ...
    'Units','normalized', ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Panel C: total RNA abundance
%% ------------------------------------------------------------
axes(axC);
hold on;

plot(t1, RNA1_plot, '-', ...
    'Color', color_base, ...
    'LineWidth',2.4);

plot(t2, RNA2_plot, '-', ...
    'Color', color_tumor, ...
    'LineWidth',2.4);

set(gca, 'YScale','log');
xlabel('Time');
ylabel('Total RNA, y_{31}');
title('Total mRNA abundance', 'FontWeight','bold');

legend({'Baseline', 'Tumor-like'}, ...
    'Location','best', ...
    'Box','off', ...
    'FontSize',9);

box off;
grid on;
set(gca, 'FontSize',10.5, 'GridAlpha',0.12);

text(axC, -0.22, 1.08, 'C', ...
    'Units','normalized', ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Panel D: mRNA concentration dynamics
%% ------------------------------------------------------------
axes(axD);
hold on;

plot(t1, conc1, '-', ...
    'Color', color_base, ...
    'LineWidth',2.8);

plot(t2, conc2, '-', ...
    'Color', color_tumor, ...
    'LineWidth',2.8);

% Terminal mean lines
yline(conc1_mean, '--', ...
    'Color', color_base, ...
    'LineWidth',1.2);

yline(conc2_mean, '--', ...
    'Color', color_tumor, ...
    'LineWidth',1.2);

xlabel('Time');
ylabel('mRNA concentration, y_{31}/T_u');
title('Nonlinear change in mRNA concentration', 'FontWeight','bold');

legend({'Baseline', 'Tumor-like', ...
        'Baseline terminal mean', 'Tumor-like terminal mean'}, ...
    'Location','best', ...
    'Box','off', ...
    'FontSize',9.5);

% Annotation box
xpos = tspan(1) + 0.50 * (tspan(2)-tspan(1));
yRange = ylim;
ypos = yRange(1) + 0.75 * (yRange(2)-yRange(1));

annotationText = {
    sprintf('p_{56} increase: %.1f-fold', p56_fold)
    sprintf('p_2 increase: %.1f-fold', p2_fold)
    sprintf('Observed concentration increase: %.2f-fold', conc_fold)
    };

text(xpos, ypos, annotationText, ...
    'FontSize',10.5, ...
    'BackgroundColor','w', ...
    'EdgeColor',[0.82 0.82 0.82], ...
    'Margin',8);

box off;
grid on;
set(gca, 'FontSize',11, 'GridAlpha',0.12);

text(axD, -0.09, 1.08, 'D', ...
    'Units','normalized', ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Panel E: endpoint fold-change summary
%% ------------------------------------------------------------
axes(axE);
hold on;

foldData = [p56_fold, RNA_fold, Tu_fold, conc_fold];

barColors = [
    0.45 0.45 0.45
    0.45 0.35 0.80
    0.90 0.55 0.20
    0.10 0.55 0.35
];

for k = 1:numel(foldData)
    bar(k, foldData(k), ...
        'FaceColor', barColors(k,:), ...
        'EdgeColor','none', ...
        'BarWidth',0.72);
end

yline(1, '-', ...
    'Color',[0.45 0.45 0.45], ...
    'LineWidth',1.0);

yline(p56_fold, '--', ...
    'Color',[0.20 0.20 0.20], ...
    'LineWidth',1.0);

text(4.35, p56_fold, ...
    'Expected from p_{56}', ...
    'FontSize',8.5, ...
    'Color',[0.25 0.25 0.25], ...
    'HorizontalAlignment','left');

xticks(1:4);
xticklabels({'p_{56}', 'RNA', 'T_u', 'RNA/T_u'});
xtickangle(30);

ylabel('Fold-change');
title('Endpoint fold-change', 'FontWeight','bold');

% Use log scale if fold changes vary strongly
set(gca, 'YScale','log');

% Auto y-limit
validFold = foldData(isfinite(foldData) & foldData > 0);
ylim([max(min(validFold)*0.5, 1e-3), max(validFold)*2.5]);

% Add value labels
for k = 1:numel(foldData)
    text(k, foldData(k)*1.12, ...
        sprintf('%.2g×', foldData(k)), ...
        'HorizontalAlignment','center', ...
        'FontSize',9.5, ...
        'FontWeight','bold');
end

box off;
grid on;
set(gca, 'FontSize',10.5, 'GridAlpha',0.12);

text(axE, -0.22, 1.08, 'E', ...
    'Units','normalized', ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Global title
%% ------------------------------------------------------------


%% ------------------------------------------------------------
% Export high-resolution figure
%% ------------------------------------------------------------
exportgraphics(fig, 'Figure9_redesigned.png', 'Resolution',600);
exportgraphics(fig, 'Figure9_redesigned.pdf', 'ContentType','vector');