%% ============================================================
% Figure 10 Redesigned
% Surface antigen-density gate limits tumor control despite high immune capacity
%% ============================================================
clc; clear; close all;

%% =========================
% SCI-style figure settings
% =========================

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
par.p56 = 0.1; %% 转录系数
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


%% 时间区间
tspan = [0 80];

%% 求解器设置
% opts = odeset('RelTol',1e-8,'AbsTol',1e-10,'NonNegative',1:36);

%% 求解
[t1,y1] = ode15s(@(t,y) tumor_immune_interaction(t,y,par), tspan, y0);




%% 空白对照，什么也不加

immune_capacity = 100; %% 2 是正常状态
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
par.p56 = 0.1; %% 转录系数
par.p57 = 1e2; %% 翻译系数

par.p58 = 1e2;
par.p59 = 1e2;
par.p60 = 0;

par.p61 = 1e8;

[t2, y2] = ode15s(@(t,y) tumor_immune_interaction(t,y,par), tspan, y0);
%% -------------------------
% Global graphics settings
%% -------------------------
set(groot, 'defaultFigureColor', 'w');
set(groot, 'defaultAxesFontName', 'Arial');
set(groot, 'defaultTextFontName', 'Arial');
set(groot, 'defaultAxesFontSize', 10);
set(groot, 'defaultAxesLineWidth', 1.1);
set(groot, 'defaultLineLineWidth', 2.2);
set(groot, 'defaultAxesTickDir', 'out');
set(groot, 'defaultAxesBox', 'off');

%% -------------------------
% Extract model variables
%% -------------------------
eps_Tu = 1e-12;

Tu_1 = max(y1(:,1), eps_Tu);
Tu_2 = max(y2(:,1), eps_Tu);

complex1_density_1 = y1(:,33) ./ Tu_1;
complex1_density_2 = y2(:,33) ./ Tu_2;

complex2_density_1 = y1(:,34) ./ Tu_1;
complex2_density_2 = y2(:,34) ./ Tu_2;

% Optional antigen-processing variables
% y35: tumor membrane protein
% y36: tumor MHC-I complex
Nsur_density_1  = y1(:,35) ./ Tu_1;
Nsur_density_2  = y2(:,35) ./ Tu_2;

MHC_density_1   = y1(:,36) ./ Tu_1;
MHC_density_2   = y2(:,36) ./ Tu_2;

%% -------------------------
% Effective half-maximal lysis thresholds
% killing terms use d^4/(d^4 + p5) and d^4/(d^4 + p7)
%% -------------------------
complex1_threshold = par.p5^(1/4);
complex2_threshold = par.p7^(1/4);

% Recognition-to-threshold ratios
c1_ratio_1 = complex1_density_1 ./ complex1_threshold;
c1_ratio_2 = complex1_density_2 ./ complex1_threshold;

c2_ratio_1 = complex2_density_1 ./ complex2_threshold;
c2_ratio_2 = complex2_density_2 ./ complex2_threshold;

% Effective killing activation, ranging from 0 to 1
kill1_1 = complex1_density_1.^4 ./ ...
    (complex1_density_1.^4 + par.p5 + eps);
kill1_2 = complex1_density_2.^4 ./ ...
    (complex1_density_2.^4 + par.p5 + eps);

kill2_1 = complex2_density_1.^4 ./ ...
    (complex2_density_1.^4 + par.p7 + eps);
kill2_2 = complex2_density_2.^4 ./ ...
    (complex2_density_2.^4 + par.p7 + eps);

%% -------------------------
% Summary metrics
%% -------------------------
immune_capacity_low  = 1;
immune_capacity_high = 100;

finalTumor = [Tu_1(end), Tu_2(end)];
maxC1Ratio = [max(c1_ratio_1), max(c1_ratio_2)];
maxC2Ratio = [max(c2_ratio_1), max(c2_ratio_2)];
maxKill1   = [max(kill1_1), max(kill1_2)];
maxKill2   = [max(kill2_1), max(kill2_2)];

%% ============================================================
% Create clean Cell-style figure
%% ============================================================
fig = figure('Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 26 18]);

% Color palette
color_lowIC   = [191 55 45]  / 255;   % muted red
color_highIC  = [38 112 190] / 255;   % deep blue
color_thresh  = [0.32 0.32 0.32];
color_green   = [45 145 85]  / 255;
color_orange  = [230 145 55] / 255;

% Manual axes positioning avoids messy tiledlayout behavior
axA = axes('Position',[0.07 0.64 0.20 0.26]);
axB = axes('Position',[0.34 0.64 0.28 0.26]);
axC = axes('Position',[0.70 0.64 0.24 0.26]);

axD = axes('Position',[0.07 0.15 0.27 0.34]);
axE = axes('Position',[0.42 0.15 0.23 0.34]);
axF = axes('Position',[0.73 0.15 0.21 0.34]);

%% ------------------------------------------------------------
% Panel A: simulation design
%% ------------------------------------------------------------
axes(axA);
hold on;

barData = [immune_capacity_low, immune_capacity_high];

b = bar(1:2, barData, 0.65);
b.FaceColor = 'flat';
b.CData(1,:) = color_lowIC;
b.CData(2,:) = color_highIC;
b.EdgeColor = 'none';

set(gca, 'YScale','log');
ylim([0.5 200]);

xticks([1 2]);
xticklabels({'Low IC', 'High IC'});
ylabel('Immune capacity');
title('Immune-capacity perturbation', 'FontWeight','bold');

text(1.5, sqrt(immune_capacity_low * immune_capacity_high), ...
    '100-fold increase', ...
    'HorizontalAlignment','center', ...
    'FontSize',9.5, ...
    'FontWeight','bold', ...
    'Color',[0.25 0.25 0.25]);

grid on;
set(gca, 'GridAlpha',0.12, 'FontSize',10.5);

text(axA, -0.22, 1.08, 'A', ...
    'Units','normalized', ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Panel B: tumor burden dynamics
%% ------------------------------------------------------------
axes(axB);
hold on;

plot(t1, Tu_1, '-', ...
    'Color', color_lowIC, ...
    'LineWidth',2.6);

plot(t2, Tu_2, '-', ...
    'Color', color_highIC, ...
    'LineWidth',2.6);

set(gca, 'YScale','log');
xlabel('Time');
ylabel('Tumor cells, T_u');
title('Tumor growth remains uncontrolled', 'FontWeight','bold');

legend({'Immune capacity = 1', 'Immune capacity = 100'}, ...
    'Location','northwest', ...
    'Box','off', ...
    'FontSize',9);

xlim([tspan(1), tspan(2)]);
grid on;
set(gca, 'GridAlpha',0.12, 'FontSize',10.5);

text(axB, -0.17, 1.08, 'B', ...
    'Units','normalized', ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Panel C: antigen-processing densities
%% ------------------------------------------------------------
axes(axC);
hold on;

plot(t1, max(Nsur_density_1, eps), '-', ...
    'Color', color_lowIC, ...
    'LineWidth',2.2);

plot(t2, max(Nsur_density_2, eps), '-', ...
    'Color', color_highIC, ...
    'LineWidth',2.2);

plot(t1, max(MHC_density_1, eps), '--', ...
    'Color', color_lowIC, ...
    'LineWidth',2.0);

plot(t2, max(MHC_density_2, eps), '--', ...
    'Color', color_highIC, ...
    'LineWidth',2.0);

set(gca, 'YScale','log');
xlabel('Time');
ylabel('Antigen-related density / T_u');
title('Surface antigen-processing output', 'FontWeight','bold');

legend({'Membrane protein, IC=1', ...
        'Membrane protein, IC=100', ...
        'MHC-I complex, IC=1', ...
        'MHC-I complex, IC=100'}, ...
    'Location','best', ...
    'Box','off', ...
    'FontSize',7.8);

xlim([tspan(1), tspan(2)]);
grid on;
set(gca, 'GridAlpha',0.12, 'FontSize',10.5);

text(axC, -0.20, 1.08, 'C', ...
    'Units','normalized', ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Panel D: antibody-dependent recognition density
%% ------------------------------------------------------------
axes(axD);
hold on;

plot(t1, max(c1_ratio_1, eps), '-', ...
    'Color', color_lowIC, ...
    'LineWidth',2.6);

plot(t2, max(c1_ratio_2, eps), '-', ...
    'Color', color_highIC, ...
    'LineWidth',2.6);

yline(1, '--', ...
    'Recognition threshold', ...
    'Color', color_thresh, ...
    'LineWidth',1.3, ...
    'LabelHorizontalAlignment','left', ...
    'LabelVerticalAlignment','bottom');

set(gca, 'YScale','log');
xlabel('Time');
ylabel('(complex_1/T_u) / threshold');
title('Antibody-dependent recognition gate', 'FontWeight','bold');

xlim([tspan(1), tspan(2)]);
grid on;
set(gca, 'GridAlpha',0.12, 'FontSize',10.5);

text(axD, -0.18, 1.08, 'D', ...
    'Units','normalized', ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Panel E: TCR-dependent recognition density
%% ------------------------------------------------------------
axes(axE);
hold on;

plot(t1, max(c2_ratio_1, eps), '-', ...
    'Color', color_lowIC, ...
    'LineWidth',2.6);

plot(t2, max(c2_ratio_2, eps), '-', ...
    'Color', color_highIC, ...
    'LineWidth',2.6);

yline(1, '--', ...
    'Recognition threshold', ...
    'Color', color_thresh, ...
    'LineWidth',1.3, ...
    'LabelHorizontalAlignment','left', ...
    'LabelVerticalAlignment','bottom');

set(gca, 'YScale','log');
xlabel('Time');
ylabel('(complex_2/T_u) / threshold');
title('TCR-dependent recognition gate', 'FontWeight','bold');

xlim([tspan(1), tspan(2)]);
grid on;
set(gca, 'GridAlpha',0.12, 'FontSize',10.5);

text(axE, -0.22, 1.08, 'E', ...
    'Units','normalized', ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Panel F: endpoint and gating summary
%% ------------------------------------------------------------
axes(axF);
hold on;

summaryData = [
   
    maxC1Ratio(1), maxC1Ratio(2);
    maxC2Ratio(1), maxC2Ratio(2);
    maxKill1(1),   maxKill1(2);
    maxKill2(1),   maxKill2(2)
];

% Normalize tumor burden to low immune-capacity condition for compact display
summaryDataPlot = summaryData;
summaryDataPlot(1,:) = summaryData(1,:) ./ max(summaryData(1,1), eps);

b = bar(summaryDataPlot, 'grouped', 'LineWidth',0.8);
b(1).FaceColor = color_lowIC;
b(2).FaceColor = color_highIC;
b(1).EdgeColor = 'none';
b(2).EdgeColor = 'none';

set(gca, 'YScale','log');

yline(1, '--', ...
    'Color', color_thresh, ...
    'LineWidth',1.0);

xticks(1:5);
xticklabels({'Max C1 gate', 'Max C2 gate', 'Max ADCC', 'Max TCR'});
xtickangle(35);

ylabel('Normalized value or fractional activation');
title('Failure occurs despite immune amplification', 'FontWeight','bold');

legend({'IC = 1', 'IC = 100'}, ...
    'Location','northwest', ...
    'Box','off', ...
    'FontSize',8.5);

grid on;
set(gca, 'GridAlpha',0.12, 'FontSize',10.2);

text(axF, -0.25, 1.08, 'F', ...
    'Units','normalized', ...
    'FontSize',18, ...
    'FontWeight','bold');

%% ------------------------------------------------------------
% Global title
%% ------------------------------------------------------------


%% ------------------------------------------------------------
% Export
%% ------------------------------------------------------------
exportgraphics(fig, 'Figure10_redesigned_antigen_density_gate.png', ...
    'Resolution',600);

exportgraphics(fig, 'Figure10_redesigned_antigen_density_gate.pdf', ...
    'ContentType','vector');