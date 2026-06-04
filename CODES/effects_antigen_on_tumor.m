clc; clear; close all;

%% =========================
decay_ratio = 1; %% 2 是正常状态
self_constant = 1;
% 参数定义
% =========================
par.p1  = 0;          % 这里改成 0
par.p2  = 0.25;
par.p3  = 0.05;
par.p4  = 10;
par.p5  = 1e24;% 
par.p6  = 1e-9*self_constant;% 5e-9
par.p7  = 1e12; % 
par.p8  = 1e-12*self_constant;
par.p9  = 0.1;
par.p10 = 0.9;
par.p11 = 1e9;
par.p12 = 9*1.22e10;
par.p13 = 0.1;
par.p14 = 1e-9*self_constant;
par.p15 = 1.1;
par.p16 = 0.1;
par.p17 = 1e-10*self_constant;
par.p18 = 2;
par.p19 = 1e8;
par.p20 = 0.01;
par.p21 = 1e1*decay_ratio;
par.p22 = 1e1*decay_ratio;
par.p23 = 1;
par.p24 = 0.01;
par.p25 = 1e5;
par.p26 = 1e8;
par.p27 = 0.01;
par.p28 = 0.1;
par.p29 = 1e2*decay_ratio;
par.p30 = 1;% 8e-8
par.p31 = 1;
par.p32 = 1;
par.p33 = 0.2;
par.p34 = 1e3;
par.p35 = 1e9;
par.p36 = 9*1.22e10;
par.p37 = 1e-11*self_constant;
par.p38 = 1.1;
par.p39 = 1e-10*self_constant;
par.p40 = 2;
par.p41 = 1;
par.p42 = 1e12;
par.p43 = 0.01;
par.p44 = 0.01;
par.p45 = 0.9;
par.p46 = 0.01;
par.p47 = 1;
par.p48 = 0.1;
par.p49 = 1;
par.p50 = 1;
par.p51 = 1e5*decay_ratio;
par.p52 = 40;
par.p53 = 0.01;
par.p54 = 0;
par.p55 = 0;
par.p56 = 10; %% 转录系数
par.p57 = 10; %% 翻译系数

par.p58 = 1e2;
par.p59 = 1e2;
par.p60 = 0;


% par.p58 = 1e6;
% par.p59 = 0.06;
% par.p60 = 0.05;
% par.p61 = 0.01; % low 转录系数

% 肿瘤清零阈值
par.Tu_cutoff = 1e-4;

%% =========================
% 初值
% 变量顺序：
% 1 Tu, 2 N, 3 C, 4 F1, 5 F2, 6 F3, 7 W, 8 Wp, 9 X, 10 A,
% 11 Tc, 12 Tc_non, 13 Tcp, 14 Z, 15 Zp, 16 R1, 17 R2,
% 18 F1p, 19 F2p, 20 F3p, 21 Y, 22 Yp, 23 B, 24 Bp, 25 P,
% 26 C1, 27 M1, 28 M2, 29 M3, 30 Xp 31 RNA  32 N_inside  33 complex_1
% 34 complex_2
%% =========================
y0 = zeros(34,1);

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
% y0(33) = 1e8;%% normal cell
% y0(34) = 0;
% y0(35) = 0;


%% 时间区间
tspan = [0 50];

%% 求解器设置
opts = odeset('RelTol',1e-8,'AbsTol',1e-10,'NonNegative',1:34);

%% 求解
[t1,y1] = ode15s(@(t,y) tumor_immune_rhs_updated_new(t,y,par), tspan, y0,opts);
y_eq = y1(end, :)';

par.p60 = 0;


y_eq(10) = y_eq(10)+1e17;




tspan2 = [50 500];

[t2, y2] = ode15s(@(t,y) tumor_immune_rhs_updated_new(t,y,par), tspan2, y_eq, opts);

t = [t1;t2;];
y = [y1;y2;];


%% 为了显示上更干净，再把输出结果中的Tu也截断一次
y(y(:,1) < par.Tu_cutoff,1) = 0;

%% 作图
figure;
plot(t,y(:,1),'r','LineWidth',2); hold on;
plot(t,y(:,11),'b','LineWidth',2);hold on
plot(t,y(:,12),'m','LineWidth',2);
legend('Tumor T_u','T_c','T_c''');
xlabel('Time');
ylabel('Cells / concentration');
title('Tumor and CD8 T cells');
grid on;

figure;
plot(t,y(:,7),'g','LineWidth',2); hold on;
plot(t,y(:,8),'k--','LineWidth',2);
legend('W','W''');
xlabel('Time');
ylabel('Cells');
title('Specific and non-specific CD4 T cells');
grid on;

figure;
plot(t,y(:,23),'b','LineWidth',2); hold on;
plot(t,y(:,24),'r--','LineWidth',2);
plot(t,y(:,25),'m','LineWidth',2);
legend('B','B''','P');
xlabel('Time');
ylabel('Cells / receptor');
title('B cell related dynamics');
grid on;

%% 输出末态
disp('Final state at t = 2000:')
for i = 1:length(y0)
    fprintf('y(%2d) = %.6e\n', i, y(end,i));
end