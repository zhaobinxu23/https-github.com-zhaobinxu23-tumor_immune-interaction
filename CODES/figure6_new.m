%% ============================================================
% Figure 6 | Neoantigen vaccination reshapes tumor dynamics
% Cell-style two-panel visualization
%
% Panel A: Prophylactic neoantigen vaccination
% Panel B: Therapeutic neoantigen vaccination
%
% Required file:
%   tumor_immune_interaction.m
%
% Author: revised for publication-quality visualization
%% ============================================================

clc; clear; close all;

%% =========================
% Global graphic settings
% =========================
set(groot, 'defaultAxesFontName', 'Arial');
set(groot, 'defaultTextFontName', 'Arial');
set(groot, 'defaultAxesLineWidth', 1.15);
set(groot, 'defaultAxesTickDir', 'out');
set(groot, 'defaultAxesBox', 'off');
set(groot, 'defaultFigureColor', 'w');

%% =========================
% Model parameters and initial conditions
% =========================
[par, y0_base] = initialize_model_parameters();

%% =========================
% Vaccination dose settings
% =========================
neoantigen_doses = [0, 1e8, 1e9, 1e10, 1e11, 1e12];

dose_labels = { ...
    '0', ...
    '10^8', ...
    '10^9', ...
    '10^{10}', ...
    '10^{11}', ...
    '10^{12}'};

nDose = numel(neoantigen_doses);

% Color-blind friendly scientific palette
% Low dose: light blue; high dose: deep purple
cmap = customDoseColormap(nDose);

%% =========================
% Run simulations
% =========================
prophylactic_data = cell(nDose, 1);
therapeutic_data  = cell(nDose, 1);

for i = 1:nDose
    dose = neoantigen_doses(i);

    prophylactic_data{i} = simulate_prophylactic_vaccination( ...
        par, y0_base, dose);

    therapeutic_data{i} = simulate_therapeutic_vaccination( ...
        par, y0_base, dose);
end

%% =========================
% Figure layout
% =========================
fig = figure('Units', 'centimeters', ...
    'Position', [3, 3, 24, 10.5], ...
    'Color', 'w');

tiledlayout(1, 2, ...
    'Padding', 'compact', ...
    'TileSpacing', 'compact');

%% ============================================================
% Panel A: Prophylactic vaccination
%% ============================================================
ax1 = nexttile;
hold(ax1, 'on');

plot_tumor_dynamics_panel( ...
    ax1, prophylactic_data, neoantigen_doses, dose_labels, cmap, par, ...
    'prophylactic');

title(ax1, 'Prophylactic vaccination', ...
    'FontSize', 13, ...
    'FontWeight', 'bold');

xlabel(ax1, 'Time');
ylabel(ax1, 'Tumor burden, T_u');

% Event annotations
xline(ax1, 0, '--', ...
    {'Neoantigen', 'vaccination'}, ...
    'Color', [0.25 0.25 0.25], ...
    'LineWidth', 1.1, ...
    'LabelOrientation', 'horizontal', ...
    'LabelVerticalAlignment', 'bottom', ...
    'FontSize', 9);

xline(ax1, 100, '--', ...
    {'Tumor', 'challenge'}, ...
    'Color', [0.55 0.15 0.15], ...
    'LineWidth', 1.2, ...
    'LabelOrientation', 'horizontal', ...
    'LabelVerticalAlignment', 'bottom', ...
    'FontSize', 9);

text(ax1, 0.01, 1.05, 'A', ...
    'Units', 'normalized', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

%% ============================================================
% Panel B: Therapeutic vaccination
%% ============================================================
ax2 = nexttile;
hold(ax2, 'on');

plot_tumor_dynamics_panel( ...
    ax2, therapeutic_data, neoantigen_doses, dose_labels, cmap, par, ...
    'therapeutic');

title(ax2, 'Therapeutic vaccination', ...
    'FontSize', 13, ...
    'FontWeight', 'bold');

xlabel(ax2, 'Time');
ylabel(ax2, 'Tumor burden, T_u');

% Event annotations
xline(ax2, 10, '--', ...
    {'Neoantigen', 'treatment'}, ...
    'Color', [0.55 0.15 0.15], ...
    'LineWidth', 1.2, ...
    'LabelOrientation', 'horizontal', ...
    'LabelVerticalAlignment', 'bottom', ...
    'FontSize', 9);

text(ax2, 0.01, 1.05, 'B', ...
    'Units', 'normalized', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

%% =========================
% Shared formatting
% =========================
all_axes = [ax1, ax2];

for ax = all_axes
    set(ax, ...
        'YScale', 'log', ...
        'FontSize', 10.5, ...
        'LineWidth', 1.15, ...
        'Layer', 'top', ...
        'XColor', [0.15 0.15 0.15], ...
        'YColor', [0.15 0.15 0.15], ...
        'GridColor', [0.75 0.75 0.75], ...
        'GridAlpha', 0.22, ...
        'MinorGridAlpha', 0.12);

    grid(ax, 'on');
    ax.YMinorGrid = 'on';

    ylim(ax, [par.Tu_cutoff, 1e12]);
end

xlim(ax1, [0, 200]);
xlim(ax2, [0, 100]);

% Main title


%% =========================
% Legend
% =========================
legend_labels = cellfun(@(x) sprintf('%s neoantigen', x), ...
    dose_labels, ...
    'UniformOutput', false);

lgd = legend(ax2, legend_labels, ...
    'Location', 'eastoutside');

title(lgd, 'Dose');
lgd.Box = 'off';
lgd.FontSize = 9.5;
lgd.Title.FontSize = 10.5;

%% =========================
% Export publication-quality files
% =========================
exportgraphics(fig, 'Figure6_neoantigen_vaccination_CellStyle.pdf', ...
    'ContentType', 'vector');

exportgraphics(fig, 'Figure6_neoantigen_vaccination_CellStyle.png', ...
    'Resolution', 600);

exportgraphics(fig, 'Figure6_neoantigen_vaccination_CellStyle.tif', ...
    'Resolution', 600);

disp('Figure 6 exported successfully.');

%% ============================================================
% Local functions
%% ============================================================

function [par, y0_pre, y0_treat] = initialize_model_parameters()

    %% =========================
    % Parameter definitions
    %% =========================
    immune_capacity = 1;
    self_constant   = 1;

    par.p1  = 0;
    par.p2  = 0.5;
    par.p3  = 0.05;
    par.p4  = 10;
    par.p5  = 1e20;
    par.p6  = 1e-9 * self_constant;
    par.p7  = 1e8;
    par.p8  = 1e-12 * self_constant;
    par.p9  = 0.1;
    par.p10 = 0.9;
    par.p11 = 1e9;
    par.p12 = 9 * 1.22e10;
    par.p13 = 0.1;
    par.p14 = 1e-9 * self_constant;
    par.p15 = 1.0;
    par.p16 = 0.01;
    par.p17 = 1e-10 * self_constant;
    par.p18 = 1;
    par.p19 = 1e8;
    par.p20 = 0.01;
    par.p21 = 1e1 * immune_capacity;
    par.p22 = 1e1 * immune_capacity;
    par.p23 = 0.01;
    par.p24 = 0.01;
    par.p25 = 1e7;
    par.p26 = 1e8;
    par.p27 = 0.01;
    par.p28 = 0.5;
    par.p29 = 1e1 * immune_capacity;
    par.p30 = 1;
    par.p31 = 1;
    par.p32 = 1;
    par.p33 = 0.1;
    par.p34 = 1e4;
    par.p35 = 1e9;
    par.p36 = 9 * 1.22e10;
    par.p37 = 1e-11 * self_constant;
    par.p38 = 1.1;
    par.p39 = 1e-10 * self_constant;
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
    par.p51 = 1e5 * immune_capacity;
    par.p52 = 50;
    par.p53 = 0.01;
    par.p54 = 0;
    par.p55 = 0;
    par.p56 = 1e2;
    par.p57 = 1e2;
    par.p58 = 1e2;
    par.p59 = 1e2;
    par.p60 = 0;
    par.p61 = 1e8;

    par.Tu_cutoff = 1e-4;

    %% =========================
    % Initial conditions for prophylactic setting
    % (same as main_neoantigen_preinjection_on_tumor.m)
    %% =========================
    y0_pre = zeros(36,1);
    y0_pre(1)  = 0;
    y0_pre(2)  = 0;
    y0_pre(3)  = 0;
    y0_pre(4)  = 0;
    y0_pre(5)  = 0;
    y0_pre(6)  = 0;
    y0_pre(7)  = 1e6;
    y0_pre(8)  = 9999*1e6;
    y0_pre(9)  = 0;
    y0_pre(10) = 1e10;
    y0_pre(11) = 1e6;
    y0_pre(12) = 9999*1e6;
    y0_pre(13) = 0;
    y0_pre(14) = 0;
    y0_pre(15) = 0;
    y0_pre(16) = 0;
    y0_pre(17) = 0;
    y0_pre(18) = 0;
    y0_pre(19) = 1e10;
    y0_pre(20) = 0;
    y0_pre(21) = 0;
    y0_pre(22) = 0;
    y0_pre(23) = 1e10;
    y0_pre(24) = 9999*1e10;
    y0_pre(25) = 1e6;
    y0_pre(26) = 0;
    y0_pre(27) = 0;
    y0_pre(28) = 1e10;
    y0_pre(29) = 0;
    y0_pre(30) = 0;
    y0_pre(31) = 0;
    y0_pre(32) = 0;
    y0_pre(33) = 0;
    y0_pre(34) = 0;
    y0_pre(35) = 0;
    y0_pre(36) = 0;

    %% =========================
    % Initial conditions for therapeutic setting
    % (same as main_neoantigen_injection_on_tumor.m)
    %% =========================
    y0_treat = y0_pre;
    y0_treat(1) = 100;
end

function out = simulate_prophylactic_vaccination(par, y0_base, dose)

    % Prophylactic protocol:
    % Neoantigen is administered at t = 0.
    % Tumor challenge is introduced at t = 100.

    y0 = y0_base;
    y0(1) = 0;
    y0(2) = dose;

    tspan_pre = [0, 100];

    [t1, y1] = ode15s(@(t, y) tumor_immune_interaction(t, y, par), ...
        tspan_pre, y0);

    y_challenge = y1(end, :)';
    y_challenge(1) = 100;   % tumor challenge at day 100

    tspan_post = [100, 200];

    [t2, y2] = ode15s(@(t, y) tumor_immune_interaction(t, y, par), ...
        tspan_post, y_challenge);

    % Remove duplicated t = 100 point
    t = [t1; t2(2:end)];
    y = [y1; y2(2:end, :)];

    Tu = y(:,1);
    Tu(Tu < 0) = 0;
    Tu(Tu < par.Tu_cutoff) = 0;
    Tu_plot = max(Tu, par.Tu_cutoff);

    out.t       = t;
    out.y       = y;
    out.Tu      = Tu;
    out.Tu_plot = Tu_plot;
    out.dose    = dose;
end

function out = simulate_therapeutic_vaccination(par, y0_base, dose)

    % Therapeutic protocol:
    % Tumor exists from t = 0.
    % Neoantigen is administered at t = 10.

    y0 = y0_base;
    y0(1) = 100;   % ensure tumor is present initially
    y0(2) = 0;     % no neoantigen before treatment

    tspan_pre = [0, 10];

    % Use the original solver style for consistency with the source script
    [t1, y1] = ode15s(@(t, y) tumor_immune_interaction(t, y, par), ...
        tspan_pre, y0);

    % State immediately before therapeutic injection
    y_treat = y1(end, :)';

    % Neoantigen administration at day 10
    y_treat(2) = y_treat(2) + dose;

    tspan_post = [10, 100];

    [t2, y2] = ode15s(@(t, y) tumor_immune_interaction(t, y, par), ...
        tspan_post, y_treat);

    % Remove duplicated t = 10 point
    t = [t1; t2(2:end)];
    y = [y1; y2(2:end, :)];

    % Tumor burden
    Tu = y(:,1);
    Tu(Tu < 0) = 0;
    Tu(Tu < par.Tu_cutoff) = 0;
    Tu_plot = max(Tu, par.Tu_cutoff);

    out.t       = t;
    out.y       = y;
    out.Tu      = Tu;
    out.Tu_plot = Tu_plot;
    out.dose    = dose;
end

function plot_tumor_dynamics_panel(ax, data, doses, dose_labels, cmap, par, modeName)

    nDose = numel(data);

    % Determine x-range according to mode
    switch lower(modeName)
        case 'prophylactic'
            x_fill = [0 200 200 0];
        case 'therapeutic'
            x_fill = [0 100 100 0];
        otherwise
            x_fill = [0 100 100 0];
    end

    % Clearance region
    y_clear_low  = par.Tu_cutoff;
    y_clear_high = max(10 * par.Tu_cutoff, par.Tu_cutoff + eps);

    patch(ax, x_fill, ...
        [y_clear_low y_clear_low y_clear_high y_clear_high], ...
        [0.90 0.95 0.92], ...
        'EdgeColor', 'none', ...
        'FaceAlpha', 0.85, ...
        'HandleVisibility', 'off');

    text(ax, 0.03, 0.08, 'Tumor-clearance region', ...
        'Units', 'normalized', ...
        'FontSize', 8.8, ...
        'Color', [0.20 0.45 0.25]);

    % Plot dose-response trajectories
    for i = 1:nDose
        t  = data{i}.t;
        Tu = data{i}.Tu_plot;

        if doses(i) == 0
            lineStyle = '-';
            lineWidth = 2.1;
        else
            lineStyle = '-';
            lineWidth = 2.35;
        end

        plot(ax, t, Tu, ...
            'LineStyle', lineStyle, ...
            'LineWidth', lineWidth, ...
            'Color', cmap(i, :), ...
            'DisplayName', sprintf('%s', dose_labels{i}));
    end

    % Emphasize no-vaccine control with subtle black overlay
    plot(ax, data{1}.t, data{1}.Tu_plot, ...
        'Color', [0.10 0.10 0.10], ...
        'LineWidth', 2.4, ...
        'DisplayName', dose_labels{1});

    % Endpoint markers
    for i = 1:nDose
        t_end  = data{i}.t(end);
        Tu_end = data{i}.Tu_plot(end);

        scatter(ax, t_end, Tu_end, ...
            28, ...
            'MarkerFaceColor', cmap(i, :), ...
            'MarkerEdgeColor', 'w', ...
            'LineWidth', 0.8, ...
            'HandleVisibility', 'off');
    end

    % Better ticks
    ax.YTick = 10.^(0:2:12);
end

function cmap = customDoseColormap(n)

    % A refined color-blind friendly gradient:
    % gray/black control + blue-purple dose scale.

    base = [
        0.10 0.10 0.10   % control
        0.70 0.86 0.96
        0.42 0.68 0.84
        0.26 0.45 0.75
        0.36 0.25 0.65
        0.48 0.12 0.48
    ];

    if n == size(base, 1)
        cmap = base;
    else
        x  = linspace(0, 1, size(base, 1));
        xi = linspace(0, 1, n);
        cmap = interp1(x, base, xi, 'linear');
    end
end