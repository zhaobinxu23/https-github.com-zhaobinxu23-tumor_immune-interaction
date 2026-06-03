%% MHC-I / MHC-II antigen intervention scan
% 目的：
% 1. 比较 MHC-I 单独、MHC-II 单独、MHC-I+MHC-II 联合 对肿瘤的影响
% 2. 分析不同加入时间（5,10,15,20）和不同剂量（1e8~1e12）的影响
% 3. 输出用于作图和结果分析的数据
%
% 依赖文件：
% - tumor_immune_interaction.m
%
% 说明：
% - y(1): tumor cells Tu
% - y(16): MHC-II antigen pool
% - y(17): MHC-I antigen pool

clear; clc; close all;

%% 1. Basic settings
dose_list = [1e8, 1e9, 1e10, 1e11, 1e12];
time_list = [5, 10, 15, 20];
t_end = 50;

% treatment groups
group_names = {'Control','MHCI_only','MHCII_only','Combo'};

% indices in state vector
idx_tumor = 1;
idx_MHCII = 16;   % according to your variable annotation
idx_MHCI  = 17;   % according to your variable annotation

%% 2. Parameters and initial conditions
[par, y0] = get_model_setup();

%% 3. Simulate untreated control
[t_ctrl, y_ctrl] = ode15s(@(t,y) tumor_immune_interaction(t,y,par), [0 t_end], y0);

control.final_tumor = y_ctrl(end, idx_tumor);
control.min_tumor   = min(y_ctrl(:, idx_tumor));
control.max_tumor   = max(y_ctrl(:, idx_tumor));   % peak tumor burden
control.t = t_ctrl;
control.y = y_ctrl;

%% 4. Run scans for all groups
results = struct();

for g = 1:length(group_names)
    group = group_names{g};

    if strcmp(group, 'Control')
        continue;
    end

    for it = 1:length(time_list)
        t_add = time_list(it);

        for id = 1:length(dose_list)
            dose = dose_list(id);

            sim = simulate_with_intervention(y0, par, t_add, dose, group, idx_MHCII, idx_MHCI, t_end);

            results.(group)(it,id).t_add = t_add;
            results.(group)(it,id).dose = dose;
            results.(group)(it,id).t = sim.t;
            results.(group)(it,id).y = sim.y;
            results.(group)(it,id).final_tumor = sim.y(end, idx_tumor);
            results.(group)(it,id).min_tumor = min(sim.y(:, idx_tumor));
            results.(group)(it,id).max_tumor = max(sim.y(:, idx_tumor));
            results.(group)(it,id).AUC_tumor = trapz(sim.t, sim.y(:, idx_tumor));
            results.(group)(it,id).tumor_ratio_vs_control = sim.y(end, idx_tumor) / control.final_tumor;
        end
    end
end

%% 5. Convert results to matrices for plotting
% Figure D uses peak tumor burden instead of final tumor burden.

summary = struct();

summary.ControlFinalTumor = control.final_tumor;
summary.ControlPeakTumor  = control.max_tumor;
summary.dose_list = dose_list;
summary.time_list = time_list;

scan_groups = {'MHCI_only','MHCII_only','Combo'};

for g = 1:length(scan_groups)
    group = scan_groups{g};

    peakMat  = zeros(length(time_list), length(dose_list));
    aucMat   = zeros(length(time_list), length(dose_list));
    ratioMat = zeros(length(time_list), length(dose_list));

    for it = 1:length(time_list)
        for id = 1:length(dose_list)

            % Use peak tumor burden
            peakMat(it,id) = results.(group)(it,id).max_tumor;

            % AUC remains unchanged
            aucMat(it,id) = results.(group)(it,id).AUC_tumor;

            % Peak tumor ratio relative to untreated control
            ratioMat(it,id) = results.(group)(it,id).max_tumor / control.max_tumor;
        end
    end

    % Keep finalTumor field for compatibility, but now it stores peak tumor
    summary.(group).finalTumor = peakMat;

    % Explicit peak tumor field
    summary.(group).peakTumor  = peakMat;

    summary.(group).AUCtumor   = aucMat;
    summary.(group).ratioCtrl  = ratioMat;
end

%% 6. Generate original figures
% Generate the original figures first.
% Figure 4 now shows peak tumor burden because summary.finalTumor stores peak values.
plot_representative_trajectories(control, results, dose_list, time_list, idx_tumor);
plot_heatmaps(summary);

%% 7. Combine Figure 1 to Figure 4 into one figure
% Figure 5 will not be kept.
combine_first_four_figures_to_Figure8();

%% 8. Save results
save('MHC_antigen_scan_results.mat', ...
    'results', ...
    'summary', ...
    'control', ...
    'dose_list', ...
    'time_list');

disp('Simulation finished. Combined Figure 8 saved.');



function combine_first_four_figures_to_Figure8()

    drawnow;

    % Get all open figures and sort by figure number
    figs = findall(0, 'Type', 'figure');
    figNums = arrayfun(@(f) f.Number, figs);
    [~, idx] = sort(figNums, 'ascend');
    figs = figs(idx);

    if numel(figs) < 4
        error('Less than four figures were generated. Please check the original plotting functions.');
    end

    % Use only the first four figures
    figs_to_use = figs(1:4);

    % Panel labels
    panel_labels = {'A', 'B', 'C', 'D'};

    % Temporary folder for captured images
    tempDir = fullfile(tempdir, 'Figure8_temp_panels');
    if ~exist(tempDir, 'dir')
        mkdir(tempDir);
    end

    panelFiles = cell(4,1);

    % Export each original figure at high resolution
    for i = 1:4
        panelFiles{i} = fullfile(tempDir, sprintf('Figure8_panel_%d.png', i));

        set(figs_to_use(i), 'Color', 'w');

        % Make the source figure larger before export so the panel image is sharper
        set(figs_to_use(i), 'Units', 'pixels');
        pos = get(figs_to_use(i), 'Position');
        pos(3) = max(pos(3), 1800);
        pos(4) = max(pos(4), 1300);
        set(figs_to_use(i), 'Position', pos);

        drawnow;

        exportgraphics(figs_to_use(i), panelFiles{i}, ...
            'Resolution', 900);
    end

    % Create combined Figure 8
    fig8 = figure('Units', 'pixels', ...
        'Position', [100, 100, 2600, 2000], ...
        'Color', 'w', ...
        'Name', 'Figure 8', ...
        'Renderer', 'painters');

    tiledlayout(fig8, 2, 2, ...
        'Padding', 'loose', ...
        'TileSpacing', 'loose');

    for i = 1:4
        ax = nexttile;
        img = imread(panelFiles{i});

        image(ax, img);
        axis(ax, 'image');
        axis(ax, 'off');

        % Put the panel label above the image, not on top of it
        ht = title(ax, panel_labels{i}, ...
            'FontSize', 18, ...
            'FontWeight', 'bold', ...
            'Color', 'k');

        ht.Units = 'normalized';
        ht.Position = [0.02, 1.03, 0];
        ht.HorizontalAlignment = 'left';
        ht.VerticalAlignment = 'bottom';
    end

    % No overall title
    % sgtitle is intentionally omitted

    % Export combined figure
    exportgraphics(fig8, 'Figure8_MHC_combined_four_panels.pdf', ...
        'ContentType', 'vector');

    exportgraphics(fig8, 'Figure8_MHC_combined_four_panels.png', ...
        'Resolution', 900);

    exportgraphics(fig8, 'Figure8_MHC_combined_four_panels.tif', ...
        'Resolution', 900);

    % Close original figures and keep only the combined figure
    allFigs = findall(0, 'Type', 'figure');
    for i = 1:numel(allFigs)
        if allFigs(i) ~= fig8
            close(allFigs(i));
        end
    end

    disp('Combined Figure 8 exported successfully.');

end