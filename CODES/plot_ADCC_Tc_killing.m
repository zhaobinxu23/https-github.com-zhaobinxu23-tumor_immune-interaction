[KAb, KTCR, fracAb, fracTc] = compute_killing_terms(t1, y1, par);

IAb  = trapz(t1, KAb);
ITc  = trapz(t1, KTCR);
Itot = IAb + ITc + eps;

ADCC_contribution = IAb / Itot;
Tc_contribution   = ITc / Itot;

fprintf('\n==============================\n');
fprintf('%s\n', scenario_title);
fprintf('p58 = %.4e, p59 = %.4e\n', par.p58, par.p59);
fprintf('Integrated ADCC killing = %.4e\n', IAb);
fprintf('Integrated Tc killing   = %.4e\n', ITc);
fprintf('ADCC contribution       = %.2f %%\n', 100 * ADCC_contribution);
fprintf('Tc contribution         = %.2f %%\n', 100 * Tc_contribution);
fprintf('==============================\n');

%% =========================
% Colors, Cell-like
% =========================
color_tumor = [0.80 0.10 0.10];   % red
color_ab    = [0.10 0.35 0.80];   % blue
color_tc    = [0.75 0.15 0.65];   % magenta/purple
color_gray  = [0.35 0.35 0.35];

if ~exist('scenario_col','var')
    scenario_col = 1;
end

if ~exist('scenario_title','var')
    scenario_title = sprintf('p58 = %.1e, p59 = %.1e', par.p58, par.p59);
end

if ~exist('scenario_note','var')
    scenario_note = sprintf('p58 = %.1e\np59 = %.1e', par.p58, par.p59);
end

%% =========================
% Row 1: tumor dynamics
% =========================
subplot(3,3,scenario_col);

plot(t1, y1(:,1), '-', 'Color', color_tumor, 'LineWidth', 2.2);
hold on;

% tumor clearance threshold
if isfield(par, 'Tu_cutoff')
    yline(par.Tu_cutoff, '--', 'Color', color_gray, 'LineWidth', 1.0);
end

set(gca, 'YScale', 'log');
box off;
grid off;
xlabel('Time');
ylabel('Tumor burden T_u');

title(scenario_title, 'FontWeight', 'bold');

% Add annotation text
yl = ylim;
xl = xlim;
text(xl(1) + 0.04*(xl(2)-xl(1)), ...
     10^(log10(yl(1)) + 0.72*(log10(yl(2))-log10(yl(1)))), ...
     scenario_note, ...
     'FontSize', 8.5, ...
     'Color', [0.15 0.15 0.15], ...
     'BackgroundColor', [1 1 1 0.75], ...
     'EdgeColor', [0.85 0.85 0.85], ...
     'Margin', 5);

if scenario_col == 1
    ylabel('Tumor burden T_u');
else
    ylabel('');
end

%% =========================
% Row 2: instantaneous killing rates
% =========================
subplot(3,3,3 + scenario_col);

plot(t1, KAb, '-', 'Color', color_ab, 'LineWidth', 2.2);
hold on;
plot(t1, KTCR, '-', 'Color', color_tc, 'LineWidth', 2.2);

box off;
grid off;
xlabel('Time');

if scenario_col == 1
    ylabel('Killing rate');
else
    ylabel('');
end

title('Instantaneous killing flux', 'FontWeight', 'normal');

% Add integrated contribution annotation
txt_kill = sprintf('Integrated killing\nADCC/CDC: %.1f%%\nTc: %.1f%%', ...
                   100*ADCC_contribution, 100*Tc_contribution);

yl = ylim;
xl = xlim;
text(xl(1) + 0.05*(xl(2)-xl(1)), ...
     yl(1) + 0.78*(yl(2)-yl(1)), ...
     txt_kill, ...
     'FontSize', 8.5, ...
     'Color', [0.15 0.15 0.15], ...
     'BackgroundColor', [1 1 1 0.75], ...
     'EdgeColor', [0.85 0.85 0.85], ...
     'Margin', 5);

if scenario_col == 3
    legend({'ADCC/CDC-like killing K_{Ab}', ...
            'Tc-mediated killing K_{TCR}'}, ...
            'Location', 'best', 'Box', 'off');
end

%% =========================
% Row 3: relative killing fraction
% =========================
subplot(3,3,6 + scenario_col);

h_area = area(t1, [fracAb fracTc], 'LineStyle', 'none');
h_area(1).FaceColor = color_ab;
h_area(1).FaceAlpha = 0.78;
h_area(2).FaceColor = color_tc;
h_area(2).FaceAlpha = 0.78;

box off;
grid off;
xlabel('Time');
ylim([0 1]);

if scenario_col == 1
    ylabel('Fraction of killing');
else
    ylabel('');
end

title('Relative contribution to tumor killing', 'FontWeight', 'normal');

% Add dominant mechanism label
if ADCC_contribution > Tc_contribution
    dominant_text = sprintf('Dominant mechanism:\nADCC/CDC-like killing');
    dominant_color = color_ab;
else
    dominant_text = sprintf('Dominant mechanism:\nTc-mediated killing');
    dominant_color = color_tc;
end

xl = xlim;
text(xl(1) + 0.05*(xl(2)-xl(1)), ...
     0.72, ...
     dominant_text, ...
     'FontSize', 8.5, ...
     'FontWeight', 'bold', ...
     'Color', dominant_color, ...
     'BackgroundColor', [1 1 1 0.75], ...
     'EdgeColor', [0.85 0.85 0.85], ...
     'Margin', 5);

if scenario_col == 3
    legend({'ADCC/CDC fraction', 'Tc fraction'}, ...
           'Location', 'best', 'Box', 'off');
end

%% =========================
% Panel labels
% =========================
panel_labels = {'A','B','C','D','E','F','G','H','I'};
panel_id = scenario_col;
subplot(3,3,panel_id);
text(-0.16, 1.10, panel_labels{panel_id}, ...
     'Units', 'normalized', ...
     'FontSize', 14, ...
     'FontWeight', 'bold');

panel_id = 3 + scenario_col;
subplot(3,3,panel_id);
text(-0.16, 1.10, panel_labels{panel_id}, ...
     'Units', 'normalized', ...
     'FontSize', 14, ...
     'FontWeight', 'bold');

panel_id = 6 + scenario_col;
subplot(3,3,panel_id);
text(-0.16, 1.10, panel_labels{panel_id}, ...
     'Units', 'normalized', ...
     'FontSize', 14, ...
     'FontWeight', 'bold');