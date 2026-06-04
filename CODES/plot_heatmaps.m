function plot_heatmaps(summary)

groups = {'MHCI_only','MHCII_only','Combo'};
titles = {'MHC-I alone','MHC-II alone','MHC-I + MHC-II'};

% ============================================================
% Figure D: Peak tumor burden heatmaps
% This function generates only ONE figure.
% No Figure 5 will be generated.
% ============================================================

% Use peak tumor burden.
% Prefer summary.(group).peakTumor if available.
% Otherwise use summary.(group).finalTumor for backward compatibility.
plotData = cell(length(groups), 1);

for i = 1:length(groups)
    group = groups{i};

    if isfield(summary.(group), 'peakTumor')
        tumorMat = summary.(group).peakTumor;
    else
        tumorMat = summary.(group).finalTumor;
    end

    plotData{i} = log10(tumorMat + 1);
end

% ============================================================
% Use unified colorbar range across all three panels
% ============================================================
allValues = [];

for i = 1:length(groups)
    tmp = plotData{i};
    allValues = [allValues; tmp(:)];
end

clim_min = min(allValues);
clim_max = max(allValues);

% Optional: make the colorbar range slightly rounded
clim_min = floor(clim_min * 10) / 10;
clim_max = ceil(clim_max * 10) / 10;

figure('Color','w','Position',[100 100 1400 400]);

for i = 1:length(groups)

    subplot(1,3,i);

    imagesc(plotData{i});

    % Important: unified colorbar span
    caxis([clim_min clim_max]);

    colormap(parula);

    cb = colorbar;
    ylabel(cb, 'log_{10}(Peak tumor burden)');

    xticks(1:length(summary.dose_list));
    xticklabels(arrayfun(@(x) sprintf('%.0e',x), ...
        summary.dose_list, 'UniformOutput', false));

    yticks(1:length(summary.time_list));
    yticklabels(arrayfun(@num2str, ...
        summary.time_list, 'UniformOutput', false));

    xlabel('Dose');
    ylabel('Treatment time');

    title(['log_{10}(Peak tumor): ' titles{i}]);

    set(gca,'FontSize',11);
end

end