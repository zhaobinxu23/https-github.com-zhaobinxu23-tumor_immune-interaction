function plot_representative_trajectories(control, results, dose_list, time_list, idx_tumor)

scan_groups = {'MHCI_only','MHCII_only','Combo'};
titles = {'MHC-I alone','MHC-II alone','MHC-I + MHC-II'};

for g = 1:length(scan_groups)
    group = scan_groups{g};

    figure('Color','w','Position',[100 100 1200 800]);

    for it = 1:length(time_list)
        subplot(2,2,it);
        hold on;

        % control
        plot(control.t, control.y(:,idx_tumor), 'k--', 'LineWidth', 2);

        cmap = lines(length(dose_list));
        for id = 1:length(dose_list)
            sim = results.(group)(it,id);
            semilogy(sim.t, sim.y(:,idx_tumor), 'LineWidth', 1.8, 'Color', cmap(id,:));
        end

        xlabel('Time');
        ylabel('Tumor cells');
        title(sprintf('%s, treatment at t = %d', titles{g}, time_list(it)));
        grid on;
        box on;

        lgd = cell(1, length(dose_list)+1);
        lgd{1} = 'Control';
        for id = 1:length(dose_list)
            lgd{id+1} = sprintf('Dose = %.0e', dose_list(id));
        end
        legend(lgd, 'Location', 'best');
    end
end
end