function sim = simulate_with_intervention(y0, par, t_add, dose, group, idx_MHCII, idx_MHCI, t_end)

% 第一段：先跑到加药时刻
[t1, y1] = ode15s(@(t,y) tumor_immune_interaction(t,y,par), [0 t_add], y0);

% 加药前状态
y_add = y1(end, :)';

% 根据不同组别加抗原
switch group
    case 'MHCI_only'
        y_add(idx_MHCI) = y_add(idx_MHCI) + dose;

    case 'MHCII_only'
        y_add(idx_MHCII) = y_add(idx_MHCII) + dose;

    case 'Combo'
        y_add(idx_MHCI)  = y_add(idx_MHCI)  + dose;
        y_add(idx_MHCII) = y_add(idx_MHCII) + dose;

    otherwise
        error('Unknown group: %s', group);
end

% 第二段：加药后继续跑到终点
[t2, y2] = ode15s(@(t,y) tumor_immune_interaction(t,y,par), [t_add t_end], y_add);

% 拼接，避免重复时间点
sim.t = [t1; t2(2:end)];
sim.y = [y1; y2(2:end,:)];
end