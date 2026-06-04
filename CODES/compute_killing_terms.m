function [KAb, KTCR, fracAb, fracTc] = compute_killing_terms(t, y, par)

    % =========================
    % 根据你的变量顺序修改这里
    % =========================
    idx_Tu = 1;
    idx_Complex1 = 33;   % 如果你的 Complex1 不是第29个变量，请修改
    idx_Complex2 = 34;   % 如果你的 Complex2 不是第30个变量，请修改

    Tu       = y(:, idx_Tu);
    Complex1 = y(:, idx_Complex1);
    Complex2 = y(:, idx_Complex2);

    p4 = par.p4;
    p5 = par.p5;
    p7 = par.p7;

    eps_val = 1e-30;

    Tu_eff = max(Tu, eps_val);

    rho_Ab  = Complex1 ./ Tu_eff;
    rho_TCR = Complex2 ./ Tu_eff;

    KAb = p4 .* Tu .* rho_Ab.^4 ./ (rho_Ab.^4 + p5);
    KTCR = p4 .* Tu .* rho_TCR.^4 ./ (rho_TCR.^4 + p7);

    % 避免数值误差
    KAb(Tu <= par.Tu_cutoff) = 0;
    KTCR(Tu <= par.Tu_cutoff) = 0;

    totalK = KAb + KTCR + eps_val;

    fracAb = KAb ./ totalK;
    fracTc = KTCR ./ totalK;

end