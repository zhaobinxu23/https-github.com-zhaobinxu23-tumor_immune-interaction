function kill = compute_killing_terms_section22(t, y, par)
% compute_killing_terms_section22
% Compute antibody-mediated and Tc-mediated tumor killing terms.
%
% Variables:
% y(:,1)  = Tu
% y(:,33) = Complex_1, tumor-surface antigen-antibody complex
% y(:,34) = Complex_2, tumor-surface MHC-I-peptide-TCR complex
%
% Model assumption:
% Killing depends nonlinearly on per-tumor-cell recognition-complex density.

Tu = y(:,1);
Complex1 = y(:,33);
Complex2 = y(:,34);

Tu_safe = max(Tu, eps);

rho_Ab = Complex1 ./ Tu_safe;   % antibody-recognition complex density
rho_Tc = Complex2 ./ Tu_safe;   % TCR-recognition complex density

% Cooperative killing functions.
% 根据论文公式，ADCC/CDC-like killing 和 TCR-mediated killing
% 均为 recognition-complex density 的高阶函数。
hillPower = 4;

KAb_perCell = par.p4 .* (rho_Ab.^hillPower) ./ ...
    (rho_Ab.^hillPower + par.p5 + eps);

KTc_perCell = par.p4 .* (rho_Tc.^hillPower) ./ ...
    (rho_Tc.^hillPower + par.p7 + eps);

% Total killing flux
KAb = KAb_perCell .* Tu;
KTc = KTc_perCell .* Tu;

Ktot = KAb + KTc;
ADCC_fraction_t = KAb ./ max(Ktot, eps);
Tc_fraction_t   = KTc ./ max(Ktot, eps);

kill = struct();
kill.t = t;
kill.Tu = Tu;

kill.Complex1 = Complex1;
kill.Complex2 = Complex2;

kill.rho_Ab = rho_Ab;
kill.rho_Tc = rho_Tc;

kill.KAb = KAb;
kill.KTc = KTc;
kill.Ktot = Ktot;

kill.ADCC_fraction_t = ADCC_fraction_t;
kill.Tc_fraction_t   = Tc_fraction_t;
end