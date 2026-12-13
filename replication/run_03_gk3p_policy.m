function res = run_03_gk3p_policy(repoRoot)
% RUN_03_GK3P_POLICY Replicate 3-period GK leverage cap & tax implementation (Table 2, Figs 3 & 5).
%
% Purpose:
%   Solves the 3-period GK model under a 2% period-0 leverage cap (tau0 = 0.98)
%   to locate both the Good (Ramsey) and Bad equilibria (Table 2, p. S213;
%   Figure 3, p. S215), and then evaluates the household capital tax
%   tau*(k_0^h - kbar) for tau in {0, 0.05, 0.125} to eliminate the Bad
%   equilibrium (Figure 5, p. S218).
%
% Inputs:
%   repoRoot - Optional path to repository root.
%   File read: build/gk3p_baseline.mat (computed automatically if absent).
%
% Outputs:
%   res      - Struct with fields lrOut, kbar, table2Data, and taxOut.
%   Files written:
%     build/gk3p_policy.mat
%     output/tables/table2_gk3p_leverage_policy.tex
%     output/figures/fig3_gk3p_euler_error.pdf
%     output/figures/fig5_gk3p_tax_policy.pdf

if nargin < 1 || isempty(repoRoot)
    repoRoot = fileparts(fileparts(mfilename('fullpath')));
end
addpath(repoRoot);
bankpanic.utils.figureStyle();

fprintf('\n--- Step 3: Three-Period GK Macroprudential Policy (Table 2, Figures 3 & 5) ---\n');
t0 = tic;

baseFile = fullfile(repoRoot, 'build', 'gk3p_baseline.mat');
if exist(baseFile, 'file')
    b = load(baseFile);
else
    b = run_01_gk3p_baseline(repoRoot);
end
p      = b.p;
baseEq = b.baseEq;

% 1. Leverage restriction: phi_0 <= 0.98 * phi_0^baseline
tau0   = 0.98;
kgrid3 = [0, 1e-8, 0.01:0.01:0.99];
polLR  = struct('period0leverage', 1, 'phi0_cap', baseEq.phi0 * tau0, ...
                'dbar', baseEq.d0, 'eps', [0, 0]);
lrOut  = bankpanic.gk3p.solvePolicyEquilibria(kgrid3, p, baseEq, polLR);

assert(numel(lrOut.equilibria) == 2, 'run_03_gk3p_policy:EqCount', ...
    'Expected 2 interior leverage-restricted equilibria, found %d.', numel(lrOut.equilibria));
assert(lrOut.equilibria(1).check.valid && lrOut.equilibria(2).check.valid, ...
    'run_03_gk3p_policy:ICFailed', 'An interior policy equilibrium violated banker IC.');
assert(~isempty(lrOut.corner0.check) && lrOut.corner0.check.badIC0, ...
    'run_03_gk3p_policy:CornerCheck', 'Expected k_0^h=0 boundary to violate period-0 IC.');

eqGood = lrOut.equilibria(1).sol;
eqBad  = lrOut.equilibria(2).sol;
kbar   = eqGood.k0h;

% Figure 3: Euler equation error in t = 0 under leverage restriction (published p. S215)
f3 = figure('Visible', 'off', 'Name', 'Figure 3: Euler Error (tau0=0.98)');
plot(lrOut.kgrid, lrOut.err0, lrOut.kgrid, zeros(size(lrOut.err0)));
xlabel('$k_{0}^h$', 'FontSize', 14);
ylabel('Error Function, $g(k_{0}^h)$', 'FontSize', 14);
annotation('textarrow', [0.70, 0.74], [0.60, 0.50], ...
    'String', "Marginal cost minus marginal benefit to" + newline + ...
              "household of acquiring capital in period 0", 'FontSize', 12);
bankpanic.utils.savePdf(f3, fullfile(repoRoot, 'output', 'figures', 'fig3_gk3p_euler_error.pdf'), 9.8, 5.8);
close(f3);

% Table 2: Baseline vs Policy (Good) vs Policy (Bad) (published p. S213)
[colBase, colGood, chgGood] = buildPolicyColumns(p, baseEq, eqGood);
[~,       colBad,  chgBad]  = buildPolicyColumns(p, baseEq, eqBad);
table2Data = [colBase, colGood, chgGood, colBad, chgBad];
table2Cols = {'Baseline', 'Policy (Good)', 'Change $(\%)$', 'Policy (Bad)', 'Change $(\%)$'};
table2Rows = { ...
    '$\phi_0$','$\phi_1$','$\psi_0$','$\psi_1$','$c_0$','$k_0^b$','$k_1^b$', ...
    '$c_1$','$c_1^*$','$c_2$','$Q_0$','$Q_1$','$Q^*$','$x$','$P$', ...
    '$R_0$','$R_1$','$R_1^*$','$R^k_1$','$R^{*,k}_1$','$R^k_2$','$R^{*,k}_2$', ...
    '$d_0$','$d_1$','$N_0$','$N_1$','$\sigma_C$','Risk Premium','Welfare'};
bankpanic.utils.writeLatexTable( ...
    fullfile(repoRoot, 'output', 'tables', 'table2_gk3p_leverage_policy.tex'), ...
    table2Rows, table2Cols, table2Data, '%.4f', 'cccccc');

% 2. Tax implementation: tau in {0, 0.05, 0.125} on (k_0^h - kbar)
kgridTax = 0:0.01:0.99;
tauGrid  = [0, 0.05, 0.125];
taxOut   = cell(1, numel(tauGrid));
for jj = 1:numel(tauGrid)
    polTax = struct('period0leverage', 1, 'phi0_cap', baseEq.phi0 * tau0, ...
                    'dbar', kbar, 'eps', [0, tauGrid(jj)]);
    taxOut{jj} = bankpanic.gk3p.solvePolicyEquilibria(kgridTax, p, baseEq, polTax);
end

% Figure 5: Euler equation error with leverage restriction and tax (published p. S218)
f5 = figure('Visible', 'off', 'Name', 'Figure 5: Euler Error with Capital Tax');
plot(kgridTax, taxOut{1}.err0, 'k', ...
     kgridTax, taxOut{2}.err0, 'k--', ...
     kgridTax, taxOut{3}.err0, 'k-.', ...
     kgridTax, zeros(size(kgridTax)), 'k');
axis([0, 0.5, -0.05, 0.1]);
xlabel('$k_{0}^h$', 'FontSize', 14);
ylabel('Error Function, $g(k_{0}^h)$', 'FontSize', 14);
legend('$\tau=0$', '$\tau=0.05$', '$\tau=0.125$', 'Location', 'northwest');
bankpanic.utils.savePdf(f5, fullfile(repoRoot, 'output', 'figures', 'fig5_gk3p_tax_policy.pdf'), 4.9, 2.9);
close(f5);

fprintf('  Leverage cap equilibria: Good k_0^h=%.4f (dW=+%.4f%%), Bad k_0^h=%.4f (dW=%.4f%%)\n', ...
    eqGood.k0h, eqGood.delta_percent, eqBad.k0h, eqBad.delta_percent);
fprintf('  Tax implementation (kbar=%.4f): tau=0.125 leaves %d unique equilibrium. Completed in %.2fs.\n', ...
    kbar, numel(taxOut{3}.equilibria), toc(t0));

res = struct('lrOut', lrOut, 'kbar', kbar, 'table2Data', table2Data, ...
    'tauGrid', tauGrid, 'taxOut', {taxOut});
save(fullfile(repoRoot, 'build', 'gk3p_policy.mat'), '-struct', 'res');
end

function [colBase, colPol, colChg] = buildPolicyColumns(p, b, s)
[c0, mup0, ~, c1, mup1, ~, c1_st, mup1_st, ~, c2, mup2, ~, bh1, bh2] = ...
    bankpanic.gk3p.utility(p.alpha, p.sigma, p.y, s.k0h, s.k1h, p.Z, p.Z2, p.beta, 1);
R1_st   = mup1_st / (p.beta * mup2);
psi1    = bh2 * ((s.Rk2 - s.R1) * s.phi1 + s.R1);
psi0    = bh1 * (1 - s.P) * psi1 * ((s.Rk1 - s.R0) * s.phi0 + s.R0);
R_free  = mup0 / (p.beta * (1 - s.P) * mup1 + p.beta * s.P * mup1_st);
risk    = 100 * (s.R0 - R_free);
Sdev    = 100 * sqrt(s.P * (1 - s.P)) * log(c1 / c1_st);
Rk1_st  = (p.Z + s.Q_st) / s.Q0;
Rk2_st  = p.Z2 / s.Q_st;
x_pol   = Rk1_st * s.Q0 * s.k0b / (s.R0 * s.d0);

x_base  = b.Rk1_st * b.Q0 * b.k0b / (b.R0 * b.d0);

baseCore = [b.phi0; b.phi1; b.psi0; b.psi1; b.c0; b.k0b; b.k1b; b.c1; b.c1_st; b.c2; ...
    b.Q0; b.Q1; b.Q_st; x_base; b.P; b.R0; b.R1; b.R1_st; b.Rk1; b.Rk1_st; b.Rk2; b.Rk2_st; ...
    b.d0; b.d1; b.N0; b.N1; b.sigmaC; b.riskPremium];
polCore  = [s.phi0; s.phi1; psi0; psi1; c0; s.k0b; s.k1b; c1; c1_st; c2; ...
    s.Q0; s.Q1; s.Q_st; x_pol; s.P; s.R0; s.R1; R1_st; s.Rk1; Rk1_st; s.Rk2; Rk2_st; ...
    s.d0; s.d1; s.N0; s.N1; Sdev; risk];

colBase = [baseCore; b.Welfare];
colPol  = [polCore;  s.Welfare];
colChg  = [100 * (polCore ./ baseCore - 1); s.delta_percent];
end
