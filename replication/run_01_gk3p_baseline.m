function res = run_01_gk3p_baseline(repoRoot)
% RUN_01_GK3P_BASELINE Replicate 3-period GK baseline equilibrium, Table 1, and Figure 4.
%
% Purpose:
%   Solves the calibrated 3-period Gertler-Kiyotaki (running-away) baseline
%   equilibrium, computes the Section I entry-cost metrics, writes Table 1
%   (baseline parameter values) and the baseline variables summary table,
%   and plots Figure 4 (phi_1 as a function of k_1^h).
%
% Inputs:
%   repoRoot - Optional path to repository root (defaults to parent of
%              replication/).
%
% Outputs:
%   res      - Struct containing p, baseEq, entryCost, levCurve, table1Data,
%              and baseVarsData.
%   Files written:
%     build/gk3p_baseline.mat
%     output/tables/table1_gk3p_parameters.tex
%     output/tables/gk3p_baseline_vars.tex
%     output/figures/fig4_gk3p_leverage_curve.pdf

if nargin < 1 || isempty(repoRoot)
    repoRoot = fileparts(fileparts(mfilename('fullpath')));
end
addpath(repoRoot);
bankpanic.utils.figureStyle();

fprintf('\n--- Step 1: Three-Period GK Baseline (Table 1 & Figure 4) ---\n');
t0 = tic;

p         = bankpanic.gk3p.defaultParams();
baseEq    = bankpanic.gk3p.solveBaseline(p);
assert(baseEq.valid, 'run_01_gk3p_baseline:SolveFailed', 'Baseline equilibrium failed to converge.');
entryCost = bankpanic.gk3p.computeEntryCost(p, baseEq);
levCurve  = bankpanic.gk3p.computeLeverageCurve(p, baseEq, 0.55);

% Table 1: Baseline Parameter Values (published p. S212)
table1Data = [p.beta; p.sigma; baseEq.alpha; baseEq.theta; p.theta0; ...
              p.Z; p.Z2; p.y; p.kh_m1; p.Rd_m1];
table1Rows = { ...
    '$\beta$: subjective discount rate', ...
    '$\sigma$: curvature in utility function', ...
    '$\alpha$: household management cost', ...
    '$\theta_1$: bank running away parameter, $t=1$', ...
    '$\theta_0$: bank running away parameter, $t=0$', ...
    '$Z$: capital productivity, $t=0,1$', ...
    '$Z_2$: capital productivity, $t=2$', ...
    '$y$: labor income, $t=0,1$', ...
    '$k^h_{-1}$: household capital, $t=-1$', ...
    '$R_{-1} \times d_{-1}$: bank liabilities, $t=-1$'};
bankpanic.utils.writeLatexTable( ...
    fullfile(repoRoot, 'output', 'tables', 'table1_gk3p_parameters.tex'), ...
    table1Rows, {''}, table1Data, '%.2f', 'lc');

% Baseline endogenous variables (column 1 of Table 2)
baseVarsData = [baseEq.phi0; baseEq.phi1; baseEq.psi0; baseEq.psi1; ...
    baseEq.c0; baseEq.k0b; baseEq.k1b; baseEq.c1; baseEq.c1_st; baseEq.c2; ...
    baseEq.Q0; baseEq.Q1; baseEq.Q_st; baseEq.x; baseEq.P; ...
    baseEq.R0; baseEq.R1; baseEq.R1_st; baseEq.Rk1; baseEq.Rk1_st; baseEq.Rk2; ...
    baseEq.d0; baseEq.d1; baseEq.N0; baseEq.N1; baseEq.sigmaC; baseEq.riskPremium];
baseVarsRows = { ...
    '$\phi_0$','$\phi_1$','$\psi_0$','$\psi_1$','$c_0$','$k_0^b$','$k_1^b$', ...
    '$c_1$','$c_1^*$','$c_2$','$Q_0$','$Q_1$','$Q^*$','$x$','$P$', ...
    '$R_0$','$R_1$','$R_1^*$','$R^k_1$','$R^{k*}_1$','$R^k_2$', ...
    '$d_0$','$d_1$','$N_0$','$N_1$','$\sigma_C$','Risk Premium'};
bankpanic.utils.writeLatexTable( ...
    fullfile(repoRoot, 'output', 'tables', 'gk3p_baseline_vars.tex'), ...
    baseVarsRows, {'Baseline'}, baseVarsData, '%.4f', 'cc');

% Figure 4: phi_1 as a function of k_1^h (published p. S217)
f = figure('Visible', 'off', 'Name', 'Figure 4: phi_1(k_1^h)');
plot(levCurve.kh, levCurve.phi1);
xlabel('$k_1^h$');
ylabel('$\phi_1$');
bankpanic.utils.savePdf(f, fullfile(repoRoot, 'output', 'figures', 'fig4_gk3p_leverage_curve.pdf'), 4.9, 2.9);
close(f);

fprintf('  Baseline solved: phi_0=%.4f, phi_1=%.4f, P=%.4f, Welfare=%.4f\n', ...
    baseEq.phi0, baseEq.phi1, baseEq.P, baseEq.Welfare);
fprintf('  Section I entry cost: phi_1^*=%.1f, psi_1^*=$%.1f ($%.1f at rounded theta_1=0.5), psi_0(no Assump. 1)=%.1f\n', ...
    entryCost.phi1_star, entryCost.psi1_star_exact, entryCost.psi1_star_rounded_theta, entryCost.psi0_no_assumption1);
fprintf('  Completed in %.2fs.\n', toc(t0));

res = struct('p', p, 'baseEq', baseEq, 'entryCost', entryCost, ...
    'levCurve', levCurve, 'table1Data', table1Data, 'baseVarsData', baseVarsData);
save(fullfile(repoRoot, 'build', 'gk3p_baseline.mat'), '-struct', 'res');
end
