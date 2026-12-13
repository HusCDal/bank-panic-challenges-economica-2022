function res = run_04_he_model(repoRoot)
% RUN_04_HE_MODEL Replicate the hidden-effort model (Tables 3-4, Figures 7-9).
%
% Purpose:
%   Solves all three period-1 equilibria of the hidden-effort (Christiano-
%   Ikeda) banking model, computes the positive-net-worth entrant contract
%   in an annihilation run (Section II, p. S232), writes Tables 3 and 4,
%   computes and plots deposit demand curves (Figures 7 and 8), and computes
%   the full 1,001-point best-response mapping fresh from scratch (Figure 9).
%
% Inputs:
%   repoRoot - Optional path to repository root.
%
% Outputs:
%   res      - Struct containing p, eqRes, demand, br, table3Data, table4Data.
%   Files written:
%     build/he_results.mat
%     output/tables/table3_he_parameters.tex
%     output/tables/table4_he_equilibria.tex
%     output/figures/fig7_he_demand_norun.pdf
%     output/figures/fig8_he_demand_all.pdf
%     output/figures/fig9_he_best_response.pdf

if nargin < 1 || isempty(repoRoot)
    repoRoot = fileparts(fileparts(mfilename('fullpath')));
end
addpath(repoRoot);
bankpanic.utils.figureStyle();

fprintf('\n--- Step 4: Hidden-Effort Model (Tables 3 & 4, Figures 7, 8 & 9) ---\n');
t0 = tic;

p      = bankpanic.he.defaultParams();
eqRes  = bankpanic.he.solveEquilibria(p);
demand = bankpanic.he.computeDemandCurves(p, eqRes);
br     = bankpanic.he.solveBestResponse(p, eqRes);

% Table 3: Baseline Parameters (published p. S228)
table3Data = [p.alpha; p.beta; p.sigma; p.g1; p.b1; p.abar; p.bbar; ...
              p.L0; 1 - p.k0h; p.Z1; p.Z1hat; p.Z2; p.y];
table3Rows = { ...
    '$\alpha$: household management cost', ...
    '$\beta$: subjective discount rate', ...
    '$\sigma$: curvature in utility function', ...
    '$g$: good project productivity', ...
    '$b$: bad project productivity', ...
    '$\bar{a}$: project probability parameter', ...
    '$\bar{b}$: project probability parameter', ...
    '$L_0$: bank liabilities, $t = 0$', ...
    '$k_0^b$: bank capital, $t=0$', ...
    '$Z$: household productivity, $t=1$', ...
    '$\hat{Z}$: banker productivity, $t=1$', ...
    '$Z_2$: banker productivity, $t=2$', ...
    '$y$: household labor income, $t=1$'};
bankpanic.utils.writeLatexTable( ...
    fullfile(repoRoot, 'output', 'tables', 'table3_he_parameters.tex'), ...
    table3Rows, {''}, table3Data, '%.4f', 'lc');

% Table 4: Three Equilibria in Hidden-Effort Model (published p. S228)
nr = eqRes.norun; pr = eqRes.partial; an = eqRes.annihilation;
table4Data = [ ...
    nr.k1h,  pr.k1h,  1; ...
    nr.e1,   pr.e1,   an.e1; ...
    nr.prob, pr.prob, an.prob; ...
    nr.R1,   pr.R1,   an.R1; ...
    nr.Q1,   pr.Q1,   an.Q1; ...
    nr.N1,   pr.N1,   an.N1; ...
    nr.d1,   pr.d1,   an.d1; ...
    nr.c1,   pr.c1,   an.c1; ...
    nr.c2,   pr.c2,   an.c2; ...
    nr.V1,   pr.V1,   an.V1; ...
    nr.N1,   pr.N1,   an.N1];
table4Rows = {'$k^h$','$e$','$p(e)$','$R$','$Q$','$N$','$d$','$c$','$c_2$','$V$','$V_{Save}$'};
bankpanic.utils.writeLatexTable( ...
    fullfile(repoRoot, 'output', 'tables', 'table4_he_equilibria.tex'), ...
    table4Rows, {'No-run', 'Partial run', 'Annihilation run'}, table4Data, '%.4f', 'cccc');

% Figure 7: Bank demand for deposits in no-run equilibrium (published p. S225)
R1_aux = demand.R1min:0.0001:0.19;
d1_aux = 0:0.01:30;
f7 = figure('Visible', 'off', 'Name', 'Figure 7: HE Deposit Demand (No-Run)');
plot(demand.d1_normal, demand.R1_normal, 'k-'); hold on;
plot(nr.N1 * demand.Rb1 ./ (R1_aux - demand.Rb1), R1_aux, 'k--');
plot(d1_aux, demand.R1min * ones(size(d1_aux)), 'k:');
plot(d1_aux, demand.R1max * ones(size(d1_aux)), 'k-.');
xlim([0, 1]);
xlabel('Deposit $d$'); ylabel('Interest rate $R$');
bankpanic.utils.savePdf(f7, fullfile(repoRoot, 'output', 'figures', 'fig7_he_demand_norun.pdf'), 6, 5);
close(f7);

% Figure 8: Bank demand curves across all 3 equilibria (published p. S229)
f8 = figure('Visible', 'off', 'Name', 'Figure 8: HE Demand Curves (All 3 Equilibria)');
plot(demand.d1_normal, demand.R1_normal, 'k-'); hold on;
plot(demand.d1_mid,    demand.R1_mid,    'k--');
plot(demand.d1_run,    demand.R1_run * ones(size(demand.d1_run)), 'k:');
plot([nr.d1, pr.d1, 0], [nr.R1, pr.R1, an.R1], 'k*');
xlim([0, 0.3]);
xlabel('Deposit $d$'); ylabel('Interest rate $R$');
legend('No-run', 'Partial run', 'Annihilation run', 'Location', 'NorthEast');
bankpanic.utils.savePdf(f8, fullfile(repoRoot, 'output', 'figures', 'fig8_he_demand_all.pdf'), 6, 5);
close(f8);

% Figure 9: 9-panel best response function (published p. S231)
f9 = figure('Visible', 'off', 'Name', 'Figure 9: HE Best Response');
dgrid = br.dgrid; i1 = br.ind1; i0 = br.ind0; im = br.indm1; ieq = br.indeq;
jumpIdx = [max(i1), min(i0)];

subplot(3, 3, 1);
plot(dgrid(i1), br.dchoice(i1), 'k-', dgrid(i0), br.dchoice(i0), 'k-', ...
     dgrid(im), br.dchoice(im), 'k-', dgrid(jumpIdx), br.dchoice(jumpIdx), 'k-', ...
     dgrid, dgrid, 'k--', dgrid(end), br.dchoice(end), 'k*', ...
     dgrid(ieq), br.dchoice(ieq), 'k*', 0, br.d_new, 'k-o');
xlim([0, 0.3]); xlabel('$D$'); title('Best response: $d$');

subplot(3, 3, 2);
plot(dgrid(i1), 1 - br.kchoice(i1), 'k-', dgrid(i0), 1 - br.kchoice(i0), 'k-', ...
     dgrid(im), 1 - br.kchoice(im), 'k-', dgrid(jumpIdx), 1 - br.kchoice(jumpIdx), 'k-', ...
     dgrid, 1 - br.kgrid, 'k--', dgrid(end), 1 - br.kchoice(end), 'k*', ...
     dgrid(ieq), 1 - br.kchoice(ieq), 'k*');
xlim([0, 0.3]); xlabel('$D$'); title('Best response: $k^b$');

subplot(3, 3, 3);
plot(dgrid(i1), br.echoice(i1), 'k-', dgrid(i0), br.echoice(i0), 'k-', ...
     dgrid(im), br.echoice(im), 'k-', dgrid, br.estar, 'k--', ...
     dgrid(end), br.estar(end), 'k*', dgrid(ieq), br.estar(ieq), 'k*', ...
     dgrid, br.ess, 'k:');
xlim([0, 0.3]); ylim([0, 0.45]); xlabel('$D$'); title('Best response: $e$');

subplot(3, 3, 4);
h1 = plot(dgrid(i1), br.pi_echoice(i1), 'k-'); hold on;
plot(dgrid(i0), br.pi_echoice(i0), 'k-', dgrid(im), br.pi_echoice(im), 'k-', ...
     dgrid(end), br.pi_echoice(end), 'k*', dgrid(ieq), br.pi_echoice(ieq), 'k*');
h2 = plot(dgrid, br.Rstar, 'k--');
xlim([0, 0.3]); xlabel('$D$');
legend([h1, h2], {'$\pi_d(e)$', 'R'}, 'Location', 'NorthEast');
title('$\pi_d(e^\ast)$');

subplot(3, 3, 5);
plot(dgrid, br.Z2hatstar, 'k--', dgrid(end), br.Z2hatstar(end), 'k*', dgrid(ieq), br.Z2hatstar(ieq), 'k*');
xlim([0, 0.3]); ylim([0.085, 0.103]); xlabel('$D$'); title('Bank productivity: $\hat{Z_2}$');

subplot(3, 3, 6);
plot(dgrid, br.c1star, 'k--', dgrid(end), br.c1star(end), 'k*', dgrid(ieq), br.c1star(ieq), 'k*');
xlim([0, 0.3]); xlabel('$D$'); title('Consumption: $C$');

subplot(3, 3, 7);
plot(dgrid, br.Rstar, 'k-', dgrid(end), br.Rstar(end), 'k*', dgrid(ieq), br.Rstar(ieq), 'k*'); hold on;
plot(dgrid, br.Rgstar, 'k--', dgrid, br.Rbstar, 'k--', dgrid, br.Rdgstar, 'k:', dgrid, br.Rdbstar, 'k:');
xlim([0, 0.3]); xlabel('$D$'); title('Interest rate: $R$');

subplot(3, 3, 8);
plot(dgrid, br.Q1star, 'k--', dgrid(end), br.Q1star(end), 'k*', dgrid(ieq), br.Q1star(ieq), 'k*');
xlim([0, 0.3]); xlabel('$D$'); title('Capital price: $Q$');

subplot(3, 3, 9);
plot(dgrid, br.Nstar, 'k--', dgrid(end), br.Nstar(end), 'k*', dgrid(ieq), br.Nstar(ieq), 'k*');
xlim([0, 0.3]); xlabel('$D$'); title('Bank net worth: $N$');

bankpanic.utils.savePdf(f9, fullfile(repoRoot, 'output', 'figures', 'fig9_he_best_response.pdf'), 6, 5);
close(f9);

ent = eqRes.entrant;
fprintf('  Section II entrant in annihilation run: V(N)/N=%.3f, phi=%.3f, e=%.3f, p(e)=%.3f, R*=%.4f\n', ...
    ent.VN_new, ent.phi_new, ent.e_new, ent.p_new, ent.R1star);
fprintf('  Open circle at D=0 (newborn entry): d_new=%.4f. Completed in %.2fs.\n', br.d_new, toc(t0));

res = struct('p', p, 'eqRes', eqRes, 'demand', demand, 'br', br, ...
    'table3Data', table3Data, 'table4Data', table4Data);
save(fullfile(repoRoot, 'build', 'he_results.mat'), '-struct', 'res');
end
