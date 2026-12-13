function res = run_02_gk3p_best_response(repoRoot)
% RUN_02_GK3P_BEST_RESPONSE Replicate 3-period GK best-response analysis (Figure 6).
%
% Purpose:
%   Computes the period-1 continuation equilibria (annihilation run, partial
%   run, and no-run) and the individual banker deposit best response d_1(D_1)
%   for the 3-period GK model, generating the 6-panel Figure 6 (p. S220 of
%   Christiano, Dalgic, and Li, 2022).
%
% Inputs:
%   repoRoot - Optional path to repository root.
%   File read: build/gk3p_baseline.mat (computed automatically if absent).
%
% Outputs:
%   res      - Struct with fields cont (continuation equilibria) and br (best response).
%   Files written:
%     build/gk3p_best_response.mat
%     output/figures/fig6_gk3p_best_response.pdf

if nargin < 1 || isempty(repoRoot)
    repoRoot = fileparts(fileparts(mfilename('fullpath')));
end
addpath(repoRoot);
bankpanic.utils.figureStyle();

fprintf('\n--- Step 2: Three-Period GK Best Response (Figure 6) ---\n');
t0 = tic;

baseFile = fullfile(repoRoot, 'build', 'gk3p_baseline.mat');
if exist(baseFile, 'file')
    b = load(baseFile);
else
    b = run_01_gk3p_baseline(repoRoot);
end
p      = b.p;
baseEq = b.baseEq;

cont = bankpanic.gk3p.solveContinuationEquilibria(p, baseEq);
assert(~cont.warn, 'run_02_gk3p_best_response:ContWarn', 'Continuation equilibrium warning.');
assert(abs(baseEq.Q_st - cont.run.Q1) < 1e-11 && abs(baseEq.c1_st - cont.run.c1) < 1e-11, ...
    'run_02_gk3p_best_response:RunMismatch', 'Annihilation run does not match baseline.');

DD1 = [0, 1e-6:5e-5:(cont.eq.d1(1) * 1.3)]';
br  = bankpanic.gk3p.solveBestResponse(DD1, p, baseEq);

% Figure 6: 6-panel individual banker best response (published p. S220)
f = figure('Visible', 'off', 'Name', 'Figure 6: 3-Period GK Best Response');
tt = 1:6:numel(DD1);

subplot(2, 3, 1);
plot(DD1, br.d1, '.k', DD1, DD1, 'k--', DD1(1), 0, 'k*', cont.eq.d1, cont.eq.d1, 'k*');
xlabel('$D_{1}$'); ylabel('$d_{1}$'); title('best response: $d$');
axis tight;

subplot(2, 3, 2);
plot(DD1, br.Q1, 'k', 0, cont.run.Q1, 'k*', cont.eq.d1, cont.eq.Q1, 'k*');
title('price of capital, $Q_{1}$');
axis tight;

subplot(2, 3, 3);
plot(DD1, br.N1, 'k', 0, cont.run.N1, 'k*', cont.eq.d1, cont.eq.N1, 'k*');
title('net worth, $N_{1}$');
axis tight;

subplot(2, 3, 4);
plot(DD1, br.k1h, 'k', 0, 1, 'k*', cont.eq.d1, cont.eq.k1h, 'k*');
title('household capital, $k_{1}^{h}$');
axis tight;

subplot(2, 3, 5);
plot(DD1, br.phi1, 'k', cont.eq.d1, (cont.eq.N1 + cont.eq.d1) ./ cont.eq.N1, 'k*');
title('leverage, $\phi_{1} = (d_{1} + N_{1})/N_{1}$');
xlim([0, DD1(end)]);

subplot(2, 3, 6);
plot(DD1(tt), br.R1(tt), 'k--', DD1(tt), br.Rk2(tt), 'k', DD1(tt), (1 + p.theta) * br.R1(tt), 'k-.');
legend('$R_{1}$', '$R_{2}^{k}$', '$(1+\theta)R_{1}$', 'Location', 'northeast');
axis tight;

bankpanic.utils.savePdf(f, fullfile(repoRoot, 'output', 'figures', 'fig6_gk3p_best_response.pdf'), 9.8, 5.8);
close(f);

fprintf('  3 Nash equilibria found: d_1 = [0, %.4f (partial), %.4f (no-run)] (%d grid pts, %.2fs).\n', ...
    cont.eq.d1(2), cont.eq.d1(1), numel(DD1), toc(t0));

res = struct('cont', cont, 'br', br);
save(fullfile(repoRoot, 'build', 'gk3p_best_response.mat'), '-struct', 'res');
end
