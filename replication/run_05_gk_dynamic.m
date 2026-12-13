function res = run_05_gk_dynamic(repoRoot)
% RUN_05_GK_DYNAMIC Replicate infinite-horizon GK (2015) model (Online Appendix Fig C1 & psi).
%
% Purpose:
%   Solves the infinite-horizon Gertler-Kiyotaki (2015) Markov-chain
%   baseline equilibrium and all four newborn-entry continuation best-
%   response regimes fresh from scratch (using sparse block-tridiagonal
%   Jacobians), producing Online Appendix Figure C1(a)-(d) (p. A-15) and
%   the Section C.3 Slide 72 banker value comparison figure (psi.pdf).
%
% Inputs:
%   repoRoot - Optional path to repository root.
%
% Outputs:
%   res      - Struct with fields p, base, br_full, br_part60, br_part10,
%              and br_slow.
%   Files written:
%     build/gk_dynamic_results.mat
%     output/figures/figC1a_gk_dynamic_full_entry.pdf
%     output/figures/figC1b_gk_dynamic_40pct_out.pdf
%     output/figures/figC1c_gk_dynamic_90pct_out.pdf
%     output/figures/figC1d_gk_dynamic_100pct_out.pdf
%     output/figures/figC3_gk_dynamic_psi.pdf

if nargin < 1 || isempty(repoRoot)
    repoRoot = fileparts(fileparts(mfilename('fullpath')));
end
addpath(repoRoot);
bankpanic.utils.figureStyle();

fprintf('\n--- Step 5: Infinite-Horizon GK (2015) Model (Online Appendix Fig C1 & Slide 72) ---\n');
t0 = tic;

p    = bankpanic.gk_dynamic.defaultParams();
base = bankpanic.gk_dynamic.solveBaseline(p, false);
fprintf('  Baseline solved: Q(1)=%.4f, Q_ss=%.4f, P_ss=%.4f, run condition=%.3f (maxErr=%.2e)\n', ...
    base.Q(1), base.SS.q, base.SS.p, base.condition, base.maxErr);

% Slide 72 (Online Appendix p. 92): psi_s(phi_s) vs psi_s(1) vs tilde{psi}_s(1)
wIn = 4.9 * 1.5;
hIn = 3.9 * 1.5;
fPsi = figure('Visible', 'off', 'Name', 'Online Appendix Slide 72: Banker Value psi_s');
plot(base.psi_issue(2:end-1), 'k'); hold on;
plot(base.psi_noissue(2:end),  'k--');
plot(base.psi_noissue2(2:end), 'k:');
legend('$\psi_S(\phi_S)$', '$\psi_S(1)$', '$\tilde{\psi}_S(1)$', 'Location', 'Northeast');
xlabel('State: $s$'); ylabel('$\psi$');
bankpanic.utils.savePdf(fPsi, fullfile(repoRoot, 'output', 'figures', 'figC3_gk_dynamic_psi.pdf'), wIn, hIn);
close(fPsi);

% Solve all 4 continuation best-response regimes at state tPrime = 10
tPrime    = 10;
br_full   = bankpanic.gk_dynamic.solveBestResponse(base, 'full',    1.0, tPrime); % Fig C1(a)
br_part60 = bankpanic.gk_dynamic.solveBestResponse(base, 'gradual', 0.6, tPrime); % Fig C1(b): 40% stay out
br_part10 = bankpanic.gk_dynamic.solveBestResponse(base, 'gradual', 0.1, tPrime); % Fig C1(c): 90% stay out
br_slow   = bankpanic.gk_dynamic.solveBestResponse(base, 'gradual', 0.0, tPrime); % Fig C1(d): 100% stay out

% Figure C1(a): All newborns stay out when D = 0, full entry for D > 0
R1 = br_full.Response;
er1 = R1(:, 1) - R1(:, 3);
M1  = find(er1(1:end-1) .* er1(2:end) < 0);
fA = figure('Visible', 'off', 'Name', 'Figure C1(a): Full Entry for D > 0');
plot(0:0.01:max(R1(:, 1)), 0:0.01:max(R1(:, 1)), 'k--'); hold on;
plot(R1(:, 1), R1(:, 3), 'k-');
plot(R1(M1(1), 1), 0.5 * (R1(M1(1) + 1, 1) + R1(M1(1), 1)), 'k*');
plot(0, 0, 'k*');
plot(0, br_full.D0, 'k-o');
axis([0, 0.45, 0, 0.55]); xlabel('D'); ylabel('d');
bankpanic.utils.savePdf(fA, fullfile(repoRoot, 'output', 'figures', 'figC1a_gk_dynamic_full_entry.pdf'), wIn, hIn);
close(fA);

% Figure C1(b): 40% stay out when D = 0 (frac0 = 0.6)
plotGradualPanel(br_part60.Response, [0, 0.45, 0, 0.55], false, ...
    fullfile(repoRoot, 'output', 'figures', 'figC1b_gk_dynamic_40pct_out.pdf'), wIn, hIn);

% Figure C1(c): 90% stay out when D = 0 (frac0 = 0.1)
plotGradualPanel(br_part10.Response, [0, 0.45, 0, 0.55], false, ...
    fullfile(repoRoot, 'output', 'figures', 'figC1c_gk_dynamic_90pct_out.pdf'), wIn, hIn);

% Figure C1(d): 100% stay out when D = 0 (frac0 = 0.0)
plotGradualPanel(br_slow.Response, [0, 0.45, 0, 0.45], true, ...
    fullfile(repoRoot, 'output', 'figures', 'figC1d_gk_dynamic_100pct_out.pdf'), wIn, hIn);

fprintf('  Appendix C.2.3 entry cost: phi_1=%.2f, entry cost=$%.1f, open circle D_0=%.4f\n', ...
    br_full.phi_run, br_full.entryCost, br_full.D0);
fprintf('  Completed all 4 best-response curves + psi.pdf in %.2fs.\n', toc(t0));

res = struct('p', p, 'base', base, 'br_full', br_full, ...
    'br_part60', br_part60, 'br_part10', br_part10, 'br_slow', br_slow);
save(fullfile(repoRoot, 'build', 'gk_dynamic_results.mat'), '-struct', 'res');
end

function plotGradualPanel(R2, axLims, markAllCrossings, outPath, wIn, hIn)
er = R2(:, 1) - R2(:, 3);
M  = find(er(1:end-1) .* er(2:end) < 0);
f = figure('Visible', 'off');
plot(R2(:, 1), R2(:, 1), 'k--'); hold on;
plot(R2(:, 1), R2(:, 3), 'k-');
plot(R2(M(1), 1), R2(M(1), 1), 'k*');
if markAllCrossings
    if numel(M) >= 2
        plot(R2(M(2) + 1, 1), R2(M(2) + 1, 1), 'k*');
    end
    plot(0, 0, 'k*');
end
axis(axLims); xlabel('D'); ylabel('d');
bankpanic.utils.savePdf(f, outPath, wIn, hIn);
close(f);
end
