% MAIN Master replication script for Christiano, Dalgic, and Li (2022, Economica).
%
% Purpose:
%   Reproduces all quantitative tables (Tables 1-4), figures (Figures 3-9),
%   Online Appendix figures (Figure C1(a)-(d) and Section C.3 Slide 72),
%   and in-text entry-cost calculations from scratch for:
%     Christiano, L., Dalgic, H., and Li, X. (2022). "Modelling the Great
%     Recession as a Bank Panic: Challenges." Economica, 89(S1), S200-S238.
%
% Inputs:
%   None (all calibrated parameters are defined inside +bankpanic/).
%
% Outputs:
%   build/*.mat               - Cached intermediate model solutions.
%   output/tables/*.tex       - LaTeX files for Tables 1, 2, 3, and 4.
%   output/figures/*.pdf      - Vector PDFs for Figures 3-9, C1(a)-(d), and psi.

repoRoot = fileparts(mfilename('fullpath'));
addpath(repoRoot, fullfile(repoRoot, 'replication'));

for sub = {'build', fullfile('output', 'tables'), fullfile('output', 'figures')}
    d = fullfile(repoRoot, sub{1});
    if ~exist(d, 'dir'), mkdir(d); end
end

fprintf('========================================================================\n');
fprintf('  Christiano, Dalgic, and Li (2022, Economica) -- Full Replication\n');
fprintf('========================================================================\n');
tAll = tic;

run_01_gk3p_baseline(repoRoot);
run_02_gk3p_best_response(repoRoot);
run_03_gk3p_policy(repoRoot);
run_04_he_model(repoRoot);
run_05_gk_dynamic(repoRoot);

fprintf('\n========================================================================\n');
fprintf('  ALL REPLICATION STEPS COMPLETED in %.1f seconds.\n', toc(tAll));
fprintf('  Tables:  %s\n', fullfile(repoRoot, 'output', 'tables'));
fprintf('  Figures: %s\n', fullfile(repoRoot, 'output', 'figures'));
fprintf('========================================================================\n');
