classdef TestGoldenEquivalence < matlab.unittest.TestCase
% TESTGOLDENEQUIVALENCE Regression tests verifying exact match to legacy benchmark.
%
% Purpose:
%   Compares every equilibrium scalar, table cell, LaTeX table file, and
%   plotted curve produced by the refactored pipeline (build/ and output/)
%   against the frozen double-precision golden benchmark captured from the
%   original replication package (_legacy/benchmark/).
%
% Inputs:
%   Files read:
%     _legacy/benchmark/gk3p_benchmark.mat
%     _legacy/benchmark/gk_dynamic_benchmark.mat
%     _legacy/benchmark/he_benchmark.mat
%     _legacy/benchmark/tables/*.tex
%     build/*.mat
%     output/tables/*.tex
%
% Outputs:
%   matlab.unittest.TestResult verification report.

    properties
        RepoRoot
        BenchDir
    end

    methods (TestClassSetup)
        function setupPaths(testCase)
            testCase.RepoRoot = fileparts(fileparts(mfilename('fullpath')));
            testCase.BenchDir = fullfile(testCase.RepoRoot, '_legacy', 'benchmark');
            testCase.assumeTrue(exist(testCase.BenchDir, 'dir') == 7, ...
                '_legacy/benchmark/ not present (expected in public GitHub clones).');
            addpath(testCase.RepoRoot, fullfile(testCase.RepoRoot, 'replication'));
            testCase.addTeardown(@() rmpath(testCase.RepoRoot, fullfile(testCase.RepoRoot, 'replication')));
        end
    end

    methods (Test)
        function testGk3pBaselineAndFig4(testCase)
            gold = load(fullfile(testCase.BenchDir, 'gk3p_benchmark.mat'));
            cur  = load(fullfile(testCase.RepoRoot, 'build', 'gk3p_baseline.mat'));

            testCase.verifyEqual(cur.table1Data,   gold.table1_params,    'AbsTol', 1e-12);
            testCase.verifyEqual(cur.baseVarsData, gold.table1_vars_base, 'AbsTol', 1e-10);

            % Verify Appendix A loss objective matches legacy find_base.m
            par14 = [cur.p.sigma; cur.p.beta; cur.p.Z; cur.p.Z2; cur.p.theta; cur.p.alpha; ...
                     cur.p.kh_m1; cur.p.Rd_m1; cur.p.y; cur.p.theta0; cur.baseEq.k0h; cur.baseEq.k1h; 0; 0];
            L_cur = bankpanic.gk3p.evalBaselineObjective(par14, cur.p.priors, 1);
            testCase.verifyEqual(L_cur, gold.baseline.L, 'AbsTol', 1e-10);

            % Verify Figure 4 exact formula against legacy Qkh.m on same grid
            kh = cur.levCurve.kh;
            c1_gold   = gold.baseline.Z + gold.baseline.y - gold.baseline.alpha * kh.^2;
            Q1_gold   = gold.baseline.beta * (gold.baseline.Z2^(1 - gold.baseline.sigma)) * (c1_gold.^gold.baseline.sigma) - gold.baseline.alpha * kh;
            N1_gold   = max((gold.baseline.Z + Q1_gold) * (1 - gold.baseline.k0hb) - gold.baseline.R0b * gold.baseline.d0b, 0);
            phi1_gold = Q1_gold .* (1 - kh) ./ N1_gold;
            testCase.verifyEqual(cur.levCurve.phi1, phi1_gold, 'AbsTol', 1e-12);
        end

        function testGk3pFig6BestResponse(testCase)
            gold = load(fullfile(testCase.BenchDir, 'gk3p_benchmark.mat'));
            cur  = load(fullfile(testCase.RepoRoot, 'build', 'gk3p_best_response.mat'));

            testCase.verifyEqual(cur.cont.eq.d1,  gold.fig6.d1eq,  'AbsTol', 1e-10);
            testCase.verifyEqual(cur.cont.eq.Q1,  gold.fig6.Q1eq,  'AbsTol', 1e-10);
            testCase.verifyEqual(cur.cont.eq.N1,  gold.fig6.N1eq,  'AbsTol', 1e-10);
            testCase.verifyEqual(cur.cont.eq.k1h, gold.fig6.k1heq, 'AbsTol', 1e-10);

            testCase.verifyEqual(cur.br.D1,  gold.fig6.DD1,  'AbsTol', 1e-12);
            testCase.verifyEqual(cur.br.d1,  gold.fig6.d1x,  'AbsTol', 1e-10);
            testCase.verifyEqual(cur.br.Q1,  gold.fig6.Q1x,  'AbsTol', 1e-10);
            testCase.verifyEqual(cur.br.N1,  gold.fig6.N1x,  'AbsTol', 1e-10);
            testCase.verifyEqual(cur.br.k1h, gold.fig6.k1hx, 'AbsTol', 1e-10);
            testCase.verifyEqual(cur.br.R1,  gold.fig6.R1x,  'AbsTol', 1e-10);
        end

        function testGk3pTable2AndFigs35(testCase)
            gold = load(fullfile(testCase.BenchDir, 'gk3p_benchmark.mat'));
            cur  = load(fullfile(testCase.RepoRoot, 'build', 'gk3p_policy.mat'));

            testCase.verifyEqual(cur.kbar,       gold.policy.kbar, 'AbsTol', 1e-10);
            testCase.verifyEqual(cur.table2Data, gold.table2_data, 'AbsTol', 1e-10);

            % Figure 3 Euler error curve (101 points)
            testCase.verifyEqual(cur.lrOut.err0, gold.policy.err0_fig3, 'AbsTol', 1e-10);

            % Figure 5 tax curves (3 x 100 points, compare finite indices)
            goldTax = {gold.policy.err0_notax, gold.policy.err0_lowtax, gold.policy.err0_hightax};
            for jj = 1:3
                gVec = goldTax{jj};
                cVec = cur.taxOut{jj}.err0;
                mask = ~isnan(gVec);
                testCase.verifyEqual(cVec(mask), gVec(mask), 'AbsTol', 1e-10);
            end
        end

        function testHeTablesDemandAndBestResponse(testCase)
            gold = load(fullfile(testCase.BenchDir, 'he_benchmark.mat'));
            cur  = load(fullfile(testCase.RepoRoot, 'build', 'he_results.mat'));

            testCase.verifyEqual(cur.table3Data, gold.table3_params, 'AbsTol', 1e-12);
            % Legacy Table4.m used fsolve TolFun=1e-10 (~1e-9 solution noise),
            % while refactored +he/ uses analytical inner solver + 1e-12 tolerance.
            testCase.verifyEqual(cur.table4Data, gold.table4_data,   'AbsTol', 1e-8);

            % Entrant metrics in annihilation run (Section II, p. S232)
            for fn = {'VN_new','e_new','phi_new','Rdg_new','Rdb_new','Rgst','Rbst','R1star','p_new'}
                testCase.verifyEqual(cur.eqRes.entrant.(fn{1}), gold.entrant.(fn{1}), 'AbsTol', 1e-8, 'RelTol', 1e-8);
            end

            % Demand curves (Figures 7 & 8; d1_run diverges to ~34 at right asymptote)
            for fn = {'d1_normal','R1_normal','d1_mid','R1_mid','d1_run','R1_run'}
                testCase.verifyEqual(cur.demand.(fn{1}), gold.demand.(fn{1}), 'AbsTol', 1e-8, 'RelTol', 1e-7);
            end

            % Full 1,001-point best response (Figure 9)
            for fn = {'kgrid','dgrid','kchoice','echoice','Vchoice','V1choice','Vss', ...
                      'estar','dstar','Nstar','Rstar','Rbstar','Rgstar','Q1star','dchoice'}
                testCase.verifyEqual(cur.br.(fn{1}), gold.br.(fn{1}), 'AbsTol', 1e-8, 'RelTol', 1e-8);
            end
            testCase.verifyEqual(cur.br.d_new,   gold.br.d_new,   'AbsTol', 1e-8);
            testCase.verifyEqual(cur.br.phi_new, gold.br.phi_new, 'AbsTol', 1e-7, 'RelTol', 1e-8);
        end

        function testGkDynamicBaselineAndBestResponses(testCase)
            gold = load(fullfile(testCase.BenchDir, 'gk_dynamic_benchmark.mat'));
            cur  = load(fullfile(testCase.RepoRoot, 'build', 'gk_dynamic_results.mat'));

            testCase.verifyEqual(cur.base.q_run, gold.q_run, 'AbsTol', 1e-9);
            for fn = {'Q','Kh','D','R','N','C','phi'}
                cVal = cur.base.(fn{1}); gVal = gold.(fn{1});
                mask = ~isnan(gVal);
                testCase.verifyEqual(cVal(mask), gVal(mask), 'AbsTol', 1e-8, 'RelTol', 1e-7);
            end
            testCase.verifyEqual(cur.base.prob,         gold.p,            'AbsTol', 1e-9);
            testCase.verifyEqual(cur.base.psi_issue,    gold.psi_issue,    'AbsTol', 1e-7, 'RelTol', 1e-7);
            testCase.verifyEqual(cur.base.psi_noissue,  gold.psi_noissue,  'AbsTol', 1e-7, 'RelTol', 1e-7);
            testCase.verifyEqual(cur.base.psi_noissue2, gold.psi_noissue2, 'AbsTol', 1e-7, 'RelTol', 1e-7);

            % All 4 continuation best-response regimes (Figure C1a-d).
            % Legacy outer q_run loop stopped at 1e-10 (~1.4e-8 rel shift on phi(1) ~1188
            % and up to 3.5e-7 rel shift near the vertical phi_try asymptote).
            pairs = { ...
                cur.br_full,   gold.br1; ...
                cur.br_slow,   gold.br2_slow; ...
                cur.br_part60, gold.br3_part; ...
                cur.br_part10, gold.br4_part01};
            for k = 1:size(pairs, 1)
                cBR = pairs{k, 1}; gBR = pairs{k, 2};
                testCase.verifyEqual(size(cBR.Response), size(gBR.Response));
                % Compare columns 1-6 (exclude column 7 exitflag which depends on algorithm)
                cMat = cBR.Response(:, 1:6);
                gMat = gBR.Response(:, 1:6);
                mask = ~isnan(gMat);
                testCase.verifyEqual(cMat(mask), gMat(mask), 'AbsTol', 1e-7, 'RelTol', 5e-7);
                testCase.verifyEqual(cBR.D0,      gBR.D0,      'AbsTol', 1e-8);
                testCase.verifyEqual(cBR.phi_run, gBR.phi_run, 'AbsTol', 1e-5, 'RelTol', 1e-7);
            end
        end

        function testPublishedLatexTablesMatchLegacy(testCase)
            pairs = { ...
                fullfile('output','tables','table1_gk3p_parameters.tex'),    'benchmark_param.tex'; ...
                fullfile('output','tables','gk3p_baseline_vars.tex'),        'benchmark_vars.tex'; ...
                fullfile('output','tables','table2_gk3p_leverage_policy.tex'),'multiple_equilibria.tex'; ...
                fullfile('output','tables','table3_he_parameters.tex'),      'Table_HE_parameters.tex'; ...
                fullfile('output','tables','table4_he_equilibria.tex'),      'Table_3equil_period1.tex'};
            for k = 1:size(pairs, 1)
                newNums  = parseTexNumbers(fullfile(testCase.RepoRoot, pairs{k, 1}));
                goldNums = parseTexNumbers(fullfile(testCase.BenchDir, 'tables', pairs{k, 2}));
                testCase.verifyEqual(numel(newNums), numel(goldNums), ...
                    sprintf('Cell count mismatch in %s', pairs{k, 1}));
                testCase.verifyEqual(newNums, goldNums, 'AbsTol', 0, ...
                    sprintf('Printed digit mismatch in %s', pairs{k, 1}));
            end
        end
    end
end

function nums = parseTexNumbers(filepath)
txt   = fileread(filepath);
lines = splitlines(txt);
nums  = [];
for i = 1:numel(lines)
    ln = strtrim(lines{i});
    if contains(ln, '&') && endsWith(ln, '\\')
        parts = split(erase(ln, '\\'), '&');
        for j = 2:numel(parts)
            v = str2double(strtrim(parts{j}));
            if ~isnan(v)
                nums(end + 1) = v; %#ok<AGROW>
            end
        end
    end
end
end
