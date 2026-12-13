classdef TestCoreEngine < matlab.unittest.TestCase
% TESTCOREENGINE Public unit and economic-sanity tests for +bankpanic/.
%
% Purpose:
%   Verifies that the reusable +bankpanic/ core package (utilities, 3-period
%   GK model, infinite-horizon GK model, and hidden-effort model) runs
%   cleanly on base MATLAB + Optimization Toolbox with zero global variables,
%   zero missing-toolbox dependencies, and tight equilibrium residuals.
%
% Inputs:
%   None (self-contained MATLAB unittest suite).
%
% Outputs:
%   matlab.unittest.TestResult summary via runtests('tests/TestCoreEngine.m').

    methods (TestClassSetup)
        function addRepoPath(testCase)
            repoRoot = fileparts(fileparts(mfilename('fullpath')));
            addpath(repoRoot);
            testCase.addTeardown(@() rmpath(repoRoot));
        end
    end

    methods (Test)
        function testBaseMatlabDistributions(testCase)
            % Analytical identities for Beta PDF, Inverse-Gamma PDF, Lognormal CDF
            testCase.verifyEqual(bankpanic.utils.pdfs.betaPdf(0.5, 2, 2), 1.5, 'AbsTol', 1e-14);
            testCase.verifyEqual(bankpanic.utils.pdfs.betaPdf(0.3, 1, 1), 1.0, 'AbsTol', 1e-14);
            testCase.verifyEqual(bankpanic.utils.pdfs.invGammaPdf(1.0, 2, 1), exp(-1), 'AbsTol', 1e-14);
            testCase.verifyEqual(bankpanic.utils.pdfs.lognCdf(exp(6), 6, 1), 0.5, 'AbsTol', 1e-14);
            testCase.verifyEqual(bankpanic.utils.pdfs.lognCdf(0, 6, 1), 0, 'AbsTol', 0);

            rng(42, 'twister');
            g = bankpanic.utils.pdfs.gammaRnd(2, 1);
            b = bankpanic.utils.pdfs.betaRnd(3, 5);
            testCase.verifyGreaterThan(g, 0);
            testCase.verifyTrue(b > 0 && b < 1);
        end

        function testParameterValidation(testCase)
            p1 = bankpanic.gk3p.defaultParams('theta', 0.45);
            testCase.verifyEqual(p1.theta, 0.45);
            testCase.verifyError(@() bankpanic.gk3p.defaultParams('nonexistent', 1), ...
                'bankpanic:gk3p:UnknownParam');

            p2 = bankpanic.gk_dynamic.defaultParams('T', 120);
            testCase.verifyEqual(p2.T, 120);
            testCase.verifyError(@() bankpanic.gk_dynamic.defaultParams('bad_field', 1), ...
                'bankpanic:gk_dynamic:UnknownParam');

            p3 = bankpanic.he.defaultParams('beta', 0.96);
            testCase.verifyEqual(p3.beta, 0.96);
            testCase.verifyError(@() bankpanic.he.defaultParams('bad_field', 1), ...
                'bankpanic:he:UnknownParam');
        end

        function testGk3pBaselineAndEntryCost(testCase)
            p  = bankpanic.gk3p.defaultParams();
            eq = bankpanic.gk3p.solveBaseline(p);
            testCase.verifyTrue(eq.valid);
            testCase.verifyLessThan(eq.maxEulerErr, 1e-11);

            chk = bankpanic.gk3p.checkIncentives(p, eq);
            testCase.verifyTrue(chk.valid);

            ec = bankpanic.gk3p.computeEntryCost(p, eq);
            testCase.verifyEqual(round(ec.phi1_star), 756);
            testCase.verifyEqual(round(ec.psi1_star_rounded_theta), 378);
            testCase.verifyEqual(round(ec.psi1_star_exact), 375);
            testCase.verifyEqual(round(ec.psi0_no_assumption1), 32);
        end

        function testGk3pContinuationFixedPoints(testCase)
            p    = bankpanic.gk3p.defaultParams();
            eq   = bankpanic.gk3p.solveBaseline(p);
            cont = bankpanic.gk3p.solveContinuationEquilibria(p, eq);
            testCase.verifyFalse(cont.warn);
            testCase.verifyEqual(numel(cont.eq.d1), 2);

            % Best response at all 3 Nash equilibria must satisfy d1(D1) == D1
            D_nash = [0; cont.eq.d1(:)];
            br = bankpanic.gk3p.solveBestResponse(D_nash, p, eq);
            testCase.verifyEqual(br.d1, D_nash, 'AbsTol', 1e-10);
        end

        function testGk3pLeverageCapAndTax(testCase)
            p  = bankpanic.gk3p.defaultParams();
            eq = bankpanic.gk3p.solveBaseline(p);

            polLR = struct('period0leverage', 1, 'phi0_cap', eq.phi0 * 0.98, ...
                           'dbar', eq.d0, 'eps', [0, 0]);
            outLR = bankpanic.gk3p.solvePolicyEquilibria([0, 1e-8, 0.01:0.01:0.99], p, eq, polLR);
            testCase.verifyEqual(numel(outLR.equilibria), 2);
            testCase.verifyGreaterThan(outLR.equilibria(1).sol.delta_percent, 0); % Good raises welfare
            testCase.verifyLessThan(outLR.equilibria(2).sol.delta_percent, 0);    % Bad lowers welfare
            testCase.verifyTrue(outLR.corner0.check.badIC0);                      % k0h=0 violates IC

            kbar   = outLR.equilibria(1).sol.k0h;
            polTax = struct('period0leverage', 1, 'phi0_cap', eq.phi0 * 0.98, ...
                            'dbar', kbar, 'eps', [0, 0.125]);
            outTax = bankpanic.gk3p.solvePolicyEquilibria(0:0.01:0.99, p, eq, polTax);
            testCase.verifyEqual(numel(outTax.equilibria), 1);                    % Unique Good eq
            testCase.verifyEqual(outTax.equilibria(1).sol.k0h, kbar, 'AbsTol', 2e-3);
            % Tangent root at kbar: exact Euler residual at kbar is zero and Bad eq is eliminated
            erAtKbar = bankpanic.gk3p.solvePerturbed( ...
                [kbar, outLR.equilibria(1).sol.k1h], p, eq, polTax);
            testCase.verifyLessThan(abs(erAtKbar(1)), 1e-12);
            testCase.verifyGreaterThan(min(outTax.err0(outTax.kgrid > 0.2)), 0);
        end

        function testHeEquilibriaAndEntrant(testCase)
            p   = bankpanic.he.defaultParams();
            res = bankpanic.he.solveEquilibria(p);
            testCase.verifyTrue(res.constraints.valid);
            testCase.verifyLessThan(res.norun.k1h, res.partial.k1h);
            testCase.verifyEqual(res.annihilation.d1, 0, 'AbsTol', 1e-14);
            testCase.verifyEqual(res.entrant.VN_new, 7.8, 'AbsTol', 0.05);
            testCase.verifyEqual(res.entrant.phi_new, 255.2, 'AbsTol', 0.2);
        end

        function testGkDynamicBaselineAndEntryCost(testCase)
            p    = bankpanic.gk_dynamic.defaultParams();
            base = bankpanic.gk_dynamic.solveBaseline(p, false);
            % T=160 finite-horizon truncation floor is ~1.1e-10 (paper bound: 3e-6)
            testCase.verifyLessThan(base.maxErr, 1e-9);
            testCase.verifyLessThan(base.condition, 0);
            testCase.verifyGreaterThan(base.SS.p, 0);

            % Check newborn entry leverage (~782) & entry cost (~$151)
            phi_run = (1 / p.theta) * (1 - p.sigma + p.sigma * p.theta * base.phi(2)) ...
                / (1 - (1 / p.theta) * (1 - p.sigma + p.sigma * p.theta * base.phi(2)) ...
                   * ((p.alpha + base.Q(1)) / base.Q(1) - 1));
            testCase.verifyEqual(round(phi_run), 782);
            testCase.verifyEqual(round(p.theta * phi_run), 151);
        end
    end
end
