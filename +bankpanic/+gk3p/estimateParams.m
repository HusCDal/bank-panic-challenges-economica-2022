function [pEst, result] = estimateParams(nStarts, seed)
% ESTIMATEPARAMS Opt-in quasi-Bayesian calibration of the 3-period GK model.
%
% Purpose:
%   Implements the four-step quasi-Bayesian parameter search described in
%   Online Appendix Section A (legacy Parameters.m with param = 1): draws
%   feasible starting points from the Table A1 priors using base-MATLAB
%   random samplers, optimizes each with Nelder-Mead (fminsearch), and
%   returns the lowest-loss parameter set.
%
% Inputs:
%   nStarts - Number of independent random starting points (default 16).
%   seed    - RNG seed for reproducibility (default 2022).
%
% Outputs:
%   pEst    - Calibrated parameter struct (compatible with defaultParams).
%   result  - Struct with fields YY (10 x nStarts), fval (1 x nStarts),
%             bestIdx, bestL, and bestEq.

if nargin < 1 || isempty(nStarts), nStarts = 16; end
if nargin < 2 || isempty(seed),    seed = 2022; end

rngState = rng(seed, 'twister');
cleaner  = onCleanup(@() rng(rngState));

pBase  = bankpanic.gk3p.defaultParams();
pr     = pBase.priors;
YY     = nan(10, nStarts);
fval   = inf(1, nStarts);
par0   = nan(10, nStarts);

maxDraws = 500;
for i = 1:nStarts
    found = false;
    for d = 1:maxDraws
        sig   = min(1 / bankpanic.utils.pdfs.gammaRnd(pr.A_sig, 1 / pr.B_sig), 5);
        bet   = bankpanic.utils.pdfs.betaRnd(pr.A_bet, pr.B_bet);
        Z     = bankpanic.utils.pdfs.betaRnd(pr.A_betZ, pr.B_betZ);
        Z2    = bankpanic.utils.pdfs.betaRnd(pr.A_betZ, pr.B_betZ);
        P_exo = bankpanic.utils.pdfs.betaRnd(pr.A_P, pr.B_P);
        C1rat = bankpanic.utils.pdfs.betaRnd(pr.A_C1sC1, pr.B_C1sC1);
        khm1  = bankpanic.utils.pdfs.betaRnd(pr.A_khm1, pr.B_khm1);
        Rdm1  = bankpanic.utils.pdfs.betaRnd(pr.A_betRd, pr.B_betRd);
        y_val = bankpanic.utils.pdfs.betaRnd(pr.A_bety, pr.B_bety);
        th0   = bankpanic.utils.pdfs.betaRnd(pr.A_bettheta0, pr.B_bettheta0);

        pTry = bankpanic.gk3p.defaultParams('sigma', sig, 'beta', bet, 'Z', Z, ...
            'Z2', Z2, 'kh_m1', khm1, 'Rd_m1', Rdm1, 'y', y_val, 'theta0', th0);
        eqTry = bankpanic.gk3p.solveBaseline(pTry, ...
            struct('swch', 0, 'calib', 1, 'P_exo', P_exo, 'C1sC1_exo', C1rat));
        if eqTry.valid
            par0(:, i) = [sig; bet; Z; Z2; P_exo; C1rat; khm1; Rdm1; y_val; th0];
            found = true;
            break;
        end
    end
    if found
        obj = @(v) bankpanic.gk3p.evalBaselineObjective(v, pr, 0);
        [YY(:, i), fval(i)] = fminsearch(obj, par0(:, i));
    end
end

[bestL, bestIdx] = min(fval);
bestPar = YY(:, bestIdx);
[~, bestEq] = bankpanic.gk3p.evalBaselineObjective(bestPar, pr, 0);

pEst = bankpanic.gk3p.defaultParams( ...
    'sigma', bestPar(1), 'beta', bestPar(2), 'Z', bestPar(3), 'Z2', bestPar(4), ...
    'theta', bestEq.theta, 'alpha', bestEq.alpha, 'kh_m1', bestPar(7), ...
    'Rd_m1', bestPar(8), 'y', bestPar(9), 'theta0', bestPar(10), ...
    'k0h_init', bestEq.k0h, 'k1h_init', bestEq.k1h);

result = struct('YY', YY, 'fval', fval, 'bestIdx', bestIdx, ...
    'bestL', bestL, 'bestEq', bestEq);
end
