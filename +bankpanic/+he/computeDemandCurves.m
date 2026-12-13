function dc = computeDemandCurves(p, eqRes)
% COMPUTEDEMANDCURVES Compute banker deposit demand curves for all 3 HE equilibria.
%
% Purpose:
%   Sweeps the deposit interest rate R holding Q and N fixed at each of the
%   three period-1 equilibria (no-run, partial-run, annihilation-run) to
%   trace the banker deposit demand curves displayed in Figures 7 and 8 of
%   Christiano, Dalgic, and Li (2022).
%
% Inputs:
%   p     - Parameter struct from bankpanic.he.defaultParams().
%   eqRes - Equilibrium struct from bankpanic.he.solveEquilibria().
%
% Outputs:
%   dc    - Struct with fields d1_normal, R1_normal, e1_normal, R1max, R1min,
%           Rb1, d1_mid, R1_mid, e1_mid, R1max_mid, R1min_mid, d1_run, R1_run.

opts = optimoptions('fsolve', 'Algorithm', 'levenberg-marquardt', ...
    'StepTolerance', 1e-12, 'FunctionTolerance', 1e-12, ...
    'OptimalityTolerance', 1e-12, 'Display', 'off');

% 1. Normal (no-run) equilibrium demand curve
nr   = eqRes.norun;
Rg1  = exp(p.g1) * p.Z2 / nr.Q1;
Rb1  = exp(p.b1) * p.Z2 / nr.Q1;
m1   = 1 / (p.beta * nr.R1);
efb  = p.beta * m1 * p.bbar * (Rg1 - Rb1);
pfb  = p.abar + p.bbar * efb;
R1max = pfb * Rg1 + (1 - pfb) * Rb1 - efb^2 / (2 * p.beta * m1);
R1min = p.abar * Rg1 + (1 - p.abar) * Rb1;

R1_test = R1max:-0.0001:(R1min + 0.0004);
[e1_R, d1_R] = traceBranch(R1_test, [efb, 0.05], nr.N1, Rg1, Rb1, p, m1, opts);
dFlat = 0:0.001:min(d1_R);
d1_normal = [dFlat, d1_R];
e1_normal = [efb * ones(size(dFlat)), e1_R];
R1_normal = [R1max * ones(size(dFlat)), R1_test];

% 2. Partial-run equilibrium demand curve
pr     = eqRes.partial;
Rg1mid = exp(p.g1) * p.Z2 / pr.Q1;
Rb1mid = exp(p.b1) * p.Z2 / pr.Q1;
m1mid  = 1 / (p.beta * pr.R1);
efbmid = p.beta * m1mid * p.bbar * (Rg1mid - Rb1mid);
pfbmid = p.abar + p.bbar * efbmid;
R1max_mid = pfbmid * Rg1mid + (1 - pfbmid) * Rb1mid - efbmid^2 / (2 * p.beta * m1mid);
R1min_mid = p.abar * Rg1mid + (1 - p.abar) * Rb1mid;

R1_test_mid = R1max_mid:-0.0001:(R1min_mid + 0.001);
[e1_Rm, d1_Rm] = traceBranch(R1_test_mid, [efb, 0.05], pr.N1, Rg1mid, Rb1mid, p, m1mid, opts);
dFlatMid = 0:0.001:min(d1_Rm);
d1_mid = [dFlatMid, d1_Rm];
e1_mid = [efbmid * ones(size(dFlatMid)), e1_Rm];
R1_mid = [R1max_mid * ones(size(dFlatMid)), R1_test_mid];

% 3. Annihilation-run equilibrium demand curve (infinitely elastic at R1_run)
an    = eqRes.annihilation;
Rgst  = exp(p.g1) * p.Z2 / an.Q1;
Rbst  = exp(p.b1) * p.Z2 / an.Q1;
d1_run = 0:0.001:max(d1_mid);
R1_run = p.abar * Rgst + (1 - p.abar) * Rbst;

dc = struct( ...
    'd1_normal', d1_normal, 'R1_normal', R1_normal, 'e1_normal', e1_normal, ...
    'R1max', R1max, 'R1min', R1min, 'Rb1', Rb1, ...
    'd1_mid', d1_mid, 'R1_mid', R1_mid, 'e1_mid', e1_mid, ...
    'R1max_mid', R1max_mid, 'R1min_mid', R1min_mid, ...
    'd1_run', d1_run, 'R1_run', R1_run);
end

function [eBranch, dBranch] = traceBranch(Rgrid, guess, N1, Rg, Rb, p, m, opts)
n = numel(Rgrid);
eBranch = nan(1, n);
dBranch = nan(1, n);
solGuess = guess;
for i = 1:n
    fun = @(X) bankpanic.he.solveContract.residualD(X(1), X(2), N1, Rgrid(i), Rg, Rb, p.abar, p.bbar, p.beta, m);
    [sol, fval, flag] = fsolve(fun, solGuess, opts);
    if max(abs(fval)) <= 1e-8 || flag > 0
        eBranch(i) = sol(1);
        dBranch(i) = sol(2);
        solGuess   = sol;
    else
        error('bankpanic:he:DemandCurveFailed', ...
            'Failed to solve demand curve at R = %.6f.', Rgrid(i));
    end
end
end
