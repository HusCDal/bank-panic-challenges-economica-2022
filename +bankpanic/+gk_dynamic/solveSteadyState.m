function SS = solveSteadyState(p, q_run, X0)
% SOLVESTEADYSTATE Solve the 4D asymptotic steady state X_infinity(Q*) of GK (2015).
%
% Purpose:
%   Computes the stationary no-run limit X_infinity = [q, Kh, D, R, N, c,
%   phi, p] conditional on the run-state capital price q_run (Online
%   Appendix Section C.2.4, eq. C.5).
%
% Inputs:
%   p     - Parameter struct from bankpanic.gk_dynamic.defaultParams().
%   q_run - Scalar candidate capital price in the annihilation run state s=1.
%   X0    - Optional 1x4 initial guess [q, Kh, D, R] (default [1, 0.3, 0.6, 1/beta]).
%
% Outputs:
%   SS    - Struct with fields q, Kh, D, R, N, c, phi, p, valid.

if nargin < 3 || isempty(X0)
    X0 = [1, 0.3, 0.6, 1 / p.beta];
end

opts = optimoptions('fsolve', 'FunctionTolerance', 1e-14, 'StepTolerance', 1e-14, ...
    'OptimalityTolerance', 1e-14, 'MaxFunctionEvaluations', 1e6, 'Display', 'off');

[X, fval] = fsolve(@(x) ssResiduals(x, p, q_run), X0, opts);

if any(isnan(X)) || max(abs(imag(X))) > 1e-11 || max(abs(fval)) > 1e-9
    SS = struct('q', NaN, 'Kh', NaN, 'D', NaN, 'R', NaN, ...
        'N', NaN, 'c', NaN, 'phi', NaN, 'p', NaN, 'valid', false);
    return;
end

[~, N, c, phi, prob] = ssResiduals(X, p, q_run);
SS = struct('q', X(1), 'Kh', X(2), 'D', X(3), 'R', X(4), ...
    'N', N, 'c', c, 'phi', phi, 'p', prob, 'valid', true);
end

function [er, N, c, phi, prob] = ssResiduals(X, p, q_run)
q  = X(1);
Kh = X(2);
D  = X(3);
R  = X(4);
z  = p.z_ss;

N    = p.sigma * ((q + z) * (1 - Kh) - D * R) + p.Wb;
c    = z + p.W - (1 - p.sigma) / p.sigma * (N - p.Wb) - (p.alpha / 2) * Kh^2;
phi  = q * (1 - Kh) / N;
xrec = min((z + q_run) * (1 - Kh) / (R * D), 1);
prob = 1 - xrec;

mu_c    = bankpanic.utils.crraUtility(c, p.gamma);
mu_crun = bankpanic.utils.crraUtility(p.c_run, p.gamma);

er = [ ...
    p.beta * (1 - prob) * R + prob * p.beta * (mu_crun / mu_c) * R * xrec - 1; ...
    N - p.sigma * N * (phi * (z + q) / q - (phi - 1) * R) - p.Wb; ...
    phi - (1 - prob) * (p.beta / p.theta) * (1 - p.sigma + p.sigma * p.theta * phi) ...
        * (phi * (z + q) / q - (phi - 1) * R); ...
    (1 - prob) * p.beta * (z + q) / (q + p.alpha * Kh) ...
        + prob * p.beta * (mu_crun / mu_c) * (z + q_run) / (q + p.alpha * Kh) - 1 ...
];
end
