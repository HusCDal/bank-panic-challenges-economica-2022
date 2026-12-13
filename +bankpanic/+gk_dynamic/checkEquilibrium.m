function [maxErr, errMat] = checkEquilibrium(path, p, q_run, varInit)
% CHECKEQUILIBRIUM Verify all 8 equilibrium conditions along a GK (2015) path.
%
% Purpose:
%   Evaluates all 8 equilibrium equations across states 1..T-1 for either
%   the baseline Markov chain (varInit empty) or a continuation path
%   (varInit nonempty), throwing an error if max residual exceeds 3e-6.
%
% Inputs:
%   path    - Struct from bankpanic.gk_dynamic.unpackPath().
%   p       - Parameter struct from bankpanic.gk_dynamic.defaultParams().
%   q_run   - Scalar run-state capital price Q(1).
%   varInit - Empty [] for baseline mode; 1x6 vector for continuation mode.
%
% Outputs:
%   maxErr  - Maximum absolute residual across all checked equations/states.
%   errMat  - (T-1) x 8 matrix of individual equation residuals.

Q = path.Q; Kh = path.Kh; D = path.D; R = path.R;
N = path.N; C = path.C; phi = path.phi; prob = path.prob;

Tm1    = numel(Q) - 1;
errMat = nan(Tm1, 8);
muC    = bankpanic.utils.crraUtility(C, p.gamma);
muCrun = bankpanic.utils.crraUtility(p.c_run, p.gamma);

if nargin < 4 || isempty(varInit)
    for ii = 2:Tm1
        errMat(ii, 1) = -phi(ii) + (1 - prob(ii)) * (p.beta / p.theta) * (1 - p.sigma + p.sigma * p.theta * phi(ii + 1)) ...
            * (phi(ii) * (p.z_ss + Q(ii + 1)) / Q(ii) - (phi(ii) - 1) * R(ii));
        errMat(ii, 2) = -N(ii + 1) + p.sigma * N(ii) * (phi(ii) * (p.z_ss + Q(ii + 1)) / Q(ii) - (phi(ii) - 1) * R(ii)) + p.Wb;
        xp1 = (p.z_ss + Q(1)) * (1 - Kh(ii)) / ((phi(ii) - 1) * N(ii) * R(ii));
        errMat(ii, 3) = -prob(ii) + 1 - min(xp1, 1);
        errMat(ii, 4) = -1 + (1 - prob(ii)) * R(ii) * p.beta * (muC(ii + 1) / muC(ii)) ...
            + prob(ii) * p.beta * (muC(1) / muC(ii)) * R(ii) * xp1;
        errMat(ii, 5) = Kh(ii) * ((1 - prob(ii)) * p.beta * (muC(ii + 1) / muC(ii)) * (p.z_ss + Q(ii + 1)) / (Q(ii) + p.alpha * Kh(ii)) ...
            + prob(ii) * p.beta * (muC(1) / muC(ii)) * (p.z_ss + Q(1)) / (Q(ii) + p.alpha * Kh(ii)) - 1);
        errMat(ii, 6) = C(ii) + (1 - p.sigma) * (N(ii) - p.Wb) / p.sigma + (p.alpha / 2) * Kh(ii)^2 - p.z_ss - p.W;
        errMat(ii, 7) = phi(ii) - Q(ii) * (1 - Kh(ii)) / N(ii);
        errMat(ii, 8) = N(ii) + D(ii) - Q(ii) * (1 - Kh(ii));
    end
    errMat(1, 2) = N(2) - (1 + p.sigma) * p.Wb;
    errMat(1, 3) = prob(1);
    errMat(1, 5) = p.beta * (muC(2) / muC(1)) * (p.z_ss + Q(2)) / (Q(1) + p.alpha) - 1;
    errMat(1, 6) = C(1) + p.alpha / 2 - p.z_ss - p.W + p.Wb;
    errMat(2, 6) = -C(2) + p.z_ss + p.W + p.sigma * p.Wb - (p.alpha / 2) * Kh(2)^2;
    errMat(1, 8) = 1 - Kh(1);
else
    for ii = 2:Tm1
        errMat(ii, 1) = -phi(ii) + (1 - prob(ii)) * (p.beta / p.theta) * (1 - p.sigma + p.sigma * p.theta * phi(ii + 1)) ...
            * (phi(ii) * (p.z_ss + Q(ii + 1)) / Q(ii) - (phi(ii) - 1) * R(ii));
        errMat(ii, 2) = -N(ii) + max(p.sigma * ((1 - Kh(ii - 1)) * (p.z_ss + Q(ii)) - D(ii - 1) * R(ii - 1)), 0) + p.Wb;
        xp1 = (p.z_ss + q_run) * (1 - Kh(ii)) / ((phi(ii) - 1) * N(ii) * R(ii));
        errMat(ii, 3) = -prob(ii) + 1 - min(xp1, 1);
        errMat(ii, 4) = -1 + (1 - prob(ii)) * R(ii) * p.beta * (muC(ii + 1) / muC(ii)) ...
            + prob(ii) * p.beta * (muCrun / muC(ii)) * R(ii) * xp1;
        errMat(ii, 5) = Kh(ii) * ((1 - prob(ii)) * p.beta * (muC(ii + 1) / muC(ii)) * (p.z_ss + Q(ii + 1)) / (Q(ii) + p.alpha * Kh(ii)) ...
            + prob(ii) * p.beta * (muCrun / muC(ii)) * (p.z_ss + q_run) / (Q(ii) + p.alpha * Kh(ii)) - 1);
        errMat(ii, 6) = C(ii) + (1 - p.sigma) * (N(ii) - p.Wb) / p.sigma + (p.alpha / 2) * Kh(ii)^2 - p.z_ss - p.W;
        errMat(ii, 7) = phi(ii) - Q(ii) * (1 - Kh(ii)) / N(ii);
        errMat(ii, 8) = N(ii) + D(ii) - Q(ii) * (1 - Kh(ii));
    end
    errMat(1, 1) = D(1) - varInit(5);
    errMat(1, 2) = -N(1) + max(p.sigma * ((p.z_ss + Q(1)) * (1 - varInit(2)) - varInit(3) * varInit(4)), 0) + p.Wb * varInit(6);
    errMat(2, 2) = -N(2) + p.sigma * ((p.z_ss + Q(2)) * (1 - Kh(1)) - D(1) * R(1)) + p.Wb * (1 + p.sigma * (1 - varInit(6)));

    xp1 = (p.z_ss + q_run) * (1 - Kh(1)) / ((phi(1) - 1) * N(1) * R(1));
    errMat(1, 3) = -prob(1) + 1 - min(xp1, 1);
    errMat(1, 4) = -1 + (1 - prob(1)) * R(1) * p.beta * (muC(2) / muC(1)) ...
        + prob(1) * p.beta * (muCrun / muC(1)) * R(1) * xp1;
    errMat(1, 5) = Kh(1) * ((1 - prob(1)) * p.beta * (muC(2) / muC(1)) * (p.z_ss + Q(2)) / (Q(1) + p.alpha * Kh(1)) ...
        + prob(1) * p.beta * (muCrun / muC(1)) * (p.z_ss + q_run) / (Q(1) + p.alpha * Kh(1)) - 1);
    errMat(1, 6) = -C(1) - (1 - p.sigma) * max(N(1) - p.Wb, 0) / p.sigma + p.z_ss + p.W - (1 - varInit(6)) * p.Wb - (p.alpha / 2) * Kh(1)^2;
    errMat(2, 6) = -C(2) - (1 - p.sigma) * max(N(2) - p.Wb, 0) / p.sigma + p.z_ss + p.W + p.sigma * (1 - varInit(6)) * p.Wb - (p.alpha / 2) * Kh(2)^2;
    errMat(1, 7) = phi(1) - Q(1) * (1 - Kh(1)) / N(1);
    errMat(1, 8) = N(1) + D(1) - Q(1) * (1 - Kh(1));
end

maxErr = max(abs(errMat(:)), [], 'omitnan');
if maxErr > 3e-6
    error('bankpanic:gk_dynamic:AccuracyCheckFailed', ...
        'Equilibrium residual %.3e exceeded 3e-6.', maxErr);
end
end
