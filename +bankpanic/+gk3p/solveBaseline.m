function eq = solveBaseline(p, opts)
% SOLVEBASELINE Solve the baseline 3-period GK competitive equilibrium.
%
% Purpose:
%   Computes the competitive equilibrium of the 3-period running-away model
%   (Section I, Definition 1 of Christiano, Dalgic, and Li, 2022). Supports
%   both standard mode (swch=1: exogenous theta, alpha; endogenous x, P)
%   and calibration mode (swch=0: exogenous P, c1*/c1; endogenous theta, alpha).
%
% Inputs:
%   p    - Parameter struct from bankpanic.gk3p.defaultParams().
%   opts - Optional struct with fields:
%            swch     (default 1: standard; 0: calibration mode)
%            calib    (default 0: enforce inequality checks; 1: skip for penalty opt)
%            constr   (default 1: interior logit transform on k0h, k1h)
%            P_exo    (required if swch==0: target run probability P)
%            C1sC1_exo(required if swch==0: target c1*/c1 ratio)
%            kh_guess (optional 2x1 logit guess for [k0h; k1h])
%            verbose  (default false)
%
% Outputs:
%   eq   - Struct containing all baseline equilibrium variables, welfare,
%          risk premium, consumption volatility, and validity flag.

if nargin < 2 || isempty(opts), opts = struct(); end
swch    = getOpt(opts, 'swch', 1);
calib   = getOpt(opts, 'calib', 0);
constr  = getOpt(opts, 'constr', 1);
verbose = getOpt(opts, 'verbose', false);

if swch == 1
    P_arg       = p.theta;
    C1sC1_arg   = p.alpha;
    if isfield(opts, 'kh_guess') && ~isempty(opts.kh_guess)
        kh = opts.kh_guess;
    else
        kh = [log(p.k0h_init / (1 - p.k0h_init)); log(p.k1h_init / (1 - p.k1h_init))];
    end
else
    P_arg     = opts.P_exo;
    C1sC1_arg = opts.C1sC1_exo;
    if isfield(opts, 'kh_guess') && ~isempty(opts.kh_guess)
        kh = opts.kh_guess;
    else
        kh = [-log(1 / 0.051 - 1); -log(1 / 0.051 - 1)];
    end
end

if constr == 1
    kh = kh(1:2);
end

evalFun = @(v) evalModelResiduals(v, p.Z, p.Z2, p.beta, p.theta0, p.kh_m1, p.Rd_m1, ...
    p.sigma, p.y, P_arg, C1sC1_arg, constr, p.SDF, swch);

[err, res] = evalFun(kh);

if max(abs(err)) > 5e-10
    fsolveOpts = optimoptions('fsolve', 'Display', 'off', ...
        'Algorithm', 'levenberg-marquardt', ...
        'FunctionTolerance', 1e-16, 'StepTolerance', 1e-16, ...
        'MaxIterations', 20000, 'MaxFunctionEvaluations', 20000);
    if swch == 1
        fsolveOpts.MaxIterations = 200000;
        fsolveOpts.MaxFunctionEvaluations = 200000;
    end
    [X, fval, exitflag] = fsolve(evalFun, kh, fsolveOpts);

    % Base-MATLAB multi-start lsqnonlin fallback (replaces Global Optimization MultiStart)
    if swch == 1 && max(abs(fval)) > 5e-10
        lsqOpts = optimoptions('lsqnonlin', 'Display', 'off', ...
            'Algorithm', 'levenberg-marquardt', ...
            'FunctionTolerance', 1e-16, 'StepTolerance', 1e-16, ...
            'MaxIterations', 20000, 'MaxFunctionEvaluations', 20000);
        bestNorm = norm(fval);
        bestX = X;
        rngState = rng(0, 'twister');
        cleaner = onCleanup(@() rng(rngState));
        starts = [kh(:)'; -10 + 20 * rand(10, numel(kh))];
        for s = 1:size(starts, 1)
            [xs, ~, rfs] = lsqnonlin(evalFun, starts(s, :)', [-10; -10], [10; 10], lsqOpts);
            if norm(rfs) < bestNorm
                bestNorm = norm(rfs);
                bestX = xs;
            end
            if bestNorm < 1e-11, break; end
        end
        [X, fval, exitflag] = fsolve(evalFun, bestX, fsolveOpts);
    end

    if max(abs(fval)) < 5e-10 || exitflag == 1
        kh = X;
        [~, res] = evalFun(kh);
        if swch == 1
            if abs(res.alpha - C1sC1_arg) > 1e-11 || abs(res.theta - P_arg) > 1e-11
                error('bankpanic:gk3p:FixedPointError', ...
                    'Fixed point property failed in solveBaseline.');
            end
        end
    else
        eq = makeInvalidEq();
        return;
    end
end

if constr == 1
    k0h = 1 / (1 + exp(-kh(1)));
    k1h = 1 / (1 + exp(-kh(2)));
    mu = 0; nu = 0;
else
    k0h = kh(1); k1h = kh(2);
    mu = kh(3)^2; nu = kh(4)^2;
end

alpha = res.alpha;
theta = res.theta;
x     = res.x;
P     = 1 - x;

[c0, m_u0, u0, c1, m_u1, u1, c1_st, m_u1_st, u1_st, c2, m_u2, u2, betahat1, betahat2] = ...
    bankpanic.gk3p.utility(alpha, p.sigma, p.y, k0h, k1h, p.Z, p.Z2, p.beta, p.SDF);

R1_st  = m_u1_st / (p.beta * m_u2);
Rk1_st = (p.Z + res.Q_st) / res.Q0;
Rk2_st = p.Z2 / res.Q_st;

psi1 = betahat2 * ((res.Rk2 - res.R1) * res.phi1 + res.R1);
bb0  = betahat1 * (1 - P) * psi1 * (res.Rk1 - res.R0) / p.theta0 - 1;
psi0 = betahat1 * (1 - P) * psi1 * ((res.Rk1 - res.R0) * res.phi0 + res.R0);

bad = false;
if abs(res.N1 / res.N0 - res.Rk1 * res.phi0 + res.R0 * (res.phi0 - 1)) > 1e-11
    bad = true;
end
Eul0 = (1 - mu) * m_u0 - p.beta * (1 - P) * m_u1 * ((p.Z + res.Q1) / (res.Q0 + alpha * k0h)) ...
    - p.beta * P * m_u1_st * ((p.Z + res.Q_st) / (res.Q0 + alpha * k0h));
Eul1 = (1 - nu) * m_u1 - p.beta * m_u2 * p.Z2 / (res.Q1 + alpha * k1h);
Eul_st = m_u1_st - p.beta * m_u2 * p.Z2 / (res.Q_st + alpha);
if abs(Eul0) > 1e-8 || abs(Eul1) > 1e-8 || abs(Eul_st) > 1e-11 || res.Q_st < 0
    bad = true;
end

if calib == 0
    if (res.Rk1 < res.R0) || (res.Rk2 < res.R1) || (bb0 > 0) || ...
            (res.Rk2 > (1 + theta) * res.R1) || (Rk2_st > (1 + theta) * R1_st) || ...
            (res.Q_st < alpha / theta)
        bad = true;
    end
end

if bad
    eq = makeInvalidEq();
    return;
end

R_free      = m_u0 / (p.beta * (1 - P) * m_u1 + p.beta * P * m_u1_st);
riskPremium = 100 * (res.R0 - R_free);
Welfare     = u0 + p.beta * (1 - P) * (u1 + p.beta * u2) + p.beta * P * (u1_st + p.beta * u2);
sigmaC      = 100 * sqrt(P * (1 - P)) * log(c1 / c1_st);

eq = struct();
eq.valid       = true;
eq.alpha       = alpha;
eq.theta       = theta;
eq.theta0      = p.theta0;
eq.x           = x;
eq.P           = P;
eq.k0h         = k0h;
eq.k1h         = k1h;
eq.k0b         = 1 - k0h;
eq.k1b         = 1 - k1h;
eq.c0          = c0;
eq.c1          = c1;
eq.c1_st       = c1_st;
eq.c2          = c2;
eq.Q0          = res.Q0;
eq.Q1          = res.Q1;
eq.Q_st        = res.Q_st;
eq.d0          = res.d0;
eq.d1          = res.d1;
eq.N0          = res.N0;
eq.N1          = res.N1;
eq.phi0        = res.phi0;
eq.phi1        = res.phi1;
eq.psi0        = psi0;
eq.psi1        = psi1;
eq.R0          = res.R0;
eq.R1          = res.R1;
eq.R1_st       = R1_st;
eq.Rk1         = res.Rk1;
eq.Rk1_st      = Rk1_st;
eq.Rk2         = res.Rk2;
eq.Rk2_st      = Rk2_st;
eq.R_free      = R_free;
eq.riskPremium = riskPremium;
eq.sigmaC      = sigmaC;
eq.Welfare     = Welfare;
eq.mu          = mu;
eq.nu          = nu;
eq.bb0         = bb0;
eq.maxEulerErr = max(abs([Eul0, Eul1, Eul_st]));

if verbose
    fprintf('GK 3-period baseline solved: phi0=%.4f, phi1=%.4f, P=%.4f, Welfare=%.4f\n', ...
        eq.phi0, eq.phi1, eq.P, eq.Welfare);
end
end

%% Local helpers
function [err, res] = evalModelResiduals(kh, Z, Z2, beta, theta0, kh_m1, Rd_m1, ...
    sigma, y, P_in, C1sC1_in, constr, SDF, swch)

ia = 2 + 2 * (constr ~= 1);
if constr == 1
    k0h = 1 / (1 + exp(-kh(1)));
    k1h = 1 / (1 + exp(-kh(2)));
    mu = 0; nu = 0;
else
    k0h = kh(1); k1h = kh(2);
    mu = kh(3)^2; nu = kh(4)^2;
end
k0b = 1 - k0h;
k1b = 1 - k1h;

if swch == 1
    alpha = C1sC1_in;
else
    alpha = 2 * (Z + y) * (C1sC1_in - 1) / (k1h^2 * C1sC1_in - 1);
end

[c0, mup0, ~, c1, mup1, ~, c1_st, mup1_st, ~, c2, mup2, ~, betahat1, betahat2] = ...
    bankpanic.gk3p.utility(alpha, sigma, y, k0h, k1h, Z, Z2, beta, SDF);

Q_st = beta * mup2 * Z2 / mup1_st - alpha;
R1   = mup1 / (beta * mup2);
Q1   = beta * mup2 / ((1 - nu) * mup1) * Z2 - alpha * k1h;

if swch == 1
    theta_target = P_in;
    xGrid = (1e-6:1e-4:1)';
    fGrid = helpFindBase(xGrid, mup0, mup1, beta, mup1_st, Z, Z2, Q_st, Q1, ...
        kh_m1, k0b, k1b, Rd_m1, R1, mu, alpha, betahat2) - theta_target;
    II = find([0; diff(sign(fGrid))] ~= 0);
    if isempty(II)
        err = -ones(ia, 1) * max(fGrid) * 1e16;
        res = struct('alpha', NaN, 'theta', NaN, 'x', NaN, 'Q_st', NaN, 'Q0', NaN, 'Q1', NaN, ...
            'd0', NaN, 'd1', NaN, 'N0', NaN, 'N1', NaN, 'phi0', NaN, 'phi1', NaN, ...
            'R0', NaN, 'R1', NaN, 'Rk1', NaN, 'Rk2', NaN);
        return;
    end
    nR = numel(II);
    xx = zeros(nR, 1);
    rootFun = @(xv) helpFindBase(xv, mup0, mup1, beta, mup1_st, Z, Z2, Q_st, Q1, ...
        kh_m1, k0b, k1b, Rd_m1, R1, mu, alpha, betahat2) - theta_target;
    fzOpts = optimset('Display', 'off');
    for ii = 1:nR
        [xx(ii), fval] = fzero(rootFun, [xGrid(II(ii) - 1), xGrid(II(ii))], fzOpts);
        if abs(fval) > 2e-11
            error('bankpanic:gk3p:FzeroFailed', 'Failed to solve for x in solveBaseline.');
        end
    end
    pick = 2;
    if nR == 1, pick = 1; end
    x = xx(pick);
    [theta, P, R0, d0, Q0, N0, phi0, Rk1, Rk2, N1, phi1] = helpFindBase( ...
        x, mup0, mup1, beta, mup1_st, Z, Z2, Q_st, Q1, kh_m1, k0b, k1b, Rd_m1, R1, mu, alpha, betahat2);
else
    x = 1 - P_in;
    [theta, P, R0, d0, Q0, N0, phi0, Rk1, Rk2, N1, phi1] = helpFindBase( ...
        x, mup0, mup1, beta, mup1_st, Z, Z2, Q_st, Q1, kh_m1, k0b, k1b, Rd_m1, R1, mu, alpha, betahat2);
end

d1 = Q1 * k1b - N1;

err = zeros(ia, 1);
err(1) = phi0 - (betahat1 / theta0) * (1 - P) * (theta * phi1) * ((Rk1 - R0) * phi0 + R0);
err(2) = Q0 * k0b - d0 - N0;
if constr ~= 1
    err(3) = mu * k0h;
    err(4) = nu * k1h;
end

res = struct('alpha', alpha, 'theta', theta, 'x', x, 'c0', c0, 'c1', c1, ...
    'c1_st', c1_st, 'c2', c2, 'Q_st', Q_st, 'Q0', Q0, 'Q1', Q1, ...
    'd0', d0, 'd1', d1, 'N0', N0, 'N1', N1, 'phi0', phi0, 'phi1', phi1, ...
    'R0', R0, 'R1', R1, 'Rk1', Rk1, 'Rk2', Rk2);
end

function [theta, P, R0, d0, Q0, N0, phi0, Rk1, Rk2, N1, phi1] = helpFindBase( ...
    x, mup0, mup1, beta, mup1_st, Z, Z2, Q_st, Q1, kh_m1, k0b, k1b, Rd_m1, R1, mu, alpha, betahat2)
P    = 1 - x;
k0h  = 1 - k0b;
R0   = mup0 ./ (beta * (1 - P) * mup1 + beta * P * mup1_st .* x);
d0   = (Z + Q_st) * k0b ./ (R0 .* x);
Q0   = (beta * (1 - P) * mup1 * (Z + Q1) + beta * P * mup1_st * (Z + Q_st) ...
       - alpha * k0h * (1 - mu) * mup0) ./ ((1 - mu) * mup0);
N0   = (Z + Q0) * (1 - kh_m1) - Rd_m1;
phi0 = Q0 * k0b ./ N0;
Rk1  = (Z + Q1) ./ Q0;
Rk2  = Z2 / Q1;
N1   = (Rk1 .* phi0 - R0 .* (phi0 - 1)) .* N0;
phi1 = Q1 * k1b ./ N1;
theta = (betahat2 ./ phi1) .* ((Rk2 - R1) .* phi1 + R1);
end

function eq = makeInvalidEq()
fields = {'alpha','theta','theta0','x','P','k0h','k1h','k0b','k1b', ...
    'c0','c1','c1_st','c2','Q0','Q1','Q_st','d0','d1','N0','N1', ...
    'phi0','phi1','psi0','psi1','R0','R1','R1_st','Rk1','Rk1_st', ...
    'Rk2','Rk2_st','R_free','riskPremium','sigmaC','Welfare','mu','nu','bb0','maxEulerErr'};
eq = struct('valid', false);
for k = 1:numel(fields)
    eq.(fields{k}) = NaN;
end
end

function v = getOpt(s, field, defaultVal)
if isfield(s, field)
    v = s.(field);
else
    v = defaultVal;
end
end
