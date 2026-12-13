function [er, sol] = solvePerturbed(kh, p, baseEq, policy)
% SOLVEPERTURBED Evaluate period-0/1 Euler residuals under leverage cap and/or tax.
%
% Purpose:
%   Given candidate household capital holdings kh = [k_0^h, k_1^h], solves
%   for the recovery rate X and all endogenous prices/quantities of the
%   3-period GK model under a period-0 leverage cap (phi_0 <= phi0_cap)
%   and/or household capital tax tau*(k_0^h - kbar) (Section I, eq. 32 and
%   Figures 3 & 5 of Christiano, Dalgic, and Li, 2022). Uses an exact
%   closed-form solution for X when period0leverage == 1 and eps(1) == 0,
%   with a general grid+fzero solver otherwise.
%
% Inputs:
%   kh     - 2-element vector [k0h, k1h].
%   p      - Parameter struct from bankpanic.gk3p.defaultParams().
%   baseEq - Baseline equilibrium struct from bankpanic.gk3p.solveBaseline().
%   policy - Struct with fields:
%              period0leverage - 1 for binding leverage cap, 0 otherwise.
%              phi0_cap        - Period-0 leverage cap (e.g., 0.98 * baseEq.phi0).
%              dbar            - Reference threshold (d0b for cap, kbar for tax).
%              eps             - 1x2 tax vector [deposit_tax, capital_tax].
%
% Outputs:
%   er     - 2x1 vector [er0; er1] of period-0 (normalized) and period-1
%            household capital Euler equation residuals.
%   sol    - Struct containing all solved quantities, welfare, delta_percent,
%            and mu_negative_at_k1heq0 flag.

k0h = kh(1);
k1h = kh(2);
k0b = 1 - k0h;
k1b = 1 - k1h;

[~, mup0, u0, ~, mup1, u1, ~, mup1_st, u1_st, ~, mup2, u2] = ...
    bankpanic.gk3p.utility(p.alpha, p.sigma, p.y, k0h, k1h, p.Z, p.Z2, p.beta, p.SDF);

Q_st = p.beta * mup2 * p.Z2 / mup1_st - p.alpha;

phi0b = policy.phi0_cap;
p0lev = policy.period0leverage;
dbar  = policy.dbar;
eps   = policy.eps;

innerFun = @(X) evalInner(X, p.beta, p.theta, mup0, mup1, mup1_st, mup2, ...
    Q_st, p.Z, p.Z2, p.kh_m1, p.Rd_m1, k0h, k1h, phi0b, p0lev, dbar, eps, p.theta0);

yy = NaN;
if p0lev == 1 && eps(1) == 0
    % Exact closed-form solution for X when phi0b*N0 - Q0*(1-k0h) = 0
    A = phi0b * (1 - p.kh_m1) - k0b;
    B = phi0b * (p.Z * (1 - p.kh_m1) - p.Rd_m1);
    if abs(A) > 0 && k0b > 0
        Q0_s = -B / A;
        N0_s = (p.Z + Q0_s) * (1 - p.kh_m1) - p.Rd_m1;
        d0_s = Q0_s * (k0b - (1 - p.kh_m1)) - (p.Z * (1 - p.kh_m1) - p.Rd_m1);
        if Q0_s > 0 && N0_s > 0 && d0_s > 0 && (p.Z + Q_st) > 0
            denomScale = p.beta * (p.Z + Q_st) * k0b;
            X1 = 1 - (d0_s * mup0 / denomScale - mup1) / mup1_st;
            X2 = denomScale * mup1 / (mup0 * d0_s);
            if X1 > 1e-5 && X1 <= 1
                yy = X1;
            elseif X2 > 1 && X2 < 2.5
                yy = X2;
            end
        end
    end
else
    % General bracket + fzero solver (preserves full legacy generality)
    Xgrid = (1e-5:1e-4:2.5)';
    [eG, ~, ~, ~, ~, ~, ~, Q0g, Q1g, N0g, N1g] = innerFun(Xgrid);
    LL = find(Q0g > 0 & Q1g > 0 & N1g > 0 & N0g > 0);
    eG = eG(LL);
    Xg = Xgrid(LL);
    JJ = find(eG == 0, 1);
    if ~isempty(JJ)
        yy = Xg(JJ);
    elseif numel(Xg) > 1
        II = find([0; abs(diff(sign(eG)))] == 2);
        II = II(II < numel(eG));
        if numel(II) > 1
            keep = false(size(II));
            for ij = 1:numel(II)
                d11 = eG(II(ij) + 1) - eG(II(ij));
                d10 = eG(II(ij)) - eG(II(ij) - 1);
                keep(ij) = (sign(d11) == sign(d10));
            end
            II = II(keep);
        elseif numel(II) == 1
            if II <= 2 || sign(eG(II + 1) - eG(II)) ~= sign(eG(II - 1) - eG(II - 2))
                II = [];
            end
        end
        if numel(II) == 1
            [cand, fval, flag] = fzero(innerFun, [Xg(II - 1), Xg(II)], ...
                optimset('Display', 'off'));
            if abs(fval) <= 1e-11 || flag == 1
                yy = cand;
            end
        end
    end
end

if isnan(yy)
    er  = nan(2, 1);
    sol = makeNanSol(k0h, k1h);
    return;
end

[errX, R1, R0, Rk1, Rk2, d0, d1, Q0, Q1, N0, N1, P, phi0, phi1] = innerFun(yy);
if ~(Q0 > 0 && Q1 > 0 && N0 > 0 && N1 > 0 && abs(errX) < 1e-9)
    er  = nan(2, 1);
    sol = makeNanSol(k0h, k1h);
    return;
end

er = zeros(2, 1);
er(1) = (mup0 - (1 - P) * p.beta * mup1 * (p.Z + Q1) / (Q0 + p.alpha * k0h + eps(2) * (k0h - dbar)) ...
              - P * p.beta * mup1_st * (p.Z + Q_st) / (Q0 + p.alpha * k0h + eps(2) * (k0h - dbar))) / mup0;
er(2) = mup1 - p.beta * mup2 * p.Z2 / (Q1 + p.alpha * k1h);

muNeg = (k1h == 0) && (er(2) < 0);

Welfare = u0 + p.beta * (1 - P) * (u1 + p.beta * u2) + p.beta * P * (u1_st + p.beta * u2);
D_wel   = Welfare - baseEq.Welfare;
delta_percent = 100 * ((((1 - p.sigma) * D_wel + baseEq.c0^(1 - p.sigma))^(1 / (1 - p.sigma))) / baseEq.c0 - 1);

if nargout > 1
    k0hat = max(0, ((1 - P) * p.beta * mup1 * (p.Z + Q1) + P * p.beta * mup1_st * (p.Z + Q_st) - mup0 * Q0) / (mup0 * p.alpha));
    d0hat = (p.Z + Q_st) * (1 - k0hat) / (R0 * yy);
    sol = struct( ...
        'valid', true, 'er', er, 'k0h', k0h, 'k1h', k1h, 'k0b', k0b, 'k1b', k1b, ...
        'R0', R0, 'R1', R1, 'Rk1', Rk1, 'Rk2', Rk2, 'd0', d0, 'd1', d1, ...
        'Q0', Q0, 'Q1', Q1, 'Q_st', Q_st, 'N0', N0, 'N1', N1, 'P', P, 'x', yy, ...
        'phi0', Q0 * k0b / N0, 'phi1', Q1 * k1b / N1, 'phi0_unconstrained', phi0, 'phi1_ic', phi1, ...
        'Welfare', Welfare, 'delta_percent', delta_percent, ...
        'mu_negative_at_k1heq0', muNeg, 'k0hat', k0hat, 'd0hat', d0hat);
end
end

function [err, R1, R0, Rk1, Rk2, d0, d1, Q0, Q1, N0, N1, P, phi0, phi1] = evalInner( ...
    X, beta, theta, mup0, mup1, mup1_st, mup2, Q_st, Z, Z2, kh_m1, Rd_m1, ...
    k0h, k1h, phi0b, period0leverage, dbar, eps, theta0)

P   = 1 - min(X, 1);
R1  = mup1 / (beta * mup2);
R0  = mup0 ./ (beta * (1 - P) * mup1 + beta * P * mup1_st .* X);
d0  = (Z + Q_st) * (1 - k0h) ./ (R0 .* X);

Q1  = (Z * (1 - k0h) + Z2 * (1 - k1h) ./ R1 - R0 .* d0) ./ ((1 + theta) .* (1 - k1h) - (1 - k0h));
Rk2 = Z2 ./ Q1;
N1  = max((Z + Q1) .* (1 - k0h) - R0 .* d0, 0);
d1  = Q1 .* (1 - k1h) - N1;
phi1 = (1 + theta - Z2 ./ (Q1 .* R1)) .^ (-1);

Q0  = (Z * (1 - kh_m1) - Rd_m1 + d0 .* (1 - eps(1) * (d0 - dbar))) ./ ((1 - k0h) - (1 - kh_m1));
N0  = max((Z + Q0) * (1 - kh_m1) - Rd_m1, 0);
Rk1 = (Z + Q1) ./ Q0;

coef = (beta / theta0) * (mup1 ./ mup0) .* (1 - P) .* (theta * phi1);
phi0 = coef .* R0 ./ (1 - coef .* (Rk1 - R0));

if period0leverage == 0
    err = phi0 .* N0 - Q0 * (1 - k0h);
else
    err = phi0b .* N0 - Q0 * (1 - k0h);
end
end

function sol = makeNanSol(k0h, k1h)
sol = struct( ...
    'valid', false, 'er', nan(2, 1), 'k0h', k0h, 'k1h', k1h, 'k0b', 1 - k0h, 'k1b', 1 - k1h, ...
    'R0', NaN, 'R1', NaN, 'Rk1', NaN, 'Rk2', NaN, 'd0', NaN, 'd1', NaN, ...
    'Q0', NaN, 'Q1', NaN, 'Q_st', NaN, 'N0', NaN, 'N1', NaN, 'P', NaN, 'x', NaN, ...
    'phi0', NaN, 'phi1', NaN, 'phi0_unconstrained', NaN, 'phi1_ic', NaN, ...
    'Welfare', NaN, 'delta_percent', NaN, 'mu_negative_at_k1heq0', NaN, ...
    'k0hat', NaN, 'd0hat', NaN);
end
