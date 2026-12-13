function cont = solveContinuationEquilibria(p, baseEq)
% SOLVECONTINUATIONEQUILIBRIA Find all period-1 continuation equilibria in 3-period GK.
%
% Purpose:
%   Given period-0 baseline quantities (k_0^h, R_0, d_0), systematically
%   searches k_1^h in (0, 1] to locate the annihilation-run equilibrium
%   (k_1^h = 1) and all interior period-1 continuation equilibria (no-run
%   and partial-run) reported in Figure 6 of Christiano, Dalgic, and Li (2022).
%
% Inputs:
%   p      - Parameter struct from bankpanic.gk3p.defaultParams().
%   baseEq - Baseline equilibrium struct from bankpanic.gk3p.solveBaseline().
%
% Outputs:
%   cont   - Struct with fields:
%              run   - Annihilation-run struct (c1, c2, R1, Q1, x, N1, d1, R2k, k1h).
%              eq    - Struct of column vectors for interior equilibria (sorted by k1h:
%                      element 1 = no-run, element 2 = partial-run).
%              warn  - Logical flag indicating any rate-of-return bound violation.

K1h = [1e-8:1e-5:0.05, 0.050001:1e-4:1]';
if K1h(end) ~= 1
    K1h = [K1h; 1];
end

resFun = @(k) evalContinuationResidual(k, p.alpha, p.Z2, p.sigma, p.beta, ...
    baseEq.k0h, baseEq.R0, baseEq.d0, p.Z, p.y, p.theta, p.SDF);

errGrid = resFun(K1h);
bad = false;
II = find([0; abs(diff(sign(errGrid)))] ~= 0);

if numel(II) == 3
    if sign((errGrid(II(2) - 1) - errGrid(II(2) - 2)) * (errGrid(II(2) + 1) - errGrid(II(2)))) ~= 1
        bad = true;
    end
    if sign((errGrid(II(2) - 1) - errGrid(II(2) - 2)) * (errGrid(II(2)) - errGrid(II(2) - 1))) == 1
        nInt = 2;
    else
        nInt = 1;
    end
    if II(3) == numel(errGrid) && abs(errGrid(end)) > 1e-9
        bad = true;
    end
    if II(1) > 10
        if sign((errGrid(II(1) - 1) - errGrid(II(1) - 2)) * (errGrid(II(1) + 1) - errGrid(II(1)))) ~= 1 || ...
           sign((errGrid(II(1) - 1) - errGrid(II(1) - 2)) * (errGrid(II(1)) - errGrid(II(1) - 1))) ~= 1
            bad = true;
        end
    end
else
    bad = true;
    nInt = 1;
end

% Annihilation run at k1h = 1
[errRun, c1_r, c2_r, R1_r, Q1_r, x_r, N1_r, d1_r] = resFun(1);
if abs(errRun) > 1e-11
    bad = true;
end

c1x = nan(nInt, 1); c2x = nan(nInt, 1); R1x = nan(nInt, 1); Q1x = nan(nInt, 1);
xx  = nan(nInt, 1); N1x = nan(nInt, 1); d1x = nan(nInt, 1); k1hx = nan(nInt, 1);

fzOpts = optimset('Display', 'off', 'TolX', 1e-14);
if ~bad
    for ii = 1:nInt
        bracket = [K1h(II(ii) - 1), K1h(II(ii))];
        eb = resFun(bracket);
        if eb(1) * eb(2) > 0
            bad = true;
            continue;
        end
        [yy, fval] = fzero(resFun, bracket, fzOpts);
        if abs(fval) > 1e-9
            bad = true;
        else
            k1hx(ii) = yy;
            [eChk, c1x(ii), c2x(ii), R1x(ii), Q1x(ii), xx(ii), N1x(ii), d1x(ii)] = resFun(yy);
            if abs(eChk) > 1e-9
                bad = true;
            end
        end
    end
end

R2kx   = p.Z2 ./ Q1x;
R2k_r  = p.Z2 / Q1_r;
warn   = any(R2kx < R1x) || (R2k_r < R1_r) || ...
         any(R2kx > (1 + p.theta) * R1x) || (R2k_r > (1 + p.theta) * R1_r);

if bad || warn
    c1x = NaN; c2x = NaN; R1x = NaN; Q1x = NaN;
    xx = NaN; N1x = NaN; d1x = NaN; k1hx = NaN; R2kx = NaN;
end

cont = struct();
cont.run = struct('c1', c1_r, 'c2', c2_r, 'R1', R1_r, 'Q1', Q1_r, ...
    'x', x_r, 'N1', N1_r, 'd1', d1_r, 'R2k', R2k_r, 'k1h', 1);
cont.eq = struct('c1', c1x, 'c2', c2x, 'R1', R1x, 'Q1', Q1x, ...
    'x', xx, 'N1', N1x, 'd1', d1x, 'R2k', R2kx, 'k1h', k1hx);
cont.warn = warn || bad;
end

function [err, c1, c2, R1, Q1, x, N1, d1] = evalContinuationResidual( ...
    K1h, alpha, Z2, sigma, beta, k0hb, R0b, d0b, Z, y, theta, SDF)
[~, ~, ~, c1, m_u1, ~, ~, ~, ~, c2, m_u2, ~, ~, betahat2] = ...
    bankpanic.gk3p.utility(alpha, sigma, y, k0hb, K1h, Z, Z2, beta, SDF);
R1  = m_u1 ./ (beta * m_u2);
Q1  = beta * m_u2 * Z2 ./ m_u1 - alpha * K1h;
x   = (Z + Q1) .* (1 - k0hb) ./ (R0b * d0b);
N1  = max(R0b * d0b * (x - 1), 0);
d1  = ((1 / theta) ./ (1 - (betahat2 / theta) .* (Z2 ./ Q1 - R1)) - 1) .* N1;
err = Q1 .* (1 - K1h) - d1 - N1;
end
