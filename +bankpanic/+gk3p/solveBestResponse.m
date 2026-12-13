function br = solveBestResponse(DD1, p, baseEq)
% SOLVEBESTRESPONSE Compute individual banker deposit best response d_1(D_1).
%
% Purpose:
%   Evaluates the period-1 continuation equilibrium and individual banker
%   optimal deposit response d_1(D_1) across a vector of conjectured aggregate
%   deposits DD1 (Section I, eq. 35 and Figure 6 of Christiano, Dalgic, and
%   Li, 2022). Exploits the fact that market-clearing prices and net worth
%   as a function of k_1^h are independent of D_1, precomputing the grid once
%   outside the loop for a ~30x speedup with exact numerical equivalence.
%
% Inputs:
%   DD1    - Column vector (or scalar) of aggregate deposit levels D_1 >= 0.
%   p      - Parameter struct from bankpanic.gk3p.defaultParams().
%   baseEq - Baseline equilibrium struct from bankpanic.gk3p.solveBaseline().
%
% Outputs:
%   br     - Struct with column vectors of length numel(DD1):
%            D1, d1, c1, c2, R1, Q1, x, N1, k1h, k1b, phi1, Rk2.

DD1 = DD1(:);
nD  = numel(DD1);

% Precompute D1-independent quantities once on the fine k1h grid
k1hGrid = (1e-6:1e-4:1)';
if k1hGrid(end) ~= 1
    k1hGrid = [k1hGrid; 1];
end

[~, ~, ~, R1g, Q1g, ~, N1g] = evalBestResponseAt(k1hGrid, 0, ...
    p.alpha, p.Z, p.y, p.Z2, p.sigma, p.beta, p.theta, baseEq.R0, baseEq.d0, baseEq.k0h, p.SDF);

Rk2g = p.Z2 ./ Q1g;
adm  = (Rk2g < (1 + p.theta) * R1g) & (Rk2g > p.theta * R1g);

kAdm = k1hGrid(adm);
lhsAdm = Q1g(adm) .* (1 - kAdm) - N1g(adm); % err(k, D1) = lhsAdm(k) - D1

d1x  = nan(nD, 1); c1x  = nan(nD, 1); c2x  = nan(nD, 1);
R1x  = nan(nD, 1); Q1x  = nan(nD, 1); xx   = nan(nD, 1);
N1x  = nan(nD, 1); k1hx = nan(nD, 1); k1bx = nan(nD, 1);

fzOpts = optimset('Display', 'off', 'TolX', 1e-16);

for ii = 1:nD
    D1 = DD1(ii);
    errAdm = lhsAdm - D1;
    II = find([0; abs(diff(sign(errAdm)))] ~= 0);

    if isempty(II)
        error('bankpanic:gk3p:BestResponseFailed', ...
            'Failed to bracket best response at D1 = %.6g.', D1);
    end

    if isscalar(II) && II == numel(errAdm) && abs(errAdm(II)) < 1e-13
        kStar = kAdm(end);
    else
        rootFun = @(k) evalBestResponseAt(k, D1, p.alpha, p.Z, p.y, p.Z2, ...
            p.sigma, p.beta, p.theta, baseEq.R0, baseEq.d0, baseEq.k0h, p.SDF);
        [kStar, fval] = fzero(rootFun, [kAdm(II(1) - 1), kAdm(II(1))], fzOpts);
        if abs(fval) >= 1e-11
            continue;
        end
    end

    [eChk, c1x(ii), c2x(ii), R1x(ii), Q1x(ii), xx(ii), N1x(ii), d1x(ii), k1bx(ii)] = ...
        evalBestResponseAt(kStar, D1, p.alpha, p.Z, p.y, p.Z2, ...
        p.sigma, p.beta, p.theta, baseEq.R0, baseEq.d0, baseEq.k0h, p.SDF);
    if abs(eChk) > 1e-11
        error('bankpanic:gk3p:BestResponseResidual', ...
            'Best response residual %.3e exceeds tolerance at D1 = %.6g.', eChk, D1);
    end
    k1hx(ii) = kStar;
end

br = struct();
br.D1   = DD1;
br.d1   = d1x;
br.c1   = c1x;
br.c2   = c2x;
br.R1   = R1x;
br.Q1   = Q1x;
br.x    = xx;
br.N1   = N1x;
br.k1h  = k1hx;
br.k1b  = k1bx;
br.phi1 = (N1x + d1x) ./ N1x;
br.Rk2  = p.Z2 ./ Q1x;
end

function [err, c1, c2, R1, Q1, x, N1, d1, k1b] = evalBestResponseAt( ...
    k1h, D1, alpha, Z, y, Z2, sigma, beta, theta, R0b, d0b, k0hb, SDF)
c1 = Z + y - (alpha / 2) .* (k1h .^ 2);
c2 = Z2 * ones(size(k1h));
m_u1 = bankpanic.utils.crraUtility(c1, sigma);
m_u2 = bankpanic.utils.crraUtility(Z2, sigma);
if SDF == 1
    betahat = beta * m_u2 ./ m_u1;
else
    betahat = beta;
end
R1  = m_u1 ./ (beta * m_u2);
Q1  = beta * m_u2 * Z2 ./ m_u1 - alpha .* k1h;
x   = (Z + Q1) .* (1 - k0hb) ./ (R0b * d0b);
N1  = max(R0b * d0b * (x - 1), 0);
err = Q1 .* (1 - k1h) - D1 - N1;
d1  = ((betahat / theta) .* R1 ./ (1 - (betahat / theta) .* (Z2 ./ Q1 - R1)) - 1) .* N1;
k1b = (d1 + N1) ./ Q1;
end
