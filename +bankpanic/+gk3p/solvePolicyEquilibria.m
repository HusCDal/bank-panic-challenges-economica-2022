function out = solvePolicyEquilibria(kgrid, p, baseEq, policy)
% SOLVEPOLICYEQUILIBRIA Sweep period-0 Euler error g(k_0^h) and locate equilibria.
%
% Purpose:
%   For a given macroprudential policy (leverage cap and/or household
%   capital tax), solves the period-1 Euler equation er_1(k_0^h, k_1^h) = 0
%   for k_1^h at each k_0^h in kgrid, records the normalized period-0 Euler
%   error g(k_0^h) = er_0(k_0^h, k_1^h*(k_0^h)), and polishes every zero
%   crossing to full precision via 2D fsolve (Figures 3, 5 and Table 2 of
%   Christiano, Dalgic, and Li, 2022).
%
% Inputs:
%   kgrid  - Row or column vector of period-0 household capital grid points.
%   p      - Parameter struct from bankpanic.gk3p.defaultParams().
%   baseEq - Baseline equilibrium struct from bankpanic.gk3p.solveBaseline().
%   policy - Policy struct (period0leverage, phi0_cap, dbar, eps).
%
% Outputs:
%   out    - Struct with fields:
%              kgrid      - 1 x N grid of k_0^h.
%              err0       - 1 x N period-0 Euler errors g(k_0^h).
%              k1h_star   - 1 x N solved k_1^h(k_0^h).
%              equilibria - Struct array of polished interior equilibria
%                           (sorted by k_0^h ascending: 1 = Good, 2 = Bad),
%                           each with solved quantities and incentive checks.
%              corner0    - Candidate boundary equilibrium at k_0^h = 0 with
%                           its incentive check.

kgrid = kgrid(:)';
nK    = numel(kgrid);
err0  = nan(1, nK);
k1hst = nan(1, nK);

k1Scan = [0, 1e-8, 0.01:0.01:0.99];
opts1D = optimoptions('fsolve', 'Display', 'off', ...
    'Algorithm', 'levenberg-marquardt', ...
    'FunctionTolerance', 1e-13, 'StepTolerance', 1e-13, ...
    'MaxIterations', 10000, 'MaxFunctionEvaluations', 10000);
opts2D = optimoptions('fsolve', 'Display', 'off', ...
    'FunctionTolerance', 1e-15, 'StepTolerance', 1e-15, 'OptimalityTolerance', 1e-15);

prevK1 = NaN;
for j = 1:nK
    k0h = kgrid(j);
    fun1D = @(k1) evalEr2(k0h, k1, p, baseEq, policy);

    % Try fast warm-start from previous k0h first; fall back to full k1Scan
    solved = false;
    if ~isnan(prevK1) && ~isnan(fun1D(prevK1))
        [k1Sol, fval] = fsolve(fun1D, prevK1, opts1D);
        if isreal(k1Sol) && k1Sol >= 0 && k1Sol < 1 && abs(fval) < 1e-10
            [erChk, solChk] = bankpanic.gk3p.solvePerturbed([k0h, k1Sol], p, baseEq, policy);
            if solChk.valid && abs(erChk(2)) < 1e-10
                k1hst(j) = k1Sol;
                err0(j)  = erChk(1);
                prevK1   = k1Sol;
                solved   = true;
            end
        end
    end

    if ~solved
        err1 = nan(size(k1Scan));
        indic = NaN;
        for i = 1:numel(k1Scan)
            [erTmp, solTmp] = bankpanic.gk3p.solvePerturbed([k0h, k1Scan(i)], p, baseEq, policy);
            if k1Scan(i) == 0
                indic = solTmp.mu_negative_at_k1heq0;
            end
            err1(i) = erTmp(2);
        end
        if all(isnan(err1))
            prevK1 = NaN;
            continue;
        end
        in1 = find(err1(1:end-1) .* err1(2:end) <= 0);
        if isempty(in1)
            prevK1 = NaN;
            continue;
        end
        if numel(in1) > 1 && in1(1) == 1 && indic == 1
            in1 = in1(2:end);
        elseif in1(1) == 1 && indic == 0
            k1hst(j) = 0;
            [er0Chk] = bankpanic.gk3p.solvePerturbed([k0h, 0], p, baseEq, policy);
            err0(j)  = er0Chk(1);
            prevK1   = 0;
            continue;
        elseif isscalar(in1) && in1(1) == 1 && indic == 1
            prevK1 = NaN;
            continue;
        end

        if numel(in1) > 1
            sing = false(size(in1));
            for ij = 1:numel(in1)
                idx = in1(ij);
                if idx > 1 && idx < numel(err1)
                    d11 = err1(idx + 1) - err1(idx);
                    d10 = err1(idx) - err1(idx - 1);
                    sing(ij) = (sign(d11) ~= sign(d10));
                end
            end
            in1 = in1(~sing);
        end
        if numel(in1) ~= 1
            prevK1 = NaN;
            continue;
        end

        k1Guess = 0.5 * (k1Scan(in1) + k1Scan(in1 + 1));
        [k1Sol, fval] = fsolve(fun1D, k1Guess, opts1D);
        if abs(fval) <= 1e-11
            [erChk] = bankpanic.gk3p.solvePerturbed([k0h, k1Sol], p, baseEq, policy);
            k1hst(j) = k1Sol;
            err0(j)  = erChk(1);
            prevK1   = k1Sol;
        else
            prevK1 = NaN;
        end
    end
end

% Check boundary candidate k0h = 0
corner0 = struct('sol', [], 'check', []);
if ~isnan(k1hst(1))
    [~, sol0] = bankpanic.gk3p.solvePerturbed([0, k1hst(1)], p, baseEq, policy);
    if sol0.valid
        corner0.sol   = sol0;
        corner0.check = bankpanic.gk3p.checkIncentives(p, sol0);
    end
end

% Polish all interior sign changes (or tangent minimum, e.g. tau=0.125) via 2D fsolve
crossIdx = find(err0(1:end-1) .* err0(2:end) < 0);
if isempty(crossIdx) && any(~isnan(err0))
    [~, minIdx] = min(abs(err0));
    if abs(err0(minIdx)) < 1e-2
        crossIdx = minIdx;
    end
end
equilibria = repmat(struct('sol', [], 'check', [], 'fval', []), 0, 1);
for i = 1:numel(crossIdx)
    guess = [kgrid(crossIdx(i)), k1hst(crossIdx(i))];
    [xStar, fval2D] = fsolve(@(v) bankpanic.gk3p.solvePerturbed(v, p, baseEq, policy), guess, opts2D);
    if max(abs(fval2D)) < 1e-6
        [~, solStar] = bankpanic.gk3p.solvePerturbed(xStar, p, baseEq, policy);
        chkStar = bankpanic.gk3p.checkIncentives(p, solStar);
        equilibria(end + 1, 1) = struct('sol', solStar, 'check', chkStar, 'fval', fval2D); %#ok<AGROW>
    end
end

% Sort equilibria by k0h ascending (1 = Good / low k0h, 2 = Bad / high k0h)
if numel(equilibria) > 1
    k0s = arrayfun(@(e) e.sol.k0h, equilibria);
    [~, ord] = sort(k0s);
    equilibria = equilibria(ord);
end

out = struct('kgrid', kgrid, 'err0', err0, 'k1h_star', k1hst, ...
    'equilibria', equilibria, 'corner0', corner0);
end

function e2 = evalEr2(k0h, k1h, p, baseEq, policy)
er = bankpanic.gk3p.solvePerturbed([k0h, k1h], p, baseEq, policy);
e2 = er(2);
end
