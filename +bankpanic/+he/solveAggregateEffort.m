function agg = solveAggregateEffort(k1h, p)
% SOLVEAGGREGATEEFFORT Solve aggregate period-1 variables and effort given K_1^h.
%
% Purpose:
%   Given conjectured aggregate household capital K_1^h (equivalently
%   K_1^b = 1 - K_1^h), solves the aggregate banker incentive constraint for
%   effort e*(K_1^h) and computes market-clearing prices, net worth, deposits,
%   consumption, banker value, and self-financing outside option (Online
%   Appendix Section B, Step 1).
%
% Inputs:
%   k1h - Scalar aggregate household capital K_1^h in [0, 1].
%   p   - Parameter struct from bankpanic.he.defaultParams().
%
% Outputs:
%   agg - Struct with fields k1h, e1, Q1, R1, Rb, Rg, N1, d1, c1, c2, prob,
%         V1, ess, pss, Vss.

egrid = 0:0.01:p.ebar;
[erGrid, ~] = evalEffortResidual(egrid, k1h, p);

if ~any(erGrid < 0)
    e1 = 0;
elseif ~any(erGrid > 0)
    e1 = p.ebar;
else
    opts = optimoptions('fsolve', 'Algorithm', 'trust-region-dogleg', ...
        'StepTolerance', 1e-12, 'FunctionTolerance', 1e-12, ...
        'OptimalityTolerance', 1e-12, 'Display', 'off');
    [estar, val, flag] = fsolve(@(e) evalEffortResidual(e, k1h, p), 0.5, opts);
    if ~(abs(val) < 1e-10 || flag > 0)
        error('bankpanic:he:AggregateEffortFailed', ...
            'Failed to solve aggregate effort at k1h = %.6g.', k1h);
    end
    cands = estar;
    if erGrid(1) > 0,   cands = [0, cands]; end
    if erGrid(end) < 0, cands = [cands, p.ebar]; end
    [~, Vcand] = evalEffortResidual(cands, k1h, p);
    e1 = min(cands(Vcand == max(Vcand)));
end

k1b  = 1 - k1h;
k0b  = 1 - p.k0h;
c1   = p.Z1 * p.k0h + p.Z1hat * k0b + p.y - (p.alpha / 2) * k1h^2;
prob = min(p.abar + p.bbar * e1, 1);
c2   = p.Z2 * k1b * (prob * exp(p.g1) + (1 - prob) * exp(p.b1)) + p.Z2 * k1h;

mup1 = bankpanic.utils.crraUtility(c1, p.sigma);
mup2 = bankpanic.utils.crraUtility(c2, p.sigma);
R1   = 1 / (p.beta * mup2 / mup1);
Q1   = p.Z2 / R1 - p.alpha * k1h;
N1   = max((p.Z1hat + Q1) * k0b - p.L0, 0);
d1   = Q1 * k1b - N1;
Rg   = exp(p.g1) * p.Z2 / Q1;
Rb   = exp(p.b1) * p.Z2 / Q1;
V1   = (1 / R1) * ((prob * Rg + (1 - prob) * Rb) * (N1 + d1) - R1 * d1) - 0.5 * (N1 + d1) * e1^2;

ess = min((1 / R1) * p.bbar * (Rg - Rb), p.ebar);
pss = min(p.abar + p.bbar * ess, 1);
Vss = (1 / R1) * ((pss * Rg + (1 - pss) * Rb) * N1) - 0.5 * N1 * ess^2;

agg = struct('k1h', k1h, 'e1', e1, 'Q1', Q1, 'R1', R1, 'Rb', Rb, 'Rg', Rg, ...
    'N1', N1, 'd1', d1, 'c1', c1, 'c2', c2, 'prob', prob, 'V1', V1, ...
    'ess', ess, 'pss', pss, 'Vss', Vss);
end

function [er1, V] = evalEffortResidual(e1, k1h, p)
k1b  = 1 - k1h;
k0b  = 1 - p.k0h;
c1   = p.Z1 * p.k0h + p.Z1hat * k0b + p.y - (p.alpha / 2) * k1h^2;
prob = min(p.abar + p.bbar .* e1, 1);
c2   = p.Z2 * k1b .* (prob .* exp(p.g1) + (1 - prob) .* exp(p.b1)) + p.Z2 * k1h;

mup1 = bankpanic.utils.crraUtility(c1, p.sigma);
mup2 = bankpanic.utils.crraUtility(c2, p.sigma);
R1   = 1 ./ (p.beta .* mup2 ./ mup1);
Q1   = p.Z2 ./ R1 - p.alpha * k1h;
N1   = max((p.Z1hat + Q1) .* k0b - p.L0, 0);
d1   = Q1 .* k1b - N1;
Rg   = exp(p.g1) * p.Z2 ./ Q1;
Rb   = exp(p.b1) * p.Z2 ./ Q1;

er1 = e1 - (1 ./ R1) .* p.bbar .* (Rg - Rb + (Rb - R1 .* d1 ./ (N1 + d1)) ./ prob);
zeroN = (N1 == 0);
if any(zeroN)
    er1(zeroN) = e1(zeroN) - (1 ./ R1(zeroN)) .* p.bbar .* ...
        (Rg(zeroN) - Rb(zeroN) + (Rb(zeroN) - R1(zeroN)) ./ prob(zeroN));
end
V = (1 ./ R1) .* ((prob .* Rg + (1 - prob) .* Rb) .* (N1 + d1) - R1 .* d1) - 0.5 * (N1 + d1) .* (e1 .^ 2);
end
