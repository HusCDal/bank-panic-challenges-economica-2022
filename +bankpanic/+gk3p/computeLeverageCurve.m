function curve = computeLeverageCurve(p, baseEq, kMax)
% COMPUTELEVERAGECURVE Evaluate period-1 leverage phi_1(k_1^h) for Figure 4.
%
% Purpose:
%   Computes the non-monotonic relationship between household capital k_1^h
%   and bank leverage phi_1 holding period-0 variables fixed at baseline
%   values (Section I, eq. 33-34 and Figure 4 of Christiano, Dalgic, and Li,
%   2022).
%
%   Note on exact replication: Preserves the legacy Qkh.m consumption
%   expression c1 = Z + y - alpha * kh.^2 (which omits the factor 1/2
%   present in eq. 31) so Figure 4 matches the published curve verbatim.
%
% Inputs:
%   p      - Parameter struct from bankpanic.gk3p.defaultParams().
%   baseEq - Baseline equilibrium struct from bankpanic.gk3p.solveBaseline().
%   kMax   - Optional upper cutoff for plotted k_1^h (default 0.55).
%
% Outputs:
%   curve  - Struct with fields kh, Q1, N1, phi1, phi1_scaled (all truncated
%            to kh < kMax).

if nargin < 3 || isempty(kMax), kMax = 0.55; end

khAll = 0.0001:0.001:1;
c1    = p.Z + p.y - baseEq.alpha .* (khAll .^ 2); % Exact legacy Qkh.m formula
mup1  = c1 .^ (-p.sigma);
mup2  = p.Z2 ^ (-p.sigma);

Q1   = p.beta * mup2 * p.Z2 ./ mup1 - baseEq.alpha .* khAll;
N1   = max((p.Z + Q1) .* (1 - baseEq.k0h) - baseEq.R0 * baseEq.d0, 0);
phi1 = Q1 .* (1 - khAll) ./ N1;
psi1 = (1 / baseEq.R1) * ((baseEq.Rk2 - baseEq.R1) * phi1 + baseEq.R1);

mask = khAll < kMax;
curve = struct( ...
    'kh',          khAll(mask), ...
    'Q1',          Q1(mask), ...
    'N1',          N1(mask), ...
    'phi1',        phi1(mask), ...
    'phi1_scaled', phi1(mask) ./ psi1(mask));
end
