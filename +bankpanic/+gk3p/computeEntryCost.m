function ec = computeEntryCost(p, baseEq)
% COMPUTEENTRYCOST Compute implied entry leverage and entry cost in 3-period GK.
%
% Purpose:
%   Reproduces the Section I calculations (pp. S202, S213-S214, S221 of
%   Christiano, Dalgic, and Li, 2022) quantifying the leverage and return
%   per dollar of net worth for a banker entering during an annihilation run,
%   as well as the period-0 value of hoarding net worth when Assumption 1
%   is dropped.
%
% Inputs:
%   p      - Parameter struct from bankpanic.gk3p.defaultParams().
%   baseEq - Baseline equilibrium struct from bankpanic.gk3p.solveBaseline().
%
% Outputs:
%   ec     - Struct with fields phi1_star (756), psi1_star_exact (~375),
%            psi1_star_rounded_theta (~378), psi1_star_assumption1 (~1.5),
%            psi0_no_assumption1 (~32), and assets_at_0p3pct_entry (~0.29).

[~, m_u0, ~, ~, m_u1, ~, ~, m_u1_st, ~, ~, m_u2] = ...
    bankpanic.gk3p.utility(baseEq.alpha, p.sigma, p.y, baseEq.k0h, baseEq.k1h, ...
    p.Z, p.Z2, p.beta, p.SDF);

% Eq. (12) evaluated at annihilation-run rates R_1^* and R_2^{*,k}
phi1_star = baseEq.R1_st / ((1 + baseEq.theta) * baseEq.R1_st - baseEq.Rk2_st);

% Per-dollar present value of net worth in annihilation run: psi_1^* = theta_1 * phi_1^*
psi1_star_exact   = baseEq.theta * phi1_star;
psi1_star_rounded = 0.5 * phi1_star; % Paper p. S221 uses rounded theta_1 = 0.50

% Value under Assumption 1 (eq. 13): banker cannot issue deposits (phi_1^* = 1)
psi1_star_assump1 = p.beta * (m_u2 / m_u1_st) * baseEq.Rk2_st;

% Period-0 value of issuing zero debt when Assumption 1 is dropped (eq. 21 LHS)
psi0_no_assump1 = p.beta * (m_u1 / m_u0) * (1 - baseEq.P) * baseEq.psi1 * baseEq.Rk1 ...
                + p.beta * (m_u1_st / m_u0) * baseEq.P * psi1_star_exact * baseEq.Rk1_st;

% Assets supported if 0.3% of no-run net worth enters during annihilation run
assets_0p3pct = baseEq.N1 * 0.003 * phi1_star;

ec = struct( ...
    'phi1_star',               phi1_star, ...
    'psi1_star_exact',         psi1_star_exact, ...
    'psi1_star_rounded_theta', psi1_star_rounded, ...
    'psi1_star_assumption1',   psi1_star_assump1, ...
    'psi0_no_assumption1',     psi0_no_assump1, ...
    'assets_at_0p3pct_entry',  assets_0p3pct);
end
