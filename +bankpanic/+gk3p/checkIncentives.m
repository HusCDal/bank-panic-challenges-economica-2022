function chk = checkIncentives(p, sol)
% CHECKINCENTIVES Verify banker incentive constraints and rate inequalities in 3-period GK.
%
% Purpose:
%   Checks that a candidate 3-period equilibrium satisfies all return
%   ordering conditions (eq. 8, 11, 15, 19) and period-0/period-1 banker
%   incentive compatibility constraints (eq. 9, 20), and returns household
%   welfare.
%
% Inputs:
%   p   - Parameter struct from bankpanic.gk3p.defaultParams().
%   sol - Equilibrium struct containing k0h, k1h, Q_st, Q0, Q1, N0, N1,
%         Rk1, Rk2, R0, R1, P.
%
% Outputs:
%   chk - Struct with fields valid, badRates, badIC0, badIC1, c0, c1,
%         c1_st, c2, phi0, phi1, psi0, psi1, bb0, ic0Ratio, ic1Ratio, Welfare.

k0b = 1 - sol.k0h;
k1b = 1 - sol.k1h;

[c0, ~, u0, c1, ~, u1, c1_st, ~, u1_st, c2, ~, u2, betahat1, betahat2] = ...
    bankpanic.gk3p.utility(p.alpha, p.sigma, p.y, sol.k0h, sol.k1h, p.Z, p.Z2, p.beta, p.SDF);

phi1 = sol.Q1 * k1b / sol.N1;
psi1 = betahat2 * ((sol.Rk2 - sol.R1) * phi1 + sol.R1);
bb0  = betahat1 * (1 - sol.P) * psi1 * (sol.Rk1 - sol.R0) / p.theta - 1;

badRates = (sol.Rk1 < sol.R0) || (sol.Rk2 < sol.R1) || (bb0 > 0) || ...
           (sol.Rk2 > (1 + p.theta) * sol.R1) || ...
           (p.Z2 / sol.Q_st > (1 + p.theta) * p.Z2 / (sol.Q_st + p.alpha * sol.k1h));

phi0 = sol.Q0 * k0b / sol.N0;
psi0 = betahat1 * (1 - sol.P) * psi1 * ((sol.Rk1 - sol.R0) * phi0 + sol.R0);

ic1Ratio = p.theta * phi1 / psi1;
ic0Ratio = p.theta0 * phi0 / psi0;
badIC1   = ic1Ratio > 1 + 1e-11;
badIC0   = ic0Ratio > 1 + 1e-11;

Welfare = u0 + p.beta * (1 - sol.P) * (u1 + p.beta * u2) + p.beta * sol.P * (u1_st + p.beta * u2);

chk = struct( ...
    'valid',    ~(badRates || badIC0 || badIC1), ...
    'badRates', badRates, ...
    'badIC0',   badIC0, ...
    'badIC1',   badIC1, ...
    'c0', c0, 'c1', c1, 'c1_st', c1_st, 'c2', c2, ...
    'phi0', phi0, 'phi1', phi1, 'psi0', psi0, 'psi1', psi1, ...
    'bb0', bb0, 'ic0Ratio', ic0Ratio, 'ic1Ratio', ic1Ratio, 'Welfare', Welfare);
end
