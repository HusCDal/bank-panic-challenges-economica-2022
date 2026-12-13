function [L, eq] = evalBaselineObjective(parVec, priors, swch)
% EVALBASELINEOBJECTIVE Evaluate the Appendix A quasi-Bayesian calibration objective.
%
% Purpose:
%   Computes the negative log-prior/penalty objective L (Online Appendix
%   Section A.2, eq. A.5) for calibrating the 3-period GK model parameters,
%   using exact base-MATLAB Beta and Inverse-Gamma densities.
%
% Inputs:
%   parVec - 10x1 (swch=0) or 14x1 (swch=1) parameter vector:
%            [sigma, beta, Z, Z2, P_or_theta, C1sC1_or_alpha, kh_m1, Rd_m1,
%             y, theta0, (optional: k0h, k1h, mu, nu)].
%   priors - Prior/penalty struct from bankpanic.gk3p.defaultParams().priors.
%   swch   - 0 (calibration mode: parVec(5:6) = [P, c1*/c1]) or
%            1 (standard mode: parVec(5:6) = [theta, alpha]).
%
% Outputs:
%   L      - Scalar negative objective (minimized during calibration).
%   eq     - Baseline equilibrium struct returned by solveBaseline().

if nargin < 3, swch = 0; end

p = bankpanic.gk3p.defaultParams();
p.sigma  = parVec(1);
p.beta   = parVec(2);
p.Z      = parVec(3);
p.Z2     = parVec(4);
p.kh_m1  = parVec(7);
p.Rd_m1  = parVec(8);
p.y      = parVec(9);
p.theta0 = parVec(10);
p.SDF    = 1;

opts = struct('swch', swch, 'calib', 1, 'constr', 1);
if swch == 0
    opts.P_exo     = parVec(5);
    opts.C1sC1_exo = parVec(6);
    opts.kh_guess  = [-log(1 / 0.051 - 1); -log(1 / 0.051 - 1)];
else
    assert(numel(parVec) == 14, 'bankpanic:gk3p:BadParVec', ...
        'swch=1 requires a 14-element parameter vector.');
    p.theta = parVec(5);
    p.alpha = parVec(6);
    opts.kh_guess = [-log(1 / parVec(11) - 1); -log(1 / parVec(12) - 1)];
end

eq = bankpanic.gk3p.solveBaseline(p, opts);
if ~eq.valid
    L = NaN;
    return;
end

[~, m_u0x, ~, ~, m_u1x, ~, ~, m_u1_stx, ~, ~, m_u2x, ~, betahat1x, betahat2x] = ...
    bankpanic.gk3p.utility(eq.alpha, p.sigma, p.y, eq.k0h, eq.k1h, p.Z, p.Z2, p.beta, 1);

R1_st  = m_u1_stx / (p.beta * m_u2x);
Rk2_st = p.Z2 / eq.Q_st;
psi1   = betahat2x * ((eq.Rk2 - eq.R1) * eq.phi1 + eq.R1);
Pb     = 1 - min(1, eq.x);

lam = priors.lam;
lam_b     = lam(1);  lam_alph = lam(2);  lam_P    = lam(3);  lam_l    = lam(4);
lam_Z     = lam(5);  lam_Z2   = lam(6);  lam_C1   = lam(7);
lam_km1   = lam(9);  lam_bet  = lam(10); lam_theta = lam(11); lam_diffc = lam(12);
lam_bbL1  = lam(13); lam_bL1  = lam(14); lam_bbL0  = lam(15); lam_bL0   = lam(16);

% Incentive-constraint penalties (matches legacy find_base.m verbatim)
bb0 = betahat1x * (1 - Pb) * psi1 * (eq.Rk1 - eq.R0) / p.theta0 - 1;
bbL0 = max(bb0, 0) * 1e4;

psistar = p.beta * m_u2x / m_u1_stx * eq.Rk2_st;
Rk1star = (p.Z + eq.Q_st) / eq.Q0;
CheckNoDepo = (p.beta * m_u1_stx / m_u0x) * Pb * psistar * Rk1star + ...
              (p.beta * m_u1x / m_u0x) * (1 - Pb) * psi1 * eq.Rk1;
bbLInc = max(CheckNoDepo - eq.psi0, 0) * 1e5;

L = -lam_bbL0 * bbL0 - lam_bbL0 * bbLInc;
L = L - lam_b    * max(Rk2_st - (1 + eq.theta) * R1_st, 0) * 1e4;
L = L - lam_bbL1 * max(eq.Rk2 - (1 + eq.theta) * eq.R1, 0) * 1e4;
L = L - lam_bL1  * max(eq.R1 - eq.Rk2, 0) * 1e4;
L = L - lam_bL0  * max(eq.R0 - eq.Rk1, 0) * 1e4;

% Sign & flow-profit penalties
L = L + lam_alph * min(eq.alpha, 0) * 1e3;
L = L + lam_Z    * min(p.Z, 0) * 1e3;
L = L + lam_Z2   * min(p.Z2, 0) * 1e3;
flow = p.Z * (1 - p.kh_m1) - p.Rd_m1;
if flow > 0
    L = L - lam_Z2 * flow * 1e3;
end

% Smooth prior density contributions (base-MATLAB Beta & Inverse-Gamma PDFs)
if p.sigma < 0
    sigmal = -p.sigma * 1e3; % Preserved verbatim from legacy find_base.m
else
    sigmal = bankpanic.utils.pdfs.invGammaPdf(p.sigma, priors.A_sig, priors.B_sig);
end
L = L + lam_l * sigmal;

if eq.theta > 1
    thetal = -1e8 * (eq.theta - 0.5)^2;
else
    thetal = bankpanic.utils.pdfs.betaPdf(eq.theta, priors.A_theta, priors.B_theta);
end
L = L + lam_theta * thetal;

if p.beta > 1
    betal = 1 - p.beta^100;
else
    betal = bankpanic.utils.pdfs.betaPdf(p.beta, priors.A_bet, priors.B_bet);
end
L = L + lam_bet * betal;

up  = 0.3;
lup = bankpanic.utils.pdfs.betaPdf(up, priors.A_khm1, priors.B_khm1);
for kval = [p.kh_m1, eq.k0h, eq.k1h]
    if kval > up
        kl = lup - (kval - up)^2 * 1e4;
    else
        kl = bankpanic.utils.pdfs.betaPdf(kval, priors.A_khm1, priors.B_khm1);
    end
    L = L + lam_km1 * kl;
end

L = L + lam_P * bankpanic.utils.pdfs.betaPdf(parVec(5), priors.A_P, priors.B_P) ...
      + lam_C1 * bankpanic.utils.pdfs.betaPdf(parVec(6), priors.A_C1sC1, priors.B_C1sC1) ...
      - lam_diffc * ((eq.c0 - eq.c1)^2 + (eq.c1 - eq.c2)^2);

% Flip sign for minimization
L = -L;
end
