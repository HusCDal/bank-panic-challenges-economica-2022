function [c0, m_u0, u0, c1, m_u1, u1, c1_st, m_u1_st, u1_st, c2, m_u2, u2, betahat1, betahat2] = ...
    utility(alpha, sigma, y, k0h, k1h, Z, Z2, beta, SDF)
% UTILITY Compute consumptions, utilities, marginal utilities, and SDFs for 3-period GK.
%
% Purpose:
%   Evaluates period 0, period 1 (no-run and annihilation-run), and period 2
%   household consumption, CRRA utility, marginal utility, and intertemporal
%   stochastic discount factors (eq. 30-31 of Christiano, Dalgic, and Li, 2022).
%
% Inputs:
%   alpha, sigma, y, Z, Z2, beta - Model structural parameters.
%   k0h, k1h                     - Household capital holdings in t = 0 and t = 1 (no-run).
%   SDF                          - 1 for household SDF beta*u'(c_{t+1})/u'(c_t), 0 for beta.
%
% Outputs:
%   c0, c1, c1_st, c2            - Consumption in t=0, t=1 no-run, t=1 run, t=2.
%   m_u0, m_u1, m_u1_st, m_u2    - Corresponding marginal utilities.
%   u0, u1, u1_st, u2            - Corresponding utility levels.
%   betahat1, betahat2           - Banker discount factors from t=0->1 and t=1->2.

c0    = Z + y - alpha .* (k0h .^ 2) / 2;
c1    = Z + y - alpha .* (k1h .^ 2) / 2;
c1_st = Z + y - alpha / 2;
c2    = Z2;

[m_u0, u0]       = bankpanic.utils.crraUtility(c0, sigma);
[m_u1, u1]       = bankpanic.utils.crraUtility(c1, sigma);
[m_u1_st, u1_st] = bankpanic.utils.crraUtility(c1_st, sigma);
[m_u2, u2]       = bankpanic.utils.crraUtility(c2, sigma);

if SDF == 1
    betahat1 = beta * m_u1 ./ m_u0;
    betahat2 = beta * m_u2 ./ m_u1;
else
    betahat1 = beta;
    betahat2 = beta;
end
end
