function [mu, u] = crraUtility(c, sigma)
% CRRAUTILITY Evaluate CRRA (or log) marginal utility and utility.
%
% Purpose:
%   Computes marginal utility u'(c) and utility level u(c) for constant
%   relative risk aversion preferences, falling back to log utility when
%   sigma is within 1e-11 of unity.
%
% Inputs:
%   c     - Scalar or numeric array of consumption values (c > 0).
%   sigma - Scalar coefficient of relative risk aversion.
%
% Outputs:
%   mu    - Marginal utility u'(c), same size as c.
%   u     - Utility level u(c), same size as c.

if abs(sigma - 1) > 1e-11
    mu = c .^ (-sigma);
    u  = (c .^ (1 - sigma)) ./ (1 - sigma);
else
    mu = 1 ./ c;
    u  = log(c);
end
end
