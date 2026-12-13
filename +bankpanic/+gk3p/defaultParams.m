function p = defaultParams(varargin)
% DEFAULTPARAMS Construct validated parameter struct for the 3-period GK model.
%
% Purpose:
%   Returns the calibrated baseline parameters (Table 1 of Christiano,
%   Dalgic, and Li, 2022, Economica) at full double precision, along with
%   initial solver guesses and Online Appendix Table A1 prior/penalty
%   hyperparameters. Supports validated key-value overrides for
%   counterfactual analysis.
%
% Inputs:
%   varargin - Optional Name, Value pairs overriding any field of p
%              (e.g., bankpanic.gk3p.defaultParams('theta', 0.45)).
%
% Outputs:
%   p        - Struct containing all 3-period GK parameters and priors.

% Full-precision calibrated parameters from baseline estimation (Table 1)
p = struct();
p.sigma    = 1.3710474952927261;  % CRRA risk aversion
p.beta     = 0.90917321047564881; % Subjective discount factor
p.Z        = 0.053320107367495581;% Capital productivity, t = 0, 1
p.Z2       = 0.089002713239366121;% Capital productivity, t = 2
p.theta    = 0.4961841707300671;  % Bank diversion parameter, t = 1 (theta_1)
p.alpha    = 0.096669140047233842;% Household capital management cost
p.kh_m1    = 0.19146789518176707; % Initial household capital, k^h_{-1}
p.Rd_m1    = 0.2360194780804217;  % Initial bank liabilities, R_{-1} d_{-1}
p.y        = 0.2219596209156546;  % Household labor income, t = 0, 1
p.theta0   = 0.34036846121640724; % Bank diversion parameter, t = 0 (theta_0)
p.SDF      = 1;                   % 1 = household SDF, 0 = risk-neutral beta

% Baseline solver initial guesses for (k_0^h, k_1^h)
p.k0h_init = 0.045175989397939306;
p.k1h_init = 0.1908762788580084;

% Online Appendix Table A1 prior distributions & penalty weights
pr = struct();
pr.m_P = 0.15;         pr.B_P = 15;         pr.A_P = pr.m_P / (1 - pr.m_P) * pr.B_P;
pr.m_theta = 0.30;     pr.B_theta = 40;     pr.A_theta = pr.m_theta / (1 - pr.m_theta) * pr.B_theta;
pr.m_C1sC1 = 0.80;     pr.B_C1sC1 = 5;      pr.A_C1sC1 = pr.m_C1sC1 / (1 - pr.m_C1sC1) * pr.B_C1sC1;
pr.m_bet = 0.90;       pr.B_bet = 9;        pr.A_bet = pr.m_bet / (1 - pr.m_bet) * pr.B_bet;
pr.m_betZ = 0.15;      pr.B_betZ = 10;      pr.A_betZ = pr.m_betZ / (1 - pr.m_betZ) * pr.B_betZ;
pr.m_khm1 = 0.20;      pr.B_khm1 = 60;      pr.A_khm1 = pr.m_khm1 / (1 - pr.m_khm1) * pr.B_khm1;
pr.A_sig = 2;          pr.B_sig = 1;
pr.m_betRd = 0.15;     pr.B_betRd = 15;     pr.A_betRd = pr.m_betRd / (1 - pr.m_betRd) * pr.B_betRd;
pr.m_bety = 0.15;      pr.B_bety = 10;      pr.A_bety = pr.m_bety / (1 - pr.m_bety) * pr.B_bety;
pr.m_bettheta0 = 0.19; pr.B_bettheta0 = 10; pr.A_bettheta0 = pr.m_bettheta0 / (1 - pr.m_bettheta0) * pr.B_bettheta0;

pr.lam = 0.2 * ones(19, 1);
pr.lam(3) = 0.8;
pr.lam(13:17) = 1e5;
pr.lam(1) = 1e5;
p.priors = pr;

% Apply validated overrides
if ~isempty(varargin)
    if mod(numel(varargin), 2) ~= 0
        error('bankpanic:gk3p:InvalidArgs', 'Overrides must be Name, Value pairs.');
    end
    for k = 1:2:numel(varargin)
        name = char(varargin{k});
        if ~isfield(p, name)
            error('bankpanic:gk3p:UnknownParam', 'Unknown 3-period GK parameter: %s', name);
        end
        p.(name) = varargin{k + 1};
    end
end
end
