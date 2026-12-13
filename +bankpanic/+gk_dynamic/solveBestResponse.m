function br = solveBestResponse(base, mode, frac0, tPrime)
% SOLVEBESTRESPONSE Compute individual banker deposit best response in GK (2015).
%
% Purpose:
%   Solves continuation Markov-chain equilibria across a descending grid of
%   conjectured aggregate deposits D in state tPrime = 10 to produce Online
%   Appendix Figure C1(a)-(d) (full newborn entry for D > 0 vs. smooth
%   lognormal entry fraction phi(D) with intercept frac0 in {0, 0.1, 0.6}).
%   Uses exact block-tridiagonal JacobPattern for ~50x speedup and base-
%   MATLAB lognCdf (zero Statistics Toolbox dependency).
%
% Inputs:
%   base   - Baseline struct from bankpanic.gk_dynamic.solveBaseline().
%   mode   - 'full' (Figure C1a: D = 0.505:-0.001:0, frac = 1) or
%            'gradual' (Figure C1b-d: D = 0.50:-0.01:0, lognormal frac).
%   frac0  - Fraction of newborns entering at D = 0 (used when mode='gradual';
%            ignored when mode='full').
%   tPrime - State index at which deviation occurs (default 10).
%
% Outputs:
%   br     - Struct with fields:
%              Response - N x 7 matrix [D_try, phi_try, d_indiv, phi_indiv,
%                         xp0, condition, exitflag] (matching legacy format).
%              D0       - Open-circle newborn deposit limit as D -> 0+.
%              phi_run  - Newborn entry leverage in annihilation run (~781.66).
%              entryCost- Implied entry cost theta * phi_run (~$151).
%              mode, frac0, tPrime.

if nargin < 3 || isempty(frac0),  frac0  = 0;  end
if nargin < 4 || isempty(tPrime), tPrime = 10; end

p     = base.p;
SS    = base.SS;
q_run = base.q_run;
n     = p.T - 1;

B    = spdiags(ones(n, 3), -1:1, n, n);
Jpat = kron(ones(4, 4), B);
chainOpts = optimoptions('fsolve', 'Algorithm', 'trust-region-reflective', ...
    'JacobPattern', Jpat, 'FunctionTolerance', 1e-14, 'StepTolerance', 1e-14, ...
    'OptimalityTolerance', 1e-14, 'MaxFunctionEvaluations', 1e6, 'Display', 'off');

if strcmpi(mode, 'full')
    Dgrid = 0.505:-0.001:0.001; % 505 points (matches legacy while D_try>=0 stopping at 0.001)
elseif strcmpi(mode, 'gradual')
    Dgrid = 0.50:-0.01:0.01;    % 50 points + appended D=0 limit row = 51 rows
else
    error('bankpanic:gk_dynamic:UnknownMode', 'mode must be ''full'' or ''gradual''.');
end

% Precompute lognormal denominator once (exact base-MATLAB CDF)
lognDenom = bankpanic.utils.pdfs.lognCdf(0.1, 6, 1);

nD   = numel(Dgrid);
Res  = zeros(nD, 7);
Y0   = repmat([SS.q, SS.Kh, SS.D, SS.R], n, 1);
prev = [base.Q(tPrime - 1), base.Kh(tPrime - 1), base.D(tPrime - 1), base.R(tPrime - 1)];

for k = 1:nD
    D_try = Dgrid(k);
    if strcmpi(mode, 'full')
        frac = 1;
    else
        frac = min(bankpanic.utils.pdfs.lognCdf(D_try, 6, 1) / lognDenom + frac0, 1);
    end

    varInit = [prev, D_try, frac];
    [ySol, ~, exitflag] = fsolve( ...
        @(y) bankpanic.gk_dynamic.chainResiduals(y, p, q_run, SS, varInit), ...
        Y0(:), chainOpts);
    Y_sol = reshape(ySol, n, 4);

    path = bankpanic.gk_dynamic.unpackPath(Y_sol, p, q_run, SS, varInit);
    bankpanic.gk_dynamic.checkEquilibrium(path, p, q_run, varInit);

    xp0 = (1 - varInit(2)) * (p.z_ss + path.Q(1)) / (varInit(3) * varInit(4));
    coef = (1 - path.prob(1)) * (p.beta / p.theta) * (1 - p.sigma + p.sigma * p.theta * path.phi(2));
    cond = coef * ((p.z_ss + path.Q(2)) / path.Q(1) - path.R(1)) - 1;
    phi_indiv = coef * path.R(1) / (1 - coef * ((p.z_ss + path.Q(2)) / path.Q(1) - path.R(1)));
    d_indiv   = (phi_indiv - 1) * path.N(1);

    Res(k, :) = [D_try, path.phi(1), d_indiv, phi_indiv, xp0, cond, exitflag];
    Y0 = Y_sol;
end

% Newborn entry leverage at D -> 0+ (Online Appendix footnote 103: phi_1 = 781.6647).
% Preserves exact legacy GK_best_response1/2.m formula verbatim.
phi_run = (1 / p.theta) * (1 - p.sigma + p.sigma * p.theta * base.phi(2)) ...
    / (1 - (1 / p.theta) * (1 - p.sigma + p.sigma * p.theta * base.phi(2)) ...
       * ((p.alpha + base.Q(1)) / base.Q(1) - 1));

if strcmpi(mode, 'full')
    D0 = (phi_run - 1) * p.Wb;
    Response = Res;
else
    D0 = (phi_run - 1) * p.Wb * frac0;
    Response = [Res; 0, phi_run, D0, NaN, NaN, NaN, NaN];
end

br = struct( ...
    'Response',  Response, ...
    'D0',        D0, ...
    'phi_run',   phi_run, ...
    'entryCost', p.theta * phi_run, ...
    'mode',      mode, ...
    'frac0',     frac0, ...
    'tPrime',    tPrime);
end
