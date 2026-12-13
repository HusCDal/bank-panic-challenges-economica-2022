function er = chainResiduals(yVec, p, q_run, SS, varInit)
% CHAINRESIDUALS Evaluate baseline or continuation Markov-chain residuals for GK (2015).
%
% Purpose:
%   Computes the 4*n stacked equilibrium residuals [eq1; eq4; eq5; eq8] for
%   either the baseline recovery chain (s = 2..T-1, varInit empty) or a
%   one-time MIT-shock continuation chain starting at state s_bar with
%   conjectured aggregate deposits D_try = varInit(5) and newborn entry
%   fraction frac = varInit(6) (Online Appendix Sections C.2.1 & C.2.4).
%
% Inputs:
%   yVec    - (4*n) x 1 column vector (column-major reshape of n x 4 [Q, Kh, D, R]).
%   p       - Parameter struct from bankpanic.gk_dynamic.defaultParams().
%   q_run   - Scalar run-state capital price Q(1).
%   SS      - Steady-state struct from bankpanic.gk_dynamic.solveSteadyState().
%   varInit - Empty [] for baseline mode; 1x6 vector [Q_prev, Kh_prev, D_prev,
%             R_prev, D_try, frac] for continuation mode.
%
% Outputs:
%   er      - (4*n) x 1 column vector of stacked residuals [eq1; eq4; eq5; eq8].

n = numel(yVec) / 4;
Y = reshape(yVec, n, 4);

if nargin < 5 || isempty(varInit)
    % Baseline recovery chain: states 2..T-1 (n = T - 2)
    Q  = [q_run; Y(:, 1); SS.q];
    Kh = [1;     Y(:, 2); SS.Kh];
    D  = [0;     Y(:, 3); SS.D];
    R  = [SS.R;  Y(:, 4); SS.R];

    N    = p.sigma .* ((p.z_ss + Q(2:end)) .* (1 - Kh(1:end-1)) - D(1:end-1) .* R(1:end-1)) + p.Wb;
    N    = [0; N];
    N(2) = (1 + p.sigma) * p.Wb;

    C    = p.z_ss + p.W - (1 - p.sigma) * (N(2:end) - p.Wb) / p.sigma - (p.alpha / 2) .* (Kh(2:end) .^ 2);
    C    = [p.c_run; C];
    C(2) = p.z_ss + p.W + p.sigma * p.Wb - (p.alpha / 2) * Kh(2)^2;

    phi  = [0; Q(2:end) .* (1 - Kh(2:end)) ./ N(2:end)];
    xrec = min((p.z_ss + q_run) .* (1 - Kh(2:end)) ./ (R(2:end) .* D(2:end)), 1);
    prob = [0; 1 - xrec];

    muC     = bankpanic.utils.crraUtility(C, p.gamma);
    muCrun  = bankpanic.utils.crraUtility(p.c_run, p.gamma);

    idx = 2:(n + 1);
    eq4 = p.beta .* (1 - prob(idx)) .* R(idx) .* (muC(idx + 1) ./ muC(idx)) ...
        + prob(idx) .* p.beta .* (muCrun ./ muC(idx)) .* R(idx) .* xrec(1:n) - 1;
    eq8 = D(idx) - N(idx) .* (phi(idx) - 1);
    eq1 = phi(idx) - (1 - prob(idx)) .* (p.beta / p.theta) .* (1 - p.sigma + p.sigma * p.theta .* phi(idx + 1)) ...
        .* (phi(idx) .* (p.z_ss + Q(idx + 1)) ./ Q(idx) - (phi(idx) - 1) .* R(idx));
    eq5 = (1 - prob(idx)) .* p.beta .* (muC(idx + 1) ./ muC(idx)) .* (p.z_ss + Q(idx + 1)) ./ (Q(idx) + p.alpha .* Kh(idx)) ...
        + prob(idx) .* p.beta .* (muCrun ./ muC(idx)) .* (p.z_ss + q_run) ./ (Q(idx) + p.alpha .* Kh(idx)) - 1;
else
    % Continuation chain starting from varInit (n = T - 1)
    Q  = [Y(:, 1); SS.q];
    Kh = [Y(:, 2); SS.Kh];
    D  = [Y(:, 3); SS.D];
    R  = [Y(:, 4); SS.R];

    N    = [0; p.sigma .* ((p.z_ss + Q(2:end)) .* (1 - Kh(1:end-1)) - D(1:end-1) .* R(1:end-1)) + p.Wb];
    N(1) = max(p.sigma * ((p.z_ss + Q(1)) * (1 - varInit(2)) - varInit(3) * varInit(4)), 0) + p.Wb * varInit(6);
    N(2) = p.sigma * ((p.z_ss + Q(2)) * (1 - Kh(1)) - D(1) * R(1)) + p.Wb * (1 + p.sigma * (1 - varInit(6)));

    C    = p.z_ss + p.W - (1 - p.sigma) * (N - p.Wb) / p.sigma - (p.alpha / 2) .* (Kh .^ 2);
    C(1) = p.z_ss + p.W - (1 - p.sigma) * max(N(1) - p.Wb, 0) / p.sigma - (1 - varInit(6)) * p.Wb - (p.alpha / 2) * Kh(1)^2;
    C(2) = p.z_ss + p.W - (1 - p.sigma) * max(N(2) - p.Wb, 0) / p.sigma + p.sigma * (1 - varInit(6)) * p.Wb - (p.alpha / 2) * Kh(2)^2;

    phi  = Q .* (1 - Kh) ./ N;
    xrec = min((p.z_ss + q_run) .* (1 - Kh) ./ (R .* D), 1);
    prob = 1 - xrec;

    muC    = bankpanic.utils.crraUtility(C, p.gamma);
    muCrun = bankpanic.utils.crraUtility(p.c_run, p.gamma);

    idx = 1:n;
    eq4 = p.beta .* (1 - prob(idx)) .* R(idx) .* (muC(idx + 1) ./ muC(idx)) ...
        + prob(idx) .* p.beta .* (muCrun ./ muC(idx)) .* R(idx) .* xrec(idx) - 1;
    eq8 = D(idx) - N(idx) .* (phi(idx) - 1);

    idx2 = 2:n;
    eq1_tail = phi(idx2) - (1 - prob(idx2)) .* (p.beta / p.theta) .* (1 - p.sigma + p.sigma * p.theta .* phi(idx2 + 1)) ...
        .* (phi(idx2) .* (p.z_ss + Q(idx2 + 1)) ./ Q(idx2) - (phi(idx2) - 1) .* R(idx2));
    eq1 = [D(1) - varInit(5); eq1_tail];

    eq5 = (1 - prob(idx)) .* p.beta .* (muC(idx + 1) ./ muC(idx)) .* (p.z_ss + Q(idx + 1)) ./ (Q(idx) + p.alpha .* Kh(idx)) ...
        + prob(idx) .* p.beta .* (muCrun ./ muC(idx)) .* (p.z_ss + q_run) ./ (Q(idx) + p.alpha .* Kh(idx)) - 1;
end

er = [eq1; eq4; eq5; eq8];
end
