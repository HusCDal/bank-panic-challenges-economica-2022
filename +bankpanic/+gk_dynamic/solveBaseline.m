function base = solveBaseline(p, verbose)
% SOLVEBASELINE Compute the baseline Markov-chain equilibrium of GK (2015).
%
% Purpose:
%   Solves the infinite-horizon GK (2015) Markov chain via fixed-point
%   iteration on the run-state asset price Q* (Online Appendix Section
%   C.2.4), exploiting the exact block-tridiagonal Jacobian sparsity
%   pattern for fast convergence. Also computes banker deviation values
%   psi_s(phi_s), psi_s(1), and tilde{psi}_s(1) for Online Appendix Slide 72.
%
% Inputs:
%   p       - Parameter struct from bankpanic.gk_dynamic.defaultParams().
%   verbose - Optional logical flag for progress output (default false).
%
% Outputs:
%   base    - Struct with fields p, SS, q_run, Y_path, Q, Kh, D, R, N, C,
%             phi, prob, condition, Rf_ss, Rf_ss_a, premium_bp, Welfare,
%             phi_run_base, psi_issue, psi_noissue, psi_noissue2, maxErr.

if nargin < 2, verbose = false; end

X0 = [1, 0.3, 0.6, 1 / p.beta];
n  = p.T - 2;

% Exact block-tridiagonal sparsity pattern for the 4n x 4n chain Jacobian
B    = spdiags(ones(n, 3), -1:1, n, n);
Jpat = kron(ones(4, 4), B);
chainOpts = optimoptions('fsolve', 'Algorithm', 'trust-region-reflective', ...
    'JacobPattern', Jpat, 'FunctionTolerance', 1e-14, 'StepTolerance', 1e-14, ...
    'OptimalityTolerance', 1e-14, 'MaxFunctionEvaluations', 1e6, 'Display', 'off');

% Step 1: find an initial valid q_run where steady state exists
q_run = 0.9;
SS = bankpanic.gk_dynamic.solveSteadyState(p, q_run, X0);
while ~SS.valid
    q_run = q_run * 1.05;
    SS = bankpanic.gk_dynamic.solveSteadyState(p, q_run, X0);
end
Y0 = repmat([SS.q, SS.Kh, SS.D, SS.R], n, 1);

% Step 2: fixed-point iteration on q_run
errQ = 1;
iter = 0;
while abs(errQ) > 1e-12
    iter = iter + 1;
    SS = bankpanic.gk_dynamic.solveSteadyState(p, q_run, X0);
    [ySol, ~, ~] = fsolve(@(y) bankpanic.gk_dynamic.chainResiduals(y, p, q_run, SS, []), ...
        Y0(:), chainOpts);
    Y_path = reshape(ySol, n, 4);
    Y0 = Y_path;

    q_after_run  = Y_path(1, 1);
    kh_after_run = Y_path(1, 2);
    c_after_run  = p.z_ss + p.W + p.sigma * p.Wb - (p.alpha / 2) * kh_after_run^2;

    q_new = p.beta * (bankpanic.utils.crraUtility(c_after_run, p.gamma) ...
            / bankpanic.utils.crraUtility(p.c_run, p.gamma)) * (p.z_ss + q_after_run) - p.alpha;
    errQ  = q_new - q_run;
    q_run = q_new;
    if verbose
        fprintf('  GK_dynamic baseline iter %2d: q_run = %.8f, diff = %.3e\n', iter, q_run, errQ);
    end
end

path   = bankpanic.gk_dynamic.unpackPath(Y_path, p, q_run, SS, []);
maxErr = bankpanic.gk_dynamic.checkEquilibrium(path, p, q_run, []);

Q = path.Q; Kh = path.Kh; D = path.D; R = path.R;
N = path.N; C  = path.C;  phi = path.phi; prob = path.prob;
tech = p.z_ss;

condition = p.beta * (1 - p.sigma + p.sigma * phi(2) * p.theta) ...
    * ((tech + Q(2)) / Q(1) - (tech + Q(2)) / (Q(1) + p.alpha)) - p.theta;

Cp = [C(2:end); C(end)];
a  = prob .* bankpanic.utils.crraUtility(p.c_run, p.gamma) ./ bankpanic.utils.crraUtility(Cp, p.gamma);
premium_bp = 10000 * (a ./ (1 + a)) .* (prob ./ (1 - prob));
Rf_ss      = 1 / ((1 - prob(end)) * p.beta + prob(end) * p.beta ...
             * bankpanic.utils.crraUtility(C(1), p.gamma) / bankpanic.utils.crraUtility(C(end), p.gamma));
Rf_ss_a    = (Rf_ss - 1 / p.beta) * 10000;

[~, uti] = bankpanic.utils.crraUtility(C, p.gamma);
Welfare  = (1 - prob(end)) * uti(end) + prob(end) * uti(1);

% Banker deviation values for Online Appendix Slide 72 (psi.pdf).
% Preserves exact legacy GK_solve_baseline.m lines 117-139 (including
% psi_stst using (tech+Q(2))/Q(1) - R(1)) for exact replication of psi.pdf.
R(1) = (p.z_ss + Q(2)) / (Q(1) + p.alpha);
phi_run_base = (1 / p.theta) * (1 - p.sigma + p.sigma * p.theta * phi(2)) ...
    / (1 / (p.beta * R(1)) - (1 / p.theta) * (1 - p.sigma + p.sigma * p.theta * phi(2)) ...
       * ((p.alpha + Q(1)) / Q(1) - 1));
phi(1) = phi_run_base;

psi_issue = p.theta * phi;
psi_st    = p.beta * (1 - p.sigma + p.sigma * p.theta * phi(2)) ...
    * (((tech + Q(2)) / Q(1) - R(1)) * phi(1) + R(1));
psi_stst  = p.beta * (1 - p.sigma + p.sigma * p.theta * phi(2)) ...
    * ((tech + Q(2)) / Q(1) - R(1));

psi_noissue = p.beta * (1 - prob(1:end-1)) .* (1 - p.sigma + p.sigma * p.theta * phi(2:end)) .* (tech + Q(2:end)) ./ Q(1:end-1) ...
    + p.beta * prob(1:end-1) .* (1 - p.sigma + p.sigma * psi_st) .* (tech + Q(1)) ./ Q(1:end-1);
psi_noissue2 = p.beta * (1 - prob(1:end-1)) .* (1 - p.sigma + p.sigma * p.theta * phi(2:end)) .* (tech + Q(2:end)) ./ Q(1:end-1) ...
    + p.beta * prob(1:end-1) .* (1 - p.sigma + p.sigma * psi_stst) .* (tech + Q(1)) ./ Q(1:end-1);

base = struct( ...
    'p', p, 'SS', SS, 'q_run', q_run, 'Y_path', Y_path, ...
    'Q', Q, 'Kh', Kh, 'D', D, 'R', R, 'N', N, 'C', C, 'phi', phi, 'prob', prob, ...
    'condition', condition, 'Rf_ss', Rf_ss, 'Rf_ss_a', Rf_ss_a, ...
    'premium_bp', premium_bp, 'Welfare', Welfare, ...
    'phi_run_base', phi_run_base, ...
    'psi_issue', psi_issue, 'psi_noissue', psi_noissue, 'psi_noissue2', psi_noissue2, ...
    'maxErr', maxErr);
end
