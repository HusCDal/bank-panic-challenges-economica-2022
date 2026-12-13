function path = unpackPath(Y_path, p, q_run, SS, varInit)
% UNPACKPATH Recover all 8 Markov-chain series from solved [Q, Kh, D, R] matrix.
%
% Purpose:
%   Unpacks the (T-2)x4 baseline or (T-1)x4 continuation solution matrix
%   into length-T vectors Q, Kh, D, R, N, C, phi, and run probability p.
%
% Inputs:
%   Y_path  - n x 4 matrix of [Q, Kh, D, R] along the transition path.
%   p       - Parameter struct from bankpanic.gk_dynamic.defaultParams().
%   q_run   - Scalar run-state capital price Q(1).
%   SS      - Steady-state struct from bankpanic.gk_dynamic.solveSteadyState().
%   varInit - Empty [] for baseline mode; 1x6 vector for continuation mode.
%
% Outputs:
%   path    - Struct with T x 1 vectors: Q, Kh, D, R, N, C, phi, prob.

if nargin < 5 || isempty(varInit)
    Q  = [q_run; Y_path(:, 1); SS.q];
    Kh = [1;     Y_path(:, 2); SS.Kh];
    D  = [0;     Y_path(:, 3); SS.D];
    R  = [NaN;   Y_path(:, 4); SS.R];

    N    = p.sigma .* ((p.z_ss + Q(2:end)) .* (1 - Kh(1:end-1)) - D(1:end-1) .* R(1:end-1)) + p.Wb;
    N    = [0; N];
    N(2) = (1 + p.sigma) * p.Wb;

    C    = p.z_ss + p.W - (1 - p.sigma) * (N(2:end) - p.Wb) / p.sigma - (p.alpha / 2) .* (Kh(2:end) .^ 2);
    C    = [p.c_run; C];
    C(2) = p.z_ss + p.W + p.sigma * p.Wb - (p.alpha / 2) * Kh(2)^2;

    phi  = [NaN; Q(2:end) .* (1 - Kh(2:end)) ./ N(2:end)];
    prob = [0;   1 - min((p.z_ss + q_run) .* (1 - Kh(2:end)) ./ (R(2:end) .* D(2:end)), 1)];
else
    Q  = [Y_path(:, 1); SS.q];
    Kh = [Y_path(:, 2); SS.Kh];
    D  = [Y_path(:, 3); SS.D];
    R  = [Y_path(:, 4); SS.R];

    N    = [0; p.sigma .* ((p.z_ss + Q(2:end)) .* (1 - Kh(1:end-1)) - D(1:end-1) .* R(1:end-1)) + p.Wb];
    N(1) = max(p.sigma * ((p.z_ss + Q(1)) * (1 - varInit(2)) - varInit(3) * varInit(4)), 0) + p.Wb * varInit(6);
    N(2) = p.sigma * ((p.z_ss + Q(2)) * (1 - Kh(1)) - D(1) * R(1)) + p.Wb * (1 + p.sigma * (1 - varInit(6)));

    C    = p.z_ss + p.W - (1 - p.sigma) * (N - p.Wb) / p.sigma - (p.alpha / 2) .* (Kh .^ 2);
    C(1) = p.z_ss + p.W - (1 - p.sigma) * max(N(1) - p.Wb, 0) / p.sigma - (1 - varInit(6)) * p.Wb - (p.alpha / 2) * Kh(1)^2;
    C(2) = p.z_ss + p.W - (1 - p.sigma) * max(N(2) - p.Wb, 0) / p.sigma + p.sigma * (1 - varInit(6)) * p.Wb - (p.alpha / 2) * Kh(2)^2;

    phi  = Q .* (1 - Kh) ./ N;
    prob = 1 - min((p.z_ss + q_run) .* (1 - Kh) ./ (R .* D), 1);
end

path = struct('Q', Q, 'Kh', Kh, 'D', D, 'R', R, 'N', N, 'C', C, 'phi', phi, 'prob', prob);
end
