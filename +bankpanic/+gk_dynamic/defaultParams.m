function p = defaultParams(varargin)
% DEFAULTPARAMS Construct validated parameter struct for the infinite-horizon GK model.
%
% Purpose:
%   Returns the Gertler and Kiyotaki (2015) infinite-horizon parameters used
%   in Online Appendix Section C of Christiano, Dalgic, and Li (2022), with
%   newborn endowment Wb scaled by 1/1.7 so P_infinity > 0. Note: matches
%   the exact legacy code value Wb = 0.001148/1.7 (Online Appendix text
%   prints 0.0011487/1.7).
%
% Inputs:
%   varargin - Optional Name, Value pairs overriding fields of p.
%
% Outputs:
%   p        - Struct with fields theta, sigma, alpha, beta, gamma, Wh, Wb,
%              W, z_ss, T, c_run.

p = struct();
p.alpha = 0.00797;
p.theta = 0.1934;
p.sigma = 0.95;
p.beta  = 0.99;
p.gamma = 1.0;
p.Wh    = 0.045;
p.Wb    = 0.001148 / 1.7; % Exact legacy GK_solve_baseline.m value
p.z_ss  = 1 / p.beta + 0.0025 - 1;
p.T     = 160;

% Apply validated overrides before computing derived aggregates
if ~isempty(varargin)
    if mod(numel(varargin), 2) ~= 0
        error('bankpanic:gk_dynamic:InvalidArgs', 'Overrides must be Name, Value pairs.');
    end
    for k = 1:2:numel(varargin)
        name = char(varargin{k});
        if ~isfield(p, name)
            error('bankpanic:gk_dynamic:UnknownParam', 'Unknown GK_dynamic parameter: %s', name);
        end
        p.(name) = varargin{k + 1};
    end
end

p.W     = p.Wh + p.Wb;
p.c_run = p.z_ss + p.W - p.Wb - p.alpha / 2;
end
