function p = defaultParams(varargin)
% DEFAULTPARAMS Construct validated parameter struct for the hidden-effort (CI) model.
%
% Purpose:
%   Returns the baseline period t = 1, 2 parameters and period t = 0 state
%   variables for the hidden-effort moral-hazard banking model (Section II,
%   Table 3 of Christiano, Dalgic, and Li, 2022, Economica).
%
% Inputs:
%   varargin - Optional Name, Value pairs overriding fields of p.
%
% Outputs:
%   p        - Struct containing g1, b1, alpha, beta, Z1, Z1hat, y, Z2,
%              sigma, k0h, L0, abar, bbar, and derived ebar.

p = struct();
p.g1    =  0.23;
p.b1    = -0.30;
p.alpha =  0.061;
p.beta  =  0.97;
p.Z1    =  0.1263;
p.Z1hat =  0.1263;
p.y     =  0.20;
p.Z2    =  0.10;
p.sigma =  1.4951;
p.k0h   =  0.27;   % k_0^b = 1 - k_0^h = 0.73
p.L0    =  0.4239;
p.abar  =  0.25;
p.bbar  =  0.75;

if ~isempty(varargin)
    if mod(numel(varargin), 2) ~= 0
        error('bankpanic:he:InvalidArgs', 'Overrides must be Name, Value pairs.');
    end
    for k = 1:2:numel(varargin)
        name = char(varargin{k});
        if ~isfield(p, name)
            error('bankpanic:he:UnknownParam', 'Unknown hidden-effort parameter: %s', name);
        end
        p.(name) = varargin{k + 1};
    end
end

p.ebar = (1 - p.abar) / p.bbar;
end
