classdef pdfs
% PDFS Base-MATLAB probability densities, CDFs, and random samplers.
%
% Purpose:
%   Provides exact base-MATLAB implementations of Statistics Toolbox
%   distributions (Beta PDF, Inverse-Gamma PDF, Lognormal CDF, Gamma and
%   Beta random variates) so the repository runs without the Statistics
%   and Machine Learning Toolbox.
%
% Inputs:
%   See individual static method signatures below.
%
% Outputs:
%   See individual static method return values below.

    methods (Static)
        function y = betaPdf(x, a, b)
        % BETAPDF Beta probability density function on [0, 1].
        %   Inputs:  x - evaluation points; a, b - shape parameters (> 0).
        %   Outputs: y - density values, matching betapdf(x, a, b) to < 1e-15.
            y = zeros(size(x));
            inOpen = (x > 0) & (x < 1);
            y(inOpen) = exp((a - 1) .* log(x(inOpen)) ...
                + (b - 1) .* log(1 - x(inOpen)) - betaln(a, b));
            if a == 1
                y(x == 0) = b;
            elseif a < 1
                y(x == 0) = Inf;
            end
            if b == 1
                y(x == 1) = a;
            elseif b < 1
                y(x == 1) = Inf;
            end
        end

        function y = invGammaPdf(x, a, b)
        % INVGAMMAPDF Inverse-Gamma probability density function.
        %   Inputs:  x - evaluation points (> 0); a - shape; b - scale.
        %   Outputs: y - density B^A / Gamma(A) * x^(-A-1) * exp(-B/x).
            y = zeros(size(x));
            pos = x > 0;
            y(pos) = (b .^ a) ./ gamma(a) .* (x(pos) .^ (-a - 1)) .* exp(-b ./ x(pos));
        end

        function p = lognCdf(x, mu, sigma)
        % LOGNCDF Lognormal cumulative distribution function.
        %   Inputs:  x - evaluation points; mu - log-mean; sigma - log-std (> 0).
        %   Outputs: p - CDF values, matching logncdf(x, mu, sigma) to < 1e-15.
            if nargin < 2, mu = 0; end
            if nargin < 3, sigma = 1; end
            p = zeros(size(x));
            pos = x > 0;
            p(pos) = 0.5 * erfc(-(log(x(pos)) - mu) ./ (sigma * sqrt(2)));
        end

        function r = gammaRnd(a, scale)
        % GAMMARND Exact Marsaglia-Tsang (2000) Gamma(shape=a, scale) draw.
        %   Inputs:  a - shape (> 0); scale - scale (> 0).
        %   Outputs: r - scalar Gamma variate.
            if a < 1
                r = bankpanic.utils.pdfs.gammaRnd(a + 1, scale) * (rand() ^ (1 / a));
                return;
            end
            d = a - 1 / 3;
            c = 1 / sqrt(9 * d);
            while true
                x = randn();
                v = 1 + c * x;
                if v <= 0, continue; end
                v = v^3;
                u = rand();
                if u < 1 - 0.0331 * (x^4)
                    r = d * v * scale;
                    return;
                end
                if log(u) < 0.5 * x^2 + d * (1 - v + log(v))
                    r = d * v * scale;
                    return;
                end
            end
        end

        function r = betaRnd(a, b)
        % BETARND Exact Beta(a, b) draw via ratio of independent Gamma variates.
        %   Inputs:  a, b - shape parameters (> 0).
        %   Outputs: r - scalar Beta variate in (0, 1).
            x = bankpanic.utils.pdfs.gammaRnd(a, 1);
            y = bankpanic.utils.pdfs.gammaRnd(b, 1);
            r = x / (x + y);
        end
    end
end
