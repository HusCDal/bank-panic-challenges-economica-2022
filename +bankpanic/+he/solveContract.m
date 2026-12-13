classdef solveContract
% SOLVECONTRACT Loan contract FOC/IC residuals and 2D solvers for the HE model.
%
% Purpose:
%   Groups the two equivalent formulations of the hidden-effort bank loan
%   contract problem (Section II, Definition 2 and Note 89 of Christiano,
%   Dalgic, and Li, 2022):
%     (1) Unscaled (e, d) formulation given positive net worth N1.
%     (2) Scale-invariant (e, phi) formulation independent of N1 > 0.
%
% Inputs:
%   See static method signatures below.
%
% Outputs:
%   See static method return values below.

    methods (Static)
        function err = residualD(e1, d1, N1, R1, Rg1, Rb1, abar, bbar, beta, m)
        % RESIDUALD 2-equation contract residual in (e1, d1).
            p1  = abar + bbar * e1;
            eta = (-beta * m * (p1 * Rg1 + (1 - p1) * Rb1 - R1) + 0.5 * e1^2) ...
                  / (e1 - beta * m * bbar * (Rg1 - Rb1 - (R1 - Rb1) / p1));
            er1 = e1 - beta * m * bbar * (Rg1 - Rb1 + (Rb1 - R1 * d1 / (N1 + d1)) / p1);
            er3 = beta * m * bbar * (Rg1 - Rb1) - e1 ...
                  + eta * (1 - beta * m * (bbar / p1)^2 * (R1 * d1 / (N1 + d1) - Rb1));
            err = [er1, er3];
        end

        function err = residualPhi(e1, phi, R1, Rg1, Rb1, abar, bbar, beta, m)
        % RESIDUALPHI 2-equation scale-invariant contract residual in (e1, phi).
            p1  = abar + bbar * e1;
            eta = (-beta * m * (p1 * Rg1 + (1 - p1) * Rb1 - R1) + 0.5 * e1^2) ...
                  / (e1 - beta * m * bbar * (Rg1 - Rb1 - (R1 - Rb1) / p1));
            er1 = e1 - beta * m * bbar * (Rg1 - Rb1 + (Rb1 - R1 * (phi - 1) / phi) / p1);
            er3 = beta * m * bbar * (Rg1 - Rb1) - e1 ...
                  + eta * (1 - beta * m * (bbar / p1)^2 * (R1 * (phi - 1) / phi - Rb1));
            err = [er1, er3];
        end

        function [kchoice, echoice, Vchoice] = solveGivenNetWorth(kguess, eguess, R1, Rg, Rb, N1, Q1, abar, bbar, beta)
        % SOLVEGIVENNETWORTH Solve optimal (kchoice, echoice, Vchoice) via 2D fsolve on (e, d).
            opts = optimoptions('fsolve', 'Algorithm', 'levenberg-marquardt', ...
                'StepTolerance', 1e-12, 'FunctionTolerance', 1e-12, ...
                'OptimalityTolerance', 1e-12, 'Display', 'off');
            fun = @(X) bankpanic.he.solveContract.residualD(X(1), X(2), N1, R1, Rg, Rb, abar, bbar, beta, 1 / (R1 * beta));
            [sol, fval, flag] = fsolve(fun, [eguess, (1 - kguess) * Q1 - N1], opts);
            if flag > 0 && max(abs(fval)) < 1e-6
                echoice = sol(1);
                d1      = sol(2);
                kchoice = 1 - (N1 + d1) / Q1;
                p       = min(abar + bbar * echoice, 1);
                Vchoice = (1 / R1) * ((p * Rg + (1 - p) * Rb) * (N1 + d1) - R1 * d1) ...
                          - 0.5 * (N1 + d1) * echoice^2;
            else
                error('bankpanic:he:ContractSolveFailed', ...
                    '2D contract solve (e, d) failed: flag=%d, max|fval|=%.3e.', flag, max(abs(fval)));
            end
        end

        function [phichoice, echoice, VNchoice] = solveScaleInvariant(phiguess, eguess, R1, Rg, Rb, abar, bbar, beta)
        % SOLVESCALEINVARIANT Solve optimal (phi, e, V/N) independent of N > 0.
            opts = optimoptions('fsolve', 'Algorithm', 'levenberg-marquardt', ...
                'StepTolerance', 1e-12, 'FunctionTolerance', 1e-12, ...
                'OptimalityTolerance', 1e-12, 'Display', 'off');
            fun = @(X) bankpanic.he.solveContract.residualPhi(X(1), X(2), R1, Rg, Rb, abar, bbar, beta, 1 / (R1 * beta));
            [sol, fval, flag] = fsolve(fun, [eguess, phiguess], opts);
            if flag > 0 && max(abs(fval)) < 1e-6
                echoice   = sol(1);
                phichoice = sol(2);
                p         = min(abar + bbar * echoice, 1);
                VNchoice  = (1 / R1) * ((p * Rg + (1 - p) * Rb) * phichoice - R1 * (phichoice - 1)) ...
                            - 0.5 * phichoice * echoice^2;
            else
                error('bankpanic:he:ScaleInvariantSolveFailed', ...
                    '2D scale-invariant contract solve failed: flag=%d, max|fval|=%.3e.', flag, max(abs(fval)));
            end
        end
    end
end
