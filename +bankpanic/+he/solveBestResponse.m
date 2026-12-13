function br = solveBestResponse(p, eqRes, kgrid)
% SOLVEBESTRESPONSE Compute the period-1 best-response mapping in the HE model.
%
% Purpose:
%   Across a grid of aggregate household capital holdings kgrid (default
%   0:0.001:1), solves aggregate continuation prices/effort and the
%   individual banker's optimal deposit/capital/effort response, plus the
%   newborn entrant open-circle deposit level at D = 0 (Section II, Figure 9
%   and Online Appendix Section B of Christiano, Dalgic, and Li, 2022).
%
% Inputs:
%   p     - Parameter struct from bankpanic.he.defaultParams().
%   eqRes - Equilibrium struct from bankpanic.he.solveEquilibria().
%   kgrid - Optional 1 x N grid of aggregate K_1^h (default 0:0.001:1).
%
% Outputs:
%   br    - Struct containing all plotted grid vectors (kgrid, dgrid,
%           kchoice, echoice, Vchoice, V1choice, Vss, ess, estar, dstar,
%           Nstar, Rstar, Rbstar, Rgstar, Q1star, pstar, c1star, c2star,
%           Z2hatstar, dchoice, Rdbstar, Rdgstar, pi_echoice, ind0, ind1,
%           indm1, indeq) and newborn entrant fields (N_new, d_new, phi_new,
%           kchoice_new, echoice_new, Vchoice_new).

if nargin < 3 || isempty(kgrid)
    kgrid = 0:0.001:1;
end
kgrid = kgrid(:)';
nK = numel(kgrid);

estar   = nan(1, nK); dstar  = nan(1, nK); Nstar  = nan(1, nK);
Rstar   = nan(1, nK); Rbstar = nan(1, nK); Rgstar = nan(1, nK);
Q1star  = nan(1, nK); pstar  = nan(1, nK); c1star = nan(1, nK);
c2star  = nan(1, nK); Vstar  = nan(1, nK); ess    = nan(1, nK);
pss     = nan(1, nK); Vss    = nan(1, nK);
kchoice = nan(1, nK); echoice = nan(1, nK); Vchoice = nan(1, nK);

for j = 1:nK
    k1h = kgrid(j);
    agg = bankpanic.he.solveAggregateEffort(k1h, p);
    estar(j)  = agg.e1;   Q1star(j) = agg.Q1;  Rstar(j)  = agg.R1;
    Rbstar(j) = agg.Rb;   Rgstar(j) = agg.Rg;  Nstar(j)  = agg.N1;
    dstar(j)  = agg.d1;   c1star(j) = agg.c1;  c2star(j) = agg.c2;
    pstar(j)  = agg.prob; Vstar(j)  = agg.V1;  ess(j)    = agg.ess;
    pss(j)    = agg.pss;  Vss(j)    = agg.Vss;

    if j == 1
        [kchoice(j), echoice(j), Vchoice(j)] = bankpanic.he.solveIndividualChoice( ...
            k1h, estar(j), Rstar(j), Rgstar(j), Rbstar(j), Nstar(j), Q1star(j), p.abar, p.bbar);
    elseif k1h < 0.9 || Nstar(j) == 0
        [kchoice(j), echoice(j), Vchoice(j)] = bankpanic.he.solveIndividualChoice( ...
            kchoice(j - 1), echoice(j - 1), Rstar(j), Rgstar(j), Rbstar(j), Nstar(j), Q1star(j), p.abar, p.bbar);
    else
        [kchoice(j), echoice(j), Vchoice(j)] = bankpanic.he.solveContract.solveGivenNetWorth( ...
            kchoice(j - 1), echoice(j - 1), Rstar(j), Rgstar(j), Rbstar(j), Nstar(j), Q1star(j), p.abar, p.bbar, p.beta);
    end
end

% Apply outside option (self-financing when Vss > Vchoice)
V1choice = Vchoice;
e1choice = echoice;
k1choice = kchoice;

useOutside = Vss > Vchoice;
kchoice(useOutside) = 1 - Nstar(useOutside) ./ Q1star(useOutside);
echoice(useOutside) = ess(useOutside);
Vchoice(useOutside) = Vss(useOutside);

dchoice   = Q1star .* (1 - kchoice) - Nstar;
dgrid     = Q1star .* (1 - kgrid)   - Nstar;
Z2hatstar = p.Z2 .* (pstar .* exp(p.g1) + (1 - pstar) .* exp(p.b1));

% Newborn entrant open circle at D = 0 (Note 85: xi = 0.0011487 / 1.7 / 0.0176)
N_new = eqRes.norun.N1 * (0.0011487 / 1.7 / 0.0176);
[kchoice_new, echoice_new, Vchoice_new] = bankpanic.he.solveIndividualChoice( ...
    0.5, eqRes.norun.e1, Rstar(end), Rgstar(end), Rbstar(end), N_new, Q1star(end), p.abar, p.bbar);

p_new   = p.abar + p.bbar * echoice_new;
d_new   = (1 - kchoice_new) * Q1star(end) - N_new;
phi_new = (N_new + d_new) / N_new;
Rdb_new = Rbstar(end) * (N_new + d_new) / d_new;
Rdg_new = (Rstar(end) - (1 - p_new) * Rdb_new) / p_new;

% Derived series & regime indices for Figure 9
ereqd = kgrid - kchoice;
ind2  = find(abs(diff(sign(ereqd))) == 2);
indeq = [ind2, nK];

Rdbstar = Rbstar .* (Nstar + dstar) ./ dstar;
Rdgstar = (Rstar - (1 - pstar) .* Rdbstar) ./ pstar;

ind0  = find(Vss <= V1choice & Vss > 0);
ind1  = find(Vss > V1choice);
indm1 = find(Vss == 0);

pchoice    = p.abar + p.bbar .* echoice;
pi_echoice = pchoice .* Rgstar + (1 - pchoice) .* Rbstar - 0.5 .* Rstar .* (echoice .^ 2);

br = struct( ...
    'kgrid', kgrid, 'dgrid', dgrid, 'kchoice', kchoice, 'echoice', echoice, ...
    'Vchoice', Vchoice, 'V1choice', V1choice, 'e1choice', e1choice, 'k1choice', k1choice, ...
    'Vss', Vss, 'ess', ess, 'pss', pss, 'estar', estar, 'dstar', dstar, ...
    'Nstar', Nstar, 'Rstar', Rstar, 'Rbstar', Rbstar, 'Rgstar', Rgstar, ...
    'Q1star', Q1star, 'pstar', pstar, 'c1star', c1star, 'c2star', c2star, ...
    'Vstar', Vstar, 'Z2hatstar', Z2hatstar, 'dchoice', dchoice, ...
    'Rdbstar', Rdbstar, 'Rdgstar', Rdgstar, 'pi_echoice', pi_echoice, ...
    'ind0', ind0, 'ind1', ind1, 'indm1', indm1, 'indeq', indeq, ...
    'N_new', N_new, 'kchoice_new', kchoice_new, 'echoice_new', echoice_new, ...
    'Vchoice_new', Vchoice_new, 'd_new', d_new, 'phi_new', phi_new, ...
    'p_new', p_new, 'Rdb_new', Rdb_new, 'Rdg_new', Rdg_new);
end
