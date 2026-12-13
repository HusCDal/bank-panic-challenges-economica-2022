function res = solveEquilibria(p)
% SOLVEEQUILIBRIA Solve all three equilibria and entrant contract in the HE model.
%
% Purpose:
%   Computes the no-run, partial-run, and annihilation-run period-1
%   equilibria (Table 4 of Christiano, Dalgic, and Li, 2022), verifies
%   participation and bad-state cash constraints, and computes the
%   scale-invariant contract (V(N)/N, leverage phi, effort e, interest
%   rates) for a banker entering with positive net worth during an
%   annihilation run (Section II, p. S232).
%
% Inputs:
%   p   - Parameter struct from bankpanic.he.defaultParams().
%
% Outputs:
%   res - Struct with fields:
%           norun        - No-run equilibrium struct.
%           partial      - Partial-run equilibrium struct.
%           annihilation - Annihilation-run equilibrium struct.
%           constraints  - Constraint verification struct (valid, V1, Vss, Vsave, badcash).
%           entrant      - Scale-invariant entrant contract struct in annihilation run.

opts = optimoptions('fsolve', 'Algorithm', 'levenberg-marquardt', ...
    'StepTolerance', 1e-12, 'FunctionTolerance', 1e-12, ...
    'OptimalityTolerance', 1e-12, 'Display', 'off');

eqFun = @(k1h) period1Residual(k1h, p);

% 1. No-run equilibrium
[k1h_nr, fval, flag] = fsolve(eqFun, 0.5, opts);
if ~(max(abs(fval)) < 1e-10 || flag > 0)
    error('bankpanic:he:NoRunFailed', 'Failed to solve no-run equilibrium.');
end
norun = bankpanic.he.solveAggregateEffort(k1h_nr, p);

% 2. Partial-run equilibrium
[k1h_pr, fval, flag] = fsolve(eqFun, 0.9, opts);
if ~(max(abs(fval)) < 1e-10 || flag > 0)
    error('bankpanic:he:PartialRunFailed', 'Failed to solve partial-run equilibrium.');
end
partial = bankpanic.he.solveAggregateEffort(k1h_pr, p);

% 3. Annihilation-run equilibrium (k1h = 1)
annih = bankpanic.he.solveAggregateEffort(1, p);

% 4. Verify outside-option and bad-state cash constraints in no-run equilibrium
constraints = checkNoRunConstraints(norun, p);
if ~constraints.valid
    error('bankpanic:he:ConstraintViolation', 'No-run equilibrium violated feasibility constraints.');
end

% 5. Optimal contract for positive-net-worth entrant in annihilation run (p. S232)
[phi_ch, e_ch, VN_ch] = bankpanic.he.solveContract.solveScaleInvariant( ...
    100, 0.1, annih.R1, annih.Rg, annih.Rb, p.abar, p.bbar, p.beta);

p_ch   = p.abar + p.bbar * e_ch;
Rdb_ch = annih.Rb * phi_ch / (phi_ch - 1);
Rdg_ch = (annih.R1 - (1 - p_ch) * Rdb_ch) / p_ch;

ess_new  = min((1 / annih.R1) * p.bbar * (annih.Rg - annih.Rb), p.ebar);
pss_new  = min(p.abar + p.bbar * ess_new, 1);
VNss_new = (1 / annih.R1) * (pss_new * annih.Rg + (1 - pss_new) * annih.Rb) - 0.5 * ess_new^2;

if (Rdg_ch < annih.Rg) && (VN_ch > VNss_new)
    phi_new = phi_ch;
    e_new   = e_ch;
    VN_new  = VN_ch;
else
    phi_new = 1;
    e_new   = ess_new;
    VN_new  = VNss_new;
end

entrant = struct( ...
    'VN_new',  VN_new, ...
    'e_new',   e_new, ...
    'p_new',   p.abar + p.bbar * e_new, ...
    'phi_new', phi_new, ...
    'Rdg_new', Rdg_ch, ...
    'Rdb_new', Rdb_ch, ...
    'Rgst',    annih.Rg, ...
    'Rbst',    annih.Rb, ...
    'R1star',  annih.R1);

res = struct('norun', norun, 'partial', partial, 'annihilation', annih, ...
    'constraints', constraints, 'entrant', entrant);
end

function er = period1Residual(k1h, p)
agg = bankpanic.he.solveAggregateEffort(k1h, p);
[kch, ech, Vch] = bankpanic.he.solveIndividualChoice( ...
    k1h, agg.e1, agg.R1, agg.Rg, agg.Rb, agg.N1, agg.Q1, p.abar, p.bbar);
if agg.Vss > Vch
    ech = agg.ess;
    kch = 1 - agg.N1 / agg.Q1;
end
er = [ech - agg.e1, kch - k1h];
end

function chk = checkNoRunConstraints(eq, p)
prob    = p.abar + eq.e1 * p.bbar;
V1      = (1 / eq.R1) * ((prob * eq.Rg + (1 - prob) * eq.Rb) * (eq.N1 + eq.d1) - eq.R1 * eq.d1) ...
          - 0.5 * (eq.N1 + eq.d1) * eq.e1^2;
Vsave   = eq.N1;
badcash = (eq.N1 + eq.d1) * eq.Rb / eq.d1 - eq.R1;
valid   = (V1 >= eq.Vss) && (V1 >= Vsave) && (badcash < 0);
chk = struct('valid', valid, 'V1', V1, 'Vss', eq.Vss, 'Vsave', Vsave, 'badcash', badcash);
end
