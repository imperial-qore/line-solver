% A fluid stochastic Petri net: an on-off source feeding a fluid buffer.
%
% A FLUID place holds one real level instead of tokens (Place.setFluid). The
% transitions move it: a FLOW changes the level continuously while its mode runs
% (setFluidRate, per running server), an IMPULSE jumps it when the mode fires
% (setFluidImpulse), a GUARD enables a mode only while the level is on one side
% of a threshold (setFluidGuard), and a level-dependent multiplier re-times an
% exponential mode (setFluidRateDependence). The level stays in [0, B]: an empty
% place passes on what it receives, a full one admits what it releases.
%
% Two solvers answer such a net:
%
%   * SolverFLD 'dae' solves the level as one more coordinate of the same
%     mean-field drift it solves the marking with, and the two bounds as rows of
%     its active set. A level the fixed point pins to a bound is reported there
%     (fluid_boundary='reflect'), or replaced by the mean of a reflected Brownian
%     motion with the net inflow's drift and variance rate
%     (fluid_boundary='diffusion'), which is what a stable buffer's level is.
%   * SolverSSA simulates the piecewise-deterministic sample path on its NRM
%     Petri runner: levels move linearly between firings, and guard crossings
%     and bound hits are scheduled events.

clear model Poff Pon Buf Ton Toff jc R

%% -- the classical on-off buffer, against its exact solution ----------------
% A single token toggles between Off and On: it switches on at rate a and off
% at rate b. While Off the buffer drains at c; while On it fills at r - c. With
% a = 1, b = 2, r = 3, c = 1.5 the mean inflow r*a/(a+b) = 1 is below c.
a = 1; b = 2; r = 3; c = 1.5;
model = Network('spn_fluid_onoff');
Poff = Place(model, 'Off');
Pon = Place(model, 'On');
Buf = Place(model, 'Buf');
Buf.setFluid(true);
Buf.setFluidCapacity(2);
Ton = Transition(model, 'Ton');
Toff = Transition(model, 'Toff');
jc = ClosedClass(model, 'Source', 1, Poff);

m1 = Ton.addMode('switchOn');
Ton.setDistribution(m1, Exp(a));
Ton.setEnablingConditions(m1, jc, Poff, 1);
Ton.setFiringOutcome(m1, jc, Pon, 1);
Ton.setFluidRate(m1, Buf, -c);        % runs while Off: the buffer drains

m2 = Toff.addMode('switchOff');
Toff.setDistribution(m2, Exp(b));
Toff.setEnablingConditions(m2, jc, Pon, 1);
Toff.setFiringOutcome(m2, jc, Poff, 1);
Toff.setFluidRate(m2, Buf, r - c);    % runs while On: the buffer fills

R = model.initRoutingMatrix();
R{1,1}(Poff, Ton) = 1; R{1,1}(Ton, Pon) = 1;
R{1,1}(Pon, Toff) = 1; R{1,1}(Toff, Poff) = 1;
model.link(R);
Poff.setState(1);
Pon.setState(0);

% The fixed point pins a stable buffer to its empty level; the diffusion
% refinement reports the level its fluctuations hold it at.
AvgTableReflect = SolverFLD(model, 'method', 'dae').getAvgTable()
options = SolverFLD.defaultOptions;
options.method = 'dae';
options.config.fluid_boundary = 'diffusion';
AvgTableDiffusion = SolverFLD(model, options).getAvgTable()
AvgTableSSA = SolverSSA(model, 'samples', 2e5, 'seed', 23000).getAvgTable()

% The exact mean level (Anick-Mitra-Sondhi, one source): F(x) = c0*pi + k*v*e^(z*x)
% on [0, B), with z the nonzero root of det(Q - z*Rd) = 0, no On mass at 0 and no
% Off mass at B.
B = Buf.getFluidCapacity();
Q = [-a a; b -b];
Rd = diag([-c, r - c]);
pi0 = [b a] / (a + b);
z = a/c - b/(r - c);
v = null((Q - z*Rd)')';
v = v / sum(v);
sol = [pi0(2) v(2); pi0(1) v(1)*exp(z*B)] \ [0; pi0(1)];
exactLevel = B - (sol(1)*B + sol(2)*sum(v)*(exp(z*B) - 1)/z);
fprintf('exact mean buffer level: %.6f\n', exactLevel);

%% -- a level guard and an impulse --------------------------------------------
% The source may switch on only while the buffer holds at most 1, each switch-off
% dumps 0.2 into it, and it drains at 0.5 while Off: the guard now binds, and
% the level settles at the threshold. The transient starts from a level of 3.
gmodel = Network('spn_fluid_guard');
Goff = Place(gmodel, 'Off');
Gon = Place(gmodel, 'On');
Gbuf = Place(gmodel, 'Buf');
Gbuf.setFluid(true);
Gbuf.setFluidCapacity(5);
Gbuf.setFluidLevel(3);
Gt1 = Transition(gmodel, 'Ton');
Gt2 = Transition(gmodel, 'Toff');
gc = ClosedClass(gmodel, 'Source', 1, Goff);

g1 = Gt1.addMode('switchOn');
Gt1.setDistribution(g1, Exp(1));
Gt1.setEnablingConditions(g1, gc, Goff, 1);
Gt1.setFiringOutcome(g1, gc, Gon, 1);
Gt1.setFluidGuard(g1, Gbuf, '<=', 1);
g0 = Gt1.addMode('idle');             % carries the drain, unguarded
Gt1.setDistribution(g0, Exp(1));
Gt1.setEnablingConditions(g0, gc, Goff, 1);
Gt1.setFiringOutcome(g0, gc, Goff, 1);
Gt1.setFluidRate(g0, Gbuf, -0.5);

g2 = Gt2.addMode('switchOff');
Gt2.setDistribution(g2, Exp(2));
Gt2.setEnablingConditions(g2, gc, Gon, 1);
Gt2.setFiringOutcome(g2, gc, Goff, 1);
Gt2.setFluidRate(g2, Gbuf, 2.5);
Gt2.setFluidImpulse(g2, Gbuf, 0.2);

Rg = gmodel.initRoutingMatrix();
Rg{1,1}(Goff, Gt1) = 1; Rg{1,1}(Gt1, Gon) = 1; Rg{1,1}(Gt1, Goff) = 1;
Rg{1,1}(Gon, Gt2) = 1; Rg{1,1}(Gt2, Goff) = 1;
gmodel.link(Rg);
Goff.setState(1);
Gon.setState(0);

AvgTableGuardFLD = SolverFLD(gmodel, 'method', 'dae').getAvgTable()
AvgTableGuardSSA = SolverSSA(gmodel, 'samples', 2e5, 'seed', 23000).getAvgTable()

% The level drains at 0.5 from 3 to the guard, reaching it at t = 4, then holds.
fld = SolverFLD(gmodel, 'method', 'dae', 'timespan', [0 10]);
QNt = fld.getTranAvg();
level = QNt{Gbuf.index, 1};
fprintf('level at t = %g: %.4f, at t = %g: %.4f\n', level.t(1), level.metric(1), ...
    level.t(end), level.metric(end));
