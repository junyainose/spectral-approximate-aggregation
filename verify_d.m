%% verify_d.m
% Numerical verification of the (d) lemmas (run AFTER master_run.m):
%   C1  PE-vs-GE interlacing: slow spectrum of the price-frozen KFE
%       operator A' vs the full reduced generator L. Claim: branch moves
%       by at most O(ladder spacing) under the (low-rank) GE feedback.
%   C2  1-D homogenized operator (KINETIC form, zero-flux) reproduces the
%       branch: edge, spacing, anharmonicity, node counts.
%   C3  Edge formula mu1 = |sbar'(a*)| across all 13 sweep points.
%   C4  Validity prediction: 1-D vs full ladder divergence sets in where
%       mixing length ~ eigenfunction wavelength.
%
% Inputs: canonical_results.mat (from master_run.m)

clear; clc; close all;
load canonical_results.mat R base

bl  = R.baseline;
par = bl.par;
I = par.I;  n = 2*I;  a = par.a;  da = par.da;
lam = par.la;  lamp = sum(lam);
piU = lam(2)/lamp;  piE = lam(1)/lamp;

%% ---- rebuild steady state policies at baseline ----
[r, w, V0, g0, cpol] = eq_with_policy(par);
sU = w*par.z(1) + r*a - cpol(:,1);
sE = w*par.z(2) + r*a - cpol(:,2);
sbar = piU*sU + piE*sE;
dels = sU - sE;

%% ================= C1: PE vs GE interlacing =================
[A0,~,~] = buildA(V0, r, w, par);
evPE = eig(full(A0'));                      % price-frozen KFE generator
nslow = 15;
muL  = slow_ladder(bl.evL, nslow);
muPE = slow_ladder(evPE,  nslow);
spc  = abs(diff(muL));  spc = median(spc);  % ladder spacing scale
fprintf('================ C1: PE vs full-L branch ================\n');
fprintf('%4s %12s %12s %14s\n','n','mu (full L)','mu (PE)','|diff|/spacing');
for k = 1:nslow
    fprintf('%4d %12.6f %12.6f %14.3f\n', k, muL(k), muPE(k), abs(muL(k)-muPE(k))/spc);
end
fprintf('PASS if |diff|/spacing = O(1) or less (interlacing bound).\n');

%% ================= C2: 1-D homogenized operator =================
% kinetic form: dt f = -d_a[ sbar f ] + d_a[ (dels/lamp) d_a( piU*piE*dels*f ) ]
% zero-flux FV discretization on the same grid.
% CORRECT TARGET: the homogenization approximates the PRICE-FROZEN (PE)
% operator. Difference to full L is the GE shift, quantified separately.
L1 = build_L1(a, da, sbar, dels, lamp, piU, piE);
ev1 = eig(full(L1));
mu1D = slow_ladder(ev1, nslow);
fprintf('\n================ C2: 1-D reduction vs PE branch ================\n');
fprintf('%4s %12s %12s %12s %10s %10s\n','n','mu (PE)','mu (1-D)','mu (full L)','1D vs PE','GE shift');
reldiff = zeros(nslow,1);
for k = 1:nslow
    reldiff(k) = abs(mu1D(k)-muPE(k))/abs(muPE(k));
    geshift    = abs(muL(k)-muPE(k))/abs(muPE(k));
    fprintf('%4d %12.6f %12.6f %12.6f %9.1f%% %9.1f%%\n', ...
        k, muPE(k), mu1D(k), muL(k), 100*reldiff(k), 100*geshift);
end
fprintf('imag parts of 1-D slow modes (emergent detailed balance => 0): max = %.2e\n', ...
    max(abs(imag(slow_ladder_raw(ev1, nslow)))));

%% ================= C3: edge across sweeps, three-way =================
% Per point: mu1 from full L (canonical), mu1 from PE operator, mu1 from
% the 1-D homogenized operator, and the harmonic-approx |sbar'(a*)|.
% MAIN TEST: mu1(1D)/mu1(PE) ~ 1 uniformly (homogenization explains the
% branch edge). |sbar'(a*)| is reported as the (asymptotic, gap->large)
% harmonic formula and is EXPECTED to fail near the knife edge.
fprintf('\n================ C3: edge, three-way comparison ================\n');
P = [R.A, R.B, R.C];  P = P([P.ok]);
fprintf('%6s %6s %8s %11s %11s %11s %11s %8s %8s %8s\n', ...
    'sweep','b_rep','rho','mu1(L)','mu1(PE)','mu1(1D)','|sbar''|','1D/PE','L/PE','sb''/PE');
res = zeros(numel(P),4);
for k = 1:numel(P)
    pk = P(k).par;
    [rk, wk, ~, ~, ck, Ak] = eq_with_policy(pk);
    lampk = sum(pk.la);
    piUk = pk.la(2)/lampk;  piEk = pk.la(1)/lampk;
    ak = pk.a;  dak = pk.da;
    sUk = wk*pk.z(1) + rk*ak - ck(:,1);
    sEk = wk*pk.z(2) + rk*ak - ck(:,2);
    sbk = piUk*sUk + piEk*sEk;
    dlk = sUk - sEk;
    [~, slope] = zero_cross(ak, sbk);
    muPEk = slow_ladder(eig(full(Ak')), 1);
    L1k   = build_L1(ak, dak, sbk, dlk, lampk, piUk, piEk);
    mu1Dk = slow_ladder(eig(full(L1k)), 1);
    res(k,:) = [abs(P(k).mu1), abs(muPEk), abs(mu1Dk), abs(slope)];
    fprintf('%6s %6.2f %8.4f %11.5f %11.5f %11.5f %11.5f %8.3f %8.3f %8.3f\n', ...
        P(k).sweep, pk.b_rep, pk.rho, abs(P(k).mu1), abs(muPEk), abs(mu1Dk), ...
        abs(slope), abs(mu1Dk)/abs(muPEk), abs(P(k).mu1)/abs(muPEk), abs(slope)/abs(muPEk));
end
fprintf(['PASS if 1D/PE ~ 1 uniformly; sb''/PE is expected to drift off near the edge.\n' ...
         'L/PE = GE amplification of the branch edge (rank-1 feedback):\n' ...
         '  two-factor decomposition  mu1(L)/gap = [L/PE] x [mu1(PE)/gap]\n' ...
         '  (GE factor ~4/3, flat along sweep A; well factor ~7, flat along sweep C).\n']);

figure(1)
subplot(1,2,1)
loglog(res(:,2), res(:,3), 'ko', 'MarkerSize', 8); hold on
loglog([min(res(:,2)) max(res(:,2))],[min(res(:,2)) max(res(:,2))],'r--');
grid on; xlabel('|\mu_1| (PE)'); ylabel('|\mu_1| (1-D homogenized)');
title('C3 main: 1-D reduction vs PE edge')
subplot(1,2,2)
loglog(res(:,2), res(:,4), 'ko', 'MarkerSize', 8); hold on
loglog([min(res(:,2)) max(res(:,2))],[min(res(:,2)) max(res(:,2))],'r--');
grid on; xlabel('|\mu_1| (PE)'); ylabel('|sbar''(a*)| (harmonic approx)');
title('C3 aux: harmonic formula (asymptotic only)')

%% ================= C4: validity range prediction =================
% mixing length vs eigenfunction wavelength; predicted divergence onset
ell = abs(dels)/lamp;                        % mixing length profile
[astar0, ~] = zero_cross(a, sbar);
ell_star = interp1(a, ell, astar0);
% wavelength of 1-D mode n: median node spacing * 2
[V1,D1] = eig(full(L1));
[~,o1]  = sort(abs(real(diag(D1))));
fprintf('\n================ C4: validity range ================\n');
fprintf('mixing length at a* : %.2f asset units\n', ell_star);
fprintf('%4s %12s %12s %12s\n','n','wavelength','ell/wavelen','rel diff');
for k = 2:min(12,nslow)                      % skip zero mode
    phi = real(V1(:,o1(k)));
    nodes = a(abs(diff(sign(phi)))>0);
    if numel(nodes) >= 2, wl = 2*median(diff(nodes)); else, wl = NaN; end
    fprintf('%4d %12.1f %12.3f %11.1f%%\n', k-1, wl, ell_star/wl, 100*reldiff(k));
end
fprintf('PREDICTION: rel diff grows where ell/wavelength approaches O(1).\n');

save('verify_d_results.mat','muL','muPE','mu1D','res','ell_star');
fprintf('\nsaved -> verify_d_results.mat\n');

%% ================= local functions =================
function L1 = build_L1(a, da, sbar, dels, lamp, piU, piE)
% 1-D homogenized operator, KINETIC operator ordering (do not reshuffle
% into Ito form: the O(d_a D) noise-induced drift matters at this order):
%   dt f = -d_a[ sbar f ] + d_a[ (dels/lamp) d_a( piU*piE*dels * f ) ]
% zero-flux finite volume, upwind advection.
    I = numel(a);
    u_of_f = piU*piE*dels;
    L1 = sparse(I,I);
    sb_f = 0.5*(sbar(1:end-1) + sbar(2:end));
    dl_f = 0.5*(dels(1:end-1) + dels(2:end));
    for i = 1:I-1
        if sb_f(i) > 0, adv = sparse(1,[i i+1],[sb_f(i) 0],1,I);
        else,           adv = sparse(1,[i i+1],[0 sb_f(i)],1,I);
        end
        dif = sparse(1,[i i+1], (dl_f(i)/lamp)*[u_of_f(i), -u_of_f(i+1)]/da, 1, I);
        Fface = adv + dif;
        L1(i,:)   = L1(i,:)   - Fface/da;
        L1(i+1,:) = L1(i+1,:) + Fface/da;
    end
end

function mu = slow_ladder(ev, k)
% k slowest nonzero real parts (sorted by |Re|), zero mode excluded
    ev = ev(abs(real(ev)) > 1e-7);
    [~,o] = sort(abs(real(ev)));
    mu = real(ev(o(1:k)));
end
function ev = slow_ladder_raw(ev, k)
    ev = ev(abs(real(ev)) > 1e-7);
    [~,o] = sort(abs(real(ev)));
    ev = ev(o(1:k));
end

function [astar, slope] = zero_cross(a, s)
% first downcrossing of sbar (target of the buffer stock)
    ix = find(s(1:end-1) > 0 & s(2:end) <= 0, 1, 'first');
    if isempty(ix)   % sbar may start negative near constraint; take last crossing
        ix = find(sign(s(1:end-1)) ~= sign(s(2:end)), 1, 'last');
    end
    t = s(ix)/(s(ix) - s(ix+1));
    astar = a(ix) + t*(a(ix+1)-a(ix));
    slope = (s(ix+1)-s(ix))/(a(ix+1)-a(ix));
end

function [r, w, V, g, cpol, Amat] = eq_with_policy(par)
    Ir = 60; crit_S = 1e-5;
    par.a  = linspace(par.amin, par.amax, par.I)';
    par.da = (par.amax-par.amin)/(par.I-1);
    r = min(0.012, 0.8*par.rho); rmin = 1e-4; rmax = 0.999*par.rho;
    for ir = 1:Ir
        KD = (par.al*par.Aprod/(r+par.d))^(1/(1-par.al))*par.z_ave;
        w  = (1-par.al)*par.Aprod*KD^par.al*par.z_ave^(-par.al);
        V  = solve_hjb(r, w, par);
        [Amat,cpol,~] = buildA(V, r, w, par);
        AT = Amat';  b = zeros(2*par.I,1);  b(1) = .1;
        AT(1,:) = [1, zeros(1,2*par.I-1)];
        gg = AT\b;  gg = gg/(sum(gg)*par.da);
        g  = [gg(1:par.I), gg(par.I+1:end)];
        K  = sum(sum(g.*[par.a,par.a]))*par.da;
        S  = K - KD;
        if S > crit_S,      rmax = r; r = 0.5*(r+rmin);
        elseif S < -crit_S, rmin = r; r = 0.5*(r+rmax);
        else, break
        end
    end
end

function [Amat, c, u] = buildA(V, r, w, par)
    I = par.I; da = par.da; a = par.a; z = par.z; la = par.la; ga = par.ga;
    aa = [a,a];  zz = ones(I,1)*z;
    dVf = zeros(I,2); dVb = zeros(I,2);
    dVf(1:I-1,:) = (V(2:I,:)-V(1:I-1,:))/da;
    dVf(I,:)     = (w*z + r.*a(I)).^(-ga);
    dVb(2:I,:)   = (V(2:I,:)-V(1:I-1,:))/da;
    dVb(1,:)     = (w*z + r.*a(1)).^(-ga);
    cf = dVf.^(-1/ga);  ssf = w*zz + r.*aa - cf;
    cb = dVb.^(-1/ga);  ssb = w*zz + r.*aa - cb;
    c0 = w*zz + r.*aa;
    If = ssf>0;  Ib = ssb<0;  I0 = 1-If-Ib;
    c  = cf.*If + cb.*Ib + c0.*I0;
    if ga==1, u = log(c); else, u = c.^(1-ga)/(1-ga); end
    X = -min(ssb,0)/da;  Y = -max(ssf,0)/da + min(ssb,0)/da;  Z = max(ssf,0)/da;
    A1 = spdiags(Y(:,1),0,I,I)+spdiags(X(2:I,1),-1,I,I)+spdiags([0;Z(1:I-1,1)],1,I,I);
    A2 = spdiags(Y(:,2),0,I,I)+spdiags(X(2:I,2),-1,I,I)+spdiags([0;Z(1:I-1,2)],1,I,I);
    Asw = [-speye(I)*la(1), speye(I)*la(1); speye(I)*la(2), -speye(I)*la(2)];
    Amat = [A1, sparse(I,I); sparse(I,I), A2] + Asw;
end

function V = solve_hjb(r, w, par)
    I = par.I; z = par.z; a = par.a; rho = par.rho; ga = par.ga;
    Delta = 1000; maxit = 200; crit = 1e-8;
    if ga==1
        V = [log(w*z(1)+r.*a), log(w*z(2)+r.*a)]/rho;
    else
        V = [(w*z(1)+r.*a).^(1-ga), (w*z(2)+r.*a).^(1-ga)]/((1-ga)*rho);
    end
    for it = 1:maxit
        [Amat,~,u] = buildA(V, r, w, par);
        Bm = (1/Delta + rho)*speye(2*I) - Amat;
        Vs = Bm\(u(:) + V(:)/Delta);
        chg = max(abs(Vs - V(:)));
        V = reshape(Vs, I, 2);
        if chg < crit, break, end
    end
end
