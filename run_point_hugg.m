function out = run_point_hugg(par)
%RUN_POINT_HUGG  Huggett (pure exchange, bond net supply Bbar) counterpart of run_point.
% Control economy for the alignment test. Inherits the saddle-path reduction,
% transfer function and R^2 machinery of run_point.m unchanged; only the
% economic block differs:
%   - No production. The price r is set by bond market clearing <a,g>=Bbar (not the MPK).
%   - The aggregate shock scales endowments e_j -> e_j(1+Z), Z an OU(thetaZ) process,
%     with the same persistence as in Aiyagari.
%
% Structural predictions (the code verifies these with built-in checks):
%   Clearing <a,g>=Bbar holds at every instant => mean capital <a,.> is conserved
%   by the dynamics (an emergent zero mode) => the transfer function G_a(w) is
%   identically zero, i.e. mean capital goes dark. L then carries two zero modes
%   (mass and capital). Linearizing clearing, dr = -<s,dg>/S_r, makes the saving
%   policy s_j(a)=psi_r the observable conjugate to the price.
%   Built-in checks confirm <1,B>~0 (mass conservation) and <a,B>~0 (capital dark).
%
% Required fields of par:
%   I, amin (= borrowing constraint phi < 0), amax, ga, rho, la(1x2),
%   e(1x2 endowments), thetaZ, Bbar(>0)
%   opts (optional): nw(100), eqonly(false)
%
% The default internal read-out is the saving policy (the conjugate, live
% observable). The Gnorm of the capital observable is reported alongside it to
% confirm the dark case. The full observable sweep is done in u10_final.m.

if ~isfield(par,'opts'), par.opts = struct(); end
nw     = getdef(par.opts,'nw',100);
eqonly = getdef(par.opts,'eqonly',false);

assert(par.Bbar > 1e-6, 'Bbar>0 required (bond net supply; nondegenerate clearing price)');
assert(par.amin < 0, 'amin (borrowing constraint phi) < 0 assumed');

par.a  = linspace(par.amin, par.amax, par.I)';
par.da = (par.amax - par.amin)/(par.I - 1);
ppi    = [par.la(2), par.la(1)]/(par.la(1)+par.la(2));   % stationary [pi_U, pi_E]
par.ppi = ppi;  par.e_ave = ppi*par.e(:);

out = struct(); out.par = par; out.ok = false;

%% ---- stationary equilibrium: bisect r to match <a,g>=Bbar ----
[r, V0, g0, Acap, conv, S_end] = solve_eq_hugg(par);
out.converged = conv;  out.r = r;  out.Acap = Acap;  out.S_end = S_end;
if ~conv
    warning('run_point_hugg: equilibrium r did not converge (<a,g>-Bbar=%.2e, r=%.4f)', S_end, r);
    return
end
par.r0 = r;                                  % warm start for the clearing Newton step
out.gap = par.rho - r;
out.tail = sum(sum(g0(round(0.95*par.I):end,:)))*par.da;
if out.tail > 1e-6
    warning('run_point_hugg: tail mass %.2e at amax=%g; consider raising amax', out.tail, par.amax);
end

% stationary consumption and saving policies (s = psi_r = price-conjugate observable)
[~, cpol] = buildA_hugg(V0, r, par.e, par);
aa2 = [par.a, par.a];  ee2 = ones(par.I,1)*par.e(:)';
spol = ee2 + r*aa2 - cpol;                   % I x 2 saving policy
out.cpol = cpol;  out.spol = spol;  out.V0 = V0;  out.g0 = g0;
out.agg_saving = sum(sum(spol.*g0))*par.da;   % ~0 at the stationary point
out.frac_constrained = sum(g0(1,:))*par.da;
if eqonly, out.ok = true; return, end

%% ---- augmented Jacobian [V; g; Z] (central differences) ----
I = par.I;  n = 2*I;  Ntot = 2*n + 1;
x0 = [V0(:); g0(:); 0];
J = zeros(Ntot,Ntot);
for jc = 1:Ntot
    h  = 1e-6*max(1, abs(x0(jc)));
    xp = x0; xp(jc) = xp(jc)+h;  xm = x0; xm(jc) = xm(jc)-h;
    J(:,jc) = (vecfield_hugg(xp,par) - vecfield_hugg(xm,par))/(2*h);
end

%% ---- saddle split -> L, B (same as run_point.m, with a looser tol0) ----
% In Huggett, L carries two marginal modes (mass and capital conservation).
% They sit far enough from the branch (mu1 ~ 3e-3), so tol0=1e-5 puts the
% marginal modes (|Re|~0) reliably on the stable side.
tol0 = 1e-5;
[U,T] = schur(J,'real');
evT = ordeig(T);
out.n_unstable = sum(real(evT) > tol0);
out.C0_ok = (out.n_unstable == n);
if ~out.C0_ok
    warning('run_point_hugg: C0 fails (unstable %d, expect %d)', out.n_unstable, n);
end
sel = real(evT) < tol0;
[US,~] = ordschur(U,T,sel);
Q = US(:,1:sum(sel));
Q2 = Q(n+1:end,:);
out.condQ2 = cond(Q2);
Haug = real(Q(1:n,:)/Q2);
Lh = J(n+1:end-1,1:n)*Haug + [J(n+1:end-1,n+1:end-1), J(n+1:end-1,end)];
L = Lh(:,1:n);   B = Lh(:,end);
out.L = L;  out.B = B;

%% ---- conservation-law checks (the core of the alignment test) ----
avec = [par.a; par.a];                       % capital observable (column, n x 1)
out.massB = ones(1,n)*B;                      % <1,B> : mass conservation -> ~0
out.capB  = (avec'*B)*par.da;                 % <a,B> : capital conserved (dark) -> ~0
evL = sort(abs(real(eig(L))));
out.evL_small3 = evL(1:3);                    % smallest three: expect two zero modes (mass, capital)
fprintf('  [conservation check] <1,B>=%.2e  <a,B>=%.2e  smallest 3 |Re eig L|=[%.2e %.2e %.2e]\n', ...
        out.massB, out.capB, evL(1), evL(2), evL(3));

%% ---- transfer function: default read-out = saving policy (conjugate, live), plus the capital Gnorm (dark) ----
svec = [spol(:,1); spol(:,2)];               % psi_r observable (n x 1)
wgrid = logspace(-5, 0.7, nw)';
Gc = zeros(nw,1);  Ga = zeros(nw,1);
for iw = 1:nw
    x = (1i*wgrid(iw)*speye(n) - L)\B;
    Gc(iw) = svec' * x * par.da;             % conjugate (saving policy)
    Ga(iw) = avec' * x * par.da;             % capital (to confirm the dark case)
end
out.wgrid = wgrid;  out.G = Gc;
SZ  = 2*par.thetaZ ./ (par.thetaZ^2 + wgrid.^2);
swz = sqrt(SZ);
out.Gnorm_conj    = sqrt(sum(SZ.*abs(Gc).^2));
out.Gnorm_capital = sqrt(sum(SZ.*abs(Ga).^2));
out.dark_ratio    = out.Gnorm_capital / out.Gnorm_conj;   % ~0 means capital is dark

%% ---- one-pole fit + R^2 (for the conjugate observable; same formulas as run_point.m) ----
agrid = -logspace(log10(2e-4), log10(0.5), 600);
yr = [real(Gc); imag(Gc)].*[swz; swz];
bestE = inf;
for a1 = agrid
    bas = 1./(1i*wgrid - a1);
    Ar  = [real(bas); imag(bas)].*[swz; swz];
    b1  = Ar\yr;
    E   = norm(yr - Ar*b1)/norm(yr);
    if E < bestE, bestE = E; out.alpha = a1; out.beta = b1; end
end
out.E1 = bestE;

y = 1i*wgrid.*Gc;
Areg = [[real(Gc);imag(Gc)],[ones(nw,1);zeros(nw,1)]].*[swz;swz];
yreg = [real(y);imag(y)].*[swz;swz];
ab = Areg\yreg;
out.R2 = 1 - sum((yreg-Areg*ab).^2)/sum(yreg.^2);

out.ok = true;
end

%% ================= local functions =================
function v = getdef(s,f,d), if isfield(s,f), v=s.(f); else, v=d; end, end

function [r, V, g, Acap, conv, S_end] = solve_eq_hugg(par)
% Stationary: bisect r to match <a,g>=Bbar (higher r -> more saving -> larger <a,g>).
% Precautionary saving is strong in Huggett and r*<0 is possible, so the lower
% bracket extends into negative rates.
    Ir = 80; crit_B = 1e-6;
    rmin = -0.02; rmax = 0.999*par.rho; r = 0.5*par.rho;
    conv = false; V=[]; g=[]; Acap=NaN; S_end=NaN;
    e0 = par.e;                                  % Z=0
    for ir = 1:Ir
        V = solve_hjb_hugg(r, e0, par);
        [Amat,~,~] = buildA_hugg(V, r, e0, par);
        AT = Amat';  b = zeros(2*par.I,1);  b(1) = .1;
        AT(1,:) = [1, zeros(1,2*par.I-1)];
        gg = AT\b;  gg = gg/(sum(gg)*par.da);
        g  = [gg(1:par.I), gg(par.I+1:end)];
        Acap = sum(sum(g.*[par.a,par.a]))*par.da;
        S_end = Acap - par.Bbar;
        if     Acap > par.Bbar + crit_B, rmax = r; r = 0.5*(r+rmin);
        elseif Acap < par.Bbar - crit_B, rmin = r; r = 0.5*(r+rmax);
        else,  conv = true; break
        end
    end
end

function r = clear_r_hugg(V, g, e_eff, par)
% Dynamic clearing: r(g,V,Z) solving aggregate saving sum_j int s_j(r) g_j da = 0.
% s is linear in r (c follows from V by the FOC, and only the upwind choice
% depends on r), so the Newton step r <- r - S/<a,g> (dS/dr ~ <a,g>) converges
% in a few iterations.
    a = par.a; da = par.da; aa = [a,a];
    ee = ones(par.I,1)*e_eff(:)';
    Acap = sum(sum(aa.*g))*da;
    r = par.r0;
    for it = 1:12
        [~, c] = buildA_hugg(V, r, e_eff, par);
        Ssav = sum(sum((ee + r*aa - c).*g))*da;
        dr = -Ssav/Acap;
        r = r + dr;
        if abs(dr) < 1e-13, break, end
    end
end

function F = vecfield_hugg(x, par)
    I = par.I;  n = 2*I;
    V = reshape(x(1:n), I, 2);
    g = reshape(x(n+1:2*n), I, 2);
    Zs = x(end);
    e_eff = par.e*(1+Zs);                         % aggregate endowment shock
    r = clear_r_hugg(V, g, e_eff, par);           % price endogenous via bond clearing
    [Amat,~,u] = buildA_hugg(V, r, e_eff, par);
    RV = u(:) + Amat*V(:) - par.rho*V(:);
    F = [-RV; Amat'*g(:); -par.thetaZ*Zs];
end

function [Amat, c, u] = buildA_hugg(V, r, e_eff, par)
    I = par.I; da = par.da; a = par.a; ga = par.ga; la = par.la;
    aa = [a,a];  ee = ones(I,1)*e_eff(:)';
    dVf = zeros(I,2); dVb = zeros(I,2);
    dVf(1:I-1,:) = (V(2:I,:)-V(1:I-1,:))/da;
    dVf(I,:)     = (e_eff(:)' + r*a(I)).^(-ga);
    dVb(2:I,:)   = (V(2:I,:)-V(1:I-1,:))/da;
    dVb(1,:)     = (e_eff(:)' + r*a(1)).^(-ga);    % boundary at the borrowing constraint a=phi
    cf = dVf.^(-1/ga);  ssf = ee + r*aa - cf;
    cb = dVb.^(-1/ga);  ssb = ee + r*aa - cb;
    c0 = ee + r*aa;
    If = ssf>0;  Ib = ssb<0;  I0 = 1-If-Ib;
    c  = cf.*If + cb.*Ib + c0.*I0;
    if ga==1, u = log(c); else, u = c.^(1-ga)/(1-ga); end
    X = -min(ssb,0)/da;  Y = -max(ssf,0)/da + min(ssb,0)/da;  Z = max(ssf,0)/da;
    A1 = spdiags(Y(:,1),0,I,I)+spdiags(X(2:I,1),-1,I,I)+spdiags([0;Z(1:I-1,1)],1,I,I);
    A2 = spdiags(Y(:,2),0,I,I)+spdiags(X(2:I,2),-1,I,I)+spdiags([0;Z(1:I-1,2)],1,I,I);
    Asw = [-speye(I)*la(1), speye(I)*la(1); speye(I)*la(2), -speye(I)*la(2)];
    Amat = [A1, sparse(I,I); sparse(I,I), A2] + Asw;
end

function V = solve_hjb_hugg(r, e_eff, par)
    I = par.I; a = par.a; rho = par.rho; ga = par.ga;
    Delta = 1000; maxit = 200; crit = 1e-8;
    % The initial guess is kept strictly increasing in a (so dV>0 even near r=0).
    % A floored positive rate rg and the shift (a-amin>=0) keep the c-proxy
    % positive and increasing.
    rg = max(r, 0.005);
    cg1 = e_eff(1) + rg*(a - par.amin);
    cg2 = e_eff(2) + rg*(a - par.amin);
    if ga==1
        V = [log(cg1), log(cg2)]/rho;
    else
        V = [cg1.^(1-ga), cg2.^(1-ga)]/((1-ga)*rho);
    end
    for it = 1:maxit
        [Amat,~,u] = buildA_hugg(V, r, e_eff, par);
        Bm = (1/Delta + rho)*speye(2*I) - Amat;
        Vs = Bm\(u(:) + V(:)/Delta);
        chg = max(abs(Vs - V(:)));
        V = reshape(Vs, I, 2);
        if chg < crit, break, end
    end
end
