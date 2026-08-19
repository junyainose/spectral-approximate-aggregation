function out = run_point_N(par)
%RUN_POINT_N N-state generalization of the canonical pipeline run_point.m.
% The 2-state canon (run_point.m) is FROZEN for the paper; this file is
% the continuation-project (universality test) version.
%
% Differences from run_point.m:
%   par.La : N x N intensity matrix (off-diag rates i->j >= 0, rows sum 0)
%   par.z  : 1 x N income levels
%   pi (stationary occupancy) computed from La' * pi = 0
%   switching block = kron(La, speye(I)); everything else dimension-generic
%
% All validated numerical choices of the canon are inherited:
% bisection flag, central-difference augmented Jacobian, ordered Schur,
% no omega=0, deflated DC, real residues, 600-pt alpha grid, band fidelity.

if ~isfield(par,'opts'), par.opts = struct(); end
nw      = getdef(par.opts,'nw',100);
do2pole = getdef(par.opts,'do2pole',false);
eqonly  = getdef(par.opts,'eqonly',false);

N = size(par.La,1);
assert(all(abs(sum(par.La,2)) < 1e-12), 'La rows must sum to zero');
ppi = null(par.La');  ppi = ppi(:)'/sum(ppi);          % stationary occupancy
par.ppi = ppi;
par.z_ave = ppi * par.z(:);
par.N = N;
par.a  = linspace(par.amin, par.amax, par.I)';
par.da = (par.amax - par.amin)/(par.I - 1);

out = struct(); out.par = par; out.ok = false;
out.eigLa = sort(eig(par.La));                          % income relaxation rates
out.r_slow = -max(real(out.eigLa(abs(out.eigLa) > 1e-12)));  % slowest nonzero

%% ---- stationary equilibrium ----
[r, w, V0, g0, K0, conv, S_end] = solve_eq(par);
out.converged = conv;  out.S_end = S_end;
if ~conv
    warning('run_point_N: equilibrium failed (rho=%.4f, S=%.2e)', par.rho, S_end);
    return
end
out.r = r;  out.w = w;  out.K = K0;  out.gap = par.rho - r;
out.m_a5 = sum(sum(g0(1:5,:)))*par.da;
out.tail = sum(sum(g0(round(0.95*par.I):end,:)))*par.da;
if out.tail > 1e-6
    warning('run_point_N: tail mass %.2e at amax=%g', out.tail, par.amax);
end
out.g0 = g0;  out.V0 = V0;
if eqonly, out.ok = true; return, end

%% ---- augmented Jacobian ----
I = par.I;  n = N*I;  Ntot = 2*n + 1;
x0 = [V0(:); g0(:); 0];
J = zeros(Ntot,Ntot);
for jc = 1:Ntot
    h  = 1e-6*max(1, abs(x0(jc)));
    xp = x0; xp(jc) = xp(jc)+h;  xm = x0; xm(jc) = xm(jc)-h;
    J(:,jc) = (vecfield(xp,par) - vecfield(xm,par))/(2*h);
end

%% ---- saddle split -> L, B ----
tol0 = 1e-7;
[U,T] = schur(J,'real');
evT = ordeig(T);
out.n_unstable = sum(real(evT) > tol0);
out.C0_ok = (out.n_unstable == n);
if ~out.C0_ok
    warning('run_point_N: C0 fails (unstable %d, expect %d)', out.n_unstable, n);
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

%% ---- spectrum: branch edge, mass mode, reversibility (U3) ----
evL = eig(L);  out.evL = evL;
evnz = evL(abs(real(evL)) > tol0);
out.mu1 = -min(abs(real(evnz)));
[~,o] = sort(abs(real(evnz)));
out.branch_imag = max(abs(imag(evnz(o(1:min(15,numel(o)))))));   % U3 diagnostic

%% ---- transfer function (no w=0) + deflated DC ----
aa = repmat(par.a, N, 1);
[~,i0] = min(abs(evL));
[PHI,~] = eig(L);  v0 = real(PHI(:,i0));  v0 = v0/norm(v0);
wgrid = logspace(-5, 0.7, nw)';
G = zeros(nw,1);
for iw = 1:nw
    G(iw) = aa' * ((1i*wgrid(iw)*speye(n) - L)\B) * par.da;
end
out.wgrid = wgrid;  out.G = G;
M  = [ -L, v0 ; ones(1,n)/n, 0 ];     % row-scaled bordering (RCOND hygiene)
xs = M \ [B; 0];
out.G0 = real(aa' * xs(1:n) * par.da);

SZ  = 2*par.thetaZ ./ (par.thetaZ^2 + wgrid.^2);
swz = sqrt(SZ);

%% ---- one-pole fit, real residue ----
agrid = -logspace(log10(2e-4), log10(0.5), 600);
yr = [real(G); imag(G)].*[swz; swz];
bestE = inf;
for a1 = agrid
    bas = 1./(1i*wgrid - a1);
    Ar  = [real(bas); imag(bas)].*[swz; swz];
    b1  = Ar\yr;
    E   = norm(yr - Ar*b1)/norm(yr);
    if E < bestE, bestE = E; out.alpha = a1; out.beta = b1; end
end
out.E1 = bestE;
Ghat = out.beta./(1i*wgrid - out.alpha);

out.E2 = NaN; out.pole2 = NaN; out.share2 = NaN;
if do2pole
    ag2 = -logspace(log10(2e-4), log10(0.5), 80);
    bestE2 = inf;
    for i1 = 1:numel(ag2)
        bas1 = 1./(1i*wgrid - ag2(i1));
        for i2 = i1+1:numel(ag2)
            bas2 = 1./(1i*wgrid - ag2(i2));
            Ar = [real([bas1,bas2]); imag([bas1,bas2])].*[swz, swz; swz, swz];
            bb = Ar\yr;
            E  = norm(yr - Ar*bb)/norm(yr);
            if E < bestE2, bestE2 = E; p2 = [ag2(i1) ag2(i2)]; b2 = bb'; end
        end
    end
    out.E2 = bestE2;
    dcw = abs(b2./p2);  [~,im] = max(dcw);
    out.pole2 = p2(3-im);  out.share2 = dcw(3-im)/sum(dcw);
end

%% ---- population R^2 ----
y = 1i*wgrid.*G;
Areg = [[real(G);imag(G)],[ones(nw,1);zeros(nw,1)]].*[swz;swz];
yreg = [real(y);imag(y)].*[swz;swz];
ab = Areg\yreg;
out.a1_reg = ab(1);  out.a2_reg = ab(2);
out.R2 = 1 - sum((yreg-Areg*ab).^2)/sum(yreg.^2);

%% ---- band-restricted fidelity ----
bc_lo = 2*pi/32;  bc_hi = 2*pi/6;
bands = {wgrid < bc_lo, wgrid >= bc_lo & wgrid <= bc_hi, wgrid > bc_hi};
out.band_err = zeros(1,3);
for ib = 1:3
    k = bands{ib};
    out.band_err(ib) = sqrt( sum(SZ(k).*abs(G(k)-Ghat(k)).^2) / sum(SZ(k).*abs(G(k)).^2) );
end

%% ---- RANK benchmark ----
K_R  = (par.al*par.Aprod/(par.rho+par.d))^(1/(1-par.al)) * par.z_ave;
c_R  = par.Aprod*K_R^par.al*par.z_ave^(1-par.al) - par.d*K_R;
Fpp  = par.al*(par.al-1)*par.Aprod*K_R^(par.al-2)*par.z_ave^(1-par.al);
out.mu_RANK = (par.rho - sqrt(par.rho^2 - 4*c_R*Fpp))/2;
out.ratio   = out.alpha/out.mu_RANK;

out.ok = true;
end

%% ================= local functions =================
function v = getdef(s, f, d)
    if isfield(s,f), v = s.(f); else, v = d; end
end

function [r, w, V, g, K, converged, S_end] = solve_eq(par)
    Ir = 60; crit_S = 1e-5;
    r = min(0.012, 0.8*par.rho); rmin = 1e-4; rmax = 0.999*par.rho;
    converged = false;  V = []; g = []; K = NaN; w = NaN; S_end = NaN;
    N = par.N; I = par.I;
    for ir = 1:Ir
        KD = (par.al*par.Aprod/(r+par.d))^(1/(1-par.al))*par.z_ave;
        w  = (1-par.al)*par.Aprod*KD^par.al*par.z_ave^(-par.al);
        V  = solve_hjb(r, w, par);
        [Amat,~,~] = buildA(V, r, w, par);
        AT = Amat';  b = zeros(N*I,1);  b(1) = .1;
        AT(1,:) = [1, zeros(1,N*I-1)];
        gg = AT\b;  gg = gg/(sum(gg)*par.da);
        g  = reshape(gg, I, N);
        K  = sum(sum(g.*repmat(par.a,1,N)))*par.da;
        S  = K - KD;  S_end = S;
        if S > crit_S,      rmax = r; r = 0.5*(r+rmin);
        elseif S < -crit_S, rmin = r; r = 0.5*(r+rmax);
        else, converged = true; break
        end
    end
end

function F = vecfield(x, par)
    N = par.N; I = par.I;  n = N*I;
    V = reshape(x(1:n), I, N);
    g = reshape(x(n+1:2*n), I, N);
    Zs = x(end);
    Aeff = par.Aprod*(1+Zs);
    K = sum(sum(g.*repmat(par.a,1,N)))*par.da;
    r = par.al*Aeff*K^(par.al-1)*par.z_ave^(1-par.al) - par.d;
    w = (1-par.al)*Aeff*K^par.al*par.z_ave^(-par.al);
    [Amat,~,u] = buildA(V, r, w, par);
    RV = u(:) + Amat*V(:) - par.rho*V(:);
    F = [-RV; Amat'*g(:); -par.thetaZ*Zs];
end

function [Amat, c, u] = buildA(V, r, w, par)
    N = par.N; I = par.I; da = par.da; a = par.a; z = par.z; ga = par.ga;
    aa = repmat(a,1,N);  zz = ones(I,1)*z(:)';
    dVf = zeros(I,N); dVb = zeros(I,N);
    dVf(1:I-1,:) = (V(2:I,:)-V(1:I-1,:))/da;
    dVf(I,:)     = (w*z(:)' + r.*a(I)).^(-ga);
    dVb(2:I,:)   = (V(2:I,:)-V(1:I-1,:))/da;
    dVb(1,:)     = (w*z(:)' + r.*a(1)).^(-ga);
    cf = dVf.^(-1/ga);  ssf = w*zz + r.*aa - cf;
    cb = dVb.^(-1/ga);  ssb = w*zz + r.*aa - cb;
    c0 = w*zz + r.*aa;
    If = ssf>0;  Ib = ssb<0;  I0 = 1-If-Ib;
    c  = cf.*If + cb.*Ib + c0.*I0;
    if ga==1, u = log(c); else, u = c.^(1-ga)/(1-ga); end
    X = -min(ssb,0)/da;  Y = -max(ssf,0)/da + min(ssb,0)/da;  Z = max(ssf,0)/da;
    Adrift = sparse(N*I, N*I);
    for j = 1:N
        Aj = spdiags(Y(:,j),0,I,I)+spdiags(X(2:I,j),-1,I,I)+spdiags([0;Z(1:I-1,j)],1,I,I);
        Adrift((j-1)*I+1:j*I, (j-1)*I+1:j*I) = Aj;
    end
    Amat = Adrift + kron(sparse(par.La), speye(I));
end

function V = solve_hjb(r, w, par)
    N = par.N; I = par.I; z = par.z; a = par.a; rho = par.rho; ga = par.ga;
    Delta = 1000; maxit = 200; crit = 1e-8;
    V = zeros(I,N);
    for j = 1:N
        if ga==1, V(:,j) = log(w*z(j)+r.*a)/rho;
        else,     V(:,j) = (w*z(j)+r.*a).^(1-ga)/((1-ga)*rho);
        end
    end
    for it = 1:maxit
        [Amat,~,u] = buildA(V, r, w, par);
        Bm = (1/Delta + rho)*speye(N*I) - Amat;
        Vs = Bm\(u(:) + V(:)/Delta);
        chg = max(abs(Vs - V(:)));
        V = reshape(Vs, I, N);
        if chg < crit, break, end
    end
end