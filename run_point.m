function out = run_point(par)
%RUN_POINT Canonical pipeline: one parameter point -> all paper quantities.
% Consolidates the validated choices from the exploratory phase:
%   - bisection with explicit convergence flag (v1 pinning lesson)
%   - augmented Jacobian [dV; dg; Z] by central differences (envelope-safe)
%   - ordered real Schur graph; C0 count and cond(Q2) recorded
%   - frequency grid NEVER touches w = 0 (mass-mode singularity lesson)
%   - DC gain by deflated bordered solve
%   - REAL residues in all pole fits (true branch residues are real)
%   - fine alpha grid (600 log-spaced points; quantization lesson)
%   - population R^2 by weighted real-stacked LSQ (Lemma B2 implementation)
%   - band-restricted fidelity (low / business-cycle / high), Sec. W2(b)
%
% par fields (all required unless noted):
%   I, amin, amax, ga, rho, d, al, Aprod, b_rep, la (1x2), thetaZ
%   opts (optional struct): nw (100), do2pole (true), envcheck (false)
%
% out: struct with all diagnostics; out.ok = false if equilibrium failed.

if ~isfield(par,'opts'), par.opts = struct(); end
nw      = getdef(par.opts,'nw',100);
do2pole = getdef(par.opts,'do2pole',true);
envchk  = getdef(par.opts,'envcheck',false);
eqonly  = getdef(par.opts,'eqonly',false);   % stop after equilibrium (cheap gap eval)

par.z = [par.b_rep, 1];
par.z_ave = (par.z(1)*par.la(2) + par.z(2)*par.la(1))/(par.la(1)+par.la(2));
par.a  = linspace(par.amin, par.amax, par.I)';
par.da = (par.amax - par.amin)/(par.I - 1);

out = struct(); out.par = par; out.ok = false;

%% ---- stationary equilibrium ----
[r, w, V0, g0, K0, conv, S_end] = solve_eq(par);
out.converged = conv;  out.S_end = S_end;
if ~conv
    warning('run_point: equilibrium failed (rho=%.4f, b_rep=%.2f, S=%.2e)', ...
            par.rho, par.b_rep, S_end);
    return
end
out.r = r;  out.w = w;  out.K = K0;  out.gap = par.rho - r;
out.m_a1 = sum(g0(1,:))*par.da;
out.m_a5 = sum(sum(g0(1:5,:)))*par.da;
out.tail = sum(sum(g0(round(0.95*par.I):end,:)))*par.da;
if out.tail > 1e-6
    warning('run_point: tail mass %.2e at amax=%g; enlarge grid', out.tail, par.amax);
end
if eqonly, out.ok = true; return, end

%% ---- augmented Jacobian ----
I = par.I;  n = 2*I;  N = 2*n + 1;
x0 = [V0(:); g0(:); 0];
J = zeros(N,N);
for jc = 1:N
    h  = 1e-6*max(1, abs(x0(jc)));
    xp = x0; xp(jc) = xp(jc)+h;  xm = x0; xm(jc) = xm(jc)-h;
    J(:,jc) = (vecfield(xp,par) - vecfield(xm,par))/(2*h);
end
if envchk
    [A0,~,~] = buildA(V0, r, w, par);
    J11 = J(1:n,1:n);
    out.env_err = norm(J11-(par.rho*speye(n)-A0),'fro')/norm(full(par.rho*speye(n)-A0),'fro');
end

%% ---- saddle split -> L, B ----
tol0 = 1e-7;
[U,T] = schur(J,'real');
evT = ordeig(T);
out.n_unstable = sum(real(evT) > tol0);
out.C0_ok = (out.n_unstable == n);
if ~out.C0_ok
    warning('run_point: C0 fails (unstable %d, expect %d)', out.n_unstable, n);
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

%% ---- spectrum: branch edge and mass mode ----
[PHI, D] = eig(L);
evL = diag(D);  out.evL = evL;
[~,i0] = min(abs(evL));
v0 = real(PHI(:,i0));  v0 = v0/norm(v0);
evnz = evL(abs(real(evL)) > tol0);
out.mu1 = -min(abs(real(evnz)));

%% ---- transfer function (no w=0) + deflated DC ----
aa = [par.a; par.a];
wgrid = logspace(-5, 0.7, nw)';
G = zeros(nw,1);
for iw = 1:nw
    G(iw) = aa' * ((1i*wgrid(iw)*speye(n) - L)\B) * par.da;
end
out.wgrid = wgrid;  out.G = G;
M  = [ -L, v0 ; ones(1,n)*par.da, 0 ];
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

%% ---- eigenmode rejection: can the slowest eigenmode ALONE describe G? ----
% Pure post-processing of the canonical (L,B,aa): NO re-solve, NO equilibrium.
% Tests the naive reading "the slowest generator eigenmode mu_1 carries the
% observable's closure" directly on G. Compares a single-slowest-EIGENMODE fit
% of G against the closure (one-pole at the emergent alpha), same S_Z fidelity.
% Gated by opts.do_eig (default off) so sweeps/grid stay cheap.
if getdef(par.opts,'do_eig',false)
    % NOTE: L is strongly non-normal (cond of eigenvector basis ~1e20 here), so
    % the eigenvector/eigenfunction expansion is numerically ILL-POSED. We avoid
    % it entirely: (i) the rejection metric is residue-free (LSQ at fixed pole),
    % (ii) the slowest-mode residue is extracted by a CONTOUR integral of the
    % resolvent (well-conditioned for s off the spectrum), not by eigenvectors.
    wrel = @(Dn,k) sqrt( sum(SZ(k).*abs(Dn(k)).^2) / sum(SZ(k).*abs(G(k)).^2) );
    allk = true(nw,1);  bc = (wgrid>=2*pi/32 & wgrid<=2*pi/6);

    % --- (i) BEST single pole fixed at mu_1: residue-free, robust to non-normality ---
    mu1c = out.mu1;                              % canonical slowest eigenvalue (real)
    bas  = 1./(1i*wgrid - mu1c);
    Ar   = [real(bas);imag(bas)].*[swz;swz];
    yr   = [real(G);imag(G)].*[swz;swz];
    b1   = Ar\yr;                                % optimal real residue at fixed pole mu_1
    Geig_best = b1 ./ (1i*wgrid - mu1c);
    out.eig_mu1         = mu1c;
    out.eig_beta_at_mu1 = b1;
    out.eig_eta_best    = wrel(G-Geig_best, allk);
    out.eig_eta_best_bc = wrel(G-Geig_best, bc);
    out.eig_E1_full     = wrel(G-Ghat, allk);    % sanity: == out.E1
    out.eig_clo_bc      = wrel(G-Ghat, bc);      % sanity: == out.band_err(2)

    % --- (ii) slowest-mode residue via CONTOUR (eigenvector-free) ---
    % G(s)=aa'(sI-L)^{-1}B*da has a simple pole at mu_1; r1=(1/2pi i)oint_{|s-mu1|=eps}G ds.
    % radius excludes the nearest other eigenvalue AND the zero (mass) mode.
    evnz  = evL(abs(real(evL)) > tol0);
    dself = abs(evnz - mu1c);
    dmin  = min(dself(dself > 1e-9));            % nearest OTHER eigenvalue (exclude mu_1 itself)
    eps_r = 0.4*min(dmin, abs(mu1c));            % stay clear of neighbour AND of the zero mode
    mth   = 32;  th = 2*pi*(0:mth-1)'/mth;  sk = mu1c + eps_r*exp(1i*th);
    Gs    = zeros(mth,1);
    for ic = 1:mth
        Gs(ic) = aa' * ((sk(ic)*eye(n) - L)\B) * par.da;
    end
    r1 = (eps_r/mth) * sum(Gs.*exp(1i*th));      % residue of G at mu_1
    out.eig_r1          = r1;
    out.eig_r1_imagfrac = abs(imag(r1))/max(abs(real(r1)),eps);
    out.eig_contour_eps = eps_r;

    Geig_true = r1 ./ (1i*wgrid - mu1c);
    out.eig_eta_true = wrel(G-Geig_true, allk);
    out.eig_dcShare1 = real( (r1/(-mu1c)) / out.G0 );   % share of DC gain from slowest mode

    % --- (iii) where alpha sits; non-normality signature ---
    [out.eig_alphaDistMin,~] = min(abs(evL - out.alpha));
    out.eig_nBelowAlpha = sum( abs(real(evnz)) < abs(out.alpha) );
    out.eig_condPhi = cond(PHI);                 % ~1e20 => eigenfunction expansion ill-posed

    % --- (iv) branch spacing: eps = gamma_3/gamma_2 (grid-invariant no-gap diagnostic) ---
    % mass/zero mode excluded ROBUSTLY (drop min-|ev|); a loose reality threshold
    % would let the zero mode leak in as the slowest "mode" and corrupt gamma_2.
    evb = evL;  [~,imass] = min(abs(evb));  evb(imass) = [];
    revb = real(evb);  isr = abs(imag(evb)) < 1e-6*max(abs(revb));
    mu_slow = sort(revb(isr & revb < 0), 'descend');     % mu_1, mu_2, ... (toward -inf)
    if numel(mu_slow) >= 3
        sp = -diff(mu_slow);                     % sp(k) = mu_k - mu_{k+1} > 0
        out.eig_g2 = sp(1);  out.eig_g3 = sp(2);  out.eig_eps = sp(2)/sp(1);
    else
        out.eig_g2 = NaN;  out.eig_g3 = NaN;  out.eig_eps = NaN;
    end

    if getdef(par.opts,'verbose_eig',false)
        fprintf('\n--- eigenmode rejection (I=%d) ---\n', par.I);
        fprintf('  mu_1 = %.5f   alpha = %.5f   |alpha|/|mu_1| = %.1f\n', ...
                mu1c, out.alpha, abs(out.alpha)/abs(mu1c));
        fprintf('  eta_eig(best @mu_1) = %.3e   E1(closure @alpha) = %.3e   ratio = %.0fx\n', ...
                out.eig_eta_best, out.E1, out.eig_eta_best/out.E1);
        fprintf('  [BC band] eta_eig(best @mu_1) = %.3e   closure = %.3e\n', ...
                out.eig_eta_best_bc, out.eig_clo_bc);
        fprintf('  contour r_1 = %.4e (imag frac %.1e, eps=%.1e)   DC-gain share = %.2e\n', ...
                real(r1), out.eig_r1_imagfrac, eps_r, out.eig_dcShare1);
        fprintf('  eta_eig(true r_1) = %.3e\n', out.eig_eta_true);
        fprintf('  #modes slower than |alpha| = %d   nearest-eig(alpha) dist = %.3e\n', ...
                out.eig_nBelowAlpha, out.eig_alphaDistMin);
        fprintf('  branch: eps=gamma3/gamma2 = %.3f  (g2=%.3e, g3=%.3e; mass-mode excluded)\n', ...
                out.eig_eps, out.eig_g2, out.eig_g3);
        fprintf('  cond(Phi) = %.1e  (non-normality signature; eigfun expansion ill-posed)\n', ...
                out.eig_condPhi);
        fprintf('  (sanity: eig_E1_full=%.3e == out.E1=%.3e)\n', out.eig_E1_full, out.E1);
    end
end

%% ---- two-pole fit (optional) ----
out.E2 = NaN;  out.pole2 = NaN;  out.share2 = NaN;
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

%% ---- population R^2 (Lemma B2) ----
y = 1i*wgrid.*G;
Areg = [[real(G);imag(G)],[ones(nw,1);zeros(nw,1)]].*[swz;swz];
yreg = [real(y);imag(y)].*[swz;swz];
ab = Areg\yreg;
out.a1_reg = ab(1);  out.a2_reg = ab(2);
out.R2 = 1 - sum((yreg-Areg*ab).^2)/sum(yreg.^2);

%% ---- band-restricted fidelity (paper table, Sec. W2(b)) ----
% bands (rad/qtr): low w < 2*pi/32 ; business cycle 2*pi/32..2*pi/6 ; high > 2*pi/6
bc_lo = 2*pi/32;  bc_hi = 2*pi/6;
bands = {wgrid < bc_lo, wgrid >= bc_lo & wgrid <= bc_hi, wgrid > bc_hi};
out.band_err = zeros(1,3);
for ib = 1:3
    k = bands{ib};
    out.band_err(ib) = sqrt( sum(SZ(k).*abs(G(k)-Ghat(k)).^2) / sum(SZ(k).*abs(G(k)).^2) );
end

%% ---- RANK benchmark at this parameter point ----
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
    for ir = 1:Ir
        KD = (par.al*par.Aprod/(r+par.d))^(1/(1-par.al))*par.z_ave;
        w  = (1-par.al)*par.Aprod*KD^par.al*par.z_ave^(-par.al);
        V  = solve_hjb(r, w, par);
        [Amat,~,~] = buildA(V, r, w, par);
        AT = Amat';  b = zeros(2*par.I,1);  b(1) = .1;
        AT(1,:) = [1, zeros(1,2*par.I-1)];
        gg = AT\b;  gg = gg/(sum(gg)*par.da);
        g  = [gg(1:par.I), gg(par.I+1:end)];
        K  = sum(sum(g.*[par.a,par.a]))*par.da;
        S  = K - KD;  S_end = S;
        if S > crit_S,      rmax = r; r = 0.5*(r+rmin);
        elseif S < -crit_S, rmin = r; r = 0.5*(r+rmax);
        else, converged = true; break
        end
    end
end

function F = vecfield(x, par)
    I = par.I;  n = 2*I;
    V = reshape(x(1:n), I, 2);
    g = reshape(x(n+1:2*n), I, 2);
    Zs = x(end);
    Aeff = par.Aprod*(1+Zs);
    K = sum(sum(g.*[par.a,par.a]))*par.da;
    r = par.al*Aeff*K^(par.al-1)*par.z_ave^(1-par.al) - par.d;
    w = (1-par.al)*Aeff*K^par.al*par.z_ave^(-par.al);
    [Amat,~,u] = buildA(V, r, w, par);
    RV = u(:) + Amat*V(:) - par.rho*V(:);
    F = [-RV; Amat'*g(:); -par.thetaZ*Zs];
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