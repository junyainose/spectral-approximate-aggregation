%% u3_sweep.m
% Universality test, design (a): unemployment depth as time-scale lever.
% States {U_L, U_S, E}. Calibration discipline per point:
%   u_total = 6.5% fixed, s_L = pi_UL/(pi_UL+pi_US) = 1/3 fixed,
%   lambda_EU = 0.028 fixed, lever = lambda_LE (U_L -> E exit rate).
% Stationarity then pins lambda_SL = s_L/(1-s_L)*lambda_LE and
%   lambda_SE = (pi_E*lambda_EU - pi_UL*lambda_LE)/pi_US.
% CONSISTENCY: at lambda_LE = 0.40 this yields lambda_SE ~ 0.404, the two
% U-states lump exactly and the point reproduces the N=2 baseline.
%
% Tests:
%  U1 (single scaling surface): does 1-R2 at each N=3 point lie on the
%     N=2 elasticity surface log(1-R2) = b0 + e_m log(m_a) + e_g log(gap)?
%     Report residual vs invasion index r_slow/|mu1|.
%  U3 (reversibility): the directed chain U_S->U_L->E breaks detailed
%     balance for lambda_LE != lambda_SE. Does the branch acquire
%     imaginary parts? Report max|Im| over 15 slowest modes.
%  GK (optional): Green-Kubo 1-D reduction (N-state generalization of
%     lemma D1) vs PE branch edge.
%
% Requires: run_point_N.m, canonical_results.mat (for N=2 surface coeffs)

clear; clc; close all;
load canonical_results.mat R

% N=2 elasticity surface (pooled, 13 pts)
b0  = R.elasticity.beta(1);
e_m = R.elasticity.beta(2);
e_g = R.elasticity.beta(3);
fprintf('N=2 surface: log(1-R2) = %.2f + %.3f log(m_a) + %.3f log(gap)\n\n', b0, e_m, e_g);

% ---- fixed design parameters ----
base = struct('I',250,'amin',0,'amax',200,'ga',1,'rho',0.015,'d',0.025, ...
              'al',0.36,'Aprod',1,'thetaZ',0.125);
u_tot  = 0.065;          % total unemployment (matches N=2 pi_U)
s_L    = 1/3;            % long-term share of unemployment
lam_EU = 0.028;          % separation rate (canon)
b_rep  = 0.10;           % benefit (same in U_L and U_S: income vector binary)

ppi_t = [s_L*u_tot, (1-s_L)*u_tot, 1-u_tot];     % target (pi_UL, pi_US, pi_E)

% ---- the lever ----
lamLE_grid = [0.40 0.20 0.10 0.05 0.02 0.01 0.005];

S = struct([]);
fprintf('%8s %8s %8s | %9s %9s %9s %9s %9s | %9s %8s %9s\n', ...
 'lam_LE','lam_SE','lam_SL','gap','m_a','mu1','alpha','1-R2','r_slow','r_s/mu1','br_imag');
for k = 1:numel(lamLE_grid)
    lamLE = lamLE_grid(k);
    lamSL = s_L/(1-s_L) * lamLE;
    lamSE = (ppi_t(3)*lam_EU - ppi_t(1)*lamLE) / ppi_t(2);
    assert(lamSE > 0, 'calibration infeasible at lam_LE=%.3f', lamLE);

    % intensity matrix, state order {U_L, U_S, E}
    La = [ -lamLE,            0,      lamLE ;
            lamSL, -(lamSL+lamSE),    lamSE ;
                0,        lam_EU,   -lam_EU ];

    p = base;
    p.La = La;
    p.z  = [b_rep, b_rep, 1];
    q = run_point_N(p);
    if ~q.ok, warning('point failed at lam_LE=%.3f', lamLE); continue, end

    % U1: predicted from N=2 surface, residual
    q.pred_l1R2 = b0 + e_m*log(q.m_a5) + e_g*log(q.gap);
    q.resid     = log(1-q.R2) - q.pred_l1R2;
    q.invasion  = q.r_slow/abs(q.mu1);
    q.lamLE = lamLE; q.lamSE = lamSE; q.lamSL = lamSL;
    S = [S, q]; %#ok<AGROW>

    fprintf('%8.3f %8.3f %8.3f | %9.2e %9.2e %9.4f %9.4f %9.2e | %9.4f %8.2f %9.2e\n', ...
        lamLE, lamSE, lamSL, q.gap, q.m_a5, q.mu1, q.alpha, 1-q.R2, ...
        q.r_slow, q.invasion, q.branch_imag);
end

%% ---- U1 verdict figure ----
figure(1)
subplot(1,2,1)
semilogx([S.invasion], [S.resid], 'ko-', 'MarkerSize', 8); hold on
yline(0,'r--'); xline(1,'b:','invasion');
grid on; xlabel('invasion index  r_{slow}/|\mu_1|'); ylabel('log(1-R^2) residual vs N=2 surface');
title('U1: single scaling surface test')
subplot(1,2,2)
loglog([S.invasion], [S.branch_imag]./abs([S.mu1]), 'ks-', 'MarkerSize', 8);
grid on; xlabel('invasion index'); ylabel('max|Im \mu| / |\mu_1| (15 slowest)');
title('U3: reversibility breaking of the branch')

%% ---- alpha/RANK across the sweep ----
fprintf('\nalpha/mu_RANK across lever: ');
fprintf('%.4f ', [S.ratio]);  fprintf('\n');

%% ---- U1 refined: exponent vs amplitude universality ----
% Ising-style split: exponents may be universal while amplitudes are not.
% Refit the elasticity on the N=3 points alone and compare exponents.
lm3 = log([S.m_a5])';  lg3 = log([S.gap])';  le3 = log(1-[S.R2])';
X3 = [ones(numel(lm3),1), lm3, lg3];
bet3 = X3\le3;
fit3 = 1 - sum((le3-X3*bet3).^2)/sum((le3-mean(le3)).^2);
fprintf('\n---- U1 refined: N=3 refit vs N=2 surface ----\n');
fprintf('          intercept      e_m        e_g\n');
fprintf('N=2:      %8.2f  %8.3f  %8.3f\n', b0, e_m, e_g);
fprintf('N=3:      %8.2f  %8.3f  %8.3f   (fit R2 = %.3f, 7 pts -- thin!)\n', ...
        bet3(1), bet3(2), bet3(3), fit3);
fprintf('CAUTION: the lever traces a 1-D path in (m_a, gap); exponents from\n');
fprintf('7 collinear-ish points are indicative only. A 2-D design (lever x\n');
fprintf('b_rep) is needed for a clean exponent test.\n');

save('u3_results.mat','S','lamLE_grid','b0','e_m','e_g','bet3','fit3');
fprintf('saved -> u3_results.mat\n');

%% ================= optional: Green-Kubo 1-D reduction check =================
% N-state generalization of lemma D1. Deviation matrix
%   Dm = (Pi - La)^{-1} - Pi,  Pi = 1*ppi
% kinetic flux:  F = sbar f - sum_ij shat_i Dm_ij d_a( ppi_j shat_j f )
% 2-state check: reduces to (dels/lamp) d_a(piU piE dels f).   [verified]
DO_GK = true;
if DO_GK
    fprintf('\n========== GK: 1-D reduction vs PE edge ==========\n');
    fprintf('%8s %12s %12s %8s\n','lam_LE','mu1(PE)','mu1(GK-1D)','ratio');
    for k = 1:numel(S)
        q = S(k);  pk = q.par;
        % PE operator from stored equilibrium
        [Amat,cpol] = rebuildA(q.V0, q.r, q.w, pk);
        muPE = slow1(eig(full(Amat')));
        % state savings profiles
        ppi = pk.ppi;  Np = pk.N;
        sprof = q.w*repmat(pk.z(:)',pk.I,1) + q.r*repmat(pk.a,1,Np) - cpol;
        sbar  = sprof * ppi(:);
        shat  = sprof - sbar*ones(1,Np);
        Pi = ones(Np,1)*ppi;
        Dm = inv(Pi - pk.La) - Pi;
        % kinetic FV: F_{i+1/2} = sbar f (upwind) - sum_ij shat_i Dm_ij (u_j' )
        I = pk.I; da = pk.da;
        L1 = sparse(I,I);
        sb_f = 0.5*(sbar(1:end-1)+sbar(2:end));
        for i = 1:I-1
            if sb_f(i) > 0, adv = sparse(1,[i i+1],[sb_f(i) 0],1,I);
            else,           adv = sparse(1,[i i+1],[0 sb_f(i)],1,I);
            end
            dif = sparse(1,I);
            for ii = 1:Np
                shat_f = 0.5*(shat(i,ii)+shat(i+1,ii));
                for jj = 1:Np
                    uo = ppi(jj)*shat(:,jj);          % u_j(a) = ppi_j shat_j
                    dif = dif + sparse(1,[i i+1], ...
                        shat_f*Dm(jj,ii)*[uo(i), -uo(i+1)]/da, 1, I);
                end
            end
            Fface = adv + dif;
            L1(i,:)   = L1(i,:)   - Fface/da;
            L1(i+1,:) = L1(i+1,:) + Fface/da;
        end
        mu1D = slow1(eig(full(L1)));
        fprintf('%8.3f %12.5f %12.5f %8.3f\n', q.lamLE, muPE, mu1D, mu1D/muPE);
    end
    fprintf('NOTE: GK reduction assumes income fast; expect degradation as\n');
    fprintf('      invasion index -> 1 (that degradation IS the prediction).\n');
end

%% ================= local functions =================
function mu = slow1(ev)
    ev = ev(abs(real(ev)) > 1e-7);
    [~,o] = sort(abs(real(ev)));
    mu = real(ev(o(1)));
end

function [Amat, c] = rebuildA(V, r, w, par)
% reconstruct generator + consumption policy (mirror of run_point_N/buildA)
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
    X = -min(ssb,0)/da;  Y = -max(ssf,0)/da + min(ssb,0)/da;  Z = max(ssf,0)/da;
    Adrift = sparse(N*I, N*I);
    for j = 1:N
        Aj = spdiags(Y(:,j),0,I,I)+spdiags(X(2:I,j),-1,I,I)+spdiags([0;Z(1:I-1,j)],1,I,I);
        Adrift((j-1)*I+1:j*I, (j-1)*I+1:j*I) = Aj;
    end
    Amat = Adrift + kron(sparse(par.La), speye(I));
end