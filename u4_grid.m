%% u4_grid.m
% 2-D design for the exponent-universality test (continuation project).
%
% DESIGN
%   Layers : lam_LE in {0.40, 0.05, 0.02, 0.005}
%            (adiabatic-fast / window-bottom / window / window-edge,
%             chosen from the u3_sweep diagnostics: GK minimum and the
%             reversibility-breaking peak both sit near invasion ~ 4)
%   Within : b_rep in {0.05, 0.10, 0.15, 0.20, 0.30}
%            (b_rep >= 0.40 excluded: tail-mass discipline at amax=200)
%   Within a layer the intensity matrix La is FIXED (calibration of
%   lam_SE, lam_SL depends only on u_tot, s_L, lam_EU, lam_LE -- not on
%   b_rep), so each layer varies the income LEVEL structure at frozen
%   income DYNAMICS. The lever and the b_rep axis are therefore clean.
%
% TEST (fixed-effects form)
%   log(1-R2) = c_layer + e_m log(m_a) + e_g log(gap) + eps
%   - shared exponents (e_m, e_g) across layers, layer-specific intercepts
%   - H0 (exponent universality): (e_m, e_g) = N=2 values (0.598, -1.085)
%     and c_layer varies with the invasion index (amplitude non-universal)
%   - per-layer slopes also reported as robustness (5 pts/layer: thin)
%
% Requires: run_point_N.m, canonical_results.mat
% Runtime: ~20 points x 1-2 min.

clear; clc; close all;
load canonical_results.mat R
b0  = R.elasticity.beta(1);
e_m2 = R.elasticity.beta(2);
e_g2 = R.elasticity.beta(3);

base = struct('I',250,'amin',0,'amax',200,'ga',1,'rho',0.015,'d',0.025, ...
              'al',0.36,'Aprod',1,'thetaZ',0.125);
u_tot  = 0.065;  s_L = 1/3;  lam_EU = 0.028;
ppi_t  = [s_L*u_tot, (1-s_L)*u_tot, 1-u_tot];

lamLE_layers = [0.40, 0.05, 0.02, 0.005];
brep_grid    = [0.05, 0.10, 0.15, 0.20, 0.30];

G = struct([]);
fprintf('%8s %6s | %9s %9s %9s %9s %9s | %8s %9s\n', ...
        'lam_LE','b_rep','gap','m_a','mu1','alpha','1-R2','r_s/mu1','br_imag');
for il = 1:numel(lamLE_layers)
    lamLE = lamLE_layers(il);
    lamSL = s_L/(1-s_L) * lamLE;
    lamSE = (ppi_t(3)*lam_EU - ppi_t(1)*lamLE) / ppi_t(2);
    La = [ -lamLE,            0,      lamLE ;
            lamSL, -(lamSL+lamSE),    lamSE ;
                0,        lam_EU,   -lam_EU ];
    for ib = 1:numel(brep_grid)
        p = base;
        p.La = La;
        p.z  = [brep_grid(ib), brep_grid(ib), 1];
        q = run_point_N(p);
        if ~q.ok
            fprintf('%8.3f %6.2f | FAILED (skipped)\n', lamLE, brep_grid(ib));
            continue
        end
        q.layer = il;  q.lamLE = lamLE;  q.b_rep = brep_grid(ib);
        q.invasion = q.r_slow/abs(q.mu1);
        G = [G, q]; %#ok<AGROW>
        fprintf('%8.3f %6.2f | %9.2e %9.2e %9.4f %9.4f %9.2e | %8.2f %9.2e\n', ...
            lamLE, brep_grid(ib), q.gap, q.m_a5, q.mu1, q.alpha, 1-q.R2, ...
            q.invasion, q.branch_imag);
    end
end

%% ---- fixed-effects regression: shared exponents + layer intercepts ----
nL = numel(lamLE_layers);
lay = [G.layer]';
lm  = log([G.m_a5])';  lg = log([G.gap])';  le = log(1-[G.R2])';
Dum = zeros(numel(lay), nL);
for il = 1:nL, Dum(lay==il, il) = 1; end
X  = [Dum, lm, lg];
bet = X\le;
resid = le - X*bet;
fitR2 = 1 - sum(resid.^2)/sum((le-mean(le)).^2);
dof = numel(le) - size(X,2);
sig2 = sum(resid.^2)/dof;
se = sqrt(sig2*diag(inv(X'*X)));

fprintf('\n========== FE regression (shared exponents) ==========\n');
fprintf('exponents:  e_m = %.3f (se %.3f)   e_g = %.3f (se %.3f)   [N=2: %.3f, %.3f]\n', ...
        bet(nL+1), se(nL+1), bet(nL+2), se(nL+2), e_m2, e_g2);
fprintf('fit R2 = %.4f, dof = %d\n', fitR2, dof);
fprintf('layer intercepts (vs N=2 intercept %.2f):\n', b0);
for il = 1:nL
    inv_l = mean([G([G.layer]==il).invasion]);
    fprintf('  lam_LE=%.3f : c = %8.2f   (c - b0 = %+6.2f)   <invasion> = %7.2f\n', ...
        lamLE_layers(il), bet(il), bet(il)-b0, inv_l);
end

%% ---- per-layer slopes (robustness; 5 pts each, indicative) ----
fprintf('\n---- per-layer slopes (thin; indicative only) ----\n');
fprintf('%8s %10s %10s %8s\n','lam_LE','e_m','e_g','fit R2');
for il = 1:nL
    k = (lay==il);
    Xl = [ones(sum(k),1), lm(k), lg(k)];
    bl = Xl\le(k);
    rl = 1 - sum((le(k)-Xl*bl).^2)/sum((le(k)-mean(le(k))).^2);
    fprintf('%8.3f %10.3f %10.3f %8.3f\n', lamLE_layers(il), bl(2), bl(3), rl);
end

%% ---- design diagnostics: within-layer spread (identification check) ----
fprintf('\n---- within-layer spread of regressors ----\n');
fprintf('%8s %16s %16s\n','lam_LE','range log(m_a)','range log(gap)');
for il = 1:nL
    k = (lay==il);
    fprintf('%8.3f %16.2f %16.2f\n', lamLE_layers(il), ...
        max(lm(k))-min(lm(k)), max(lg(k))-min(lg(k)));
end

%% ---- figures ----
figure(1)
subplot(1,2,1)
mk = {'ko','rs','b^','gd'};
for il = 1:nL
    k = (lay==il);
    semilogx(exp(lg(k)), le(k) - bet(nL+1)*lm(k) - bet(nL+2)*lg(k), mk{il}); hold on
end
grid on; xlabel('gap'); ylabel('log(1-R^2) - exponent part');
legend(arrayfun(@(x)sprintf('\\lambda_{LE}=%.3f',x), lamLE_layers, 'uni',0));
title('layer intercepts after removing shared-exponent part')
subplot(1,2,2)
invL = arrayfun(@(il) mean([G([G.layer]==il).invasion]), 1:nL);
semilogx(invL, bet(1:nL)-b0, 'ko-', 'MarkerSize', 9);
grid on; xlabel('layer mean invasion index'); ylabel('c_{layer} - b_0 (N=2)');
title('amplitude shift vs invasion')

save('u4_results.mat','G','bet','se','fitR2','lamLE_layers','brep_grid');
fprintf('\nsaved -> u4_results.mat\n');
