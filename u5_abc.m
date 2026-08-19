%% u5_abc.m
% Exponent-universality test, corrected design: replicate the N=2
% identification triangle (sweeps A / B / C) INSIDE each lam_LE layer.
%
% Lesson from u4 (control layer lam_LE=0.40): a b_rep path alone moves
% m_a and gap together and CANNOT identify the exponents -- the lumped
% N=2 layer returned (2.53, -0.21) against the true (0.598, -1.085).
% Identification at N=2 came from combining A (b_rep), B (gap-controlled
% via rho-bisection), C (rho sweep). u5 reproduces that triangle per layer.
%
% Per layer (La frozen: lamSE, lamSL depend only on u_tot, s_L, lam_EU,
% lam_LE -- not on b_rep or rho):
%   A: b_rep in {0.05 0.10 0.15 0.20 0.30}, rho = 0.015          (5 pts)
%   B: gap-controlled at 3.0e-4, b_rep in {0.10 0.20 0.30}       (3 pts)
%   C: rho in {0.015 0.020 0.030 0.045}, b_rep = 0.10            (4 pts)
%   -> 12 pts/layer, 9 dof for a 3-parameter per-layer fit.
%
% VERDICTS
%   V1 per-layer (e_m, e_g) with se, vs N=2 (0.598, -1.085)
%   V2 amplitude with exponents CONSTRAINED to N=2 values:
%        c_layer = mean( log(1-R2) - e_m2 log m_a - e_g2 log gap )
%      plotted vs layer invasion index, with the control-layer scatter
%      (+-0.25) as the surface's own error band
%   V3 alpha robustness ledger across all ~48 points
%
% Requires: run_point_N.m, canonical_results.mat
% Runtime: ~48 full points + B bisections (eqonly) ~ 1.5-2 h.

clear; clc; close all;
load canonical_results.mat R
b0   = R.elasticity.beta(1);
e_m2 = R.elasticity.beta(2);
e_g2 = R.elasticity.beta(3);

base = struct('I',250,'amin',0,'amax',200,'ga',1,'rho',0.015,'d',0.025, ...
              'al',0.36,'Aprod',1,'thetaZ',0.125);
u_tot  = 0.065;  s_L = 1/3;  lam_EU = 0.028;
ppi_t  = [s_L*u_tot, (1-s_L)*u_tot, 1-u_tot];

lamLE_layers = [0.40, 0.05, 0.02, 0.005];
brepA = [0.05 0.10 0.15 0.20 0.30];
brepB = [0.10 0.20 0.30];
rhoC  = [0.015 0.020 0.030 0.045];
GAP_TARGET = 3.0e-4;

G = struct([]);
for il = 1:numel(lamLE_layers)
    lamLE = lamLE_layers(il);
    lamSL = s_L/(1-s_L) * lamLE;
    lamSE = (ppi_t(3)*lam_EU - ppi_t(1)*lamLE) / ppi_t(2);
    La = [ -lamLE,            0,      lamLE ;
            lamSL, -(lamSL+lamSE),    lamSE ;
                0,        lam_EU,   -lam_EU ];
    fprintf('\n############ LAYER lam_LE = %.3f ############\n', lamLE);

    % ---- A: b_rep sweep ----
    for ib = 1:numel(brepA)
        p = base;  p.La = La;  p.z = [brepA(ib), brepA(ib), 1];
        q = run_point_N(p);
        G = book(G, q, il, lamLE, 'A');
    end

    % ---- B: gap-controlled (rho bisection, eqonly) ----
    for ib = 1:numel(brepB)
        p = base;  p.La = La;  p.z = [brepB(ib), brepB(ib), 1];
        rho_lo = 0.0145;  rho_hi = 0.06;
        glo = gap_at(p, rho_lo);  ghi = gap_at(p, rho_hi);
        if ~(glo < GAP_TARGET && ghi > GAP_TARGET)
            fprintf('  B: not bracketed at b_rep=%.2f (g=[%.2e,%.2e]); skipped\n', ...
                    brepB(ib), glo, ghi);
            continue
        end
        for it = 1:14
            rm = 0.5*(rho_lo+rho_hi);
            gm = gap_at(p, rm);
            if gm < GAP_TARGET, rho_lo = rm; else, rho_hi = rm; end
            if abs(gm-GAP_TARGET) < 0.02*GAP_TARGET, break, end
        end
        p.rho = rm;
        q = run_point_N(p);
        G = book(G, q, il, lamLE, 'B');
    end

    % ---- C: rho sweep ----
    for ir = 1:numel(rhoC)
        p = base;  p.La = La;  p.z = [0.10, 0.10, 1];  p.rho = rhoC(ir);
        q = run_point_N(p);
        G = book(G, q, il, lamLE, 'C');
    end
end

%% ================= V1: per-layer exponents =================
nL = numel(lamLE_layers);
lay = [G.layer]';
lm = log([G.m_a5])';  lg = log([G.gap])';  le = log(1-[G.R2])';
fprintf('\n========== V1: per-layer exponents (A+B+C triangle) ==========\n');
fprintf('%8s %5s | %9s %7s | %9s %7s | %8s %5s\n', ...
        'lam_LE','npts','e_m','se','e_g','se','fit R2','dof');
EM = zeros(nL,1); EG = zeros(nL,1); SEm = EM; SEg = EM;
for il = 1:nL
    k = (lay==il);
    Xl = [ones(sum(k),1), lm(k), lg(k)];
    bl = Xl\le(k);
    rl = le(k)-Xl*bl;
    dofl = sum(k)-3;
    s2 = sum(rl.^2)/max(dofl,1);
    sel = sqrt(s2*diag(inv(Xl'*Xl)));
    EM(il)=bl(2); EG(il)=bl(3); SEm(il)=sel(2); SEg(il)=sel(3);
    fr2 = 1 - sum(rl.^2)/sum((le(k)-mean(le(k))).^2);
    fprintf('%8.3f %5d | %9.3f %7.3f | %9.3f %7.3f | %8.4f %5d\n', ...
        lamLE_layers(il), sum(k), bl(2), sel(2), bl(3), sel(3), fr2, dofl);
end
fprintf('N=2 reference:        %9.3f         | %9.3f\n', e_m2, e_g2);
fprintf('VERDICT: exponent universality holds if all layers cover the N=2\n');
fprintf('values within ~2 se. The control layer (0.400) must recover them\n');
fprintf('by construction -- if it does not, the design (not the hypothesis)\n');
fprintf('is at fault.\n');

%% ================= V2: constrained-exponent amplitude =================
fprintf('\n========== V2: amplitude with exponents fixed at N=2 ==========\n');
amp = zeros(nL,1);  ampsd = zeros(nL,1);  invL = zeros(nL,1);
for il = 1:nL
    k = (lay==il);
    resid_c = le(k) - e_m2*lm(k) - e_g2*lg(k);
    amp(il) = mean(resid_c) - b0;          % shift vs N=2 surface
    ampsd(il) = std(resid_c);
    invL(il) = mean([G(lay'==il).invasion]);
    fprintf('lam_LE=%.3f : c-b0 = %+6.2f (sd %.2f)   <invasion> = %7.2f\n', ...
        lamLE_layers(il), amp(il), ampsd(il), invL(il));
end
fprintf('Control-layer sd sets the surface''s own error band.\n');

%% ================= V3: alpha robustness ledger =================
fprintf('\n========== V3: emergent pole ledger ==========\n');
fprintf('alpha range across %d points: [%.5f, %.5f]\n', ...
        numel(G), min([G.alpha]), max([G.alpha]));
fprintf('alpha/mu_RANK range: [%.4f, %.4f]\n', min([G.ratio]), max([G.ratio]));

%% ================= figures =================
figure(1)
subplot(1,2,1)
errorbar(1:nL, EM, 2*SEm, 'ko', 'MarkerSize', 9); hold on
yline(e_m2, 'r--', 'N=2');
set(gca,'XTick',1:nL,'XTickLabel',arrayfun(@(x)sprintf('%.3f',x),lamLE_layers,'uni',0));
grid on; xlabel('\lambda_{LE} layer'); ylabel('e_m (\pm 2 se)');
title('V1: constraint-mass exponent by layer')
subplot(1,2,2)
errorbar(1:nL, EG, 2*SEg, 'ko', 'MarkerSize', 9); hold on
yline(e_g2, 'r--', 'N=2');
set(gca,'XTick',1:nL,'XTickLabel',arrayfun(@(x)sprintf('%.3f',x),lamLE_layers,'uni',0));
grid on; xlabel('\lambda_{LE} layer'); ylabel('e_g (\pm 2 se)');
title('V1: gap exponent by layer')

figure(2)
errorbar(invL, amp, 2*ampsd, 'ko', 'MarkerSize', 9); hold on
yline(0,'r--'); set(gca,'XScale','log');
grid on; xlabel('layer mean invasion index'); ylabel('c_{layer} - b_0  (exponents fixed at N=2)');
title('V2: amplitude shift vs invasion (error bars: within-layer sd)')

save('u5_results.mat','G','EM','EG','SEm','SEg','amp','ampsd','invL', ...
     'lamLE_layers','b0','e_m2','e_g2');
fprintf('\nsaved -> u5_results.mat\n');

%% ================= local functions =================
function G = book(G, q, il, lamLE, sw)
    if ~q.ok
        fprintf('  %s: point FAILED (skipped)\n', sw);  return
    end
    q.layer = il;  q.lamLE = lamLE;  q.sweep3 = sw;
    q.invasion = q.r_slow/abs(q.mu1);
    G = [G, q];
    fprintf('  %s rho=%.4f b=%.2f : gap=%.2e m_a=%.2e mu1=%.4f alpha=%.4f 1-R2=%.2e inv=%.1f\n', ...
        sw, q.par.rho, q.par.z(1), q.gap, q.m_a5, q.mu1, q.alpha, 1-q.R2, q.invasion);
end

function g = gap_at(p, rho_try)
    p.rho = rho_try;
    p.opts = struct('eqonly',true);
    q = run_point_N(p);
    if q.converged, g = q.gap; else, g = NaN; end
end
