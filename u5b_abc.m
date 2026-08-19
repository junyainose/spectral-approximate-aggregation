%% u5b_abc.m
% Corrected verdict run. Changes vs u5_abc:
%  (1) TWIN CONTROL: an exact N=2 layer (2-state La) run on the IDENTICAL
%      triangle design. All layer exponents are compared to the twin --
%      not to the old N=2 pooled numbers, whose design region (b_rep to
%      0.5, rho to 0.06) differs and confounds local-exponent curvature.
%  (2) LAYER-SPECIFIC gap target for sweep B: target = the layer's own
%      baseline gap (A point at b_rep = 0.10). Gap control identifies
%      within a layer; a common cross-layer target was never needed and
%      destroyed sweep B in the deep layers.
%  (3) rho bracket widened downward (rho_lo = 0.011).
%
% Verdicts:
%  V1' layer exponents vs TWIN exponents (same-design comparison)
%  V2' amplitude with exponents fixed at TWIN values, shift vs twin level
%  V3' pole ledger (alpha/mu_RANK) over all points incl. twin
%
% Requires: run_point_N.m. Runtime ~ 60 pts, 2-2.5 h.

clear; clc; close all;

base = struct('I',250,'amin',0,'amax',200,'ga',1,'rho',0.015,'d',0.025, ...
              'al',0.36,'Aprod',1,'thetaZ',0.125);
u_tot  = 0.065;  s_L = 1/3;  lam_EU = 0.028;
ppi_t  = [s_L*u_tot, (1-s_L)*u_tot, 1-u_tot];

lamLE_layers = [0.40, 0.05, 0.02, 0.005];     % N=3 layers
brepA = [0.05 0.10 0.15 0.20 0.30];
brepB = [0.20 0.30];                          % b=0.10 anchor is the A point
rhoC  = [0.015 0.020 0.030 0.045];

nLay = numel(lamLE_layers) + 1;               % +1 = twin (layer index 1)
G = struct([]);

for il = 1:nLay
    if il == 1
        % ---- TWIN: exact N=2 on the identical design ----
        La = [ -0.40, 0.40 ; 0.028, -0.028 ];
        mkz = @(b) [b, 1];
        layname = 'TWIN N=2';
        lamLE = NaN;
    else
        lamLE = lamLE_layers(il-1);
        lamSL = s_L/(1-s_L) * lamLE;
        lamSE = (ppi_t(3)*lam_EU - ppi_t(1)*lamLE) / ppi_t(2);
        La = [ -lamLE,            0,      lamLE ;
                lamSL, -(lamSL+lamSE),    lamSE ;
                    0,        lam_EU,   -lam_EU ];
        mkz = @(b) [b, b, 1];
        layname = sprintf('lam_LE = %.3f', lamLE);
    end
    fprintf('\n############ LAYER %d: %s ############\n', il, layname);

    % ---- A: b_rep sweep; record layer gap target at b = 0.10 ----
    target_l = NaN;
    for ib = 1:numel(brepA)
        p = base;  p.La = La;  p.z = mkz(brepA(ib));
        q = run_point_N(p);
        G = book(G, q, il, lamLE, 'A');
        if q.ok && abs(brepA(ib)-0.10) < 1e-9, target_l = q.gap; end
    end
    if isnan(target_l)
        warning('layer %d: no baseline gap target; B skipped', il);  continue
    end
    fprintf('  [layer gap target = %.3e]\n', target_l);

    % ---- B: gap-controlled at the LAYER target ----
    for ib = 1:numel(brepB)
        p = base;  p.La = La;  p.z = mkz(brepB(ib));
        rho_lo = 0.011;  rho_hi = 0.06;
        glo = gap_at(p, rho_lo);  ghi = gap_at(p, rho_hi);
        if ~(glo < target_l && ghi > target_l)
            fprintf('  B: not bracketed at b=%.2f (g=[%.2e,%.2e], tgt %.2e); skipped\n', ...
                    brepB(ib), glo, ghi, target_l);
            continue
        end
        for it = 1:14
            rm = 0.5*(rho_lo+rho_hi);
            gm = gap_at(p, rm);
            if gm < target_l, rho_lo = rm; else, rho_hi = rm; end
            if abs(gm-target_l) < 0.02*target_l, break, end
        end
        p.rho = rm;
        q = run_point_N(p);
        G = book(G, q, il, lamLE, 'B');
    end

    % ---- C: rho sweep ----
    for ir = 1:numel(rhoC)
        if abs(rhoC(ir)-0.015) < 1e-9, continue, end   % A b=0.10 point reused
        p = base;  p.La = La;  p.z = mkz(0.10);  p.rho = rhoC(ir);
        q = run_point_N(p);
        G = book(G, q, il, lamLE, 'C');
    end
end

%% ================= V1': layer exponents vs twin =================
lay = [G.layer]';
lm = log([G.m_a5])';  lg = log([G.gap])';  le = log(1-[G.R2])';
fprintf('\n========== V1'': per-layer exponents (twin-referenced) ==========\n');
fprintf('%14s %5s | %9s %7s | %9s %7s | %8s\n', ...
        'layer','npts','e_m','se','e_g','se','fit R2');
EM = zeros(nLay,1); EG = EM; SEm = EM; SEg = EM; CC = EM;
laynames = [{'TWIN N=2'}, arrayfun(@(x)sprintf('%.3f',x),lamLE_layers,'uni',0)];
for il = 1:nLay
    k = (lay==il);
    Xl = [ones(sum(k),1), lm(k), lg(k)];
    bl = Xl\le(k);
    rl = le(k)-Xl*bl;
    dofl = sum(k)-3;  s2 = sum(rl.^2)/max(dofl,1);
    sel = sqrt(s2*diag(inv(Xl'*Xl)));
    EM(il)=bl(2); EG(il)=bl(3); SEm(il)=sel(2); SEg(il)=sel(3); CC(il)=bl(1);
    fr2 = 1 - sum(rl.^2)/sum((le(k)-mean(le(k))).^2);
    fprintf('%14s %5d | %9.3f %7.3f | %9.3f %7.3f | %8.4f\n', ...
        laynames{il}, sum(k), bl(2), sel(2), bl(3), sel(3), fr2);
end
fprintf('VERDICT: compare layers 2-5 to layer 1 (twin). Same design region,\n');
fprintf('same estimator -- curvature and metrology cancel in the comparison.\n');

%% ================= V2': twin-constrained amplitude =================
fprintf('\n========== V2'': amplitude, exponents fixed at TWIN values ==========\n');
emT = EM(1);  egT = EG(1);
kT = (lay==1);
cT = mean(le(kT) - emT*lm(kT) - egT*lg(kT));
for il = 1:nLay
    k = (lay==il);
    resid_c = le(k) - emT*lm(k) - egT*lg(k);
    invL = mean([G(lay'==il).invasion]);
    fprintf('%14s : c - c_twin = %+6.2f (sd %.2f)   <invasion> = %s\n', ...
        laynames{il}, mean(resid_c)-cT, std(resid_c), inv_str(il, invL));
end

%% ================= V3': pole ledger =================
fprintf('\n========== V3'': emergent pole ledger (%d points) ==========\n', numel(G));
fprintf('alpha/mu_RANK range: [%.4f, %.4f]\n', min([G.ratio]), max([G.ratio]));

%% ================= figure =================
figure(1)
subplot(1,2,1)
errorbar(1:nLay, EM, 2*SEm, 'ko', 'MarkerSize', 9); hold on
yline(EM(1), 'r--', 'twin');
set(gca,'XTick',1:nLay,'XTickLabel',laynames); grid on
ylabel('e_m (\pm 2 se)'); title('V1'': e_m, twin-referenced')
subplot(1,2,2)
errorbar(1:nLay, EG, 2*SEg, 'ko', 'MarkerSize', 9); hold on
yline(EG(1), 'r--', 'twin');
set(gca,'XTick',1:nLay,'XTickLabel',laynames); grid on
ylabel('e_g (\pm 2 se)'); title('V1'': e_g, twin-referenced')

save('u5b_results.mat','G','EM','EG','SEm','SEg','laynames');
fprintf('\nsaved -> u5b_results.mat\n');

%% ================= local functions =================
function s = inv_str(il, invL)
    if il == 1, s = 'n/a (no slow mode)';
    else, s = sprintf('%7.2f', invL); end
end

function G = book(G, q, il, lamLE, sw)
    if ~q.ok
        fprintf('  %s: point FAILED (skipped)\n', sw);  return
    end
    q.layer = il;  q.lamLE = lamLE;  q.sweep3 = sw;
    if il == 1
        q.invasion = NaN;     % twin has no slow income mode by construction
    else
        q.invasion = q.r_slow/abs(q.mu1);
    end
    G = [G, q];
    fprintf('  %s rho=%.4f b=%.2f : gap=%.2e m_a=%.2e mu1=%.4f alpha=%.4f 1-R2=%.2e\n', ...
        sw, q.par.rho, q.par.z(1), q.gap, q.m_a5, q.mu1, q.alpha, 1-q.R2);
end

function g = gap_at(p, rho_try)
    p.rho = rho_try;
    p.opts = struct('eqonly',true);
    q = run_point_N(p);
    if q.converged, g = q.gap; else, g = NaN; end
end
