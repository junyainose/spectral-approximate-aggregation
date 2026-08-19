%% u6_boundary.m
% Two follow-ups to u5b:
%  PART 1 (instant): confidence-ellipse analysis of the per-layer
%    exponent estimates. Tests whether the apparent cross-class
%    invariant d = e_m - e_g (~2.2 in all layers) is genuinely
%    well-identified or an artifact of the sloppy direction
%    (within-sweep collinearity of log m_a and log gap).
%    For each layer report: var along (1,-1)/sqrt2 (the d-direction)
%    vs var along (1,1)/sqrt2. If the d-direction is the LOW-variance
%    direction, the invariance is real measurement, not artifact.
%  PART 2 (~40 min): boundary refinement. Two intermediate layers
%    lam_LE in {0.20, 0.10} on the identical triangle, to resolve
%    whether the class transition (twin-class -> slow-mode class)
%    is sharp or a crossover in e_m(lam_LE).
%
% Requires: run_point_N.m, u5b_results.mat

clear; clc; close all;
load u5b_results.mat G laynames

base = struct('I',250,'amin',0,'amax',200,'ga',1,'rho',0.015,'d',0.025, ...
              'al',0.36,'Aprod',1,'thetaZ',0.125);
u_tot = 0.065;  s_L = 1/3;  lam_EU = 0.028;
ppi_t = [s_L*u_tot, (1-s_L)*u_tot, 1-u_tot];

%% ================= PART 2 first: compute boundary layers =================
% (so PART 1's ellipse analysis can include them in one pass)
lamLE_new = [0.20, 0.10];
brepA = [0.05 0.10 0.15 0.20 0.30];
brepB = [0.20 0.30];
rhoC  = [0.020 0.030 0.045];

nOld = max([G.layer]);
for inew = 1:numel(lamLE_new)
    il = nOld + inew;
    lamLE = lamLE_new(inew);
    lamSL = s_L/(1-s_L) * lamLE;
    lamSE = (ppi_t(3)*lam_EU - ppi_t(1)*lamLE) / ppi_t(2);
    La = [ -lamLE,            0,      lamLE ;
            lamSL, -(lamSL+lamSE),    lamSE ;
                0,        lam_EU,   -lam_EU ];
    laynames{il} = sprintf('%.3f', lamLE); %#ok<SAGROW>
    fprintf('\n############ NEW LAYER %d: lam_LE = %.3f ############\n', il, lamLE);

    target_l = NaN;
    for ib = 1:numel(brepA)
        p = base;  p.La = La;  p.z = [brepA(ib), brepA(ib), 1];
        q = run_point_N(p);
        [G, tg] = book(G, q, il, lamLE, 'A', brepA(ib));
        if ~isnan(tg), target_l = tg; end
    end
    if ~isnan(target_l)
        fprintf('  [layer gap target = %.3e]\n', target_l);
        for ib = 1:numel(brepB)
            p = base;  p.La = La;  p.z = [brepB(ib), brepB(ib), 1];
            rho_lo = 0.011;  rho_hi = 0.06;
            glo = gap_at(p, rho_lo);  ghi = gap_at(p, rho_hi);
            if ~(glo < target_l && ghi > target_l)
                fprintf('  B: not bracketed at b=%.2f; skipped\n', brepB(ib));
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
            G = book(G, q, il, lamLE, 'B', brepB(ib));
        end
    end
    for ir = 1:numel(rhoC)
        p = base;  p.La = La;  p.z = [0.10, 0.10, 1];  p.rho = rhoC(ir);
        q = run_point_N(p);
        G = book(G, q, il, lamLE, 'C', 0.10);
    end
end

%% ================= PART 1: ellipse / invariant-combination analysis ====
nLay = max([G.layer]);
lay = [G.layer]';
lm = log([G.m_a5])';  lg = log([G.gap])';  le = log(1-[G.R2])';

fprintf('\n========== invariant combination d = e_m - e_g ==========\n');
fprintf('%10s | %7s %7s | %8s %6s | %12s %12s | %6s\n', ...
 'layer','e_m','e_g','d','se(d)','var(1,-1)dir','var(1,+1)dir','ratio');
EM=zeros(nLay,1);EG=EM;SEm=EM;SEg=EM;Dv=EM;SEd=EM; COVS=cell(nLay,1);
for il = 1:nLay
    k = (lay==il);
    Xl = [ones(sum(k),1), lm(k), lg(k)];
    bl = Xl\le(k);
    rl = le(k)-Xl*bl;  dofl = sum(k)-3;
    s2 = sum(rl.^2)/max(dofl,1);
    V = s2*inv(Xl'*Xl);  V2 = V(2:3,2:3);
    EM(il)=bl(2); EG(il)=bl(3);
    SEm(il)=sqrt(V2(1,1)); SEg(il)=sqrt(V2(2,2));
    Dv(il) = bl(2)-bl(3);
    SEd(il)= sqrt(V2(1,1)+V2(2,2)-2*V2(1,2));
    vminus = (V2(1,1)+V2(2,2)-2*V2(1,2))/2;   % variance along (1,-1)/sqrt2
    vplus  = (V2(1,1)+V2(2,2)+2*V2(1,2))/2;   % variance along (1,+1)/sqrt2
    COVS{il} = V2;
    fprintf('%10s | %7.3f %7.3f | %8.3f %6.3f | %12.2e %12.2e | %6.2f\n', ...
        laynames{il}, bl(2), bl(3), Dv(il), SEd(il), vminus, vplus, vplus/vminus);
end
fprintf(['READ: ratio >> 1 means the d-direction is the WELL-identified\n' ...
         'direction (invariance is real); ratio << 1 means d lies along the\n' ...
         'sloppy direction (invariance would be an identification artifact).\n']);

%% ================= figures =================
figure(1)  % confidence ellipses in the (e_m, e_g) plane
hold on
cols = lines(nLay);
t = linspace(0,2*pi,100);
for il = 1:nLay
    [Ve, De] = eig(COVS{il});
    xy = [EM(il);EG(il)] + 2*Ve*sqrt(De)*[cos(t); sin(t)];
    plot(xy(1,:), xy(2,:), '-', 'Color', cols(il,:), 'LineWidth', 1.4);
    plot(EM(il), EG(il), 'o', 'Color', cols(il,:), 'MarkerFaceColor', cols(il,:));
    text(EM(il)+0.02, EG(il), laynames{il}, 'Color', cols(il,:));
end
% iso-d guide lines
for dd = [2.0 2.2 2.4]
    em = linspace(0.5, 1.7, 2);  plot(em, em-dd, 'k:');
end
grid on; xlabel('e_m'); ylabel('e_g');
title('2\sigma ellipses; dotted lines = iso-(e_m - e_g)')

figure(2)  % flow of exponents across the lever (class boundary)
% order layers by lamLE: twin plotted at lamLE = 0.40 marker as reference
lamvals = nan(nLay,1);
for il = 1:nLay
    kk = find(lay==il, 1);
    if ~isnan(G(kk).lamLE), lamvals(il) = G(kk).lamLE; else, lamvals(il) = NaN; end
end
[lv, ord] = sort(lamvals);  ord = ord(~isnan(lv));  lv = lv(~isnan(lv));
subplot(1,2,1)
errorbar(lv, EM(ord), 2*SEm(ord), 'ko-', 'MarkerSize', 8); hold on
yline(EM(1), 'r--', 'twin');
set(gca,'XScale','log'); grid on
xlabel('\lambda_{LE}'); ylabel('e_m (\pm 2 se)'); title('class boundary: e_m')
subplot(1,2,2)
errorbar(lv, EG(ord), 2*SEg(ord), 'ko-', 'MarkerSize', 8); hold on
yline(EG(1), 'r--', 'twin');
set(gca,'XScale','log'); grid on
xlabel('\lambda_{LE}'); ylabel('e_g (\pm 2 se)'); title('class boundary: e_g')

save('u6_results.mat','G','EM','EG','SEm','SEg','Dv','SEd','COVS','laynames');
fprintf('\nsaved -> u6_results.mat\n');

%% ================= local functions =================
function [G, tg] = book(G, q, il, lamLE, sw, brep)
    tg = NaN;
    if ~q.ok
        fprintf('  %s: point FAILED (skipped)\n', sw);  return
    end
    q.layer = il;  q.lamLE = lamLE;  q.sweep3 = sw;
    q.invasion = q.r_slow/abs(q.mu1);
    G = [G, q];
    fprintf('  %s rho=%.4f b=%.2f : gap=%.2e m_a=%.2e mu1=%.4f alpha=%.4f 1-R2=%.2e\n', ...
        sw, q.par.rho, q.par.z(1), q.gap, q.m_a5, q.mu1, q.alpha, 1-q.R2);
    if abs(brep-0.10) < 1e-9 && abs(q.par.rho-0.015) < 1e-9, tg = q.gap; end
end

function g = gap_at(p, rho_try)
    p.rho = rho_try;
    p.opts = struct('eqonly',true);
    q = run_point_N(p);
    if q.converged, g = q.gap; else, g = NaN; end
end
