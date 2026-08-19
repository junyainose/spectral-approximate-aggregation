%% master_run.m
% W1 driver: recompute EVERYTHING through the canonical run_point pipeline
% and regenerate all paper figures/tables from a single source of truth.
%   Sec 1: baseline (I=250) with full diagnostics
%   Sec 2: grid robustness [150 250 500 1000]
%   Sec 3: sweep A (b_rep, rho fixed), B (gap-controlled), C (rho sweep)
%   Sec 4: pooled elasticity regression
%   Sec 5: figures F1-F6 (paper set)
% Runtime: dominated by I=1000 schur in Sec 2 and outer bisection in sweep B.
% Set flags below to skip heavy parts during development.

clear; clc; close all;

DO_GRID  = true;          % Sec 2 (I=1000 takes minutes)
DO_SWEEP = true;          % Sec 3
GAP_TARGET = 3.0e-4;

base = struct('I',250,'amin',0,'amax',200,'ga',1,'rho',0.015,'d',0.025, ...
              'al',0.36,'Aprod',1,'b_rep',0.10,'la',[0.40 0.028],'thetaZ',0.125);

R = struct();   % master results container

%% ---------------- Sec 1: baseline ----------------
fprintf('================ BASELINE (I=%d) ================\n', base.I);
p0 = base;  p0.opts = struct('envcheck',true,'do_eig',true);
bl = run_point(p0);
R.baseline = bl;
print_pt('baseline', bl);
fprintf('  env check = %.2e, condQ2 = %.2e, C0 = %d, tail = %.1e\n', ...
        bl.env_err, bl.condQ2, bl.C0_ok, bl.tail);
fprintf('  band errors [low | BC | high] = %.3e | %.3e | %.3e\n', bl.band_err);

%% ---------------- Sec 2: grid robustness ----------------
if DO_GRID
    fprintf('\n================ GRID ROBUSTNESS ================\n');
    Ilist = [150 250 500 1000];
    R.grid = struct([]);
    for ig = 1:numel(Ilist)
        p = base;  p.I = Ilist(ig);  p.opts = struct('do2pole',false,'do_eig',true);
        q = run_point(p);
        R.grid(ig).I = Ilist(ig);  R.grid(ig).pt = q;
        fprintf('I=%5d: r*=%.6f K=%.4f mu1=%.5f alpha=%.5f 1-R2=%.3e a/RANK=%.4f G0=%.3f\n', ...
            Ilist(ig), q.r, q.K, q.mu1, q.alpha, 1-q.R2, q.ratio, q.G0);
        fprintf('        [eig] |a|/|mu1|=%.1f  eta_best=%.3e (%.0fx)  eta_bc=%.3e  dcShare=%.2e  #<|a|=%d  eps=%.3f\n', ...
            abs(q.alpha)/abs(q.mu1), q.eig_eta_best, q.eig_eta_best/q.E1, ...
            q.eig_eta_best_bc, q.eig_dcShare1, q.eig_nBelowAlpha, q.eig_eps);
    end

    % --- CSV export (read-only of canonical fields; no computation) ---
    nG = numel(R.grid);
    vn = {'I','r','K','mu1','alpha','ratio_am','oneR2','E1', ...
          'eta_best','eta_best_bc','dcShare','nBelow','eps','g2','g3'};
    M = zeros(nG, numel(vn));
    for ig = 1:nG
        q = R.grid(ig).pt;
        M(ig,:) = [q.par.I, q.r, q.K, q.mu1, q.alpha, abs(q.alpha)/abs(q.mu1), ...
                   1-q.R2, q.E1, q.eig_eta_best, q.eig_eta_best_bc, q.eig_dcShare1, ...
                   q.eig_nBelowAlpha, q.eig_eps, q.eig_g2, q.eig_g3];
    end
    writetable(array2table(M,'VariableNames',vn), 'canonical_eig_grid.csv');
    fprintf('wrote canonical_eig_grid.csv (%d rows)\n', nG);
end

%% ---------------- Sec 3: sweeps ----------------
if DO_SWEEP
    % --- A: b_rep at fixed rho ---
    fprintf('\n================ SWEEP A ================\n');
    brA = [0.10 0.20 0.30 0.40 0.50];
    R.A = run_sweep(base, 'b_rep', num2cell(brA), 'A');

    % --- B: gap-controlled ---
    fprintf('\n================ SWEEP B (gap = %.1e) ================\n', GAP_TARGET);
    brB = [0.10 0.20 0.30];          % 0.40+ not bracketable (documented)
    R.B = struct([]);
    for ib = 1:numel(brB)
        p = base;  p.b_rep = brB(ib);  p.opts = struct('do2pole',false);
        rho_lo = 0.0145; rho_hi = 0.06;
        glo = gap_at(p, rho_lo);  ghi = gap_at(p, rho_hi);
        if ~(glo < GAP_TARGET && ghi > GAP_TARGET)
            warning('B: not bracketed at b_rep=%.2f', brB(ib));  continue
        end
        for it = 1:14
            rm = 0.5*(rho_lo+rho_hi);
            gm = gap_at(p, rm);
            if gm < GAP_TARGET, rho_lo = rm; else, rho_hi = rm; end
            if abs(gm-GAP_TARGET) < 0.02*GAP_TARGET, break, end
        end
        p.rho = rm;
        q = run_point(p);
        q.sweep = 'B';  R.B = [R.B, q];
        print_pt(sprintf('B b_rep=%.2f rho=%.4f', brB(ib), rm), q);
    end

    % --- C: rho sweep at fixed b_rep ---
    fprintf('\n================ SWEEP C ================\n');
    rhC = [0.015 0.020 0.030 0.045 0.060];
    R.C = run_sweep(base, 'rho', num2cell(rhC), 'C');
end

%% ---------------- Sec 4: pooled elasticity ----------------
if DO_SWEEP
    P = [R.A, R.B, R.C];
    P = P([P.ok]);
    lm = log([P.m_a5])';
    lg = log([P.gap])';  le = log(1-[P.R2])';
    X = [ones(numel(lm),1), lm, lg];
    bet = X\le;
    fitR2 = 1 - sum((le-X*bet).^2)/sum((le-mean(le)).^2);
    fprintf('\n=========== ELASTICITY (pooled, %d pts) ===========\n', numel(lm));
    fprintf('log(1-R2) = %.2f + (%.3f) log(m_a) + (%.3f) log(gap), fit R2 = %.4f\n', ...
            bet(1), bet(2), bet(3), fitR2);
    R.elasticity = struct('beta',bet,'fitR2',fitR2);
end

save('canonical_results.mat','R','base','GAP_TARGET','-v7.3');
fprintf('\nsaved -> canonical_results.mat\n');

%% ---------------- Sec 5: figures ----------------
bl = R.baseline;
n  = numel(bl.evL);

% F1: spectrum (full + slow zoom)
figure(1)
subplot(1,2,1)
plot(real(bl.evL), imag(bl.evL), 'b.', 'MarkerSize', 8); hold on
plot(0,0,'ko'); grid on
xlabel('Re \mu'); ylabel('Im \mu'); title('\sigma(L)')
subplot(1,2,2)
plot(real(bl.evL), imag(bl.evL), 'b.', 'MarkerSize', 12); hold on
plot(0,0,'ko'); grid on
xlim([-6*abs(bl.mu1), 0.5*abs(bl.mu1)]); ylim([-1e-3 1e-3])
xlabel('Re \mu'); title('slow branch (zoom)')

% F2: |G| and one-pole fit
figure(2)
Ghat = bl.beta./(1i*bl.wgrid - bl.alpha);
loglog(bl.wgrid, abs(bl.G), 'k', 'LineWidth', 1.6); hold on
loglog(bl.wgrid, abs(Ghat), 'r--', 'LineWidth', 1.3);
xline(bl.par.thetaZ, ':');
xline(2*pi/32, ':', 'BC band'); xline(2*pi/6, ':');
grid on; xlabel('\omega (rad/qtr)'); ylabel('|G|');
legend('|G|','one-pole fit'); title('Transfer function and one-pole approximation')

% F3: fidelity spectrum (W2b figure)
figure(3)
SZ = 2*bl.par.thetaZ ./ (bl.par.thetaZ^2 + bl.wgrid.^2);
loglog(bl.wgrid, abs(bl.G-Ghat).^2.*SZ, 'k', 'LineWidth', 1.5); hold on
Ww = abs(1i*bl.wgrid - bl.a1_reg).^2 .* SZ;
loglog(bl.wgrid, abs(bl.G-Ghat).^2.*Ww, 'b--', 'LineWidth', 1.2);
xline(2*pi/32, ':'); xline(2*pi/6, ':');
grid on; xlabel('\omega'); ylabel('weighted |G-Ghat|^2');
legend('S_Z weight (E_1 / path variance)','W weight (R^2)');
title('Fidelity spectrum with band boundaries')

% F4: sweep A panels
if DO_SWEEP && ~isempty(R.A)
    A = R.A([R.A.ok]);
    figure(4)
    bb = arrayfun(@(s)s.par.b_rep, A);
    subplot(2,2,1); semilogy(bb, 1-[A.R2], 'ko-'); grid on
    xlabel('b_{rep}'); ylabel('1-R^2'); title('closure error')
    subplot(2,2,2); semilogy(bb, [A.E1], 'ko-'); hold on
    semilogy(bb, [A.E2], 'rs-'); grid on; legend('E_1','E_2');
    xlabel('b_{rep}'); title('pole-fit errors')
    subplot(2,2,3); semilogy(bb, [A.m_a5], 'ko-'); hold on
    semilogy(bb, [A.gap], 'rs-'); grid on; legend('m_a','\rho-r*');
    xlabel('b_{rep}'); title('channels')
    subplot(2,2,4); plot(bb, [A.ratio], 'ko-'); grid on
    xlabel('b_{rep}'); ylabel('\alpha/\mu_{RANK}'); title('mean-field deviation')
end

% F5: elasticity scatter
if DO_SWEEP
    figure(5)
    mk = {'ko','rs','b^'};  sw = {R.A, R.B, R.C};
    for k = 1:3
        S = sw{k};  if isempty(S), continue, end
        S = S([S.ok]);
        subplot(1,2,1); hold on
        loglog([S.gap], 1-[S.R2], mk{k}, 'MarkerSize', 8);
        subplot(1,2,2); hold on
        loglog([S.m_a5], 1-[S.R2], mk{k}, 'MarkerSize', 8);
    end
    subplot(1,2,1); set(gca,'XScale','log','YScale','log'); grid on
    xlabel('\rho - r*'); ylabel('1-R^2'); legend('A','B','C')
    subplot(1,2,2); set(gca,'XScale','log','YScale','log'); grid on
    xlabel('m_a'); ylabel('1-R^2'); legend('A','B','C')
end

fprintf('figures 1-5 generated.\n');

%% ================= local functions =================
function out = run_sweep(base, fld, vals, tag)
    out = struct([]);
    for k = 1:numel(vals)
        p = base;  p.(fld) = vals{k};
        p.opts = struct('do2pole', strcmp(tag,'A'));   % 2-pole only where used
        q = run_point(p);
        q.sweep = tag;
        out = [out, q]; %#ok<AGROW>
        if q.ok, print_pt(sprintf('%s %s=%.3f', tag, fld, vals{k}), q); end
    end
end

function g = gap_at(p, rho_try)
    p.rho = rho_try;
    p.opts = struct('eqonly',true);
    q = run_point(p);
    if q.converged, g = q.gap; else, g = NaN; end
end

function print_pt(tag, q)
    if ~q.ok, fprintf('%s : FAILED\n', tag); return, end
    fprintf('%s : gap=%.3e m_a=%.3e mu1=%.5f alpha=%.5f a/RANK=%.4f 1-R2=%.3e E1=%.3e\n', ...
        tag, q.gap, q.m_a5, q.mu1, q.alpha, q.ratio, 1-q.R2, q.E1);
end