%% u10_final.m -- characterization of approximate aggregation by observable (final integrated run)
% ------------------------------------------------------------------------
% Claim (alignment): aggregation quality is set not by the state space but by whether
%  the aggregation observable aligns with the dominant I/O mode. In Aiyagari, capital
%  (=GE conjugate, smooth monotone) aligns rank-one and closes with one pole; not general.
%  In Huggett (capital goes dark under bond clearing) the aligned observable vanishes and closure degrades.
%
% This script sweeps both economies with the same observable family and estimator, closing two confounds:
%  Confound 1 (conjugacy vs roughness): include psi_r = saving policy s in both. If s
%    degrades by roughness in Aiyagari (though non-conjugate), Huggett psi_r degradation is roughness too.
%  Confound 2 (persistence AR1): recompute winner alpha over thetaZ in {0.05,0.125,0.5} and flat (iid) weight.
%    Invariant alpha => persistence sits in the observation weight; alpha is a robust time
%    constant of the input-output map (L,B,C).
%
% Outputs:
%  CSV : u10_obs_sweep.csv / u10_hankel.csv / u10_persistence.csv
%  FIG : u10_fig1_closure.png (1-R^2) / u10_fig2_hankel.png / u10_fig3_persistence.png
%  MAT : u10_final_results.mat
%
% Requires: run_point.m, run_point_hugg.m, canonical_results.mat
% ------------------------------------------------------------------------
clear; clc; close all;

%% ===== common setup =====
NW    = 100;
wgrid = logspace(-5, 0.7, NW)';
agrid = -logspace(log10(2e-4), log10(0.5), 600);
thetaZ0 = 0.125;
SZ0   = 2*thetaZ0 ./ (thetaZ0^2 + wgrid.^2);
swz0  = sqrt(SZ0);
tzList = [0.05 0.125 0.5];                         % persistence robustness

w_aiy = 2.2119; gap_target = 2.96e-4;              % fallback
try
    Sc = load('canonical_results.mat','R');
    w_aiy = Sc.R.baseline.w;  gap_target = Sc.R.baseline.gap;
    fprintf('Aiyagari baseline loaded: w=%.4f, gap_target=%.3e\n', w_aiy, gap_target);
catch
    warning('failed to load canonical_results.mat; using w_aiy=%.2f, gap=%.1e', w_aiy, gap_target);
end

b_rep = 0.10;
aiy_base = struct('I',250,'amin',0,'amax',200,'ga',1,'rho',0.015,'d',0.025, ...
                  'al',0.36,'Aprod',1,'b_rep',b_rep,'la',[0.40 0.028],'thetaZ',thetaZ0, ...
                  'opts',struct('do2pole',false));
hug_base = struct('I',250,'amin',-0.5,'amax',200,'ga',1,'rho',0.015, ...
                  'la',[0.40 0.028],'e',w_aiy*[b_rep 1],'thetaZ',thetaZ0,'Bbar',NaN);

%% ===== Aiyagari: run + saving-policy reconstruction + sweep =====
fprintf('\n===== Aiyagari =====\n');
qA = run_point(aiy_base);
assert(qA.ok, 'Aiyagari run_point failed');
sA = recon_aiy_policy(qA.r, qA.w, qA.par);          % saving policy (I x 2)
aA = qA.par.a; daA = qA.par.da;
cA = qA.w*(ones(qA.par.I,1)*qA.par.z) + qA.r*[aA,aA] - sA;   % consumption: c = w z + r a - s
[namesA, phisA] = make_obs(aA, sA, cA);
RA = sweep_one(qA.L, qA.B, aA, daA, wgrid, swz0, agrid, phisA, namesA);
print_table('Aiyagari', RA);
fprintf('  r*=%.5f  gap=%.3e\n', qA.r, qA.gap);

%% ===== Huggett: gap match (Bbar bisection) + run + sweep =====
fprintf('\n===== Huggett (gap match) =====\n');
fprintf('Phase1: bisect Bbar to gap=%.2e ...\n', gap_target);
Bbar = bisect_Bbar(hug_base, gap_target);
hb = hug_base; hb.Bbar = Bbar;
qH = run_point_hugg(hb);
assert(qH.ok, 'Huggett run_point_hugg failed');
aH = qH.par.a; daH = qH.par.da;  sH = qH.spol;
cH = ones(qH.par.I,1)*hb.e + qH.r*[aH,aH] - sH;     % consumption: c = e + r a - s (endowment economy)
[namesH, phisH] = make_obs(aH, sH, cH);
RH = sweep_one(qH.L, qH.B, aH, daH, wgrid, swz0, agrid, phisH, namesH);
print_table('Huggett', RH);
fprintf('  Bbar=%.4f  r*=%.5f  gap=%.3e  dark_ratio=%.2e\n', Bbar, qH.r, qH.gap, qH.dark_ratio);

%% ===== compare alignment candidates: which quantity monotonically predicts 1-R^2 =====
fprintf('\n===== alignment candidates vs closure (both economies pooled) =====\n');
ALL = struct([]); ac=0;
for src = {{'Aiy',RA},{'Hug',RH}}
    tag=src{1}{1}; Rr=src{1}{2};
    for k=1:numel(Rr)
        if Rr(k).dark, continue, end
        ac=ac+1; ALL(ac).tag=tag; ALL(ac).name=Rr(k).name;
        ALL(ac).s2=Rr(k).s2; ALL(ac).balconc1=Rr(k).balconc1; ALL(ac).balconc1w=Rr(k).balconc1w;
        ALL(ac).align1=Rr(k).align1; ALL(ac).align1u=Rr(k).align1u; ALL(ac).oneR=1-Rr(k).R2;
    end
end
% table (ascending s2 = order of better closure)
[~,o]=sort([ALL.s2]); ALLs=ALL(o);
fprintf('%-4s %-16s | %9s %9s %9s %9s %9s | %11s\n','econ','observable', ...
        's2/s1','balcnc1','balcnc1w','align1SZ','align1u','1-R^2');
for k=1:numel(ALLs)
    fprintf('%-4s %-16s | %9.2e %9.4f %9.4f %9.4f %9.4f | %11.4e\n', ALLs(k).tag, ALLs(k).name, ...
        ALLs(k).s2, ALLs(k).balconc1, ALLs(k).balconc1w, ALLs(k).align1, ALLs(k).align1u, ALLs(k).oneR);
end
% |Spearman| of each candidate vs 1-R^2 (expect: s2 positive, concentration negative)
lr = log([ALL.oneR]');
cand = {'s2',[ALL.s2]'; 'balconc1',[ALL.balconc1]'; 'balconc1w',[ALL.balconc1w]'; ...
        'align1SZ',[ALL.align1]'; 'align1u',[ALL.align1u]'};
fprintf('\n%-12s %10s\n','candidate','Spearman');
for c=1:size(cand,1)
    rho = spearman_nt(cand{c,2}, lr);
    fprintf('%-12s %+10.3f\n', cand{c,1}, rho);
end
fprintf('READ: candidate with |Spearman| near 1 is the best predictor. s2 positive (s2 up -> error up),\n');
fprintf('      concentration (balconc) expected negative (conc up -> error down). Strongest defines alignment.\n');
fprintf('      align1SZ uses the S_Z-weighted excitation covariance; align1u uses the unweighted\n');
fprintf('      controllability gramian, the same weighting as balconc1. Compare balconc1 with\n');
fprintf('      align1u to isolate observability from the choice of weight.\n');

%% ===== Confound 1: conjugacy vs roughness (compare psi_r to constraint in both) =====
fprintf('\n===== Confound 1: is psi_r=s conjugate or just rough =====\n');
iC=1; iP=2; iA2=3; iCon=5;                           % columns: capital/psi_r/a^2/constraint
fprintf('Aiyagari : capital 1-R^2=%.3e | psi_r(s) 1-R^2=%.3e | a^2 1-R^2=%.3e | constraint 1-R^2=%.3e\n', ...
        1-RA(iC).R2, 1-RA(iP).R2, 1-RA(iA2).R2, 1-RA(iCon).R2);
fprintf('Huggett  : capital %s        | psi_r(s) 1-R^2=%.3e | a^2 1-R^2=%.3e | constraint 1-R^2=%.3e\n', ...
        tern(RA(iC).dark,'DARK','live'), 1-RH(iP).R2, 1-RH(iA2).R2, 1-RH(iCon).R2);
fprintf('READ: if Aiyagari psi_r(s) ~ constraint (both rough, non-conjugate) degrades,\n');
fprintf('      Huggett psi_r degradation is roughness too; conjugacy irrelevant (supports alignment/smoothness).\n');

%% ===== Confound 2: winner-alpha invariance to persistence thetaZ and flat (iid) weight =====
fprintf('\n===== Confound 2: winner alpha invariance to thetaZ / weight =====\n');
% identify each economy's winner (min 1-R^2, excluding dark)
RApool = RA; for k=1:numel(RApool), if RApool(k).dark, RApool(k).R2=-inf; end, end
[~,wA] = max([RApool.R2]);   % max R2 = min 1-R2
RHpool = RH; for k=1:numel(RHpool), if RHpool(k).dark, RHpool(k).R2=-inf; end, end
[~,wH] = max([RHpool.R2]);
fprintf('winner: Aiyagari = %s,  Huggett = %s\n', namesA{wA}, namesH{wH});
fprintf('%-10s %8s | %12s %12s | %12s\n','economy','thetaZ','alpha(own)','alpha(flat)','1-R^2(own)');
PERS = struct([]);  pc=0;
for ec = 1:2
    if ec==1, base=aiy_base; runner=@run_point;      widx=wA; mkphi=@(q)winner_phi(q,wA);  econ='Aiyagari';
    else,     base=hb;       runner=@run_point_hugg; widx=wH; mkphi=@(q)winner_phi(q,wH);  econ='Huggett'; end
    for tz = tzList
        p = base; p.thetaZ = tz;
        if ec==1, p.opts=struct('do2pole',false); end
        qz = runner(p);
        if ~qz.ok, continue, end
        phi = mkphi(qz);
        [al_own, R2_own] = obs_alpha(qz, phi, wgrid, tz,   agrid);   % own weight
        [al_flat, ~]     = obs_alpha(qz, phi, wgrid, -1,   agrid);   % flat weight (iid)
        pc=pc+1; PERS(pc).econ=econ; PERS(pc).thetaZ=tz; PERS(pc).al_own=al_own;
        PERS(pc).al_flat=al_flat; PERS(pc).R2_own=R2_own;
        fprintf('%-10s %8.3f | %12.5f %12.5f | %12.4e\n', econ, tz, al_own, al_flat, 1-R2_own);
    end
end
fprintf('READ: if alpha is stable across thetaZ and weight, it is a robust time constant of the\n');
fprintf('      input-output map (L,B,C), not an artifact of the evaluation weight. Persistence\n');
fprintf('      affects only S_Z (which frequencies the error is measured at); AR1 concern resolved.\n');

%% ===== output location (absolute path) =====
outdir = fullfile(pwd,'u10_out');
if ~exist(outdir,'dir'), mkdir(outdir); end
fprintf('\n===== output folder: %s =====\n', outdir);

%% ===== figures =====
% Fig1: closure error 1-R^2 by observable (Aiyagari vs Huggett)
fig1 = figure('Position',[100 100 1000 420]);
plot_closure(RA, namesA, 'Aiyagari', 1);
plot_closure(RH, namesH, 'Huggett(gap matched)', 2);
save_fig(fig1, fullfile(outdir,'u10_fig1_closure.png'));

% Fig2: Hankel singular-value decay (Aiyagari vs Huggett)
fig2 = figure('Position',[100 100 1000 420]);
plot_hankel(RA, namesA, 'Aiyagari', 1);
plot_hankel(RH, namesH, 'Huggett(gap matched)', 2);
save_fig(fig2, fullfile(outdir,'u10_fig2_hankel.png'));

% Fig3: winner-alpha invariance to persistence
fig3 = figure('Position',[100 100 640 420]);
hold on
for ec = 1:2
    econ = tern(ec==1,'Aiyagari','Huggett');
    kk = strcmp({PERS.econ},econ);
    tzv = [PERS(kk).thetaZ];  alo = [PERS(kk).al_own];  alf = [PERS(kk).al_flat];
    plot(tzv, alo, 'o-', 'LineWidth',1.5, 'DisplayName',[econ ' (own wt)']);
    plot(tzv, alf, 's--','LineWidth',1.0, 'DisplayName',[econ ' (flat/iid)']);
end
set(gca,'XScale','log'); grid on; xlabel('\theta_Z (persistence)'); ylabel('winner \alpha');
title('confound2: winner \alpha invariant to persistence & weight'); legend('Location','best','FontSize',8)
save_fig(fig3, fullfile(outdir,'u10_fig3_persistence.png'));

% Fig4: alignment candidates vs closure error (left: s2/s1, right: 1-balconc1). Both economies.
fig4 = figure('Position',[100 100 1000 440]);
econs = {{'Aiyagari',RA,'o'},{'Huggett',RH,'s'}};
subplot(1,2,1); hold on
for e=1:2
    Rr=econs{e}{2}; mkk=econs{e}{3};
    for k=1:numel(Rr)
        if Rr(k).dark, continue, end
        loglog(Rr(k).s2, 1-Rr(k).R2, mkk,'MarkerSize',8,'LineWidth',1.2);
        text(Rr(k).s2*1.08, 1-Rr(k).R2, Rr(k).name,'FontSize',6);
    end
end
set(gca,'XScale','log','YScale','log'); grid on
xlabel('\sigma_2/\sigma_1  (second Hankel ratio)'); ylabel('1 - R^2');
title('(b) \sigma_2/\sigma_1 vs closure error');

subplot(1,2,2); hold on
for e=1:2
    Rr=econs{e}{2}; mkk=econs{e}{3};
    for k=1:numel(Rr)
        if Rr(k).dark || isnan(Rr(k).balconc1w), continue, end
        x=max(1-Rr(k).balconc1w,1e-6);
        loglog(x, 1-Rr(k).R2, mkk,'MarkerSize',8,'LineWidth',1.2);
        text(x*1.08, 1-Rr(k).R2, Rr(k).name,'FontSize',6);
    end
end
set(gca,'XScale','log','YScale','log'); grid on
xlabel('1 - align  (off-dominant Hankel energy)'); ylabel('1 - R^2');
title('(a) dominant-mode energy concentration vs closure error');
sgtitle('Alignment candidates (o: Aiyagari, s: Huggett)');
try, exportgraphics(fig4,fullfile(outdir,'u10_fig4_alignment.png'),'Resolution',150);
     d=dir(fullfile(outdir,'u10_fig4_alignment.png')); fprintf('  [FIG] %s (%d bytes)\n',fullfile(outdir,'u10_fig4_alignment.png'),d.bytes);
catch, save_fig(fig4, fullfile(outdir,'u10_fig4_alignment.png')); end

% Fig4b (paper, standalone): alignment (=1-balconc1) vs closure error. Both economies, fixed colors, legend.
fig4b = figure('Position',[100 100 560 480]); hold on
colE = struct('Aiyagari',[0 0.45 0.74],'Huggett',[0.85 0.33 0.10]);
hLeg=[]; labLeg={};
for e=1:2
    nm=econs{e}{1}; Rr=econs{e}{2}; mkk=econs{e}{3};
    first=true;
    for k=1:numel(Rr)
        if Rr(k).dark || isnan(Rr(k).balconc1w), continue, end
        x=max(1-Rr(k).balconc1w,1e-6); y=1-Rr(k).R2;
        hh=loglog(x,y,mkk,'MarkerSize',9,'LineWidth',1.4,'Color',colE.(nm));
        text(x*1.10,y,Rr(k).name,'FontSize',7,'Color',colE.(nm));
        if first, hLeg(end+1)=hh; labLeg{end+1}=nm; first=false; end %#ok<SAGROW>
    end
end
set(gca,'XScale','log','YScale','log'); grid on
xlabel('1 - align  (deviation from dominant Hankel mode)');
ylabel('1 - R^2  (closure error)');
title('Alignment predicts closure');
legend(hLeg,labLeg,'Location','southeast');
try, set(findall(fig4b,'Type','axes'),'Toolbar',[]); catch, end
save_fig(fig4b, fullfile(outdir,'u10_fig4_alignment_single.png'));

%% ===== CSV export + creation check =====
write_obs_csv(   fullfile(outdir,'u10_obs_sweep.csv'),   {'Aiyagari',RA,namesA}, {'Huggett',RH,namesH});
write_hankel_csv(fullfile(outdir,'u10_hankel.csv'),      {'Aiyagari',RA,namesA}, {'Huggett',RH,namesH});
write_pers_csv(  fullfile(outdir,'u10_persistence.csv'), PERS);
write_align_csv( fullfile(outdir,'u10_alignment.csv'),   {'Aiyagari',RA,namesA}, {'Huggett',RH,namesH});
write_bands_table_csv(fullfile(outdir,'u10_bands_table.csv'), {'Aiyagari',RA,namesA}, {'Huggett',RH,namesH});
verify_file(fullfile(outdir,'u10_obs_sweep.csv'));
verify_file(fullfile(outdir,'u10_bands_table.csv'));
verify_file(fullfile(outdir,'u10_hankel.csv'));
verify_file(fullfile(outdir,'u10_persistence.csv'));
verify_file(fullfile(outdir,'u10_alignment.csv'));

matf = fullfile(outdir,'u10_final_results.mat');
save(matf,'RA','RH','namesA','namesH','PERS','qA','qH','Bbar', ...
     'aiy_base','hug_base','gap_target','w_aiy');
verify_file(matf);
fprintf('\nall outputs saved to %s (see [OK]/[FIG] lines above for absolute paths).\n', outdir);

%% ================= local functions: sweep / estimation =================
function R = sweep_one(L, B, a, da, wgrid, swz, agrid, phis, names)
    n = size(L,1); nw = numel(wgrid); nobs = numel(phis);
    In = speye(n); X = zeros(n,nw);
    for iw=1:nw, X(:,iw)=(1i*wgrid(iw)*In - L)\B; end
    % deflation: ordered Schur for the stable invariant subspace (remove 1-2 zero modes)
    [Us,Ts]=schur(full(L),'real'); es=ordeig(Ts); keep=abs(real(es))>1e-5;
    [Uo,~]=ordschur(Us,Ts,keep); m=sum(keep); W=Uo(:,1:m);
    Lr=W'*L*W; Br=W'*B; Wc=sylvester(Lr,Lr',-(Br*Br')); Wc=(Wc+Wc')/2;
    SZ = swz.^2;  Gmax=0; Gn=zeros(nobs,1);
    for k=1:nobs, C=da*phis{k}'; Gk=(C*X).'; Gn(k)=sqrt(sum(SZ.*abs(Gk).^2)); end
    Gmax=max(Gn);
    % --- driving-mode covariance M = sum_w S_Z(w) x(w)x(w)^* (S_Z-weighted controllability gramian, common) ---
    M = zeros(n,n);
    for iw=1:nw, M = M + SZ(iw)*(X(:,iw)*X(:,iw)'); end
    M = (M+M')/2;
    [Vm,Dm] = eig(M); [lam,ord] = sort(real(diag(Dm)),'descend'); Vm = Vm(:,ord);
    lam = max(lam,0);
    % --- unweighted controllability basis: same weighting as the balancing below, so that
    %     align1u vs balconc1 isolates observability and not a change of weight ---
    [Vcu,Dcu] = eig(Wc); [lamu,oru] = sort(real(diag(Dcu)),'descend'); Vcu = Vcu(:,oru);
    lamu = max(lamu,0);
    R=struct([]);
    for k=1:nobs
        C=da*phis{k}'; dark = Gn(k) < 1e-8*Gmax;
        if dark, al=NaN;E1=NaN;R2=NaN; berr=[NaN NaN NaN]; else, [al,E1,R2,berr]=fit_pole_R2(C,X,wgrid,swz,agrid); end
        Cr=C*W; Wo=sylvester(Lr',Lr,-(Cr'*Cr)); Wo=(Wo+Wo')/2;
        % --- align1u: drive-side alignment on the UNWEIGHTED controllability gramian ---
        proju = Cr*Vcu; enu = (abs(proju).^2).*lamu'; totenu = sum(enu);
        if dark || totenu<=0, align1u=NaN; else, align1u = enu(1)/totenu; end
        hsv=sqrt(max(sort(real(eig(Wc*Wo)),'descend'),0));
        if dark||hsv(1)<=0, s2=NaN;neff=NaN; else, s2=hsv(2)/hsv(1); neff=sum(hsv/hsv(1)>1e-2); end
        % --- (old) align1: driving side only; kept for the record ---
        proj = C*Vm; en = (abs(proj).^2).*lam'; toten= sum(en);
        if dark || toten<=0, align1=NaN; cos1=NaN; nalign=NaN;
        else
            align1 = en(1)/toten; cos1 = abs(C*Vm(:,1))/norm(C);
            nalign = find(cumsum(en)/toten > 0.99, 1);
        end
        % --- (a) observation-side Hankel concentration via balancing: share on the dominant Hankel mode ---
        balconc1=NaN; balconc1w=NaN;
        if ~dark && hsv(1)>0
            Wcs=(Wc+Wc')/2; [Vc,Dc]=eig(Wcs); dc=max(real(diag(Dc)),0);
            Rc = Vc*diag(sqrt(dc));                       % Wc = Rc Rc'
            Hc = Rc'*Wo*Rc; Hc=(Hc+Hc')/2;
            [Ub,Eb]=eig(Hc); [ev,ob]=sort(real(diag(Eb)),'descend'); Ub=Ub(:,ob);
            sig=sqrt(max(ev,0));
            kk = sig > 1e-10*max(sig);                    % effective Hankel modes only
            sig=sig(kk); Ub=Ub(:,kk);
            T = Rc*Ub*diag(1./sqrt(sig+eps));             % balancing transform (m x n_keep)
            Cbal = Cr*T;                                  % balanced output weight of the observable
            w1=abs(Cbal(:)).^2;
            balconc1  = w1(1)/sum(w1);                    % unweighted concentration
            ww=w1.*sig(:);  balconc1w = ww(1)/sum(ww);    % sigma-weighted concentration (toward H2)
        end
        R(k).name=names{k}; R(k).Gnorm=Gn(k); R(k).alpha=al; R(k).E1=E1; R(k).R2=R2;
        R(k).hsv=hsv; R(k).s2=s2; R(k).neff=neff; R(k).dark=dark;
        R(k).align1=align1; R(k).cos1=cos1; R(k).nalign=nalign; R(k).align1u=align1u;
        R(k).balconc1=balconc1; R(k).balconc1w=balconc1w;
        R(k).band_err=berr;
    end
end

function [alpha,E1,R2,band_err]=fit_pole_R2(C,X,wgrid,swz,agrid)
    nw=numel(wgrid); G=(C*X).';
    yr=[real(G);imag(G)].*[swz;swz]; bestE=inf; alpha=NaN; beta=NaN;
    for a1=agrid
        bas=1./(1i*wgrid-a1); Ar=[real(bas);imag(bas)].*[swz;swz];
        b1=Ar\yr; E=norm(yr-Ar*b1)/norm(yr);
        if E<bestE, bestE=E; alpha=a1; beta=b1; end
    end
    E1=bestE;
    y=1i*wgrid.*G; Areg=[[real(G);imag(G)],[ones(nw,1);zeros(nw,1)]].*[swz;swz];
    yreg=[real(y);imag(y)].*[swz;swz]; ab=Areg\yreg;
    R2=1-sum((yreg-Areg*ab).^2)/sum(yreg.^2);
    % --- band-restricted fidelity (same bands/weight as run_point.m) ---
    Ghat = beta./(1i*wgrid - alpha);
    SZ = swz.^2;  bc_lo = 2*pi/32;  bc_hi = 2*pi/6;
    bands = {wgrid<bc_lo, wgrid>=bc_lo & wgrid<=bc_hi, wgrid>bc_hi};
    band_err = zeros(1,3);
    for ib=1:3
        kk = bands{ib};
        band_err(ib) = sqrt( sum(SZ(kk).*abs(G(kk)-Ghat(kk)).^2) / sum(SZ(kk).*abs(G(kk)).^2) );
    end
end

function [al, R2] = obs_alpha(q, phi, wgrid, thetaZ, agrid)
% thetaZ>0: S_Z weight. thetaZ<0: flat weight (iid, swz=1).
    n=size(q.L,1); nw=numel(wgrid); X=zeros(n,nw);
    for iw=1:nw, X(:,iw)=(1i*wgrid(iw)*speye(n)-q.L)\q.B; end
    C=q.par.da*phi';
    if thetaZ>0, swz=sqrt(2*thetaZ./(thetaZ^2+wgrid.^2)); else, swz=ones(nw,1); end
    [al,~,R2]=fit_pole_R2(C,X,wgrid,swz,agrid);
end

function phi = winner_phi(q, widx)
% build the observable vector from q for column widx (order of make_obs)
    a=q.par.a;
    switch widx
        case 1, phi=[a;a];
        case 2, if isfield(q,'spol'), s=q.spol; else, s=recon_aiy_policy(q.r,q.w,q.par); end
                phi=[s(:,1);s(:,2)];
        case 3, phi=[a.^2;a.^2];
        case 4, f=1-exp(-(a-a(1))/5); phi=[f;f];
        case 5, ind=double(a<=a(5)); phi=[ind;ind];
        case 6, c=cos(2*pi*a/10);  phi=[c;c];
        case 7, c=cos(2*pi*a/2.5); phi=[c;c];
        case 8, if isfield(q,'spol'), s=q.spol; inc=ones(q.par.I,1)*q.par.e;
                else, s=recon_aiy_policy(q.r,q.w,q.par); inc=q.w*(ones(q.par.I,1)*q.par.z); end
                cc=inc + q.r*[a,a] - s;  phi=[cc(:,1);cc(:,2)];
    end
end

%% ================= local functions: observables / equilibrium reconstruction =================
function [names, phis] = make_obs(a, s, c)
    f=1-exp(-(a-a(1))/5); ind=double(a<=a(5));
    c1=cos(2*pi*a/10); c2=cos(2*pi*a/2.5);
    names={'capital <a,.>','psi_r=<s,.>','2nd mom <a^2,.>','smooth','constraint reg','cos P=10','cos P=2.5','cons <c,.>'};
    phis ={[a;a],[s(:,1);s(:,2)],[a.^2;a.^2],[f;f],[ind;ind],[c1;c1],[c2;c2],[c(:,1);c(:,2)]};
end

function s = recon_aiy_policy(r, w, par)
% reconstruct Aiyagari saving policy from canonical equilibrium (r,w) (mirrors run_point.m HJB/buildA)
    V = solve_hjb_aiy(r, w, par);
    [~, c] = buildA_aiy(V, r, w, par);
    a=par.a; z=par.z; aa=[a,a]; zz=ones(par.I,1)*z;
    s = w*zz + r*aa - c;
end

function [Amat, c, u] = buildA_aiy(V, r, w, par)
    I=par.I; da=par.da; a=par.a; z=par.z; la=par.la; ga=par.ga;
    aa=[a,a]; zz=ones(I,1)*z;
    dVf=zeros(I,2); dVb=zeros(I,2);
    dVf(1:I-1,:)=(V(2:I,:)-V(1:I-1,:))/da;  dVf(I,:)=(w*z + r.*a(I)).^(-ga);
    dVb(2:I,:)=(V(2:I,:)-V(1:I-1,:))/da;    dVb(1,:)=(w*z + r.*a(1)).^(-ga);
    cf=dVf.^(-1/ga); ssf=w*zz+r.*aa-cf;
    cb=dVb.^(-1/ga); ssb=w*zz+r.*aa-cb;
    c0=w*zz+r.*aa;
    If=ssf>0; Ib=ssb<0; I0=1-If-Ib;
    c=cf.*If+cb.*Ib+c0.*I0;
    if ga==1, u=log(c); else, u=c.^(1-ga)/(1-ga); end
    X=-min(ssb,0)/da; Y=-max(ssf,0)/da+min(ssb,0)/da; Z=max(ssf,0)/da;
    A1=spdiags(Y(:,1),0,I,I)+spdiags(X(2:I,1),-1,I,I)+spdiags([0;Z(1:I-1,1)],1,I,I);
    A2=spdiags(Y(:,2),0,I,I)+spdiags(X(2:I,2),-1,I,I)+spdiags([0;Z(1:I-1,2)],1,I,I);
    Asw=[-speye(I)*la(1), speye(I)*la(1); speye(I)*la(2), -speye(I)*la(2)];
    Amat=[A1, sparse(I,I); sparse(I,I), A2]+Asw;
end

function V = solve_hjb_aiy(r, w, par)
    I=par.I; z=par.z; a=par.a; rho=par.rho; ga=par.ga;
    Delta=1000; maxit=200; crit=1e-8;
    if ga==1, V=[log(w*z(1)+r.*a), log(w*z(2)+r.*a)]/rho;
    else, V=[(w*z(1)+r.*a).^(1-ga),(w*z(2)+r.*a).^(1-ga)]/((1-ga)*rho); end
    for it=1:maxit
        [Amat,~,u]=buildA_aiy(V,r,w,par);
        Bm=(1/Delta+rho)*speye(2*I)-Amat;
        Vs=Bm\(u(:)+V(:)/Delta);
        chg=max(abs(Vs-V(:)));
        V=reshape(Vs,I,2);
        if chg<crit, break, end
    end
end

function Bbar = bisect_Bbar(hbase, gap_target)
    glo=gap_at_Bbar(1,hbase); ghi=gap_at_Bbar(80,hbase);
    Bhi=80; nb=0;
    while ghi>gap_target && Bhi<150 && nb<12, Bhi=Bhi*2; ghi=gap_at_Bbar(Bhi,hbase); nb=nb+1; end
    Blo=1;
    while glo<gap_target && Blo>1e-3, Blo=Blo/2; glo=gap_at_Bbar(Blo,hbase); end
    Bbar=0.5*(Blo+Bhi);
    for it=1:24
        Bm=0.5*(Blo+Bhi); gm=gap_at_Bbar(Bm,hbase);
        if gm>gap_target, Blo=Bm; else, Bhi=Bm; end
        Bbar=Bm;
        if abs(gm-gap_target)<0.05*gap_target, break, end
    end
end
function g = gap_at_Bbar(Bb, hbase)
    p=hbase; p.Bbar=Bb; p.opts=struct('eqonly',true);
    q=run_point_hugg(p);
    if q.ok && q.converged, g=q.gap; else, g=NaN; end
end

%% ================= local functions: output =================
function print_table(econ, R)
    fprintf('%-16s | %9s | %10s %11s | %8s %5s | %8s %7s %5s\n', ...
            'observable','Gnorm','alpha','1-R^2','s2/s1','neff','align1','cos1','nA');
    fprintf('%s\n',repmat('-',1,92));
    for k=1:numel(R)
        if R(k).dark
            fprintf('%-16s | %9.2e | %10s %11s | %8s %5s | %8s %7s %5s  DARK\n', ...
                R(k).name,R(k).Gnorm,'n/a','n/a','n/a','n/a','n/a','n/a','n/a');
        else
            fprintf('%-16s | %9.2e | %10.5f %11.4e | %8.2e %5d | %8.4f %7.4f %5d\n', ...
                R(k).name,R(k).Gnorm,R(k).alpha,1-R(k).R2,R(k).s2,R(k).neff, ...
                R(k).align1,R(k).cos1,R(k).nalign);
        end
    end
end

function plot_closure(R, names, ttl, panel)
    subplot(1,2,panel);
    oneR = arrayfun(@(s) ternv(s.dark, NaN, 1-s.R2), R);
    b=bar(oneR); set(gca,'XTickLabel',names,'XTickLabelRotation',35,'YScale','log');
    grid on; ylabel('1 - R^2'); title(ttl); ylim([1e-5 2]);
end

function plot_hankel(R, names, ttl, panel)
    subplot(1,2,panel); hold on; cols=lines(numel(R));
    for k=1:numel(R)
        if R(k).dark || R(k).hsv(1)<=0, continue, end
        h=R(k).hsv/R(k).hsv(1); nn=min(15,numel(h));
        semilogy(1:nn, h(1:nn), 'o-','Color',cols(k,:),'MarkerSize',4,'DisplayName',names{k});
    end
    set(gca,'YScale','log'); grid on; xlabel('j'); ylabel('\sigma_j/\sigma_1');
    title(['Hankel: ' ttl]); legend('Location','northeast','FontSize',6); ylim([1e-8 1.5]);
end

function write_obs_csv(fname, varargin)
    fid=fopen(fname,'w');
    fprintf(fid,'economy,observable,Gnorm,dark,alpha,one_minus_R2,E1,s2_s1,neff,band_lo,band_bc,band_hi\n');
    for v=1:numel(varargin)
        econ=varargin{v}{1}; R=varargin{v}{2}; names=varargin{v}{3};
        for k=1:numel(R)
            be=R(k).band_err;
            fprintf(fid,'%s,"%s",%.6e,%d,%.6f,%.6e,%.6e,%.6e,%d,%.6e,%.6e,%.6e\n', ...
                econ,names{k},R(k).Gnorm,R(k).dark,R(k).alpha,1-R(k).R2,R(k).E1,R(k).s2,R(k).neff,be(1),be(2),be(3));
        end
    end
    fclose(fid);
end
function write_bands_table_csv(fname, varargin)
% Paper table tab:bands. Economic group only, in paper row order:
%   make_obs index 1 capital, 8 consumption, 2 saving, 3 variance, 5 constraint.
% Control group (4 smooth, 6-7 cos) excluded. Columns in paper order.
% Aggregation/formatting only; numbers come straight from sweep_one (run_point engine).
    ECON = [1 8 2 3 5];
    fid=fopen(fname,'w');
    fprintf(fid,'economy,observable,one_minus_R2,E1,band_lo,band_bc,band_hi,neff,dark\n');
    for v=1:numel(varargin)
        econ=varargin{v}{1}; R=varargin{v}{2}; names=varargin{v}{3};
        for j=1:numel(ECON)
            k=ECON(j);  if k>numel(R), continue, end
            be=R(k).band_err;
            fprintf(fid,'%s,"%s",%.6e,%.6e,%.6e,%.6e,%.6e,%g,%d\n', ...
                econ,names{k},1-R(k).R2,R(k).E1,be(1),be(2),be(3),R(k).neff,R(k).dark);
        end
    end
    fclose(fid);
end
function write_hankel_csv(fname, varargin)
    fid=fopen(fname,'w'); fprintf(fid,'economy,observable,j,hsv_norm\n');
    for v=1:numel(varargin)
        econ=varargin{v}{1}; R=varargin{v}{2}; names=varargin{v}{3};
        for k=1:numel(R)
            if R(k).dark||R(k).hsv(1)<=0, continue, end
            h=R(k).hsv/R(k).hsv(1);
            for j=1:min(20,numel(h)), fprintf(fid,'%s,"%s",%d,%.6e\n',econ,names{k},j,h(j)); end
        end
    end
    fclose(fid);
end
function write_pers_csv(fname, PERS)
    fid=fopen(fname,'w'); fprintf(fid,'economy,thetaZ,alpha_own,alpha_flat,one_minus_R2_own\n');
    for k=1:numel(PERS)
        fprintf(fid,'%s,%.4f,%.6f,%.6f,%.6e\n',PERS(k).econ,PERS(k).thetaZ,PERS(k).al_own,PERS(k).al_flat,1-PERS(k).R2_own);
    end
    fclose(fid);
end

function write_align_csv(fname, varargin)
    fid=fopen(fname,'w');
    fprintf(fid,'economy,observable,s2_s1,balconc1,balconc1w,align1SZ,align1u,cos1,nalign,neff,one_minus_R2,dark\n');
    for v=1:numel(varargin)
        econ=varargin{v}{1}; R=varargin{v}{2}; names=varargin{v}{3};
        for k=1:numel(R)
            if R(k).dark
                fprintf(fid,'%s,"%s",,,,,,,,,,1\n',econ,names{k});
            else
                fprintf(fid,'%s,"%s",%.6e,%.6f,%.6f,%.6f,%.6f,%.6f,%d,%d,%.6e,0\n', ...
                    econ,names{k},R(k).s2,R(k).balconc1,R(k).balconc1w, ...
                    R(k).align1,R(k).align1u,R(k).cos1,R(k).nalign,R(k).neff,1-R(k).R2);
            end
        end
    end
    fclose(fid);
end

function s = tern(c,a,b), if c, s=a; else, s=b; end, end
function v = ternv(c,a,b), if c, v=a; else, v=b; end, end

function rho = spearman_nt(x, y)
    % Spearman rank correlation without Statistics Toolbox (ties ignored; sufficient here)
    x=x(:); y=y(:); ok=isfinite(x)&isfinite(y); x=x(ok); y=y(ok);
    [~,ox]=sort(x); rx=zeros(size(x)); rx(ox)=1:numel(x);
    [~,oy]=sort(y); ry=zeros(size(y)); ry(oy)=1:numel(y);
    rx=rx-mean(rx); ry=ry-mean(ry);
    rho = (rx'*ry)/sqrt((rx'*rx)*(ry'*ry));
end

function save_fig(fig, fpath)
    % if the passed figure handle is invalid, fall back to the current figure (gcf)
    if ~(isgraphics(fig) && strcmp(get(fig,'Type'),'figure'))
        fig = gcf;
    end
    set(0,'CurrentFigure',fig); drawnow;
    ok=false; errs={};
    methods = { @() exportgraphics(fig,fpath,'Resolution',150), ...
                @() saveas(fig,fpath), ...
                @() print(fig,fpath,'-dpng','-r150') };
    for i=1:numel(methods)
        try
            methods{i}();
            if exist(fpath,'file')==2, ok=true; break; end
        catch ME
            errs{end+1}=ME.message; %#ok<AGROW>
        end
    end
    if ok
        d=dir(fpath); fprintf('  [FIG] %s (%d bytes)\n', fpath, d.bytes);
    else
        fprintf(2,'  [save failed] %s\n    %s\n', fpath, strjoin(errs,'\n    '));
    end
end

function verify_file(fpath)
    if exist(fpath,'file')==2
        d=dir(fpath); fprintf('  [OK] %s (%d bytes)\n', fpath, d.bytes);
    else
        fprintf(2,'  [missing] %s was not created (check write permission/path)\n', fpath);
    end
end
