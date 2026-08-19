%% verify_ma.m
% Robustness of the definition of m_a (near-constraint mass). The elasticity
% regression of the paper,
%   log(1-R2) = b0 + e_m log(m_a) + e_g log(gap),
% uses m_a as a regressor, but the canonical definition m_a5 = (mass on the
% lowest five grid points) depends on the grid spacing da. Referee concern:
% does a da-dependent m_a contaminate the exponent e_m with grid resolution or
% with the convenience of the definition? This file answers that with three tests.
%
% TESTS
%   T1 Grid stability: recompute the same physical points at
%      I in {150,250,375,500,1000}. log(1-R2) and log(gap) are I-invariant while
%      log(m_a5) moves. Running the elasticity regression at each I shows whether
%      (e_m, e_g) is stable in I. If it is, the da-dependent level of m_a5 does
%      not pass through to the exponents.
%   T2 Alternative definitions: compute m_a three ways and run the regression on each.
%        (i)  m_a5   : mass on the lowest five grid points (canonical, da-dependent)
%        (ii) m_aFix : mass on a fixed asset window [0, aWidth] (da-independent)
%        (iii)m_a1   : mass on the lowest single grid point (da-dependent, other level)
%      Near-identical (e_m, e_g) across the three means the choice of definition
%      does not move the conclusion.
%   T3 Pooled-da sensitivity: sweep A runs at I=375 to preserve da. Recompute it
%      with da matched exactly to sweeps B/C (I=250) and check whether the pooled
%      exponents move. If they do not, mixing A@375 with B/C@250 is harmless.
%
% Outputs: verify_ma_points.csv (long format), verify_ma_summary.txt (summary).
% The T1/T2 exponent comparison is reported in the appendix of the paper.
% Requires: run_point.m (uses out.g0), canonical_results.mat

clear; clc; close all;
load canonical_results.mat R base GAP_TARGET

aWidth = 4.0;   % Fixed asset window [0, aWidth] for T2, in asset units: the
                % da-independent definition. It equals five grid points at the
                % baseline da=200/249~0.803, so it nearly coincides with m_a5 at
                % I=250 and measures the same physical width with more grid points
                % as I rises. aWidth=1.0 (earlier choice) collapses to one grid
                % point and duplicates m_a1, so it was unsuitable.

% Population of physical points: the same design as canonical sweeps A/B/C.
% A: b_rep sweep (rho=0.015), B: gap-controlled, C: rho sweep (b=0.10)
brepA = [0.10 0.20 0.30 0.40 0.50];
rhoC  = [0.015 0.020 0.030 0.045 0.060];
% B inherits its (b_rep, rho) pairs from canonical R.B (no re-bisection needed)
RB = R.B;  RB = RB([RB.ok]);
Bpairs = arrayfun(@(q)[q.par.b_rep, q.par.rho], RB, 'uni', 0);

R0 = struct([]);   % result container (all points, long format)

%% ================= T1: grid stability =================
fprintf('\n========== T1: grid stability of exponents ==========\n');
Igrid = [150 250 375 500 1000];
T1 = struct([]);
for iI = 1:numel(Igrid)
    I = Igrid(iI);
    G = struct([]);
    % A
    for b = brepA
        p = base; p.I = I; p.b_rep = b; p.rho = 0.015;
        p.opts = struct('do2pole',false);
        q = run_point(p);
        if q.ok, G = collect(G, q, I, 'A'); end
    end
    % B (inherited pairs)
    for k = 1:numel(Bpairs)
        pr = Bpairs{k};
        p = base; p.I = I; p.b_rep = pr(1); p.rho = pr(2);
        p.opts = struct('do2pole',false);
        q = run_point(p);
        if q.ok, G = collect(G, q, I, 'B'); end
    end
    % C
    for r = rhoC
        p = base; p.I = I; p.b_rep = 0.10; p.rho = r;
        p.opts = struct('do2pole',false);
        q = run_point(p);
        if q.ok, G = collect(G, q, I, 'C'); end
    end
    [em, eg, fitR2, npts] = elas_fit([G.m_a5], [G.gap], [G.R2]);
    T1(iI).I = I; T1(iI).e_m = em; T1(iI).e_g = eg; T1(iI).fitR2 = fitR2; T1(iI).npts = npts;
    fprintf('  I=%5d : e_m=%.3f  e_g=%.3f  (fit R2=%.4f, %d pts)\n', I, em, eg, fitR2, npts);
    % append each point to the long container
    for j = 1:numel(G)
        R0 = push(R0, 'T1', sprintf('I=%d %s b=%.2f',I,G(j).sw,G(j).par.b_rep), I, G(j));
    end
end

%% ================= T2: alternative definitions (I=250) =================
fprintf('\n========== T2: alternative m_a definitions (I=250) ==========\n');
I = 250;
G = struct([]);
for b = brepA
    p = base; p.I = I; p.b_rep = b; p.rho = 0.015; p.opts = struct('do2pole',false);
    q = run_point(p);  if q.ok, G = collect(G, q, I, 'A'); end
end
for k = 1:numel(Bpairs)
    pr = Bpairs{k};
    p = base; p.I = I; p.b_rep = pr(1); p.rho = pr(2); p.opts = struct('do2pole',false);
    q = run_point(p);  if q.ok, G = collect(G, q, I, 'B'); end
end
for r = rhoC
    p = base; p.I = I; p.b_rep = 0.10; p.rho = r; p.opts = struct('do2pole',false);
    q = run_point(p);  if q.ok, G = collect(G, q, I, 'C'); end
end
% compute m_a under the three definitions
ma5  = zeros(1,numel(G));  maFix = zeros(1,numel(G));  ma1 = zeros(1,numel(G));
for j = 1:numel(G)
    ma5(j)   = G(j).m_a5;
    ma1(j)   = sum(G(j).g0(1,:))*G(j).par.da;
    kFix     = max(1, round(aWidth/G(j).par.da));     % grid points inside [0,aWidth]
    maFix(j) = sum(sum(G(j).g0(1:kFix,:)))*G(j).par.da;
end
defs = {'m_a5 (5pt, canonical)', ma5; ...
        sprintf('m_aFix ([0,%.1f], da-indep)',aWidth), maFix; ...
        'm_a1 (1pt)', ma1};
fprintf('  %-30s %8s %8s %8s\n','definition','e_m','e_g','fitR2');
for d = 1:size(defs,1)
    [em, eg, fr2] = elas_fit(defs{d,2}, [G.gap], [G.R2]);
    fprintf('  %-30s %8.3f %8.3f %8.4f\n', defs{d,1}, em, eg, fr2);
    T2(d).def = defs{d,1}; T2(d).e_m = em; T2(d).e_g = eg; T2(d).fitR2 = fr2; %#ok<SAGROW>
end

%% ============ T2b: grid stability of the fixed-width definition ============
% T1 used m_a5 (five grid points fixed, so the physical width 5*da varies with I)
% and the exponents moved. T2b regresses m_aFix ([0,aWidth] fixed, so the physical
% width is fixed and the number of grid points varies with I) across I. Stable
% exponents in T2b would identify the grid dependence in T1 as coming from the
% varying physical width, and show that fixing the width removes it.
fprintf('\n========== T2b: fixed-physical-width m_aFix across I ==========\n');
fprintf('  %5s %9s %9s %9s\n','I','e_m(Fix)','e_g(Fix)','fitR2');
Igrid2 = [150 250 375 500 1000];
T2b = struct([]);
for iI = 1:numel(Igrid2)
    I = Igrid2(iI);
    GG = struct([]);
    for b = brepA
        p = base; p.I=I; p.b_rep=b; p.rho=0.015; p.opts=struct('do2pole',false);
        q = run_point(p); if q.ok, GG=collect(GG,q,I,'A'); end
    end
    for k = 1:numel(Bpairs)
        pr=Bpairs{k}; p=base; p.I=I; p.b_rep=pr(1); p.rho=pr(2); p.opts=struct('do2pole',false);
        q = run_point(p); if q.ok, GG=collect(GG,q,I,'B'); end
    end
    for r = rhoC
        p=base; p.I=I; p.b_rep=0.10; p.rho=r; p.opts=struct('do2pole',false);
        q = run_point(p); if q.ok, GG=collect(GG,q,I,'C'); end
    end
    maF = zeros(1,numel(GG));
    for j = 1:numel(GG)
        kF = max(1, round(aWidth/GG(j).par.da));
        maF(j) = sum(sum(GG(j).g0(1:kF,:)))*GG(j).par.da;
    end
    [emF, egF, frF] = elas_fit(maF, [GG.gap], [GG.R2]);
    T2b(iI).I=I; T2b(iI).e_m=emF; T2b(iI).e_g=egF; T2b(iI).fitR2=frF;
    fprintf('  %5d %9.3f %9.3f %9.4f\n', I, emF, egF, frF);
end
fprintf('  READ: if the exponents that moved in T1 (fixed grid-point count) are\n');
fprintf('        stable in T2b (fixed physical width), the grid dependence comes\n');
fprintf('        from the varying width. Universality rests on the emergent pole.\n');

%% ================= T3: pooled-da sensitivity =================
fprintf('\n========== T3: pooled da-mismatch sensitivity ==========\n');
% canonical pool (A:I=375, B/C:I=250) vs matched pool (A recomputed to match da)
% da(I=250 @ amax=200) = 200/249; da(I=375 @ amax=300)=300/374;
% I=374 at amax=300 gives da=300/373, which does not match I=250 at amax=200.
% To put A on the same da as B/C, run b>=0.4 at amax=200 and I=250 (this raises a
% tail-mass warning, but only the da-matching sensitivity is at issue here).
% The exponents are then compared across the two pools.
G375 = struct([]);  G250 = struct([]);
for b = brepA
    % A as in canonical: amax=300, I=375
    p = base; p.amax=300; p.I=375; p.b_rep=b; p.rho=0.015; p.opts=struct('do2pole',false);
    q = run_point(p); if q.ok, G375 = collect(G375, q, 375, 'A'); end
    % A with da matched to B/C: amax=200, I=250
    p = base; p.amax=200; p.I=250; p.b_rep=b; p.rho=0.015; p.opts=struct('do2pole',false);
    q = run_point(p); if q.ok, G250 = collect(G250, q, 250, 'A'); end
end
% B/C, common grid (I=250)
GBC = struct([]);
for k = 1:numel(Bpairs)
    pr = Bpairs{k};
    p = base; p.I=250; p.b_rep=pr(1); p.rho=pr(2); p.opts=struct('do2pole',false);
    q = run_point(p); if q.ok, GBC = collect(GBC, q, 250, 'B'); end
end
for r = rhoC
    p = base; p.I=250; p.b_rep=0.10; p.rho=r; p.opts=struct('do2pole',false);
    q = run_point(p); if q.ok, GBC = collect(GBC, q, 250, 'C'); end
end
% pool 1: canonical (A@375 + BC@250)
[em1,eg1,fr1] = elas_fit([ [G375.m_a5],[GBC.m_a5] ], [ [G375.gap],[GBC.gap] ], [ [G375.R2],[GBC.R2] ]);
% pool 2: da matched (A@250 + BC@250)
[em2,eg2,fr2] = elas_fit([ [G250.m_a5],[GBC.m_a5] ], [ [G250.gap],[GBC.gap] ], [ [G250.R2],[GBC.R2] ]);
fprintf('  canonical pool (A@I=375 + BC@I=250) : e_m=%.3f e_g=%.3f (fit %.4f)\n', em1,eg1,fr1);
fprintf('  da-matched pool (A@I=250 + BC@I=250): e_m=%.3f e_g=%.3f (fit %.4f)\n', em2,eg2,fr2);
fprintf('  delta: |e_m|=%.4f  |e_g|=%.4f\n', abs(em1-em2), abs(eg1-eg2));

%% ================= save =================
export_ma(R0, T1, T2, T2b, struct('em1',em1,'eg1',eg1,'em2',em2,'eg2',eg2, ...
    'dem',abs(em1-em2),'deg',abs(eg1-eg2)), aWidth);

save('verify_ma_results.mat','T1','T2','T2b','R0','em1','eg1','em2','eg2','aWidth');
fprintf('\nsaved -> verify_ma_results.mat\n');

%% ================= local functions =================
function G = collect(G, q, I, sw)
    q.sw = sw;  q.I_used = I;
    G = [G, q];
end

function [em, eg, fitR2, npts] = elas_fit(ma, gap, R2)
% elasticity regression log(1-R2) = b0 + e_m log(ma) + e_g log(gap)
    lm = log(ma(:));  lg = log(gap(:));  le = log(1-R2(:));
    ok = isfinite(lm) & isfinite(lg) & isfinite(le);
    lm=lm(ok); lg=lg(ok); le=le(ok);
    X = [ones(numel(lm),1), lm, lg];
    b = X\le;
    em = b(2); eg = b(3);
    fitR2 = 1 - sum((le-X*b).^2)/sum((le-mean(le)).^2);
    npts = numel(lm);
end

function R0 = push(R0, test, label, I, q)
    row = struct('test',{test},'label',{label},'I',I, ...
        'b_rep',q.par.b_rep,'rho',q.par.rho,'sweep',{q.sw}, ...
        'gap',q.gap,'m_a5',q.m_a5,'one_minus_R2',1-q.R2);
    R0 = [R0, row];
end

function export_ma(R0, T1, T2, T2b, T3, aWidth)
    % csv (long format; all T1 points)
    if ~isempty(R0)
        T = struct2table(R0);
        writetable(T, 'verify_ma_points.csv');
        fprintf('saved -> verify_ma_points.csv (%d pts)\n', height(T));
    end
    % txt summary
    fid = fopen('verify_ma_summary.txt','w');
    fprintf(fid, 'M_A DEFINITION ROBUSTNESS (verify_ma.m)\n');
    fprintf(fid, 'generated: %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'));
    fprintf(fid, '========================================\n\n');
    fprintf(fid, '[T1] grid stability of elasticity exponents\n');
    fprintf(fid, '  %5s %9s %9s %9s %6s\n','I','e_m','e_g','fitR2','npts');
    for i=1:numel(T1)
        fprintf(fid,'  %5d %9.3f %9.3f %9.4f %6d\n',T1(i).I,T1(i).e_m,T1(i).e_g,T1(i).fitR2,T1(i).npts);
    end
    fprintf(fid, '  READ: if e_m, e_g are stable in I, the da-dependent level of\n');
    fprintf(fid, '        m_a5 does not pass through to the exponents.\n\n');
    fprintf(fid, '[T2] alternative m_a definitions (I=250), aWidth=%.1f\n', aWidth);
    fprintf(fid, '  %-32s %9s %9s %9s\n','definition','e_m','e_g','fitR2');
    for i=1:numel(T2)
        fprintf(fid,'  %-32s %9.3f %9.3f %9.4f\n',T2(i).def,T2(i).e_m,T2(i).e_g,T2(i).fitR2);
    end
    fprintf(fid, '  READ: near-identical (e_m,e_g) across the three definitions means\n');
    fprintf(fid, '        the choice of definition does not move the conclusion.\n\n');
    fprintf(fid, '[T2b] fixed-physical-width m_aFix ([0,%.1f]) across I\n', aWidth);
    fprintf(fid, '  %5s %9s %9s %9s\n','I','e_m(Fix)','e_g(Fix)','fitR2');
    for i=1:numel(T2b)
        fprintf(fid,'  %5d %9.3f %9.3f %9.4f\n',T2b(i).I,T2b(i).e_m,T2b(i).e_g,T2b(i).fitR2);
    end
    fprintf(fid, '  READ: if the exponents that moved in T1 (fixed grid-point count)\n');
    fprintf(fid, '        are stable in T2b (fixed physical width), the grid dependence\n');
    fprintf(fid, '        comes from the varying width; universality rests on alpha.\n\n');
    fprintf(fid, '[T3] pooled da-mismatch sensitivity\n');
    fprintf(fid, '  canonical pool (A@375+BC@250): e_m=%.3f e_g=%.3f\n', T3.em1, T3.eg1);
    fprintf(fid, '  da-matched pool (A@250+BC@250): e_m=%.3f e_g=%.3f\n', T3.em2, T3.eg2);
    fprintf(fid, '  delta |e_m|=%.4f |e_g|=%.4f\n', T3.dem, T3.deg);
    fprintf(fid, '  READ: a small delta means mixing A(I=375) with BC(I=250) is harmless.\n');
    fclose(fid);
    fprintf('saved -> verify_ma_summary.txt\n');
end