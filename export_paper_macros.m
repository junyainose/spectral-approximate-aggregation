function export_paper_macros()
%EXPORT_PAPER_MACROS  Regenerate master_run-derived paper numbers and tables.
% Reads canonical_results.mat (from master_run.m) and, when present,
% u10_final_results.mat (from u10_final.m) for the observable-sweep macros.
% Aggregates/formats only; no recomputation. Normally called by make_all_outputs.m
% (which runs master_run first, so no separate master_run step is needed).
% Supersedes extract_Rsq_range.m.
%
% Writes:
%   paper_macros_autogen.tex  -- \val macros for main.tex L39-55
%   paper_tables_autogen.tex  -- LaTeX floats for tables derivable here
%
% Tables generated here (from canonical_results.mat):
%   tab:grid        Grid robustness
%   tab:calibrobust Closure robustness across calibration sweeps
% Tables NOT here (other sources): tab:obs/tab:huggett (u10_final),
%   tab:robust (u-series), tab:ma (verify_ma), tab:calib/tab:notation (static).

    if exist('canonical_results.mat','file') ~= 2
        error('canonical_results.mat not found. Run master_run.m first (make_all_outputs does this).');
    end
    S = load('canonical_results.mat','R');
    R = S.R;
    assert(isfield(R,'baseline') && R.baseline.ok, 'baseline invalid.');
    b = R.baseline;

    P = [R.A, R.B, R.C];  P = P([P.ok]);
    oneR = 1 - [P.R2];  ratios = [P.ratio];

    v.Rsq   = 1 - b.R2;   v.RsqLo = min(oneR);   v.RsqHi = max(oneR);
    v.alpha = b.alpha;    v.ratio = b.ratio;
    v.ratioLo = min(ratios);  v.ratioHi = max(ratios);
    v.muone = b.mu1;  v.gap = b.gap;  v.ma = b.m_a5;  v.Eone = b.E1;
    v.bandL = b.band_err(1);  v.bandB = b.band_err(2);  v.bandH = b.band_err(3);
    if isfield(R,'elasticity')
        v.elasm = R.elasticity.beta(2);  v.elasg = R.elasticity.beta(3);
    else
        v.elasm = NaN;  v.elasg = NaN;
    end
    v.ratioC = NaN;
    for k = 1:numel(R.C)
        if R.C(k).ok && abs(R.C(k).par.rho - 0.06) < 1e-9, v.ratioC = R.C(k).ratio; end
    end

    % --- eigenmode-rejection / branch diagnostics (present only if do_eig was on) ---
    v.eps = NaN; v.etaeig = NaN; v.etaeigx = NaN; v.etaeigbc = NaN; v.dcshare = NaN; v.condPhi = NaN;
    if isfield(b,'eig_eps')
        v.eps      = b.eig_eps;                    % gamma_3/gamma_2 (grid-invariant no-gap ratio)
        v.etaeig   = b.eig_eta_best;               % best single pole at mu_1: S_Z rel.err
        v.etaeigx  = b.eig_eta_best / b.E1;        % vs closure (alpha); rounded to 10s below
        v.etaeigbc = b.eig_eta_best_bc;            % same, business-cycle band
        v.dcshare  = abs(b.eig_dcShare1) * 100;    % slowest-mode share of G(0), percent (magnitude)
        v.condPhi  = b.eig_condPhi;                % non-normality signature
    end

    % --- observable-sweep diagnostics (present only if u10_final has been run) ---
    v = add_u10_macros(v);

    write_macros(v);
    write_tables(R);

    fprintf('\n================ paper numbers (from master_run) ================\n');
    fprintf('sweeps A/B/C valid points: %d\n', numel(P));
    fprintf('  1-R^2 baseline = %s   range = [%s, %s]\n', sci(v.Rsq,2), sci(v.RsqLo,2), sci(v.RsqHi,2));
    fprintf('  alpha = %.5f   alpha/muRANK = %.4f (range %.4f-%.4f, sweepC@rho.06 %.4f)\n', ...
            v.alpha, v.ratio, v.ratioLo, v.ratioHi, v.ratioC);
    fprintf('  mu1=%.4f  gap=%s  m_a=%s  E1=%s\n', v.muone, sci(v.gap,2), sci(v.ma,2), sci(v.Eone,2));
    fprintf('  band [lo|bc|hi] = %s | %s | %s\n', sci(v.bandL,2), sci(v.bandB,2), sci(v.bandH,2));
    fprintf('  elasticity e_m=%.3f  e_g=%.3f\n', v.elasm, v.elasg);
    if isfinite(v.eps)
        fprintf('  [eig] eps=%.3f  eta_best=%.3f (%dx)  eta_bc=%.3f  dcShare=%.2f%%  cond(Phi)=%.0e\n', ...
                v.eps, v.etaeig, round(v.etaeigx/10)*10, v.etaeigbc, v.dcshare, v.condPhi);
    end
    if isfinite(v.alignSp)
        fprintf('  [u10] |rho_S| vs 1-R^2 : align=%.3f  align_sigma=%.3f  s2/s1=%.3f  drive(unweighted)=%.3f  drive(S_Z)=%.3f\n', ...
                v.alignSp, v.alignSpSig, v.hankSp, v.alignSpDrive, v.alignSpDriveSZ);
        fprintf('  [u10] Aiyagari capital s2/s1=%s   second moment 1-R^2=%s\n', ...
                sci(v.hankCap,1), sci(v.Rsqasq,1));
    end
    fprintf('tables -> paper_tables_autogen.tex :\n');
    fprintf('  Table: Grid robustness                          (tab:grid)\n');
    fprintf('  Table: Closure robustness across sweeps         (tab:calibrobust)\n');
    fprintf('not generated here (other sources): tab:obs/tab:huggett (u10_final),\n');
    fprintf('  tab:robust (u-series), tab:ma (verify_ma), tab:calib/tab:notation (static)\n');
    fprintf('saved -> paper_macros_autogen.tex, paper_tables_autogen.tex\n');
end

% ------------------------------------------------------------------
function v = add_u10_macros(v)
% Observable-sweep numbers from u10_final_results.mat. Reads fields only; the
% rank correlations pool both economies over the observables that are not dark.
    v.alignSp = NaN; v.alignSpSig = NaN; v.hankSp = NaN;
    v.alignSpDrive = NaN; v.alignSpDriveSZ = NaN;
    v.hankCap = NaN; v.Rsqasq = NaN;
    mp = locate_u10();
    if isempty(mp)
        fprintf('note: u10_final_results.mat not found; observable-sweep macros skipped.\n');
        return
    end
    S = load(mp, 'RA', 'RH');
    if ~isfield(S,'RA') || ~isfield(S,'RH'), return, end
    ALL = [S.RA(:); S.RH(:)];
    ALL = ALL(~[ALL.dark]);
    if ~isfield(ALL,'align1u')
        fprintf('note: u10_final_results.mat predates align1u; rerun u10_final.m.\n');
    end
    lr = log(1 - [ALL.R2])';
    v.alignSp       = abs(spearman_nt([ALL.balconc1]',  lr));
    v.alignSpSig    = abs(spearman_nt([ALL.balconc1w]', lr));
    v.hankSp        = abs(spearman_nt([ALL.s2]',        lr));
    v.alignSpDriveSZ= abs(spearman_nt([ALL.align1]',    lr));
    if isfield(ALL,'align1u')
        v.alignSpDrive = abs(spearman_nt([ALL.align1u]', lr));
    end
    for k = 1:numel(S.RA)
        nm = S.RA(k).name;
        if contains(nm,'capital'),  v.hankCap = S.RA(k).s2;         end
        if contains(nm,'2nd mom'),  v.Rsqasq  = 1 - S.RA(k).R2;     end
    end
end

function mp = locate_u10()
    cand = { fullfile(pwd,'u10_out','u10_final_results.mat'), ...
             fullfile(pwd,'u10_final_results.mat'), ...
             fullfile(fileparts(pwd),'u10_out','u10_final_results.mat') };
    mp = '';
    for i = 1:numel(cand)
        if exist(cand{i},'file') == 2, mp = cand{i}; return, end
    end
end

function rho = spearman_nt(x, y)
% Spearman rank correlation without the Statistics Toolbox (ties ignored).
    x=x(:); y=y(:); ok=isfinite(x)&isfinite(y); x=x(ok); y=y(ok);
    if numel(x) < 3, rho = NaN; return, end
    [~,ox]=sort(x); rx=zeros(size(x)); rx(ox)=1:numel(x);
    [~,oy]=sort(y); ry=zeros(size(y)); ry(oy)=1:numel(y);
    rx=rx-mean(rx); ry=ry-mean(ry);
    rho = (rx'*ry)/sqrt((rx'*rx)*(ry'*ry));
end

% ------------------------------------------------------------------
function write_macros(v)
    L = {};
    L{end+1} = sprintf('%% paper_macros_autogen.tex (auto-generated %s)', datestr(now,'yyyy-mm-dd HH:MM'));
    L{end+1} = '% From canonical_results.mat. Compare against main.tex L39-55 and replace if changed.';
    L{end+1} = sprintf('\\newcommand{\\valRsq}{%s}', sci(v.Rsq,2));
    L{end+1} = sprintf('\\newcommand{\\valRsqRange}{[%s,\\ %s]}', sci(v.RsqLo,1), sci(v.RsqHi,1));
    L{end+1} = sprintf('\\newcommand{\\valalpha}{%.5f}', v.alpha);
    L{end+1} = sprintf('\\newcommand{\\valratio}{%.4f}', v.ratio);
    L{end+1} = sprintf('\\newcommand{\\valratiorange}{%.3f\\text{--}%.3f}', v.ratioLo, v.ratioHi);
    L{end+1} = sprintf('\\newcommand{\\valratioC}{%.4f}', v.ratioC);
    L{end+1} = sprintf('\\newcommand{\\valmuone}{%.4f}', v.muone);
    L{end+1} = sprintf('\\newcommand{\\valgap}{%s}', sci(v.gap,1));
    L{end+1} = sprintf('\\newcommand{\\valma}{%s}', sci(v.ma,1));
    L{end+1} = sprintf('\\newcommand{\\valEone}{%s}', sci(v.Eone,1));
    L{end+1} = sprintf('\\newcommand{\\valbandL}{%s}', sci(v.bandL,1));
    L{end+1} = sprintf('\\newcommand{\\valbandB}{%s}', sci(v.bandB,1));
    L{end+1} = sprintf('\\newcommand{\\valbandH}{%s}', sci(v.bandH,1));
    if isfinite(v.eps)
        L{end+1} = '% --- eigenmode-rejection / branch diagnostics (do_eig) ---';
        L{end+1} = sprintf('\\newcommand{\\valeps}{%.2f}', v.eps);
        L{end+1} = sprintf('\\newcommand{\\valetaeig}{%.2f}', v.etaeig);
        L{end+1} = sprintf('\\newcommand{\\valetaeigx}{%d}', round(v.etaeigx/10)*10);
        L{end+1} = sprintf('\\newcommand{\\valetaeigbc}{%.2f}', v.etaeigbc);
        L{end+1} = sprintf('\\newcommand{\\valdcshare}{%.2f}', v.dcshare);
        L{end+1} = sprintf('\\newcommand{\\valcondPhi}{10^{%d}}', round(log10(v.condPhi)));
    end
    L{end+1} = sprintf('\\newcommand{\\valelasm}{%.3f}', v.elasm);
    L{end+1} = sprintf('\\newcommand{\\valelasg}{%.3f}', v.elasg);
    if isfinite(v.alignSp)
        L{end+1} = '% --- observable sweep (u10_final_results.mat) ---';
        L{end+1} = sprintf('\\newcommand{\\valAlignSp}{%.2f}', v.alignSp);
        L{end+1} = sprintf('\\newcommand{\\valAlignSpSig}{%.2f}', v.alignSpSig);
        L{end+1} = sprintf('\\newcommand{\\valHankSp}{%.2f}', v.hankSp);
        L{end+1} = sprintf('\\newcommand{\\valAlignSpDrive}{%.2f}', v.alignSpDrive);
        L{end+1} = sprintf('\\newcommand{\\valAlignSpDriveSZ}{%.2f}', v.alignSpDriveSZ);
        L{end+1} = sprintf('\\newcommand{\\valHankCap}{%s}', sci(v.hankCap,1));
        L{end+1} = sprintf('\\newcommand{\\valRsqasq}{%s}', sci(v.Rsqasq,1));
    end
    fid = fopen('paper_macros_autogen.tex','w');
    fprintf(fid, '%s\n', strjoin(L, sprintf('\n')));
    fclose(fid);
end

% ------------------------------------------------------------------
function write_tables(R)
    fid = fopen('paper_tables_autogen.tex','w');
    fprintf(fid, '%% paper_tables_autogen.tex (auto-generated %s)\n', datestr(now,'yyyy-mm-dd HH:MM'));
    fprintf(fid, '%% Drop into main.tex. booktabs, no vertical rules (JEDC-compliant).\n\n');

    % ----- Table: Grid robustness (tab:grid) -----
    fprintf(fid, '%% Table: Grid robustness (tab:grid)\n');
    fprintf(fid, '\\begin{table}[htbp]\\centering\n');
    fprintf(fid, ['\\caption{Grid robustness ($I=150$--$1000$). The slowest eigenvalue $\\mu_1$ is\n' ...
                  'grid-dependent, whereas the emergent pole $\\alpha$ and the ratio\n' ...
                  '$\\alpha/\\mu_{\\mathrm{RANK}}$ are invariant.}\\label{tab:grid}\n']);
    fprintf(fid, '\\begin{tabular}{@{}lcccccc@{}}\n\\toprule\n');
    fprintf(fid, '$I$ & $r^{*}$ & $\\mu_1$ & $\\alpha$ & $1-R^2$ & $\\alpha/\\mu_{\\mathrm{RANK}}$ & $G(0)$ \\\\\n\\midrule\n');
    if isfield(R,'grid')
        for ig = 1:numel(R.grid)
            q = R.grid(ig).pt;  if ~q.ok, continue, end
            fprintf(fid, '$%d$ & $%.6f$ & $%.5f$ & $%.5f$ & $%s$ & $%.4f$ & $%.3f$ \\\\\n', ...
                R.grid(ig).I, q.r, q.mu1, q.alpha, sci(1-q.R2,3), q.ratio, q.G0);
        end
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n\\end{table}\n\n');

    % ----- Table: Closure robustness across sweeps (tab:calibrobust) -----
    fprintf(fid, '%% Table: Closure robustness across calibration sweeps (tab:calibrobust)\n');
    fprintf(fid, '\\begin{table}[htbp]\\centering\n');
    fprintf(fid, ['\\caption{Robustness of closure across the calibration region: sweep A\n' ...
                  '(replacement rate), sweep B (gap fixed), sweep C (discount rate). Observable is\n' ...
                  'mean capital; baseline $b_{\\mathrm{rep}}=0.10$, $\\rho=0.015$. The hardest point\n' ...
                  '(sweep A, $b_{\\mathrm{rep}}=0.50$) still has $1-R^2<10^{-3}$.}\\label{tab:calibrobust}\n']);
    fprintf(fid, '\\small\n\\begin{tabular}{cccccc}\n\\toprule\n');
    fprintf(fid, 'Sweep & $b_{\\mathrm{rep}}$ & $\\rho$ & $\\rho-r^{*}$ & $m_a$ & $1-R^2$ \\\\\n\\midrule\n');
    emit_sweep(fid, R.A, 'A', []);                 % all A points
    fprintf(fid, '\\midrule\n');
    emit_sweep(fid, R.B, 'B', 0.10);               % drop baseline duplicate b_rep=0.10
    fprintf(fid, '\\midrule\n');
    emit_sweep(fid, R.C, 'C', []);                 % C: drop rho=0.015 (baseline) inside
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n\\end{table}\n');
    fclose(fid);
end

function emit_sweep(fid, Ssw, tag, drop_brep)
    for k = 1:numel(Ssw)
        q = Ssw(k);  if ~q.ok, continue, end
        if strcmp(tag,'C') && abs(q.par.rho - 0.015) < 1e-9, continue, end   % baseline dup
        if ~isempty(drop_brep) && abs(q.par.b_rep - drop_brep) < 1e-9, continue, end
        fprintf(fid, '%s & $%.2f$ & $%.4f$ & $%s$ & $%s$ & $%s$ \\\\\n', ...
            tag, q.par.b_rep, q.par.rho, sci(q.gap,1), sci(q.m_a5,1), sci(1-q.R2,1));
    end
end

% ------------------------------------------------------------------
function s = sci(x, n)
    % format as a.aa\times10^{b} with n decimals
    if ~isfinite(x), s = '\mathrm{NaN}'; return, end
    if x == 0, s = '0'; return, end
    e = floor(log10(abs(x)));  m = x / 10^e;
    s = sprintf('%.*f\\times10^{%d}', n, m, e);
end