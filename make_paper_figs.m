%% make_paper_figs.m  -- render all paper figures (vector PDF). Drawing only.
% Source of numbers: u10_final_results.mat (from u10_final.m). Recomputes nothing.
% Output basenames match \includegraphics in main.tex (extension-less -> PDF used).
clear; clc; close all;

% Config: alignment figure plots geometric concentration 'balconc1';
% set 'balconc1w' for the sigma-weighted (energy) version.
ALIGN_FIELD = 'balconc1';

% ---- load data (single source of numbers) ----
matpath = locate_mat();
fprintf('data source: %s\n', matpath);
S = load(matpath);
req = {'RA','RH','namesA','namesH','qA'};
for i = 1:numel(req)
    assert(isfield(S,req{i}), 'variable %s missing in %s (re-run u10_final.m)', req{i}, matpath);
end
RA = S.RA;  RH = S.RH;  namesA = S.namesA;  namesH = S.namesH;  qA = S.qA;
outdir = fileparts(matpath);

% ---- spectrum figure reads baseline eigenvalues from canonical_results.mat ----
% (evL is computed by run_point and stored in R.baseline; u10's .mat does not carry it)
blSpec = [];  gridSpec = [];
cpath = locate_canonical(outdir);
if ~isempty(cpath)
    Sc = load(cpath,'R');
    if isfield(Sc,'R') && isfield(Sc.R,'baseline') && isfield(Sc.R.baseline,'evL')
        blSpec = Sc.R.baseline;
    end
    % grid spectra for the integrated-density N(lambda) overlay (optional)
    if isfield(Sc,'R') && isfield(Sc.R,'grid') && ~isempty(Sc.R.grid)
        for ig = 1:numel(Sc.R.grid)
            gp = Sc.R.grid(ig);
            if isfield(gp,'pt') && isfield(gp.pt,'evL')
                gridSpec(end+1).I = gp.I;          %#ok<AGROW>
                gridSpec(end).evL = gp.pt.evL;
            end
        end
    end
end
if isempty(blSpec)
    fprintf(2,'note: canonical_results.mat (with R.baseline.evL) not found; spectrum figure skipped.\n');
end

if ~isfield(RA, ALIGN_FIELD)
    warning('field %s absent in RA; falling back to balconc1w', ALIGN_FIELD);
    ALIGN_FIELD = 'balconc1w';
end

ST = style();

% ---- build + save figures; columns: {builder, file, label, intended English name} ----
specs = { ...
 @() fig_spectrum(blSpec, gridSpec, ST),      'u10_fig_spectrum.pdf',          'fig:spectrum', 'Quasi-continuous branch: spectrum of the reduced generator'; ...
 @() fig_fidelity(qA, ST),                    'u10_fig_fidelity.pdf',          'fig:fidelity', 'Fidelity spectrum with band boundaries'; ...
 @() fig_transfer(qA, ST),                    'u10_fig_transfer.pdf',          'fig:transfer', 'Transfer function and one-pole approximation'; ...
 @() fig_closure(RA, RH, namesA, namesH, ST), 'u10_fig1_closure.pdf',          'fig:obssweep', 'Closure error by aggregation observable'; ...
 @() fig_hankel(RA, RH, namesA, namesH, ST),  'u10_fig2_hankel.pdf',           'fig:hankel',   'Hankel singular-value decay by observable'; ...
 @() fig_alignment(RA, RH, ALIGN_FIELD, ST),  'u10_fig4_alignment_single.pdf', 'fig:align',    'Alignment predicts closure'};

% skip spectrum row if canonical eigenvalues are unavailable
if isempty(blSpec), specs(1,:) = []; end

okv = false(size(specs,1),1);
for i = 1:size(specs,1)
    r = save_fig(specs{i,1}(), fullfile(outdir, specs{i,2}));
    okv(i) = r{2};
end

% ---- summary: file, label, intended English name ----
fprintf('\n================ figures ================\n');
for i = 1:size(specs,1)
    st = tern(okv(i),'OK ','FAIL');
    fprintf('  [%s] %-30s %-12s %s\n', st, specs{i,2}, specs{i,3}, specs{i,4});
end
fprintf('saved %d/%d PDF(s) to %s\n', sum(okv), numel(okv), outdir);
fprintf('alignment field: %s\n', ALIGN_FIELD);
if ~all(okv), fprintf(2,'some figures failed; check write permission/path.\n'); end


%% ===================== figure builders =====================
function fig = fig_spectrum(bl, gridS, ST)
    % Spectrum of the reduced generator L (baseline, Aiyagari I=250).
    % Left:  full complex spectrum (baseline).
    % Right: integrated density of states N(lambda) = #{stable nonzero modes
    %        with |Re mu| <= lambda}, overlaid for I = 150/250/500/1000.
    %        No gap  -> N rises smoothly with no plateau.
    %        Continuum -> finer grids sit higher (the branch densifies).
    %        Vertical line marks |alpha|; the grid-invariant edge ratio
    %        eps = gamma_3/gamma_2 ~ 0.88 (bl.eig_eps) is annotated.
    % All numbers come from run_point via canonical_results.mat (no recompute).
    ev   = bl.evL(:);
    rev  = real(ev);  iev = imag(ev);
    fig  = newfig(820, 360, ST);

    % --- left: full complex spectrum ---
    subplot(1,2,1);
    plot(rev, iev, '.', 'Color', ST.colAiy, 'MarkerSize', 9);
    grid on; box on
    xlabel('Re \mu'); ylabel('Im \mu');
    title('\sigma(L): full spectrum', 'FontWeight','normal');

    % --- right: integrated density of states N(lambda) across grids ---
    subplot(1,2,2);  hold on
    lam_max = 1.6*abs(bl.alpha);
    if isempty(gridS)                                   % fall back to baseline alone
        GG = struct('I', bl.par.I, 'evL', bl.evL);
    else
        GG = gridS;
    end
    cmap = lines(max(numel(GG),1));
    hh   = gobjects(numel(GG),1);  labs = cell(numel(GG),1);
    for k = 1:numel(GG)
        e = GG(k).evL(:);
        [~,im0] = min(abs(e));  e(im0) = [];           % drop mass/zero mode
        re = sort(-real(e));                           % relaxation rates |Re mu| (ascending)
        re = re(re > 0 & re <= lam_max);
        Nl = (1:numel(re))';
        hh(k)   = stairs([0; re], [0; Nl], '-', 'Color', cmap(k,:), 'LineWidth', 1.4);
        labs{k} = sprintf('I=%d', GG(k).I);
    end
    xline(abs(bl.alpha), '-.', '|\alpha|', 'Color',[0.3 0.3 0.3], 'LineWidth',1.2, ...
          'LabelOrientation','horizontal', 'LabelVerticalAlignment','bottom', ...
          'LabelHorizontalAlignment','left');
    grid on; box on
    xlim([0, lam_max]);
    xlabel('\lambda = |Re \mu|   (relaxation rate)');
    ylabel('N(\lambda)   (# modes with |Re \mu| \leq \lambda)');
    title('no gap, densifying branch', 'FontWeight','normal');
    if numel(GG) > 1
        legend(hh, labs, 'Location','northwest', 'FontSize', max(ST.fs-2,7));
    end
    if isfield(bl,'eig_eps') && ~isnan(bl.eig_eps)
        fprintf('fig_spectrum: eps = gamma_3/gamma_2 = %.4f (canonical; reported in text, not on figure)\n', bl.eig_eps);
    end
end

function fig = fig_fidelity(q, ST)
    w = q.wgrid(:);  G = q.G(:);
    Ghat = q.beta ./ (1i*w - q.alpha);
    thZ = q.par.thetaZ;
    SZ = 2*thZ ./ (thZ.^2 + w.^2);                 % shock spectral density (E_1 weight)
    Ww = abs(1i*w - q.a1_reg).^2 .* SZ;            % R^2 weight (Lemma B2)
    fE = abs(G-Ghat).^2 .* SZ;
    fW = abs(G-Ghat).^2 .* Ww;
    bc_lo = 2*pi/32;  bc_hi = 2*pi/6;

    fig = newfig(640,480,ST);
    h1 = loglog(w, fE, '-',  'Color', ST.colData, 'LineWidth', ST.lw);        hold on
    h2 = loglog(w, fW, '--', 'Color', ST.colAlt,  'LineWidth', ST.lw*0.85);
    set(gca,'XScale','log','YScale','log'); grid on
    hb = band(bc_lo, bc_hi, ST);
    xlabel('\omega  (rad/quarter)');  ylabel('weighted  |G - Ghat|^2');
    title('Fidelity spectrum with band boundaries');
    legend([h1 h2 hb], ...
        {'S_Z weight  (E_1 / path variance)','W weight  (R^2)','cyclical band'}, ...
        'Location','southwest');
    finalize(ST);
end

function fig = fig_transfer(q, ST)
    w = q.wgrid(:);  G = q.G(:);
    Ghat = q.beta ./ (1i*w - q.alpha);
    thZ = q.par.thetaZ;
    bc_lo = 2*pi/32;  bc_hi = 2*pi/6;

    fig = newfig(640,480,ST);
    h1 = loglog(w, abs(G),    '-',  'Color', ST.colData, 'LineWidth', ST.lw*1.1);  hold on
    h2 = loglog(w, abs(Ghat), '--', 'Color', ST.colFit,  'LineWidth', ST.lw*0.9);
    set(gca,'XScale','log','YScale','log'); grid on
    hb = band(bc_lo, bc_hi, ST);

    xline(abs(q.alpha), '-.', '|\alpha| (emergent pole)', ...
        'Color', ST.colAiy, 'LineWidth',1.3, ...
        'LabelOrientation','horizontal','LabelVerticalAlignment','bottom');
    xline(abs(q.mu1), ':', '|\mu_1| (slowest eigenvalue)', ...
        'Color', [0.6 0.1 0.6], 'LineWidth',1.3, ...
        'LabelOrientation','horizontal','LabelVerticalAlignment','top');
    xline(thZ, ':', '\theta_Z', 'Color',[0.3 0.3 0.3], 'LineWidth',1.0, ...
        'LabelOrientation','horizontal');

    xlabel('\omega  (rad/quarter)');  ylabel('|G(\omega)|');
    title('Transfer function and one-pole approximation');
    legend([h1 h2 hb], ...
        {'|G| (full)','one-pole fit  \beta/(i\omega-\alpha)','cyclical band'}, ...
        'Location','southwest');
    finalize(ST);
end

function fig = fig_closure(RA, RH, namesA, namesH, ST)
    fig = newfig(1000,420,ST);
    subplot(1,2,1);  closure_panel(RA, namesA, 'Aiyagari',            ST.colAiy, ST);
    subplot(1,2,2);  closure_panel(RH, namesH, 'Huggett (gap matched)', ST.colHug, ST);
end

function closure_panel(R, names, ttl, col, ST)
    oneR = arrayfun(@(s) tern(s.dark, NaN, 1-s.R2), R);
    bar(oneR, 'FaceColor', col, 'EdgeColor','none', 'FaceAlpha',0.9);  hold on
    set(gca,'XTick',1:numel(names),'XTickLabel',names, ...
            'XTickLabelRotation',35,'YScale','log');
    grid on;  ylabel('1 - R^2');  title(ttl);  ylim([1e-5 2]);
    for k = 1:numel(R)
        if R(k).dark
            text(k, 1.4e-5, 'dark', 'Rotation',90, 'FontSize',8, ...
                 'Color',[0.4 0.4 0.4], 'HorizontalAlignment','left', ...
                 'VerticalAlignment','middle');
        end
    end
    finalize(ST);
end

function fig = fig_hankel(RA, RH, namesA, namesH, ST)
    fig = newfig(1000,420,ST);
    subplot(1,2,1);  hankel_panel(RA, namesA, 'Aiyagari',            ST);
    subplot(1,2,2);  hankel_panel(RH, namesH, 'Huggett (gap matched)', ST);
end

function hankel_panel(R, names, ttl, ST)
    cols = lines(numel(R));  hold on
    for k = 1:numel(R)
        if R(k).dark || isempty(R(k).hsv) || R(k).hsv(1) <= 0, continue, end
        h = R(k).hsv / R(k).hsv(1);  nn = min(15, numel(h));
        semilogy(1:nn, h(1:nn), 'o-', 'Color',cols(k,:), ...
                 'MarkerSize',4, 'LineWidth',1.1, 'DisplayName',names{k});
    end
    set(gca,'YScale','log'); grid on
    xlabel('Hankel index  j');  ylabel('\sigma_j / \sigma_1');
    title(['Hankel singular values: ' ttl]);
    legend('Location','northeast','FontSize',7);
    ylim([1e-8 1.5]);
    finalize(ST);
end

function fig = fig_alignment(RA, RH, fld, ST)
    if strcmp(fld,'balconc1')
        xlab = '1 - align  (deviation from dominant Hankel mode)';
    else
        xlab = '1 - align_\sigma  (off-dominant Hankel energy)';
    end
    econs = {{'Aiyagari',RA,ST.mkAiy,ST.colAiy}, {'Huggett',RH,ST.mkHug,ST.colHug}};

    % Which points carry a text label. 'extremes' labels the best- and
    % worst-closing observable in each economy, which is what the figure is
    % about; the other points stay unlabelled because the cluster near the top
    % right cannot hold fifteen legible labels. Table 4 lists every value.
    % Set to 'all' to label every point.
    LABEL_MODE = 'extremes';

    fig = newfig(560,480,ST);  hold on
    hLeg = [];  labLeg = {};
    P = struct('x',{},'y',{},'name',{},'col',{},'show',{});   % collect, label later
    for e = 1:2
        nm = econs{e}{1};  R = econs{e}{2};  mk = econs{e}{3};  col = econs{e}{4};
        first = true;  idx = [];
        for k = 1:numel(R)
            v = R(k).(fld);
            if R(k).dark || isnan(v), continue, end
            x = max(1 - v, 1e-6);  y = 1 - R(k).R2;
            hh = loglog(x, y, mk, 'MarkerSize',9, 'LineWidth',1.4, 'Color',col);
            P(end+1) = struct('x',x,'y',y,'name',R(k).name,'col',col,'show',true); %#ok<AGROW>
            idx(end+1) = numel(P);                                        %#ok<AGROW>
            if first, hLeg(end+1) = hh; labLeg{end+1} = nm; first = false; end %#ok<AGROW>
        end
        if strcmp(LABEL_MODE,'extremes') && numel(idx) > 2
            yy = [P(idx).y];
            [~,kBest] = min(yy);  [~,kWorst] = max(yy);
            for t = idx, P(t).show = false; end
            P(idx(kBest)).show  = true;
            P(idx(kWorst)).show = true;
        end
    end
    P = P([P.show]);
    set(gca,'XScale','log','YScale','log'); grid on
    xlabel(xlab);  ylabel('1 - R^2  (closure error)');
    title('Alignment predicts closure');
    legend(hLeg, labLeg, 'Location','southeast');
    place_labels(P);                 % after the limits are fixed
    finalize(ST);
end


%% ===================== style / helpers =====================
function place_labels(P)
% Draw point labels, nudging them apart where they would overprint and keeping
% them inside the axes. Thresholds are set from the on-screen size of a 7pt
% label: about 0.10 of a decade tall and 0.35 of a decade wide on these axes,
% expressed as fractions of the visible log range so they survive a change of
% limits. A leader line is drawn whenever a label had to move off its marker.
% Call this after the axis scales and limits are set.
    if isempty(P), return, end
    xl = log10(xlim(gca));  yl = log10(ylim(gca));
    Wx = diff(xl);          Wy = diff(yl);
    lx = log10([P.x]);      ly = log10([P.y]);

    dxOff  = 0.028*Wx;                 % gap between marker and label (markers are 9pt)
    dyStep = 0.024*Wy;                 % vertical step when nudging
    dxNear = 0.13*Wx;                  % same column within this horizontal span
    pad    = 0.015*Wy;                 % keep clear of the top and bottom

    rightZone = (lx - xl(1))/Wx > 0.60;   % label to the LEFT of the marker
    topZone   = (ly - yl(1))/Wy > 0.88;   % stack DOWNWARD from the marker

    [~, ord] = sort(ly, 'descend');     % top-down
    placed = zeros(0,2);
    for ii = ord(:)'
        if rightZone(ii)
            tx = lx(ii) - dxOff;  ha = 'right';
        else
            tx = lx(ii) + dxOff;  ha = 'left';
        end
        if topZone(ii)
            dirs = [0 -1 -2 -3 -4 -5 1 2 3];       % prefer downward
        else
            dirs = [0 1 -1 2 -2 3 -3 4 -4];        % prefer upward
        end
        ty = ly(ii);
        for d = dirs
            cand = ly(ii) + d*dyStep;
            if cand > yl(2)-pad || cand < yl(1)+pad, continue, end
            clash = false;
            for jj = 1:size(placed,1)
                if abs(tx-placed(jj,1)) < dxNear && abs(cand-placed(jj,2)) < dyStep
                    clash = true;  break
                end
            end
            if ~clash, ty = cand;  break, end
        end
        placed(end+1,:) = [tx ty];     %#ok<AGROW>
        if abs(ty - ly(ii)) > 0.5*dyStep          % label left its marker: lead the eye
            plot([10^lx(ii) 10^tx], [10^ly(ii) 10^ty], '-', ...
                 'Color',[P(ii).col 0.45], 'LineWidth',0.5, 'HandleVisibility','off');
        end
        text(10^tx, 10^ty, P(ii).name, 'FontSize',8, 'Color',P(ii).col, ...
             'HorizontalAlignment',ha, 'VerticalAlignment','middle', ...
             'Interpreter','tex', 'Clipping','on');
    end
end

function ST = style()
    ST.fs      = 11;
    ST.lw      = 1.6;
    ST.colData = [0    0    0   ];
    ST.colFit  = [0.85 0.20 0.10];
    ST.colAlt  = [0    0.30 0.85];
    ST.colAiy  = [0    0.45 0.74];
    ST.colHug  = [0.85 0.33 0.10];
    ST.colBand = [0.85 0.90 1.00];
    ST.mkAiy   = 'o';
    ST.mkHug   = 's';
end

function fig = newfig(wd, ht, ST)
    fig = figure('Position',[100 100 wd ht], 'Color','w');
    set(fig, 'DefaultAxesFontSize', ST.fs, ...
             'DefaultAxesLineWidth', 0.8, ...
             'DefaultTextFontSize',  ST.fs);
end

function hb = band(lo, hi, ST)
    % shade the cyclical band and send it to the back
    yl = ylim;
    xb = [lo hi hi lo];  yb = [yl(1) yl(1) yl(2) yl(2)];
    hb = fill(xb, yb, ST.colBand, 'EdgeColor','none', 'FaceAlpha',0.5);
    uistack(hb, 'bottom');
    ylim(yl);
end

function finalize(ST)
    ax = gca;
    set(ax, 'FontSize', ST.fs, 'Box','on', 'Layer','top');
    try, set(findall(ancestor(ax,'figure'),'Type','axes'),'Toolbar',[]); catch, end
end

function v = tern(c, a, b)
    if c, v = a; else, v = b; end
end

function cpath = locate_canonical(outdir)
    % canonical_results.mat carries R.baseline.evL (branch spectrum).
    % Returns '' if not found (spectrum figure is then skipped, not fatal).
    cand = { fullfile(outdir,'canonical_results.mat'), ...
             fullfile(pwd,'canonical_results.mat'), ...
             fullfile(fileparts(outdir),'canonical_results.mat') };
    cpath = '';
    for i = 1:numel(cand)
        if exist(cand{i},'file') == 2, cpath = cand{i}; return, end
    end
end

function matpath = locate_mat()
    % search order: ./u10_out/ -> ./ -> ../u10_out/
    cand = { fullfile(pwd,'u10_out','u10_final_results.mat'), ...
             fullfile(pwd,'u10_final_results.mat'), ...
             fullfile(fileparts(pwd),'u10_out','u10_final_results.mat') };
    for i = 1:numel(cand)
        if exist(cand{i},'file') == 2, matpath = cand{i}; return, end
    end
    error('u10_final_results.mat not found. Run u10_final.m, or run here from its folder.\nSearched:\n  %s', ...
          strjoin(cand, sprintf('\n  ')));
end

function row = save_fig(fig, fpath)
    % .pdf -> vector; otherwise 300 dpi raster
    [~, base, ext] = fileparts(fpath);  fname = [base ext];
    if ~(isgraphics(fig) && strcmp(get(fig,'Type'),'figure')), fig = gcf; end
    set(0,'CurrentFigure',fig);  drawnow;
    ok = false;  errs = {};
    if strcmpi(ext,'.pdf')
        methods = { @() exportgraphics(fig, fpath, 'ContentType','vector'), ...
                    @() print(fig, fpath, '-dpdf','-vector'), ...
                    @() saveas(fig, fpath) };
    else
        methods = { @() exportgraphics(fig, fpath, 'Resolution',300), ...
                    @() saveas(fig, fpath), ...
                    @() print(fig, fpath, '-dpng','-r300') };
    end
    for i = 1:numel(methods)
        try
            methods{i}();
            if exist(fpath,'file')==2, ok = true; break; end
        catch ME
            errs{end+1} = ME.message; %#ok<AGROW>
        end
    end
    if ok
        d = dir(fpath);  fprintf('  [FIG] %s (%d bytes)\n', fname, d.bytes);
    else
        fprintf(2,'  [save failed] %s\n    %s\n', fname, strjoin(errs, sprintf('\n    ')));
    end
    row = {fname, ok};
end