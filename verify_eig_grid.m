%% verify_eig_grid.m -- eigenmode-rejection diagnostics across the grid.
% Runs run_point at I = 150/250/500/1000 (baseline calibration) with do_eig on,
% to check which quantities are grid-robust. NO sweeps, NO figures -> minutes.
% Discipline: all numbers from run_point only.
%
% Expectation (the robust core of the rejection):
%   - alpha is grid-INVARIANT (5 digits); mu_1 drifts with the grid.
%   - so |alpha|/|mu_1|, eta_best, dcShare are baseline quantities, NOT universal,
%     but the QUALITATIVE rejection (eta_best >> E1, tiny dcShare) holds at every I.
clear; clc;

base = struct('I',250,'amin',0,'amax',200,'ga',1,'rho',0.015,'d',0.025, ...
              'al',0.36,'Aprod',1,'b_rep',0.10,'la',[0.40 0.028],'thetaZ',0.125);
Ilist = [150 250 500 1000];

fprintf('%5s | %9s %9s %7s | %10s %6s | %10s | %9s | %5s\n', ...
        'I','mu_1','alpha','|a|/m1','eta_best','xE1','eta_bc','dcShare','#<|a|');
fprintf('%s\n', repmat('-',1,84));

G = struct([]);
for ig = 1:numel(Ilist)
    p = base;  p.I = Ilist(ig);
    p.opts = struct('do2pole',false,'do_eig',true,'verbose_eig',false);
    q = run_point(p);
    assert(q.ok, 'I=%d failed', Ilist(ig));
    G(ig).I       = Ilist(ig);
    G(ig).mu1     = q.mu1;
    G(ig).alpha   = q.alpha;
    G(ig).ratio_am= abs(q.alpha)/abs(q.mu1);
    G(ig).eta     = q.eig_eta_best;
    G(ig).xE1     = q.eig_eta_best/q.E1;
    G(ig).eta_bc  = q.eig_eta_best_bc;
    G(ig).dcShare = q.eig_dcShare1;
    G(ig).nBelow  = q.eig_nBelowAlpha;
    G(ig).E1      = q.E1;
    bd = branch_diag(q.evL);            % [eps=g3/g2, flat=max/min(j>=3), g2, g3]
    G(ig).eps  = bd(1);  G(ig).flat = bd(2);  G(ig).g2 = bd(3);  G(ig).g3 = bd(4);
    G(ig).evL  = q.evL;                  % keep full spectrum for the near-edge dump
    fprintf('%5d | %+9.5f %+9.5f %7.1f | %10.3e %5.0fx | %10.3e | %+9.2e | %5d\n', ...
        Ilist(ig), q.mu1, q.alpha, G(ig).ratio_am, ...
        q.eig_eta_best, G(ig).xE1, q.eig_eta_best_bc, q.eig_dcShare1, q.eig_nBelowAlpha);
end
save('verify_eig_grid_out.mat','G','Ilist');

% grid-robustness summary
al = [G.alpha];  m1 = [G.mu1];
fprintf('%s\n', repmat('-',1,84));
fprintf('alpha spread  : [%.5f, %.5f]  (range/mean = %.2e)  <- expect ~grid-invariant\n', ...
        min(al), max(al), (max(al)-min(al))/abs(mean(al)));
fprintf('mu_1  spread  : [%.5f, %.5f]  (range/mean = %.2e)  <- expect grid-dependent\n', ...
        min(m1), max(m1), (max(m1)-min(m1))/abs(mean(m1)));
fprintf('eta_best range: [%.3e, %.3e]   (always >> E1 ~ %.1e)\n', ...
        min([G.eta]), max([G.eta]), mean([G.E1]));

% --- branch flatness across the grid (the §3 \valflat / \valeps diagnostic) ---
fprintf('\n%s\n', repmat('=',1,60));
fprintf('branch spacing diagnostics (fig_spectrum definition)\n');
fprintf('%5s | %10s %10s | %10s %10s\n','I','gamma2','gamma3','eps=g3/g2','flat j>=3');
fprintf('%s\n', repmat('-',1,60));
for ig = 1:numel(Ilist)
    fprintf('%5d | %10.3e %10.3e | %10.3f %10.3f\n', ...
        G(ig).I, G(ig).g2, G(ig).g3, G(ig).eps, G(ig).flat);
end
fl = [G.flat];  ep = [G.eps];
fprintf('%s\n', repmat('-',1,60));
fprintf('flat (max/min, j>=3) spread : [%.3f, %.3f]  (range/mean = %.2e)\n', ...
        min(fl), max(fl), (max(fl)-min(fl))/mean(fl));
fprintf('eps  (gamma3/gamma2)  spread : [%.3f, %.3f]  (range/mean = %.2e)\n', ...
        min(ep), max(ep), (max(ep)-min(ep))/mean(ep));
fprintf(['  -> if flat is ~grid-invariant, \\valflat is safe in §3.\n' ...
         '     gamma2,gamma3 themselves shrink as the branch densifies (mu_1->0);\n' ...
         '     eps (edge ratio) is expected to drift -- it is an I=250 figure number.\n']);

% --- near-edge dump: what sits next to mu_1? (real AND complex modes) ---
% If complex modes interleave with the slow real modes, the real-only adjacent
% spacing (gamma_2) skips them and jumps around with the grid -> explains the
% non-monotone gamma_2 and why eps/flat are mesh-fragile, not just density-of-states.
fprintf('\n%s\n', repmat('=',1,64));
fprintf('near-edge spectrum: modes just below the zero mode, sorted by Re\n');
for ig = 1:numel(Ilist)
    dump_near_edge(G(ig).evL, G(ig).mu1, G(ig).I, 8);
end

fprintf(['\nReading: if alpha barely moves while mu_1 drifts, the closure timescale\n' ...
         'is a grid-invariant functional of the input-output map, not a single\n' ...
         'eigenvalue. The rejection (eta_best >> E1, tiny dcShare) holding at every I\n' ...
         'makes it a property of the calibration, not a numerical artifact.\n']);


%% ================= local function =================
function bd = branch_diag(evL)
% Branch spacing diagnostics. Same intent as make_paper_figs fig_spectrum, but
% the mass/zero mode is excluded ROBUSTLY (drop the min-|ev| mode) -- the old
% threshold rev<-1e-12 let the zero mode (Re slightly negative at some grids)
% leak in as mu_slow(1), making spac(1)=|mu_1| a spurious "gamma_2".
%   eps  = gamma_3/gamma_2 = spac(2)/spac(1)
%   flat = max/min of spac(2:end)  (bulk, j>=3)
    ev = evL(:);
    [~,imass] = min(abs(ev));  ev(imass) = [];   % drop mass/zero mode
    rev = real(ev);  iev = imag(ev);
    isreal_mode = abs(iev) < 1e-6 * max(abs(rev));
    mu_slow = sort(rev(isreal_mode & rev < 0), 'descend');
    nshow   = min(12, numel(mu_slow));
    mu_s    = mu_slow(1:nshow);
    spac    = -diff(mu_s);                       % spac(k) = mu_k - mu_{k+1} > 0
    if numel(spac) >= 2, epsv = spac(2)/spac(1); else, epsv = NaN; end
    if numel(spac) >= 3, bulk = spac(2:end); flat = max(bulk)/min(bulk); else, flat = NaN; end
    g2 = spac(1);  g3 = NaN;  if numel(spac) >= 2, g3 = spac(2); end
    bd = [epsv, flat, g2, g3];
end

function dump_near_edge(evL, mu1c, Itag, kmax)
% List the slowest stable modes (just below the zero mode), sorted by Re,
% showing Re AND Im. Complex modes are flagged: if they interleave with the
% slow real modes, the real-only spacing gamma_2 is mesh-fragile.
    ev    = evL(:);
    scale = max(abs(real(ev)));
    tol_im= 1e-6*scale;                         % same as branch_diag's reality test
    [~,ix]= sort(real(ev),'descend');
    evs   = ev(ix);
    fprintf('  I=%4d  (mu_1=%+.5e):\n', Itag, mu1c);
    cnt = 0;
    for j = 1:numel(evs)
        if abs(evs(j)) < 1e-7,        continue; end   % skip mass/zero mode
        if real(evs(j)) > -1e-7,      continue; end   % stable branch only
        cnt = cnt + 1;
        if abs(imag(evs(j))) > tol_im
            tag = sprintf('  <-- COMPLEX (|Im|/|Re|=%.2f)', abs(imag(evs(j)))/abs(real(evs(j))));
        else
            tag = '';
        end
        fprintf('    %2d:  Re=%+.5e  Im=%+.3e%s\n', cnt, real(evs(j)), imag(evs(j)), tag);
        if cnt >= kmax, break; end
    end
end