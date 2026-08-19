function make_all_outputs(force)
%MAKE_ALL_OUTPUTS  Single entry point: regenerate all paper figures (vector PDF)
% and all master_run-derived numbers/tables with one command.
%
%   make_all_outputs        % compute only missing .mat, then figures + numbers
%   make_all_outputs(true)  % ignore .mat and recompute all engines (minutes)
%
% Outputs (current folder):
%   u10_fig_spectrum.pdf u10_fig_fidelity.pdf u10_fig_transfer.pdf
%   u10_fig1_closure.pdf u10_fig2_hankel.pdf  u10_fig4_alignment_single.pdf
%   canonical_eig_grid.csv  (eigenmode/branch diagnostics across grids)
%   paper_macros_autogen.tex  paper_tables_autogen.tex
%   u10_out/  (per-observable CSVs written by u10_final.m)
% main.tex uses extension-less \includegraphics, so PDFs are picked up
% automatically (no manuscript edit needed).
%
% Engines (frozen; orchestration only, no recomputation here):
%   master_run.m -> canonical_results.mat   (sweeps/elasticity/R^2; run first)
%   u10_final.m  -> u10_final_results.mat   (figures' number source)
%   make_paper_figs.m, export_paper_macros.m
% Note: u10_final.m and master_run.m call clear at the top, so they are run in
% the base workspace via evalin to preserve this function's locals.

    if nargin < 1 || isempty(force), force = false; end
    fprintf('================ make_all_outputs ================\n');

    % master_run must run first: u10_final.m reads canonical_results.mat for the
    % Aiyagari baseline (w, gap). Without it, u10_final falls back to hardcoded
    % values and the Huggett gap match would not reproduce the paper.
    if force || exist('canonical_results.mat','file') ~= 2
        fprintf('[1/4] running master_run.m ...\n');
        evalin('base', 'run(''master_run.m'')');
    else
        fprintf('[1/4] canonical_results.mat present -> reuse.\n');
    end

    if force || exist('u10_final_results.mat','file') ~= 2
        fprintf('[2/4] running u10_final.m ...\n');
        evalin('base', 'run(''u10_final.m'')');
    else
        fprintf('[2/4] u10_final_results.mat present -> reuse.\n');
    end

    fprintf('[3/4] make_paper_figs.m (vector PDF) ...\n');
    evalin('base', 'run(''make_paper_figs.m'')');

    fprintf('[4/4] export_paper_macros (numbers + tables) ...\n');
    export_paper_macros();

    fprintf('================ done ================\n');
end
