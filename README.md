# Replication package

**Approximate Aggregation as an Alignment Property: Emergent Poles without a Spectral Gap**
Junya Inose (Faculty of Economics, Toyo University)

This package regenerates every figure, number, and table reported in the paper.
All paper numbers come from the three engine files. The delivery layer draws and
formats only; it recomputes nothing.

## Requirements

MATLAB R2020a or later (tested on R2025b). No toolboxes are required: the
Gramians use `sylvester` and the invariant-subspace reduction uses `ordschur`,
both of which are in base MATLAB.

## Quick start

Put every file in one folder, make it the current folder in MATLAB, and run:

```matlab
>> make_all_outputs        % compute only the missing .mat files, then figures + numbers
>> make_all_outputs(true)  % ignore existing .mat and recompute all engines (several minutes)
```

That single command produces everything in the main text. Running `master_run`
or `u10_final` separately is not necessary.

## Outputs

Figures, as vector PDF:

| File | Paper |
|---|---|
| `u10_fig_spectrum.pdf` | Figure 1, spectrum of the reduced generator |
| `u10_fig_fidelity.pdf` | Figure 2, fidelity spectrum |
| `u10_fig_transfer.pdf` | Figure 3, transfer function and single-pole fit |
| `u10_fig1_closure.pdf` | Figure 4, closure error by observable |
| `u10_fig4_alignment_single.pdf` | Figure 5, alignment predicts closure |
| `u10_fig2_hankel.pdf` | Figure 6, Hankel singular value decay |

Numbers and LaTeX fragments:

- `canonical_eig_grid.csv` — eigenmode-rejection and branch diagnostics across grids
- `paper_macros_autogen.tex` — the `\val` macros used in the manuscript
- `paper_tables_autogen.tex` — LaTeX floats for `tab:grid` and `tab:calibrobust`
- `u10_out/` — per-observable CSVs from `u10_final.m` (`u10_obs_sweep.csv`,
  `u10_hankel.csv`, `u10_persistence.csv`, and others)

Console output is not written to a file. Use `diary('run_log.txt')` before
`make_all_outputs` to keep a full log.

The manuscript uses extension-less `\includegraphics`, so the PDFs are picked up
without editing the LaTeX source.

## Files

### Engines: the sole source of every number

| File | Role |
|---|---|
| `run_point.m` | Canonical two-state Aiyagari engine. Solves the stationary equilibrium, builds the saddle-path reduction `(L, B)`, and evaluates the transfer function, the single-pole fit, and the population `R^2`. The `do_eig` option (default off) adds the eigenmode-rejection diagnostics. |
| `run_point_hugg.m` | Huggett counterpart. Same reduction and transfer-function machinery; the price is set by bond market clearing instead of the marginal product. Produces the control economy of Section 6.2, in which mean capital goes dark. |
| `master_run.m` | Sweeps A, B, and C, the elasticity regression, and the grid robustness. Writes `canonical_results.mat` and `canonical_eig_grid.csv`. |
| `u10_final.m` | Multi-observable driver for both economies. Bisects the bond supply so that the Huggett gap matches the Aiyagari baseline, then sweeps the aggregation observable. Reports the alignment diagnostics under both the unweighted controllability Gramian and the shock-weighted excitation covariance. Writes `u10_final_results.mat`. |

### Delivery layer: no recomputation

| File | Role |
|---|---|
| `make_all_outputs.m` | Single entry point. Orchestrates the engines, then the figures and macros. |
| `make_paper_figs.m` | Renders the six figures as vector PDF from the saved `.mat` files. |
| `export_paper_macros.m` | Writes `paper_macros_autogen.tex` and `paper_tables_autogen.tex`. Reads `canonical_results.mat` for the sweep numbers and `u10_final_results.mat`, when present, for the observable-sweep macros. |

### Verification scripts

These are not needed to reproduce the main text. Each supports one appendix.

| File | Supports |
|---|---|
| `verify_ma.m` | Appendix E, robustness of the definition of the near-constraint mass |
| `verify_d.m` | Appendix G, two-factor decomposition of the general equilibrium feedback |
| `verify_eig.m` | Section 4.2, eigenmode rejection at the baseline |
| `verify_eig_grid.m` | Section 4.2, the same diagnostics across grid resolutions |

### Income-process extension

Section 6.1 (Table 6) extends income to three states. These scripts produce the
64 points of that table.

`run_point_N.m` (N-state engine), `u3_sweep.m`, `u4_grid.m`, `u5_abc.m`,
`u5b_abc.m`, `u6_boundary.m`.

Run them in the order `u3` → `u4` → `u5` → `u5b` → `u6`; `u6_boundary.m` reads
`u5b_results.mat`, and the others read `canonical_results.mat`.

## Where each table comes from

| Table | Source |
|---|---|
| Table 1 (calibration) | static, in the manuscript |
| Table 2 (grid robustness) | `export_paper_macros.m` |
| Table 3 (closure across the calibration region) | `export_paper_macros.m` |
| Table 4 (observable sweep) | `u10_final.m` |
| Table 5 (closure by frequency band, both economies) | `u10_final.m` |
| Table 6 (income-process extension) | the `u3`–`u6` series |
| Table A.1 (notation) | static, in the manuscript |
| Appendix E table (`m_a` robustness) | `verify_ma.m` |

## Notes on reproduction

Run `master_run.m` before `u10_final.m`. The Huggett economy is matched to the
Aiyagari baseline on the gap `rho - r*`, and `u10_final.m` reads that baseline
from `canonical_results.mat`. `make_all_outputs.m` enforces this order. If
`u10_final.m` is run on its own in an empty folder, it falls back to hardcoded
values and the gap match will not reproduce the paper.

The intermediate files `canonical_results.mat` and `u10_final_results.mat` are
not distributed. They are regenerated on the first run, which takes a few
minutes.

Small differences in the last digit across machines come from the grid and from
the equilibrium bisection tolerance. The manuscript states the grid robustness
of every headline number.
