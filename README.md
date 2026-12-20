# Crest geometry and anomalous scaling of first-detection delays under periodic monitoring

**Yajun Wang**

MATLAB code and numerical data for the comparison of continuous threshold monitoring with one instantaneous observation at each prescribed crest. The model combines a periodic signal with an Ornstein–Uhlenbeck (OU) process. All data are theoretical or simulated.

## Reproduce the paper

Open MATLAB in the directory containing [run_study.m](run_study.m) and run

```matlab
run_study
```

This command reconstructs Tables D.1 and D.2, checks the stored survival and first-hit records, and generates Figures 1–4 and D.1. Results go to `output/`. The reference data, figures and tables remain unchanged.

| Command | Calculation |
| --- | --- |
| `run_study('check')` | Recompute the two tables and the finite-window comparisons without graphics |
| `run_study('figures')` | Export 600 dpi PNG, vector PDF, editable MATLAB FIG and the plotted data |
| `run_study('solvers')` | Solve the Brownian cell, evaluate the moments and Airy series, and repeat the OU and moving-grid benchmarks |
| `run_study('bounds')` | Verify the rational bounds for truncating the moment series at 16,384 Airy zeros |

Tested with MATLAB R2026a Update 2 on 64-bit Windows. Only `bounds` requires Symbolic Math Toolbox. The OU benchmark allocates about 410 MB for its largest array. For interactive viewing, use `run_study('figures',true)`. No network connection or external data directory is required.

## Figures and tables

| Article | Numerical input | MATLAB implementation |
| --- | --- | --- |
| [Fig. 1](figures/fig1.png) — missed crossing | [OU path and selection rule](src/illustrative_path.m) | [plot_fig1](src/plot_fig1.m) |
| [Fig. 2](figures/fig2.png) — Brownian displacement | [Cell intercepts](data/cell/intercepts.csv), [moments](data/cell/moments.csv) | [plot_fig2](src/plot_fig2.m) |
| [Fig. 3](figures/fig3.png) — delay and exterior residual | [Frequency series](data/ou/frequency.csv), [matched waveforms](data/waveform/waveform.csv) | [plot_fig3](src/plot_fig3.m) |
| [Fig. 4](figures/fig4.png) — observation horizon | [Window curves](data/ou/window_curve.csv), [sign brackets](data/ou/zero_brackets.csv), [first-hit cohorts](data/ou/cohorts.csv) | [plot_fig4](src/plot_fig4.m) |
| [Fig. D.1](figures/figD1.png) — independent PDE comparison | [Predicted and computed grid values](data/pde/grid_forecast.csv) | [plot_figD1](src/plot_figD1.m) |
| [Table D.1](tables/tableD1.csv) — equal crest curvature | [Waveform differences](data/waveform/waveform.csv), [error budgets](data/waveform/waveform_budget.csv) | [make_tables](src/make_tables.m) |
| [Table D.2](tables/tableD2.csv) — second moments | [Series components](validation/moments/moments_components.csv) | [airy_series](src/solvers/airy_series.m), [make_tables](src/make_tables.m) |

The default run generates the illustrative path and reads the numerical solutions for the other panels. The [solver functions](src/solvers) recompute selected cases directly. The complete frequency and refinement series used in the plots are supplied as data. The commands above do not repeat every parameter sweep.

## Interpreting the comparison

For a horizon $H$, the detection delay is $W_H=R_p(H)-R_w(H)$, where $R_p$ and $R_w$ are the restricted mean waiting times under crest-only and continuous monitoring. The signed exterior residual is $E_H=W_H-C_{\mathrm{cell},H}$. A negative residual means the cell prediction exceeds the computed delay.

The [data dictionary](data/README.md) defines units, numerical fields and normalization. The [validation notes](validation/README.md) distinguish reproducibility checks from the error budgets on the physical observables. In particular, the independent PDE calculation supports a positive paired delay, while its 32 h residual interval includes zero.

