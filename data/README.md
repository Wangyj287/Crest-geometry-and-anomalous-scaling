# Numerical data

Time is in hours, height in metres and diffusivity in square metres per hour. Phase is measured in cycles. Figure 1(b) uses minutes relative to the missed crest. The Brownian cell uses one period as the unit of time and $\sigma\sqrt{P}$ as the unit of height, with $\sigma=\sqrt{2D}$.

## Parameters and observables

| Symbol or field | Definition |
| --- | --- |
| `D`, `lambda`, `A`, `b`, `y0` | OU diffusivity, relaxation rate, half-range of the forcing, minimum residual threshold and initial residual height |
| `P`, `Omega`, `phi` | Period, dimensionless frequency $2\pi/(\lambda P)$ and initial phase |
| `a`, `epsilon` | $A/(\sigma\sqrt{P})$ and $(2\pi^2 a)^{-1/3}$ for the two profiles studied |
| `G`, `rho`, `beta` | Static threshold derivative in h/m, continuous cell intercept and sampled Gaussian intercept |
| `Rp`, `Rw`, `H` | Crest-only and continuous restricted means and the observation horizon |
| `C` or `Ccell` | $G\sigma\sqrt{P}(\beta-\rho)$ in hours |
| `err*`, `proxy`, `eta*` | Empirical numerical uncertainty for the indicated quantity |

The profiles are $v(s)=1-\cos(2\pi s)$ and $q(s)=v(s)+0.1v(s)^2[2-v(s)]$. Both have a minimum of zero and the same local curvature. A comparison at fixed frequency uses the same crest times and the same peak threshold.

## Files

- [cell](cell) contains the Brownian moments, the Gaussian renewal slope, the prediction for the held-out amplitude and both sets of intercepts. `Ca` is $(\beta-\rho)/\epsilon$ and `kappaA` is $(C_a-m)/\epsilon$. The lower-case amplitude $a=512$ in Fig. 2 is distinct from the frequency ratio $\Omega=512$ in Fig. 3.
- [ou/frequency.csv](ou/frequency.csv) contains the sinusoidal series in Fig. 3. Each row gives the computed period and phase. [waveform](waveform) contains the modified profile and paired differences at 768 time intervals per period. `deltaW` is the modified delay minus the sinusoidal delay.
- [ou/window_curve.csv](ou/window_curve.csv) gives the conditional reconstruction $W=B_0+B_1$ and the direct estimate `directW` $=R_p-R_w$. The former is used for Fig. 4. $B_0$ counts time up to the next scheduled check or the deadline. $B_1$ counts subsequent waiting after a missed check. The sign brackets in the figure use `margin=10`.
- [ou/cohorts.csv](ou/cohorts.csv) splits a window extension into waiting attributable to earlier and later first hits. The plotted cell increment is subtracted. [ou/paired_windows.csv](ou/paired_windows.csv) uses $\gamma=G_{32}/G_{16}$ to cancel the common displacement.
- [ou/forecast inputs](ou/prediction.csv) and [holdout](ou/holdout.csv) cover one scenario at $D=0.030$, $\Omega=96$ and phase $1/4$. [static_shift.csv](ou/static_shift.csv) and [reflection.csv](ou/reflection.csv) record separate tests of the static-shift prediction and the reflected reward identity.
- [panels](panels) contains the plotted coordinates of Figs. 1–4. A new figure run also writes MATLAB tables and metadata to the output directory. For Fig. 1 the metadata include the random seed and interpolated crossing time. For Fig. D.1, [grid_forecast.csv](pde/grid_forecast.csv) gives both panels' data in hours. The three rows represent $R_w(16)$, $R_w(32)$ and $L_R=R_w(32)-\gamma R_w(16)$.

## Stored time series

[series.mat](series.mat) contains three structures with numeric fields. Use `s = load(fullfile('data','series.mat'))` in MATLAB.

| Structure | Contents |
| --- | --- |
| `s.ou(1:2)` | $D=0.025,0.040$ at $\Omega=64$, both starting at phase zero. The time and survival vectors are `t,S` and `tPeak,Sp`. Each row of `entrySurvival` gives the unnormalised surviving mass of a first-miss cohort at successive checks. |
| `s.wave(1:2)` | First-hit densities `fMod,fSine` on `t` at $\Omega=64,128$, together with paired restricted means and conditional-wait estimates. |
| `s.pde` | The refined finite-volume survival history and both horizon integrals, with the shared crest means, sensitivities, cell estimates and reference values. |

The last partial period is counted at its actual duration. Right-censored paths contribute the time observed. The displayed example path starts at 0.30 m, while the ensemble comparisons start at 0 m.

