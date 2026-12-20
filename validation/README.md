# Numerical validation

The reference calculations used MATLAB R2026a Update 2. The [consistency checks](consistency.csv) cover the stored first-hit histories, time integrals, paired differences, error budgets and reported resolution flags. A zero mismatch flag means the calculation reproduces the reported decision. Some of those decisions are failures of the scientific precision test.

The [solver comparisons](solver_checks.csv) give discrepancies between new calculations and the numerical reference values on the same grids. These tolerances measure repeatability. Empirical discretization budgets are reported separately below. Graphics can vary slightly with the rendering environment. The numerical data for every plotted series accompany the figures.

## Finite-window estimates

[windows.csv](windows.csv) compares two evaluations of the delay using the same Volterra first-hit law. At $D=0.025$, $\Omega=64$ and initial phase zero, both observation windows use one 32 h history with 1,024 time intervals per period.

| Residual in hours | 16 h | 32 h |
| --- | ---: | ---: |
| Conditional waiting, Fig. 4 | −0.07360316 | +0.02901989 |
| Direct difference of restricted means, Appendix D.3 | −0.07361931 | +0.02898404 |

The column `closure` gives the reconstructed delay minus the direct delay. The difference between the two paired estimates is about 0.00000441 h, within the paired reconstruction budget of 0.00003089 h. The separate [static-shift calculation](../data/ou/static_shift.csv) gives the opposite sign for the 32 h residual. The table of [paired waveform budgets](../data/waveform/waveform_budget.csv) uses 768 time intervals per period for the comparison in Table D.1.

## Moving-boundary PDE

[Analytic controls](pde/analytic_control_summary.csv), [grid levels](pde/analytic_order_levels.csv) and [increment ratios](pde/analytic_order_ratios.csv) describe the tests against translating Brownian boundaries in transformed coordinates. The coarse grid exceeded the independent flux tolerance of 0.001. Both [grid diagnostics](pde/grid_diagnostics.csv) and [refined-grid checks](pde/refined_grid.csv) are included.

The [forecast parameters](pde/forecast_parameters.json) specify the predicted raw grid values and interval widths. The [computed results](../data/pde/grid_forecast.csv) fall within these intervals. The absolute accuracy test uses the full [combined budgets](pde/method_budgets.csv), with no reduction for extrapolation.

| Quantity | Combined budget (h) | Common target (h) | Resolved at target |
| --- | ---: | ---: | --- |
| Moving mean, 16 h | 0.018957 | 0.0029020 | No |
| Moving mean, 32 h | 0.044942 | 0.0029020 | No |
| Paired moving mean | 0.008047 | 0.0029020 | No |

The [residual intervals](pde/residuals.csv) support a negative residual at 16 h, with uncertainty greater than 10% of its magnitude. The 32 h interval includes zero. The paired delay is $0.174476\pm0.008045$ h. Its uncertainty differs from the combined budget for the paired moving mean because the two comparisons share different inputs. These are empirical error estimates, not statistical confidence intervals.

## Brownian moments

The [series components](moments/moments_components.csv) use the drift $-t^2/2$. The [density calculation](moments/moments_density.csv) and [moment summary](moments/moments_summary.csv) give independent numerical comparisons. The first eight terms were also evaluated at [higher precision](moments/moments_precision.csv). The coefficients of the delay law use the drift $-t^2$.

The [rational bounds](moment_tail_certificate.csv) apply to the exact series beyond 16,384 Airy zeros. They exclude floating-point and quadrature errors. The [truncation study](moments/moments_truncation.csv) tabulates the contributions at the individual cutoffs.

