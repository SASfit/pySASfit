(statistics_v)=
# Statistics of size distributions (`_v`)

Every SASfit plugin function exports three C functions: the function itself, `_f` and `_v`. For form factors
`_v(x, param, dist)` returns a volume. For **size distributions** the third argument `dist` selects a statistic of
the distribution (`enum sasfit_dist` in `sasfit_common.h`). pySASstudio calls it as
`SASfitFunction.volume(u, dist=...)`, the Python ports as `spec.volume(u, p, dist)`.

| dist | name | argument u | result |
|---:|---|---|---|
| 0 | `DISTRIBUTION_TYPE` | – | 1 (`DISTRIBUTION_QUANTILE`) if the distribution is defined by its quantile function, 3 (`DISTRIBUTION_PROBABILITY`) if by its density |
| 1 | `DISTRIBUTION_QUANTILE` | y ∈ (0, 1) | quantile Q(y) (inverse of the CDF) |
| 2 | `DISTRIBUTION_QUANTILE_DENS` | y | quantile density q(y) = dQ/dy = 1/p(Q(y)) |
| 3 | `DISTRIBUTION_PROBABILITY` | x | N p(x) |
| 4 | `DISTRIBUTION_CUMULATIVE` | x | N F(x) |
| 5 | `DISTRIBUTION_MODE` | – | position of the maximum of p (an end point where p diverges there) |
| 6 | `DISTRIBUTION_MEAN` | – | E[X]; NaN (C) or inf (Python) where it does not exist |
| 7 | `DISTRIBUTION_VARIANCE` | – | Var[X]; inf where it does not exist |
| 8 | `DISTRIBUTION_MEDIAN` | – | Q(1/2) |
| 9 | `DISTRIBUTION_SKEWNESS` | – | Bowley (quartile) skewness (Q(¾) + Q(¼) − 2 Q(½)) / (Q(¾) − Q(¼)) |
| 10 | `DISTRIBUTION_EXCESS_KURTOSIS` | – | Moors (octile) kurtosis (Q(⅞) − Q(⅝) + Q(⅜) − Q(⅛)) / (Q(¾) − Q(¼)); 1.2331 for a normal distribution (the name is historical: it is not an excess value) |

## Conventions

* p is the **normalised shape** (∫ p dx = 1). The amplitude N (p[0]) multiplies only PROBABILITY and CUMULATIVE;
  the quantile and all other statistics do not depend on N.
* The statistics are those of the **unclipped** shape: the cut to [l, u] or [bl, bu] that some plugins apply to
  the intensity, and weightings such as x^α (std_beta, metalog), are not part of them.
* Exceptions where N is not p[0]:
  * `sd_lognorm_fp`: N follows from the volume fraction fp and the particle shape (18 cases);
  * `sd_bilognorm`: N = N₁ + N₂, the statistics are those of the normalised mixture;
  * `sd_akima8`, `sd_cspline8`, `sd_steffen8`: PROBABILITY is the spline itself, CUMULATIVE its integral from
    x_min, N the integral over [x_min, x_max];
  * `sd_skew_normal`, `sd_exponentially_modified_gaussian`: normalised on x ≥ 0 like the intensity, so the
    statistics are those of the distribution truncated at 0.
* Moments that do not exist (power-law tails) are reported as such: `sd_g_c_pdf*` (Cauchy based) have no mean,
  `sd_g_l_pdf` has E[X^k] only for k < 1/δ, `sd_wgb2` for k < a q − k, `sd_gb` with a < 0 for k < |a| p,
  `sd_g_c_e__` for k < min(α, 1/β).

## How the values are computed

Since 2026-12-12 all 43 plugin size distributions return every selector, in C and in the Python ports, with the
same algorithms. The C side uses the header-only helper `sasfit_sd_stats.h` (in `sasfit_common/include`, GSL only,
no change of the common library):

* exact density, CDF and quantile where they exist; distributions of the form X = T(W) with W normal, logistic,
  Cauchy, Beta or BetaPrime (Johnson, generalised Johnson, generalised beta, log-normal) use the exact transforms;
* otherwise the missing one of F and Q by root finding (Brent), p = 1/q(F(x)) and q = 1/p(Q(y));
* mean and variance in closed form where known (beta, log-normal, Johnson S_N/S_U/S_L, generalised Johnson with
  normal or logistic W, the weighted GB1/GB2, the log-normal mixture, the power-law series), otherwise by
  quadrature of Q(y)^k over (0, 1) (tails on infinite sides by quadrature of x^k p(x)); quantile-defined
  distributions (metalog, GUWELOP, t_r_y) by quadrature of Q over (0, ½), (½, 1) as in the ports;
* the mode: for density-defined distributions the maximum of p over 277 quantiles, refined by Brent's minimiser;
  for quantile-defined ones Q at the minimum of q on the logit scale; closed forms for the beta and log-normal
  distributions and the power-law series;
* median, Bowley skewness and Moors kurtosis from the quantile function.

C and Python agree to ~1e-9 relative for the exact selectors, to ~1e-7 for the mode (the maximum of a flat
function), to ~1e-5 for the moments of heavy-tailed distributions close to the order where the moment ceases to
exist, and for the skew normal to the accuracy of its Owen T function (~1e-7) –
`tests/studio/test_sd_statistics_c.py`.

## Changes of the C code (2026-12-12)

| functions | before |
|---|---|
| `sd_std_lognorm`, `sd_shifted_lognorm`, the four `sd_johnson_*`, six `sd_g_{n,l,c}_pdf{,_s}` | returned Q(y)/N for every `dist` (the quantile only for N = 1; for `sd_johnson_sn`, `_su`, `_sb` and `sd_g_n_pdf_s` the formula did not match the density even for N = 1) |
| `sd_lognorm_fp`, `sd_bilognorm`, `sd_wgb1`, `sd_wgb2`, `sd_gb`, `sd_skew_normal`, `sd_exponentially_modified_gaussian`, `sd_fractal_series1/2/3`, `sd_akima8`, `sd_cspline8`, `sd_steffen8`, `sd_g_{n,l,c}_pdf_b`, `sd_n_u_gl__`, `sd_u_e_gl__` | returned 0 (templates) |
| `sd_metalog_*`, `sd_p_guwelop`, `sd_fgld_`, `sd_egu_w_l`, `sd_w_l_e_`, `sd_n_l_c_`, `sd_g_c_e__`, `sd_ll_l_gl__`, `sd_p_w_gl__`, `sd_e_l_ll_` | had no mode, mean and variance (`sd_fgld_`: no mode; `sd_n_l_c_`: no quantile density; `sd_metalog_log_clipped`, `sd_metalog_logit`: no TYPE); the existing selectors are unchanged |
| `sd_std_beta` | PROBABILITY and CUMULATIVE without N (now N p, N F like the others) |

Callers inside SASfit are not affected: the form factors that integrate over a distribution (t_r_y, GUWELOP) call
the QUANTILE and CUMULATIVE selectors, which are unchanged for those plugins.
