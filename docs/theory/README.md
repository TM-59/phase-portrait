# Theory handbook

Why the program is correct, from the repository alone: every theorem the code relies on, each stated in Markdown **with a figure**, its assumptions, a proof outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: functions are $2\pi$-periodic and the Fourier series is $f(x) \sim a_0/2 + \sum_{k \ge 1} (a_k \cos kx + b_k \sin kx)$ with $a_k = \frac{1}{\pi}\int_{-\pi}^{\pi} f(x) \cos kx \, \mathrm{d}x$ and $b_k = \frac{1}{\pi}\int_{-\pi}^{\pi} f(x) \sin kx \, \mathrm{d}x$.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Fourier series and the Gibbs phenomenon](01-fourier-gibbs.md) — the coefficients of the square wave, Parseval's identity and the mean-square error, the Gibbs overshoot
2. [Picard iteration and the existence of solutions](02-picard.md) — convergence like a factorial, the guaranteed interval, two limits without a Lipschitz condition
3. [Linear stability of fixed points](03-linear-stability.md) — the six types in the trace–determinant plane, the linear part of a nonlinear system, the undecided centre
4. [The Lorenz system and its largest Lyapunov exponent](04-lorenz.md) — shrinking volumes, the three exponents, the separation of neighbouring orbits
5. [The logistic map and the Feigenbaum constant](05-period-doubling.md) — cycles of period $2^n$, the universal ratio of the intervals, the Lyapunov exponent of a map
6. [The Mandelbrot set and its area](06-mandelbrot.md) — escape and the number π, the cardioid and the disc, the area by counting with a stated error

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 coefficients of the square wave"] --> S02["S02 Parseval and the mean-square error 4/(pi n)"]
    S01 --> S03["S03 Gibbs overshoot Si(pi)/pi - 1/2 of the jump"]
    S04["S04 Picard iterates: error at most K (L t)^n / n!"] --> S05["S05 a local Lipschitz constant gives an interval b/M"]
    S04 --> S06["S06 without a Lipschitz constant the start decides the limit"]
    S07["S07 trace and determinant give the type of the origin"] --> S08["S08 the Jacobian decides when no eigenvalue is on the imaginary axis"]
    S07 --> S09["S09 a centre of the linear part decides nothing"]
    S08 --> S10["S10 Lorenz: volumes shrink, the fixed points are unstable for rho > 470/19"]
    S10 --> S11["S11 Lyapunov exponents 0.906, 0, -14.572 with the sum -41/3"]
    S11 --> S12["S12 neighbours separate at the rate of the largest exponent"]
    S13["S13 a cycle doubles its period when its multiplier passes -1"] --> S14["S14 the intervals shrink by 4.669..., for every quadratic maximum"]
    S13 --> S15["S15 Lyapunov exponent: ln 2 at r = 4, negative on stable cycles"]
    S11 -.-> S15
    S16["S16 |z| > 2 never comes back; the escape time counts pi"] --> S18["S18 the area by counting, 1.5066, with a stated error"]
    S13 -.-> S17["S17 the cardioid 3 pi / 8 and the disc pi / 16"]
    S17 --> S18
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | The square wave $f = \operatorname{sign}$ on $(-\pi, \pi)$ has $a_k = 0$ and $b_k = 4/(\pi k)$ for odd $k$, $b_k = 0$ for even $k$ | [1](01-fourier-gibbs.md) | `figures/coefficients.svg` | `src/fourier.c#square_wave`, `src/fourier.c#fourier_coefficient` | `tests/test_fourier.c#test_square_wave_coefficients` |
| S02 | Parseval: $\frac{1}{\pi}\int_{-\pi}^{\pi} f^2 = \sum b_k^2$, so the partial sum $S_n$ with $n$ odd harmonics has $\int_{-\pi}^{\pi} (f - S_n)^2 = 2\pi - \pi\sum_{j \le n} b_{2j-1}^2 = \frac{4}{\pi n}\big(1 + O(n^{-2})\big)$ | [1](01-fourier-gibbs.md) | `figures/partial-sums.svg`, `figures/mean-square.svg` | `src/fourier.c#square_partial_sum`, `src/fourier.c#mean_square_error` | `tests/test_fourier.c#test_parseval_mean_square_error` |
| S03 | Gibbs: the largest value of $S_n$ on $(0, \pi)$ is at $x = \pi/(2n)$ and overshoots the jump of 2 by $\mathrm{Si}(\pi)/\pi - 1/2 = 0.0894899$ of the jump in the limit, with an excess of $1/(24 n^2) + O(n^{-4})$; at $x = \pi/2$ the partial sums converge to $f$ | [1](01-fourier-gibbs.md) | `figures/gibbs-zoom.svg`, `figures/gibbs.svg` | `src/fourier.c#gibbs_peak`, `src/fourier.c#gibbs_limit`, `src/fourier.c#square_partial_sum` | `tests/test_fourier.c#test_gibbs_overshoot_limit`, `tests/test_fourier.c#test_gibbs_excess_falls_as_n_squared`, `tests/test_fourier.c#test_pointwise_convergence_away_from_the_jump` |
| S04 | For $f$ with Lipschitz constant $L$ in $y$ the iterates $\varphi_{n+1}(t) = y_0 + \int_0^t f(s, \varphi_n(s))\,\mathrm{d}s$ converge to the only solution with error at most $K(Lt)^n/n!$; for $y' = y$ they are the Taylor polynomials of $e^t$ | [2](02-picard.md) | `figures/picard-iterates.svg`, `figures/picard-error.svg` | `src/picard.c#picard_nodes`, `src/picard.c#picard_step`, `src/picard.c#picard_bound` | `tests/test_picard.c#test_picard_integration`, `tests/test_picard.c#test_iterates_are_taylor_polynomials`, `tests/test_picard.c#test_error_stays_below_the_factorial_bound` |
| S05 | With $\lvert f \rvert \le M$ and the constant $L$ on $\lvert y - y_0 \rvert \le b$ only, the same holds on $[0, b/M]$; for $y' = y^2$, $y(0) = 1$ this is $[0, 1/4]$ | [2](02-picard.md) | `figures/picard-square.svg` | `src/picard.c#picard_step` | `tests/test_picard.c#test_nonlinear_equation_on_the_guaranteed_interval` |
| S06 | $y' = 2\sqrt{\lvert y \rvert}$, $y(0) = 0$ has no Lipschitz constant and several solutions; the iterates from 0 stay at 0, those from $t$ converge to $t^2$ | [2](02-picard.md) | `figures/picard-root.svg` | `src/picard.c#picard_step` | `tests/test_picard.c#test_without_lipschitz_the_start_decides` |
| S07 | The eigenvalues $\frac{\tau}{2} \pm \sqrt{\frac{\tau^2}{4} - \Delta}$ of $A$ make the origin of $x' = Ax$ a saddle, a node, a spiral or a centre | [3](03-linear-stability.md) | `figures/trace-determinant.svg` | `src/stability.c#eigen2`, `src/stability.c#classify_linear`, `src/stability.c#linear_field`, `src/stability.c#plane_step`, `src/stability.c#watch_fixed_point` | `tests/test_stability.c#test_orbits_match_the_type_of_every_eigenvalue_case`, `tests/test_stability.c#test_zero_eigenvalue_is_undecided`, `tests/test_stability.c#test_linear_orbits_are_exponentials` |
| S08 | When no eigenvalue of the Jacobian has real part 0, the orbits near a fixed point behave like those of the linear part, at the rates of its eigenvalues | [3](03-linear-stability.md) | `figures/pendulum.svg` | `src/stability.c#jacobian2`, `src/stability.c#watch_fixed_point` | `tests/test_stability.c#test_nonlinear_fixed_points_have_the_type_of_the_jacobian`, `tests/test_stability.c#test_rates_near_a_fixed_point_are_the_eigenvalues` |
| S09 | $x' = -y + axr^2$, $y' = x + ayr^2$ has a centre as linear part for every $a$, but $r(t) = r_0/\sqrt{1 - 2ar_0^2t}$ | [3](03-linear-stability.md) | `figures/centre.svg` | `src/stability.c#classify_linear`, `src/stability.c#watch_fixed_point` | `tests/test_stability.c#test_a_centre_does_not_decide` |
| S10 | The Lorenz flow shrinks volumes at the constant rate $\sigma + 1 + \beta$; its fixed points $C_\pm$ lose stability at $\rho_H = \sigma(\sigma + \beta + 3)/(\sigma - \beta - 1) = 470/19$ | [4](04-lorenz.md) | `figures/lorenz-attractor.svg` | `src/lorenz.c#lorenz_step`, `src/lorenz.c#lorenz_critical_rho` | `tests/test_lorenz.c#test_volume_shrinks_at_the_constant_rate`, `tests/test_lorenz.c#test_fixed_points_lose_stability_at_the_critical_rho` |
| S11 | For $\sigma = 10$, $\rho = 28$, $\beta = 8/3$ the Lyapunov exponents are $0.90566$, $0$ and $-14.57233$, with the sum $-(\sigma + 1 + \beta)$ | [4](04-lorenz.md) | `figures/lorenz-exponent.svg` | `src/lorenz.c#lorenz_exponents` | `tests/test_lorenz.c#test_largest_exponent`, `tests/test_lorenz.c#test_exponent_is_negative_without_chaos` |
| S12 | Neighbouring orbits need the mean time $\ln(d_2/d_1)/\lambda_1$ to separate from $d_1$ to $d_2$ | [4](04-lorenz.md) | `figures/lorenz-separation.svg` | `src/lorenz.c#lorenz_separation_time` | `tests/test_lorenz.c#test_neighbours_separate_at_the_largest_exponent` |
| S13 | A cycle whose multiplier passes $-1$ gives way to one of twice the period; for $rx(1 - x)$ this happens at $r_1 = 3$, $r_2 = 1 + \sqrt 6$, $r_3 = 3.54409\ldots$ | [5](05-period-doubling.md) | `figures/logistic-attractor.svg` | `src/doubling.c#logistic_map`, `src/doubling.c#sine_map`, `src/doubling.c#cycle_solve`, `src/doubling.c#period_doubling`, `src/doubling.c#attractor_period` | `tests/test_doubling.c#test_first_bifurcations_are_known_exactly`, `tests/test_doubling.c#test_attractor_has_the_period_between_the_bifurcations` |
| S14 | $(r_n - r_{n-1})/(r_{n+1} - r_n) \to \delta = 4.669201\ldots$ for every family with a quadratic maximum | [5](05-period-doubling.md) | `figures/feigenbaum.svg` | `src/doubling.c#period_doubling` | `tests/test_doubling.c#test_ratios_tend_to_feigenbaums_constant`, `tests/test_doubling.c#test_bifurcations_accumulate` |
| S15 | The Lyapunov exponent of the logistic map is $\ln 2$ at $r = 4$ and $\frac1p\ln\lvert m \rvert$ on a stable cycle | [5](05-period-doubling.md) | `figures/logistic-lyapunov.svg` | `src/doubling.c#map_lyapunov` | `tests/test_doubling.c#test_lyapunov_exponent` |
| S16 | $c \in M$ exactly when $\lvert z_n \rvert \le 2$ for all $n$; at $-\frac34 + i\varepsilon$ and $\frac14 + \varepsilon$ the orbit leaves after about $\pi/\varepsilon$ and $\pi/\sqrt\varepsilon$ steps | [6](06-mandelbrot.md) | `figures/mandelbrot.svg` | `src/mandelbrot.c#mandelbrot_escape` | `tests/test_mandelbrot.c#test_known_orbits`, `tests/test_mandelbrot.c#test_steps_at_the_cusps_count_pi` |
| S17 | The parts of $M$ with an attracting fixed point and an attracting cycle of period 2 are the inside of a cardioid of area $\frac{3\pi}{8}$ and a disc of area $\frac{\pi}{16}$ | [6](06-mandelbrot.md) | `figures/mandelbrot-bulbs.svg` | `src/mandelbrot.c#mandelbrot_bulb` | `tests/test_mandelbrot.c#test_bulbs_are_where_the_cycles_attract`, `tests/test_mandelbrot.c#test_area_of_the_cardioid` |
| S18 | Counting on randomly moved grids gives the area of $M$, $1.50659\ldots$, within three standard errors plus the area that is late to leave; $\pi(1 - \sum m b_m^2)$ bounds it from above | [6](06-mandelbrot.md) | `figures/mandelbrot-area.svg` | `src/mandelbrot.c#mandelbrot_area`, `src/mandelbrot.c#mandelbrot_laurent`, `src/mandelbrot.c#mandelbrot_area_bound` | `tests/test_mandelbrot.c#test_area_converges_within_the_stated_error`, `tests/test_mandelbrot.c#test_area_theorem_bounds` |

## Checks and tolerances

The square wave is $f(x) = -1$ on $(-\pi, 0)$, $f(x) = 1$ on $(0, \pi)$ and $f = 0$ at the jumps; its jump at $0$ is 2. $S_n(x) = \frac{4}{\pi}\sum_{j=1}^{n} \frac{\sin (2j-1)x}{2j-1}$ is the partial sum with $n$ odd harmonics (degree $2n - 1$). Integrals over $(-\pi, \pi)$ use the composite three-point Gauss–Legendre rule on 20 000 equal cells whose edges contain the jumps.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_square_wave_coefficients` | $b_k$ for $k = 1, 3, \dots, 15$ against $4/(\pi k)$; $b_k$ for even $k \le 16$ and $a_k$ for $k \le 16$ against 0 | $1 \times 10^{-9}$ (relative); $1 \times 10^{-12}$ (absolute) |
| `test_parseval_mean_square_error` | $\int (f - S_n)^2$ by quadrature against $2\pi - \pi \sum_{j \le n} 16/(\pi^2 (2j-1)^2)$ for $n = 1, 4, 16, 64$; $n \int (f - S_n)^2$ at $n = 64$ against $4/\pi$ | $1 \times 10^{-8}$ (relative); $1 \times 10^{-4}$ (relative) |
| `test_gibbs_overshoot_limit` | $(\max S_n - 1)/2$ for $n = 1000$ against $\mathrm{Si}(\pi)/\pi - 1/2$, with $\mathrm{Si}(\pi)$ by Simpson's rule in the test; that limit against 0.0895; the place of the maximum against $\pi/(2n)$; the overshoot at $n = 100$ and $n = 10\,000$ | 0.1 % (relative); 0.1 %; $1 \times 10^{-6}$ (relative); 0.1 % |
| `test_gibbs_excess_falls_as_n_squared` | observed order $\log_{10}(e_{100}/e_{1000})$ of the excess $e_n$ of the overshoot over its limit; $e_n \cdot 24 n^2$ at $n = 100$ | within 2 % of 2; within 1 % of 1 |
| `test_pointwise_convergence_away_from_the_jump` | $\lvert S_n(\pi/2) - 1 \rvert$ for $n = 10, 100, 1000$ against the alternating-series bound $\frac{4}{\pi (2n+1)}$; $\max S_n - 1$ for the same $n$ stays above 0.17 | $\le$ bound; $\ge 0.17$ |
| `test_picard_integration` | the integrals of $(t/2)^k$, $k \le 32$, on $[0, 2]$ against $2(t/2)^{k+1}/(k+1)$ at the 33 nodes | $1 \times 10^{-13}$ |
| `test_iterates_are_taylor_polynomials` | 20 iterates of $y' = y$ on $[0, 1]$ against $\sum_{k \le n} t^k/k!$ | $1 \times 10^{-13}$ |
| `test_error_stays_below_the_factorial_bound` | the error of the iterates $n \le 20$ against $(e^T - 1)\,t^n/n!$ on $[0, 1]$ and $[0, 2]$ and against $t^n/n!$ on $[0, 1]$; the 20th iterate against $e^t$ | $\le$ bound $+\,1 \times 10^{-13}$; $1 \times 10^{-12}$ |
| `test_nonlinear_equation_on_the_guaranteed_interval` | the error of the iterates $n \le 20$ of $y' = y^2$ against $(4t)^n/n!$ on $[0, 1/4]$; $\lvert \varphi_n - 1 \rvert$; the 20th iterate against $1/(1-t)$ | $\le$ bound $+\,1 \times 10^{-13}$; $\le 1$; $1 \times 10^{-12}$ |
| `test_without_lipschitz_the_start_decides` | 40 iterates of $y' = 2\sqrt{\lvert y \rvert}$ from 0 against 0 and from $t$ against $c_n t^{p_n}$; the last against $t^2$ | exact; $1 \times 10^{-3}$ |
| `test_orbits_match_the_type_of_every_eigenvalue_case` | the type from the eigenvalues and the type from 16 orbits for 84 matrices with 42 pairs of trace and determinant; the characteristic equation | exact, 84 of 84; $1 \times 10^{-14}$ |
| `test_zero_eigenvalue_is_undecided` | $\operatorname{diag}(-1, 0)$ gets no type | exact |
| `test_linear_orbits_are_exponentials` | integrated orbits of a node, a spiral and a double eigenvalue at $t = 2$ against the closed forms | $1 \times 10^{-9}$ |
| `test_nonlinear_fixed_points_have_the_type_of_the_jacobian` | Jacobians of the pendulum and van der Pol's oscillator at four fixed points; the types from them and from the orbits | $1 \times 10^{-9}$; exact |
| `test_rates_near_a_fixed_point_are_the_eigenvalues` | frequency and decay of a small swing of the pendulum against $\sqrt{1 - c^2/4}$ and $-c/2$; the rates along the eigenvectors at the top against $-c/2 \pm \sqrt{1 + c^2/4}$ | $1 \times 10^{-5}$; $1 \times 10^{-6}$ (relative) |
| `test_a_centre_does_not_decide` | for $a = -1, 0, 1$ the linear part against a centre, the orbits against stable spiral, centre, unstable spiral, and $r(40)$ against the formula | exact; $1 \times 10^{-8}$ (relative) |
| `test_volume_shrinks_at_the_constant_rate` | the logarithm of the determinant of three tangent vectors at time 1 against $-41/3$ | $1 \times 10^{-4}$ (relative) |
| `test_fixed_points_lose_stability_at_the_critical_rho` | $\rho_H$ against $470/19$ and the Routh–Hurwitz equality; the step at $C_+$; the distance from $C_+$ over 90 time units for $\rho = 24$ and $\rho = 25.5$ | $1 \times 10^{-14}$ (relative); $1 \times 10^{-13}$; falls and grows by a factor $\ge 2$ |
| `test_largest_exponent` | three starts, $T = 10^4$: $\lambda_1$ against 0.906, $\lambda_2$ against 0, $\lambda_3$ against $-14.57233$, the sum against $-41/3$; the mean $\lambda_1$ against 0.90566 | 2 %; 0.01; 0.2 %; $1 \times 10^{-4}$ (relative); 1 % |
| `test_exponent_is_negative_without_chaos` | for $\rho = 10$ the first and last exponent against the real parts of the eigenvalues at $C_\pm$ | $5 \times 10^{-3}$ (relative) |
| `test_neighbours_separate_at_the_largest_exponent` | $\ln 10^5$ over the mean time from $10^{-8}$ to $10^{-3}$ for 190 pairs of orbits against 0.90566 | 10 % |
| `test_first_bifurcations_are_known_exactly` | $r_1, r_2, r_3$ of the logistic map against 3, $1 + \sqrt 6$ and OEIS A086181; a fixed point with multiplier $-0.9$; the superstable cycle of period 2 against $1 + \sqrt 5$ | $1 \times 10^{-12}$ (relative) |
| `test_attractor_has_the_period_between_the_bifurcations` | the period of the attractor in the middle of six intervals against $2^n$; period 3 at $r = 3.83$; none near $r = 4$ | exact |
| `test_ratios_tend_to_feigenbaums_constant` | $\delta_n$ against 4.669 for the logistic map ($n \ge 3$) and the sine map ($n \ge 4$); $\delta_{10}$ against OEIS A006890 | 0.5 %; $1 \times 10^{-6}$ (relative) |
| `test_bifurcations_accumulate` | $r_{11}$ plus the rest of the geometric series against OEIS A098587 | $1 \times 10^{-10}$ (relative) |
| `test_lyapunov_exponent` | $\lambda$ at $r = 4$ against $\ln 2$, at $r = 3.2$ and $r = 2.5$ against the multipliers, its sign at $r = 3.83$ and $r = 3.9$ | $1 \times 10^{-3}$; $1 \times 10^{-9}$ (relative); exact |
| `test_known_orbits` | five points of $M$ and three outside with known orbits | exact |
| `test_steps_at_the_cusps_count_pi` | steps times $\varepsilon$ at $-\frac34 + i\varepsilon$ and times $\sqrt\varepsilon$ at $\frac14 + \varepsilon$ against $\pi$, $\varepsilon = 10^{-2}, \dots, 10^{-6}$ | $3\varepsilon$; $3\sqrt\varepsilon$ |
| `test_bulbs_are_where_the_cycles_attract` | the inequalities against the multipliers on 160 000 points; escape within 2000 steps; the numbers of points against $\frac{3\pi}{8}$ and $\frac{\pi}{16}$ | exact; none; 1 %, 2 % |
| `test_area_of_the_cardioid` | the integral along the curve against $\frac{3\pi}{8}$; points 0.1 % off the curve | $1 \times 10^{-13}$ (relative); exact |
| `test_area_converges_within_the_stated_error` | the area for $n = 64, \dots, 1024$ with $32n$ steps against 1.5065918849; the stated error at $n = 1024$ against $10^{-3}$ and against that at $n = 64$; the estimate at $n = 1024$ against 1.5066 | stated error; $\le 10^{-3}$, $\le \frac18$; $5 \times 10^{-4}$ |
| `test_area_theorem_bounds` | $b_0, \dots, b_7$ against OEIS A054670 and A054671; the bounds for 8 to 2048 coefficients fall and stay above 1.68288 | $1 \times 10^{-15}$; strict |
| `test_worse_keeps_nan` | the helper `worse` that folds the largest error: `worse(NaN, 1)` and `worse(1, NaN)` are NaN, so an error seeded with NaN for a refused call stays NaN; `worse(1, 2)` and `worse(2, 1)` are 2 | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
| `src/svg.c#svg_raster` | writes the pictures made of cells, with the same axes |
