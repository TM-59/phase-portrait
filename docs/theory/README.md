# Theory handbook

Why the program is correct, from the repository alone: every theorem the code relies on, each stated in Markdown **with a figure**, its assumptions, a proof outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: functions are $2\pi$-periodic and the Fourier series is $f(x) \sim a_0/2 + \sum_{k \ge 1} (a_k \cos kx + b_k \sin kx)$ with $a_k = \frac{1}{\pi}\int_{-\pi}^{\pi} f(x) \cos kx \, \mathrm{d}x$ and $b_k = \frac{1}{\pi}\int_{-\pi}^{\pi} f(x) \sin kx \, \mathrm{d}x$.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Fourier series and the Gibbs phenomenon](01-fourier-gibbs.md) — the coefficients of the square wave, Parseval's identity and the mean-square error, the Gibbs overshoot

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 coefficients of the square wave"] --> S02["S02 Parseval and the mean-square error 4/(pi n)"]
    S01 --> S03["S03 Gibbs overshoot Si(pi)/pi - 1/2 of the jump"]
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | The square wave $f = \operatorname{sign}$ on $(-\pi, \pi)$ has $a_k = 0$ and $b_k = 4/(\pi k)$ for odd $k$, $b_k = 0$ for even $k$ | [1](01-fourier-gibbs.md) | `figures/coefficients.svg` | `src/fourier.c#square_wave`, `src/fourier.c#fourier_coefficient` | `tests/test_fourier.c#test_square_wave_coefficients` |
| S02 | Parseval: $\frac{1}{\pi}\int_{-\pi}^{\pi} f^2 = \sum b_k^2$, so the partial sum $S_n$ with $n$ odd harmonics has $\int_{-\pi}^{\pi} (f - S_n)^2 = 2\pi - \pi\sum_{j \le n} b_{2j-1}^2 = \frac{4}{\pi n}\big(1 + O(n^{-2})\big)$ | [1](01-fourier-gibbs.md) | `figures/partial-sums.svg`, `figures/mean-square.svg` | `src/fourier.c#square_partial_sum`, `src/fourier.c#mean_square_error` | `tests/test_fourier.c#test_parseval_mean_square_error` |
| S03 | Gibbs: the largest value of $S_n$ on $(0, \pi)$ is at $x = \pi/(2n)$ and overshoots the jump of 2 by $\mathrm{Si}(\pi)/\pi - 1/2 = 0.0894899$ of the jump in the limit, with an excess of $1/(24 n^2) + O(n^{-4})$; at $x = \pi/2$ the partial sums converge to $f$ | [1](01-fourier-gibbs.md) | `figures/gibbs-zoom.svg`, `figures/gibbs.svg` | `src/fourier.c#gibbs_peak`, `src/fourier.c#gibbs_limit`, `src/fourier.c#square_partial_sum` | `tests/test_fourier.c#test_gibbs_overshoot_limit`, `tests/test_fourier.c#test_gibbs_excess_falls_as_n_squared`, `tests/test_fourier.c#test_pointwise_convergence_away_from_the_jump` |

## Checks and tolerances

The square wave is $f(x) = -1$ on $(-\pi, 0)$, $f(x) = 1$ on $(0, \pi)$ and $f = 0$ at the jumps; its jump at $0$ is 2. $S_n(x) = \frac{4}{\pi}\sum_{j=1}^{n} \frac{\sin (2j-1)x}{2j-1}$ is the partial sum with $n$ odd harmonics (degree $2n - 1$). Integrals over $(-\pi, \pi)$ use the composite three-point Gauss–Legendre rule on 20 000 equal cells whose edges contain the jumps.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_square_wave_coefficients` | $b_k$ for $k = 1, 3, \dots, 15$ against $4/(\pi k)$; $b_k$ for even $k \le 16$ and $a_k$ for $k \le 16$ against 0 | $1 \times 10^{-9}$ (relative); $1 \times 10^{-12}$ (absolute) |
| `test_parseval_mean_square_error` | $\int (f - S_n)^2$ by quadrature against $2\pi - \pi \sum_{j \le n} 16/(\pi^2 (2j-1)^2)$ for $n = 1, 4, 16, 64$; $n \int (f - S_n)^2$ at $n = 64$ against $4/\pi$ | $1 \times 10^{-8}$ (relative); $1 \times 10^{-4}$ (relative) |
| `test_gibbs_overshoot_limit` | $(\max S_n - 1)/2$ for $n = 1000$ against $\mathrm{Si}(\pi)/\pi - 1/2$, with $\mathrm{Si}(\pi)$ by Simpson's rule in the test; that limit against 0.0895; the place of the maximum against $\pi/(2n)$; the overshoot at $n = 100$ and $n = 10\,000$ | 0.1 % (relative); 0.1 %; $1 \times 10^{-6}$ (relative); 0.1 % |
| `test_gibbs_excess_falls_as_n_squared` | observed order $\log_{10}(e_{100}/e_{1000})$ of the excess $e_n$ of the overshoot over its limit; $e_n \cdot 24 n^2$ at $n = 100$ | within 2 % of 2; within 1 % of 1 |
| `test_pointwise_convergence_away_from_the_jump` | $\lvert S_n(\pi/2) - 1 \rvert$ for $n = 10, 100, 1000$ against the alternating-series bound $\frac{4}{\pi (2n+1)}$; $\max S_n - 1$ for the same $n$ stays above 0.17 | $\le$ bound; $\ge 0.17$ |
| `test_worse_keeps_nan` | the helper `worse` that folds the largest error: `worse(NaN, 1)` and `worse(1, NaN)` are NaN, so an error seeded with NaN for a refused call stays NaN; `worse(1, 2)` and `worse(2, 1)` are 2 | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
