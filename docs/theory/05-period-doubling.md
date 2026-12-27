# 5. The logistic map and the Feigenbaum constant

Repeating $x \mapsto r x(1 - x)$ ends in a fixed point for small $r$, then in a cycle of two values, of four, of eight. The intervals of $r$ between these changes shrink, and the ratio of successive intervals tends to a number that does not depend on the map: $4.669\ldots$. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S13 — Cycles of period 1, 2, 4, 8, …

**Statement.** A cycle of period $p$ of $x \mapsto f(x)$ attracts its neighbours if its multiplier $m = (f^p)'(x) = \prod_{k<p} f'(x_k)$ has $\lvert m \rvert < 1$. When a parameter takes $m$ through $-1$, the cycle becomes unstable and a stable cycle of period $2p$ appears (for a map with negative Schwarzian derivative such as the logistic map). For $f(x) = rx(1 - x)$ the fixed point $1 - 1/r$ has $m = 2 - r$ and the cycle of period 2 has $m = 4 + 2r - r^2$, so the first doublings are at

$$r_1 = 3, \qquad r_2 = 1 + \sqrt 6 = 3.4494897\ldots, \qquad r_3 = 3.5440903\ldots$$

![Attractor against r](figures/logistic-attractor.svg)

*Figure: the values that the orbit of $x = \frac12$ takes in 200 steps after the first 2000, for 630 values of $r$. The branches split at $r_1, r_2, \dots$; the white bands beyond $r = 3.57$ are windows with a stable cycle, the widest with period 3.*

**Assumptions and where they break.** The attractor is seen by the orbit of the maximum $x = \frac12$: a stable cycle of the logistic map attracts it, so there is at most one (Fatou, Singer). At a doubling itself the approach is slower than any geometric rate, and an orbit does not show the cycle in reasonable time.

**Proof outline.** Near a cycle $f^p$ is multiplication by $m$ to first order. At $m = -1$ the implicit function theorem keeps the cycle of period $p$ (because $m \ne 1$), while $f^{2p}$ has the slope 1 there and gains two more fixed points, one on each side. For period 2, $x_1, x_2$ are the roots of $r^2x^2 - r(r + 1)x + r + 1$, and $m = r^2(1 - 2x_1)(1 - 2x_2) = 4 + 2r - r^2$, which is $-1$ at $1 + \sqrt 6$. See Devaney, *An Introduction to Chaotic Dynamical Systems*, sections 1.11 and 1.12.

**Code.** `cycle_solve` in `src/doubling.c` solves $f^p(x) = x$ and $(f^p)'(x) = m$ for $x$ and $r$ by Newton's method, with the derivatives carried along the cycle. `period_doubling` starts at the superstable cycle through $\frac12$ ($m = 0$), follows it to $m = -1$ and goes on to the next period. `attractor_period` iterates the map; `logistic_map` and `sine_map` are the two families.

**Numerical check.** `test_first_bifurcations_are_known_exactly`: $r_1 = 3$, $r_2 = 1 + \sqrt 6$ and $r_3$ (OEIS A086181) within a relative $1 \times 10^{-12}$; the fixed point with multiplier $-0.9$ and the superstable cycle of period 2 at $r = 1 + \sqrt 5$ to the same accuracy. `test_attractor_has_the_period_between_the_bifurcations`: in the middle of the $n$-th interval the orbit settles on a cycle of period $2^n$, $n = 1, \dots, 6$; at $r = 3.83$ the period is 3, and near $r = 4$ no period up to 1024 is found.

## S14 — The Feigenbaum constant

**Statement.** For families of maps with one quadratic maximum, such as $rx(1 - x)$ and $r\sin \pi x$, the doubling points $r_n$ accumulate at a value $r_\infty$, and

$$\delta_n = \frac{r_n - r_{n-1}}{r_{n+1} - r_n} \to \delta = 4.669201609\ldots,$$

the same number for all of them. For the logistic map $r_\infty = 3.569945671\ldots$

![Ratios of successive intervals](figures/feigenbaum.svg)

*Figure: $\log_{10}\lvert\delta_n/\delta - 1\rvert$ against $n$ for the logistic map and the sine map. For the sine map the error falls by a factor of about $4.7$ per doubling, for the logistic map less evenly.*

**Assumptions and where they break.** The maximum must be quadratic: for $\lvert x - \frac12\rvert^z$ with another $z$ the constant is different. The theorem is about the limit; the first ratio, $\delta_2$, is still 1.8 % off for the logistic map.

**Proof outline.** Doubling followed by rescaling, $(Tg)(x) = \alpha\, g(g(x/\alpha))$, has a fixed point in a space of functions. Its derivative there has one eigenvalue outside the unit circle, $\delta$. Families that cross the stable manifold cross the surfaces "period $2^n$ loses stability" at distances that shrink by $1/\delta$. Feigenbaum (1978) found this numerically and by this argument; Lanford (1982) proved it with the help of a computer. Digits of $\delta$ are in OEIS A006890.

**Code.** `period_doubling`. The factor 4.5 in it is only the first guess for the place of the next cycle, which Newton's method then finds; the ratios do not contain it.

**Numerical check.** `test_ratios_tend_to_feigenbaums_constant`: with doublings up to period 2048, $\delta_n$ is within 0.5 % of 4.669 from $n = 3$ on for the logistic map and from $n = 4$ on for the sine map, and $\delta_{10}$ equals $\delta$ within a relative $1 \times 10^{-6}$ for both. `test_bifurcations_accumulate`: $r_{11}$ plus the rest of the geometric series equals $r_\infty$ (OEIS A098587) within a relative $1 \times 10^{-10}$.

## S15 — The Lyapunov exponent of the map

**Statement.** The mean $\lambda = \lim \frac1n \sum_{k<n} \ln\lvert f'(x_k) \rvert$ along an orbit is $\frac1p\ln\lvert m \rvert < 0$ when the orbit ends in a stable cycle of period $p$. For $r = 4$ it is $\ln 2$ for almost every start.

![Lyapunov exponent against r](figures/logistic-lyapunov.svg)

*Figure: $\lambda$ against $r$. It touches 0 at every doubling, falls towards $-\infty$ at the superstable cycles, and is positive in the chaotic region except in the windows.*

**Assumptions and where they break.** Almost every start: a start on an unstable cycle gives the logarithm of its multiplier instead. That $\lambda > 0$ on a set of $r$ of positive length is a theorem of Jakobson (1981); a plot cannot show it, because the windows are dense.

**Proof outline.** On a cycle the mean is over its $p$ points. For $r = 4$ put $x = \sin^2(\pi u/2)$: the map becomes the tent map $u \mapsto 1 - \lvert 1 - 2u \rvert$, whose slope is $\pm 2$ everywhere. The change of variables alters the sum of logarithms by a difference of two terms only, whose mean tends to 0. See Strogatz, *Nonlinear Dynamics and Chaos*, section 10.5.

**Code.** `map_lyapunov`.

**Numerical check.** `test_lyapunov_exponent`: $\ln 2$ at $r = 4$ within a relative $1 \times 10^{-3}$ over $10^6$ steps; $\frac12\ln(4 + 2r - r^2)$ at $r = 3.2$ and $\ln\frac12$ at $r = 2.5$ within $1 \times 10^{-9}$; negative at $r = 3.83$ (period 3), positive at $r = 3.9$.

## References

- M. J. Feigenbaum, Quantitative universality for a class of nonlinear transformations, *Journal of Statistical Physics* 19 (1978) 25–52.
- O. E. Lanford, A computer-assisted proof of the Feigenbaum conjectures, *Bulletin of the American Mathematical Society* 6 (1982) 427–434.
- R. L. Devaney, *An Introduction to Chaotic Dynamical Systems*, 2nd ed., Addison-Wesley 1989.
- S. H. Strogatz, *Nonlinear Dynamics and Chaos*, Perseus Books 1994, chapter 10.
- OEIS: [A006890](https://oeis.org/A006890) ($\delta$), [A086180](https://oeis.org/A086180) ($r_2$), [A086181](https://oeis.org/A086181) ($r_3$), [A098587](https://oeis.org/A098587) ($r_\infty$).
