# 4. The Lorenz system and its largest Lyapunov exponent

Three equations that Lorenz took from a model of convection have no random term, yet their solutions cannot be forecast for long: a small error grows by a factor $e$ about every 1.1 time units until it is as large as the attractor. The growth rate is the largest Lyapunov exponent. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates. The system is

$$x' = \sigma(y - x), \qquad y' = \rho x - y - xz, \qquad z' = xy - \beta z,$$

with the classical values $\sigma = 10$, $\rho = 28$, $\beta = 8/3$ unless other values are given.

## S10 — Shrinking volumes and unstable fixed points

**Statement.** The divergence of the field is $-(\sigma + 1 + \beta)$ everywhere, so every volume that is carried along shrinks by the factor $e^{-(\sigma + 1 + \beta)t}$. For $\rho > 1$ there are three fixed points, 0 and $C_\pm = (\pm\sqrt{\beta(\rho - 1)}, \pm\sqrt{\beta(\rho - 1)}, \rho - 1)$. If $\sigma > \beta + 1$, the points $C_\pm$ are stable for $1 < \rho < \rho_H$ and unstable for $\rho > \rho_H$ with

$$\rho_H = \frac{\sigma(\sigma + \beta + 3)}{\sigma - \beta - 1} = \frac{470}{19} \approx 24.74 .$$

![The Lorenz attractor](figures/lorenz-attractor.svg)

*Figure: an orbit of the classical system in the $(x, z)$ plane over 50 time units, after 50 that are not shown, and the fixed points $C_\pm$ (dots) that it circles without coming to rest.*

**Assumptions and where they break.** That volumes shrink to 0 does not make the limit set a point or a curve: lengths may grow in one direction while volumes shrink. The theorem says nothing about where orbits go for $\rho > \rho_H$; that they fill an attractor with a robust geometric structure was proved by Tucker with the help of a computer (2002).

**Proof outline.** The trace of the Jacobian is $-\sigma - 1 - \beta$; use Liouville's formula. At $C_\pm$ the characteristic polynomial is $\lambda^3 + (\sigma + \beta + 1)\lambda^2 + \beta(\sigma + \rho)\lambda + 2\sigma\beta(\rho - 1)$. By the Routh–Hurwitz criterion all roots have negative real parts as long as the product of the two middle coefficients exceeds the last one, which is $\rho < \rho_H$. See Sparrow, *The Lorenz Equations*, chapter 2 and appendix, and Lorenz (1963).

**Code.** `lorenz_step` in `src/lorenz.c` integrates the state together with tangent vectors $v' = Df(x)v$ by one Runge–Kutta method; `lorenz_critical_rho` is $\rho_H$.

**Numerical check.** `test_volume_shrinks_at_the_constant_rate`: the logarithm of the determinant of three tangent vectors after time 1 equals $-(\sigma + 1 + \beta)$ within a relative $1 \times 10^{-4}$. `test_fixed_points_lose_stability_at_the_critical_rho`: $\rho_H = 470/19$ and the equality of the coefficients within a relative $1 \times 10^{-14}$; $C_+$ does not move within $1 \times 10^{-13}$; an orbit that starts at a distance of $10^{-3}$ comes closer by at least a factor 2 in 90 time units for $\rho = 24$ and moves away by at least a factor 2 for $\rho = 25.5$.

## S11 — The Lyapunov exponents

**Statement.** For almost every start on the attractor (with respect to its natural measure) and almost every tangent vector $v_0$ the limit

$$\lambda_1 = \lim_{t \to \infty} \frac{1}{t}\ln\frac{\lvert v(t) \rvert}{\lvert v_0 \rvert}, \qquad v' = Df(x(t))\,v,$$

exists and does not depend on the choice. With the growth rates $\lambda_1 + \lambda_2$ of areas and $\lambda_1 + \lambda_2 + \lambda_3$ of volumes it defines three exponents. One of them is 0 (the direction of the flow), and their sum is $-(\sigma + 1 + \beta) = -41/3$. For the classical parameters

$$\lambda_1 = 0.90566 \pm 0.00007, \qquad \lambda_2 = 0, \qquad \lambda_3 = -14.57233 .$$

![Estimate of the largest exponent against time](figures/lorenz-exponent.svg)

*Figure: the estimates of $\lambda_1$ from three starts against $\log_{10} T$, and the reference value 0.90566. The estimates settle slowly, with an error of the order of $1/\sqrt{T}$.*

**Assumptions and where they break.** The numerical values are computations, not theorems: they are those of Viswanath (1998), table 5.1, who gives the error as the largest he believes possible; the rounded value 0.906 is also that of Sprott. A finite time $T$ gives a value that depends on the start: among his runs with $T = 10^4$ the estimates lie between 0.9060 and 0.9090, from which he takes $0.907 \pm 0.003$ (table 5.2). The tolerance of 2 % used here for the same $T$ is six times that error. For $\rho = 10$ all orbits end at rest and $\lambda_1$ is the largest real part of the eigenvalues there, a negative number.

**Proof outline.** The limits exist by Oseledets' multiplicative ergodic theorem. For the sum use S10. The vector $f(x(t))$ is itself a solution of $v' = Df(x)v$ and stays bounded and, along most of the time, away from 0, so its rate is 0. Tangent vectors all turn into the fastest direction; making them orthogonal again after short times (Benettin and others 1980) keeps them apart without changing the areas and volumes, and the logarithms of their lengths add up to the exponents.

**Code.** `lorenz_exponents` carries three tangent vectors, applies Gram–Schmidt every 10 steps and averages the logarithms.

**Numerical check.** `test_largest_exponent`: from three starts, with $T = 10^4$ and steps of 0.002, $\lambda_1$ is within 2 % of 0.906, $\lvert\lambda_2\rvert \le 0.01$, $\lambda_3$ is within 0.2 % of $-14.57233$ and the sum within $1 \times 10^{-4}$ (relative) of $-41/3$; the mean of the three $\lambda_1$ is within 1 % of 0.90566. `test_exponent_is_negative_without_chaos`: for $\rho = 10$ the first and the last exponent equal the real parts of the eigenvalues at $C_\pm$ within a relative $5 \times 10^{-3}$.

## S12 — Neighbouring orbits separate at the rate of the largest exponent

**Statement.** Two orbits on the attractor at a small distance $d_1$ reach the distance $d_2 \ll 1$ after a mean time of about $\frac{1}{\lambda_1}\ln\frac{d_2}{d_1}$. A forecast with an initial error $d_1$ is therefore useful for that time only: each further decimal digit of the start buys $\ln 10/\lambda_1 \approx 2.5$ time units.

![Distance of neighbouring orbits](figures/lorenz-separation.svg)

*Figure: $\log_{10}$ of the distance of four pairs of orbits that start $10^{-10}$ apart, and a line with the slope $\lambda_1/\ln 10$. The growth ends when the distance is as large as the attractor.*

**Assumptions and where they break.** The distance must stay small enough for the linear equation of S11 and large enough to stand clear of rounding errors ($10^{-14}$ here). A single pair grows unevenly; the rate is a mean over the attractor.

**Proof outline.** While $d$ is small it follows $v' = Df(x)v$, whose mean logarithmic rate is $\lambda_1$ once $v$ has turned into the fastest direction. The logarithm of the distance is then a sum of nearly independent increments with a positive mean, and the mean time to cross an interval is its length divided by that mean, up to the overshoot at both ends. See Strogatz, *Nonlinear Dynamics and Chaos*, section 9.3.

**Code.** `lorenz_separation_time` follows a pair of orbits, lets it align until the distance is $d_1$, and returns the time from $d_1$ to $d_2$.

**Numerical check.** `test_neighbours_separate_at_the_largest_exponent`: for 190 pairs along one orbit, which start $10^{-10}$ apart, $\ln(10^{-3}/10^{-8})$ divided by the mean time from $10^{-8}$ to $10^{-3}$ is within 10 % of 0.90566.

## References

- E. N. Lorenz, Deterministic nonperiodic flow, *Journal of the Atmospheric Sciences* 20 (1963) 130–141.
- C. Sparrow, *The Lorenz Equations: Bifurcations, Chaos, and Strange Attractors*, Springer 1982.
- D. Viswanath, *Lyapunov Exponents from Random Fibonacci Sequences to the Lorenz Equations*, thesis, Cornell University 1998, [chapter 5](https://ecommons.cornell.edu/entities/publication/82d8f293-1b91-40f9-a6f5-8070b3a70467).
- J. C. Sprott, [Lyapunov exponent and dimension of the Lorenz attractor](https://sprott.physics.wisc.edu/chaos/lorenzle.htm).
- G. Benettin, L. Galgani, A. Giorgilli and J.-M. Strelcyn, *Meccanica* 15 (1980) 9–30.
- W. Tucker, A rigorous ODE solver and Smale's 14th problem, *Foundations of Computational Mathematics* 2 (2002) 53–117.
- S. H. Strogatz, *Nonlinear Dynamics and Chaos*, Perseus Books 1994, chapter 9.
