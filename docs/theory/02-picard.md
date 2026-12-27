# 2. Picard iteration and the existence of solutions

Does an initial value problem $y' = f(t, y)$, $y(0) = y_0$ have a solution, and only one? Picard's answer is constructive: integrate the equation, put a guess into the integral, and repeat. If $f$ is Lipschitz in $y$ the guesses converge to the only solution, with an error that falls like $1/n!$. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S04 — The iterates converge like a factorial

**Statement.** Let $f$ be continuous on $[0, T] \times \mathbb{R}$ with $\lvert f(t, y) - f(t, z) \rvert \le L \lvert y - z \rvert$. Then the iterates

$$\varphi_{n+1}(t) = y_0 + \int_0^t f(s, \varphi_n(s)) \,\mathrm{d}s$$

converge uniformly on $[0, T]$ to the only solution $y$ of $y' = f(t, y)$, $y(0) = y_0$, and if $\lvert \varphi_0 - y \rvert \le K$ on $[0, T]$,

$$\lvert \varphi_n(t) - y(t) \rvert \le K\,\frac{(Lt)^n}{n!}.$$

For $y' = y$, $y(0) = 1$ and $\varphi_0 = 1$ the iterates are the Taylor polynomials $\varphi_n(t) = \sum_{k=0}^{n} t^k/k!$ of $e^t$. Here $L = 1$ and $K = e^T - 1$; on $[0, 1]$ and for $n \ge 1$ even $\lvert \varphi_n(t) - e^t \rvert \le t^n/n!$.

![Picard iterates of y' = y](figures/picard-iterates.svg)

*Figure: the iterates $\varphi_0, \dots, \varphi_4$ for $y' = y$ on $[0, 2]$ and the solution $e^t$.*

![Error of the iterates against n](figures/picard-error.svg)

*Figure: $\log_{10}$ of the largest error on $[0, 1]$ (dots) and of the bound $L^n T^n/n!$ (line) against $n$. From $n = 1$ on the error is below the bound and falls faster than any geometric rate, until from $n = 17$ on only the rounding error of about $10^{-15}$ is left.*

**Assumptions and where they break.** The Lipschitz constant must hold for all $y$ that the iterates and the solution reach; S05 treats an $f$ that is Lipschitz only locally, S06 one that is not. The bound holds for every $T$, but for large $LT$ the factor $(LT)^n/n!$ first grows, up to $n \approx LT$.

**Proof outline.** Both $y$ and $\varphi_{n+1}$ are integrals of the same form, so $e_n = \lvert \varphi_n - y \rvert$ satisfies $e_{n+1}(t) \le L\int_0^t e_n(s) \,\mathrm{d}s$; starting from $e_0 \le K$, induction gives $e_n(t) \le K(Lt)^n/n!$. The same estimate for $\varphi_{n+1} - \varphi_n$ shows that the iterates are a Cauchy sequence, and its limit satisfies the integral equation; for two solutions it gives $\lvert y - z \rvert \le K(LT)^n/n!$ for all $n$, so $y = z$. For $y' = y$, integrating $\sum_{k \le n} s^k/k!$ gives the next Taylor polynomial. Its error is $\frac{t^n}{n!}\big(\frac{t}{n+1} + \frac{t^2}{(n+1)(n+2)} + \dots\big)$, and for $t \le 1$, $n \ge 1$ the bracket is at most $\frac12 + \frac16 + \frac1{24} + \dots = e - 2 < 1$. See Coddington and Levinson, *Theory of Ordinary Differential Equations*, chapter 1, section 3.

**Code.** `picard_step` in `src/picard.c` stores an iterate by its values at the 33 Chebyshev points of `picard_nodes`, expands $f(s, \varphi_n(s))$ in Chebyshev polynomials and integrates the expansion term by term, which is exact for polynomials of degree up to 32; `picard_bound` is $K(Lt)^n/n!$.

**Numerical check.** `test_picard_integration`: the integrals of $1, t, \dots, t^{32}$ on $[0, 2]$ (scaled to size 1) are exact within $1 \times 10^{-13}$. `test_iterates_are_taylor_polynomials`: the first 20 iterates of $y' = y$ on $[0, 1]$ equal the Taylor polynomials within $1 \times 10^{-13}$. `test_error_stays_below_the_factorial_bound`: for $n \le 20$, at every node of $[0, 1]$ and $[0, 2]$, the error exceeds $(e^T - 1)\,t^n/n!$ — and on $[0, 1]$, $n \ge 1$, also $t^n/n!$ — by at most $1 \times 10^{-13}$ (rounding), and the 20th iterate is within $1 \times 10^{-12}$ of $e^t$.

## S05 — A right-hand side that is Lipschitz near the start only

**Statement.** Let $f$ be continuous with $\lvert f \rvert \le M$ and Lipschitz in $y$ with constant $L$ on the box $0 \le t \le a$, $\lvert y - y_0 \rvert \le b$. Then a unique solution exists on $[0, h]$ with $h = \min(a, b/M)$; the iterates from $\varphi_0 = y_0$ stay in the box and satisfy $\lvert \varphi_n(t) - y(t) \rvert \le b\,(Lt)^n/n!$.

For $y' = y^2$, $y(0) = 1$ and $b = 1$: $M = 4$, $L = 4$, $h = 1/4$. The solution is $1/(1 - t)$, which ends at $t = 1$.

![Picard iterates of y' = y^2](figures/picard-square.svg)

*Figure: the iterates $\varphi_0, \dots, \varphi_4$ for $y' = y^2$ and the solution $1/(1 - t)$ on $[0, 0.6]$. The dashed line marks $h = 1/4$, up to which the theorem promises convergence.*

**Assumptions and where they break.** The guaranteed interval is not the largest one: the solution of the example lives on $[0, 1)$. No choice of $b$ gives more than $h = \max_b b/(1 + b)^2 = 1/4$ in one step, but the theorem can be applied again from the end point.

**Proof outline.** If $\varphi_n$ is in the box, $\lvert \varphi_{n+1}(t) - y_0 \rvert \le Mt \le b$, so $\varphi_{n+1}$ is in it too, and the proof of S04 applies there with $K = b$. For the example, $M = (1 + b)^2$ and $L = 2(1 + b)$ on the box. See Coddington and Levinson, chapter 1, theorem 3.1.

**Code.** `picard_step` with $f = y^2$. The iterates are polynomials of degree $2^n - 1$; from $n = 6$ on they are truncated to degree 33, which changes them by less than the rounding error because the series of $1/(1-t)$ on $[0, 1/4]$ falls by a factor 13.9 per degree.

**Numerical check.** `test_nonlinear_equation_on_the_guaranteed_interval`: for $n \le 20$ and at every node of $[0, 1/4]$ the error exceeds $(4t)^n/n!$ by at most $1 \times 10^{-13}$, $\lvert \varphi_n - 1 \rvert \le 1$, and the 20th iterate is within $1 \times 10^{-12}$ of $1/(1 - t)$.

## S06 — Without the Lipschitz condition

**Statement.** The problem $y' = 2\sqrt{\lvert y \rvert}$, $y(0) = 0$ has more than one solution, among them $y = 0$ and $y = t^2$. From $\varphi_0 = 0$ the iterates stay at 0; from $\varphi_0 = t$ they are

$$\varphi_n(t) = c_n t^{p_n}, \qquad p_{n+1} = \frac{p_n}{2} + 1, \quad c_{n+1} = \frac{2\sqrt{c_n}}{p_{n+1}}, \quad p_0 = c_0 = 1,$$

and converge to $t^2$.

![Two limits of the iteration](figures/picard-root.svg)

*Figure: the iterates $\varphi_0, \dots, \varphi_4$ from $\varphi_0 = t$ and their limit $t^2$; the iterates from $\varphi_0 = 0$ stay on the axis.*

**Assumptions and where they break.** $\sqrt{\lvert y \rvert}$ is continuous, so solutions exist (Peano's theorem), but its slope is unbounded at $y = 0$: no Lipschitz constant exists there, and the uniqueness proof of S04 fails.

**Proof outline.** Both functions solve the equation. The recursion is the integral of $2\sqrt{c_n}\,s^{p_n/2}$. Hence $2 - p_n = 2^{-n}$, so $p_n \to 2$, and $\ln c_{n+1} = \frac12 \ln c_n + \ln(2/p_{n+1})$, whose last term tends to 0, so $c_n \to 1$. See Coddington and Levinson, chapter 1, section 2.

**Code.** `picard_step` with $f = 2\sqrt{\lvert y \rvert}$. The integrand $s^{p/2}$ is not smooth at 0, so the quadrature is only accurate to a few digits there.

**Numerical check.** `test_without_lipschitz_the_start_decides`: 40 iterates from 0 are exactly 0; 40 iterates from $t$ equal $c_n t^{p_n}$ within $1 \times 10^{-3}$, and the last is within $1 \times 10^{-3}$ of $t^2$.

## References

- E. A. Coddington and N. Levinson, *Theory of Ordinary Differential Equations*, McGraw-Hill 1955, chapter 1.
- L. N. Trefethen, *Approximation Theory and Approximation Practice*, SIAM 2013, chapters 3 and 8 (Chebyshev interpolants and their rate of convergence).
