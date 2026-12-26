# 1. Fourier series and the Gibbs phenomenon

The square wave is the simplest function with a jump: $f(x) = \operatorname{sign} x$ on $(-\pi, \pi)$, extended with period $2\pi$, with $f = 0$ at the jumps. Its Fourier series converges in the mean square and at every point, but not uniformly: next to the jump the partial sums overshoot by a fixed fraction of the jump however many terms are taken. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S01 — The coefficients of the square wave

**Statement.** The Fourier coefficients of the square wave are

$$a_k = 0 \quad (k \ge 0), \qquad b_k = \frac{1}{\pi}\int_{-\pi}^{\pi} f(x) \sin kx \,\mathrm{d}x = \begin{cases} \dfrac{4}{\pi k} & k \text{ odd}, \\ 0 & k \text{ even}, \end{cases}$$

so its Fourier series is $\dfrac{4}{\pi}\Big(\sin x + \dfrac{\sin 3x}{3} + \dfrac{\sin 5x}{5} + \cdots\Big)$.

![Fourier coefficients of the square wave](figures/coefficients.svg)

*Figure: the sine coefficients $b_k$ computed by quadrature (dots) for $k = 1, \dots, 16$ and the curve $4/(\pi k)$ through the odd ones. The even coefficients and all cosine coefficients vanish.*

**Assumptions and where they break.** $f$ is bounded and piecewise smooth, so the integrals exist; the formula holds for this $f$ only. Numerically, the integrand has jumps at $0$ and $\pm\pi$; the quadrature puts them on cell edges, so the rule sees a smooth integrand on every cell. A grid that cuts a jump would lose the $O(h^6)$ accuracy and fall to $O(h)$.

**Proof outline.** $f$ is odd, so $f(x)\cos kx$ is odd and $a_k = 0$. $f(x)\sin kx$ is even, so $b_k = \frac{2}{\pi}\int_0^{\pi} \sin kx \,\mathrm{d}x = \frac{2}{\pi k}(1 - \cos k\pi) = \frac{2}{\pi k}(1 - (-1)^k)$.

**Code.** `square_wave` in `src/fourier.c` evaluates $f$ (periodically, 0 at the jumps); `fourier_coefficient` computes $a_k$ or $b_k$ of any function by the composite three-point Gauss–Legendre rule on equal cells of $(-\pi, \pi)$, whose error is $O(h^6)$ on smooth pieces.

**Numerical check.** `test_square_wave_coefficients`: with 20 000 cells, $b_k$ for $k = 1, 3, \dots, 15$ equals $4/(\pi k)$ within a relative $1 \times 10^{-9}$, and $b_k$ for even $k$ and $a_k$ for $k \le 16$ are 0 within $1 \times 10^{-12}$.

## S02 — Parseval's identity and the mean-square error

**Statement.** For a square-integrable $2\pi$-periodic $f$ (Parseval's identity)

$$\frac{1}{\pi}\int_{-\pi}^{\pi} f^2 \,\mathrm{d}x = \frac{a_0^2}{2} + \sum_{k \ge 1} \big(a_k^2 + b_k^2\big),$$

and the partial sum $S_n$ of the Fourier series is the best approximation of $f$ in the mean square among trigonometric polynomials of its degree, with error $\int (f - S_n)^2 = \int f^2 - \pi \sum_{k \le \deg S_n} (a_k^2 + b_k^2)$. For the square wave, with $S_n(x) = \frac{4}{\pi}\sum_{j=1}^{n} \frac{\sin(2j-1)x}{2j-1}$ ($n$ odd harmonics),

$$E_n = \int_{-\pi}^{\pi} (f - S_n)^2 \,\mathrm{d}x = 2\pi - \frac{16}{\pi}\sum_{j=1}^{n} \frac{1}{(2j-1)^2} = \frac{16}{\pi}\sum_{j > n} \frac{1}{(2j-1)^2} = \frac{4}{\pi n}\Big(1 - \frac{1}{12 n^2} + O(n^{-4})\Big).$$

![Partial sums of the square wave](figures/partial-sums.svg)

*Figure: the square wave and its partial sums $S_1$, $S_3$ and $S_{10}$. The partial sums approach $f$ away from the jumps and pass through 0 at the jumps, but each has a peak next to the jump (S03).*

![Mean-square error against the number of harmonics](figures/mean-square.svg)

*Figure: $\log_{10} E_n$ by quadrature (dots) against $\log_{10} n$, and the line $\log_{10}(4/(\pi n))$ of slope $-1$.*

**Assumptions and where they break.** $f \in L^2(-\pi, \pi)$. The identity is about the mean square: it says nothing about the error at a point or its largest value, which for the square wave does not go to zero (S03). The rate $1/n$ is set by the jump: the coefficients of a function with a jump fall like $1/k$, and a smoother function has faster-falling coefficients and a faster-falling $E_n$.

**Proof outline.** $\{1, \cos kx, \sin kx\}$ are orthogonal on $(-\pi, \pi)$ with $\int \cos^2 kx = \int \sin^2 kx = \pi$. Expanding $\int (f - S_n)^2$ and using orthogonality gives $\int f^2 - \pi \sum (a_k^2 + b_k^2)$ for the Fourier partial sum, and any other coefficients add a non-negative square (Bessel's inequality and best approximation). Completeness of the trigonometric system makes the limit zero (Parseval); see Katznelson, *An Introduction to Harmonic Analysis*, chapter I. Here $\int f^2 = 2\pi$ and $\sum_{j \ge 1} (2j-1)^{-2} = \pi^2/8$ make both sides equal. For the tail, $\sum_{j > n} (2j-1)^{-2} = \frac{1}{4}\psi'(n + \frac{1}{2})$ and the asymptotic series of the trigamma function gives $\frac{1}{4n}(1 - \frac{1}{12 n^2} + \dots)$.

**Code.** `square_partial_sum` in `src/fourier.c` evaluates $S_n(x)$; `mean_square_error` integrates $(f - S_n)^2$ over $(-\pi, \pi)$ by the same Gauss–Legendre rule as S01.

**Numerical check.** `test_parseval_mean_square_error`: for $n = 1, 4, 16, 64$, $E_n$ by quadrature equals $2\pi - \frac{16}{\pi}\sum_{j \le n} (2j-1)^{-2}$ within a relative $1 \times 10^{-8}$, and $n E_{64}$ equals $4/\pi$ within a relative $1 \times 10^{-4}$.

## S03 — The Gibbs overshoot

**Statement.** On $(0, \pi)$ the partial sum $S_n$ has its largest value at $x_n = \pi/(2n)$, and

$$\lim_{n \to \infty} S_n(x_n) = \frac{2}{\pi}\,\mathrm{Si}(\pi) = 1.1789797, \qquad \mathrm{Si}(\pi) = \int_0^{\pi} \frac{\sin t}{t}\,\mathrm{d}t = 1.8519370,$$

so the overshoot above $f = 1$, as a fraction of the jump 2, tends to

$$\frac{S_n(x_n) - 1}{2} \to \frac{\mathrm{Si}(\pi)}{\pi} - \frac{1}{2} = 0.0894899 \approx 8.95\,\% ,$$

with an excess $e_n = \frac{S_n(x_n) - 1}{2} - \big(\frac{\mathrm{Si}(\pi)}{\pi} - \frac{1}{2}\big) = \frac{1}{24 n^2} + O(n^{-4})$. The peak moves towards the jump as $x_n \to 0$, but its height does not shrink: the convergence is not uniform. At any fixed $x$ inside $(0, \pi)$ the partial sums still converge to $f(x) = 1$; at $x = \pi/2$, $\lvert S_n(\pi/2) - 1 \rvert \le \frac{4}{\pi(2n+1)}$.

![The partial sums near the jump, rescaled](figures/gibbs-zoom.svg)

*Figure: $S_n$ against $n x/\pi$ near the jump for $n = 5$, $n = 20$ and $n = 200$. Rescaled this way the curves almost coincide: the peak sits at $n x/\pi = 1/2$ with the same height for every $n$.*

![Overshoot against the number of harmonics](figures/gibbs.svg)

*Figure: the overshoot $(\max S_n - 1)/2$ as a fraction of the jump (dots) against $\log_{10} n$, and its limit $\mathrm{Si}(\pi)/\pi - 1/2$ (line). It approaches the limit from above and never drops towards 0.*

**Assumptions and where they break.** The overshoot fraction $0.0894899$ holds at every jump of every piecewise smooth function, because near a jump the function is a square wave plus a continuous function whose series converges uniformly there (Zygmund, *Trigonometric Series*, chapter II). The $1/(24 n^2)$ excess is specific to the square wave. Summation methods other than the partial sums (Fejér means, the Lanczos $\sigma$-factors) remove or reduce the overshoot.

**Proof outline.** $S_n'(x) = \frac{4}{\pi}\sum_{j=1}^{n} \cos(2j-1)x = \frac{2}{\pi}\frac{\sin 2nx}{\sin x}$, which is positive on $(0, \pi/(2n))$ and changes sign at $\pi/(2n)$, so the first and largest maximum is at $x_n$ (the later maxima are lower). With $t_j = (2j-1)\pi/(2n)$ and $h = \pi/n$,

$$S_n(x_n) = \frac{4}{\pi}\sum_{j=1}^{n} \frac{\sin t_j}{2j-1} = \frac{2}{\pi}\, h \sum_{j=1}^{n} \frac{\sin t_j}{t_j},$$

the composite midpoint rule for $\frac{2}{\pi}\int_0^{\pi} \frac{\sin t}{t}\,\mathrm{d}t$. By the Euler–Maclaurin formula the midpoint rule errs by $-\frac{h^2}{24}\,[g'(\pi) - g'(0)] + O(h^4)$; with $g(t) = \sin t / t$, $g'(0) = 0$ and $g'(\pi) = -1/\pi$, so $S_n(x_n) - \frac{2}{\pi}\mathrm{Si}(\pi) = \frac{2}{\pi}\frac{h^2}{24\pi} + O(n^{-4}) = \frac{1}{12 n^2} + O(n^{-4})$, half of which is $e_n$. At $x = \pi/2$, $S_n(\pi/2) = \frac{4}{\pi}\sum_{j=1}^{n} \frac{(-1)^{j-1}}{2j-1}$ is a partial sum of Leibniz's series for $\pi/4$, and an alternating series with falling terms errs by less than its first omitted term. The phenomenon was described by Wilbraham (1848) and by Gibbs (1899); see Hewitt and Hewitt, *Archive for History of Exact Sciences* 21 (1979).

**Code.** `gibbs_peak` in `src/fourier.c` locates the largest value of $S_n$ on $(0, \pi/n)$ by golden-section search (it does not assume $x_n = \pi/(2n)$) and returns its place, height and overshoot fraction; `gibbs_limit` evaluates $\mathrm{Si}(\pi)/\pi - 1/2$ from the power series $\mathrm{Si}(x) = \sum_{k \ge 0} \frac{(-1)^k x^{2k+1}}{(2k+1)(2k+1)!}$; `square_partial_sum` evaluates $S_n(\pi/2)$.

**Numerical check.** `test_gibbs_overshoot_limit` (at $n = 1000$ the overshoot equals $\mathrm{Si}(\pi)/\pi - 1/2$ within 0.1 %, with $\mathrm{Si}(\pi)$ computed independently by Simpson's rule in the test; that limit equals 0.0895 within 0.1 %; the maximum is at $\pi/(2n)$ within a relative $1 \times 10^{-6}$; the overshoot at $n = 100$ and $n = 10\,000$ is also within 0.1 % of the limit), `test_gibbs_excess_falls_as_n_squared` (the observed order of $e_n$ between $n = 100$ and $n = 1000$ is within 2 % of 2, and $e_n \cdot 24 n^2$ at $n = 100$ is within 1 % of 1) and `test_pointwise_convergence_away_from_the_jump` ($\lvert S_n(\pi/2) - 1 \rvert$ is below $\frac{4}{\pi(2n+1)}$ for $n = 10, 100, 1000$ while $\max S_n - 1$ stays above 0.17).
