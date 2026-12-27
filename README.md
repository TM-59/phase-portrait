# phase-portrait

Analysis and differential equations in C11: Fourier series, ODE stability, chaos and complex maps, each theorem checked numerically.

Plain C11 with only `libm`. Every theorem the code relies on is stated in the theory handbook ([docs/theory](docs/theory/README.md)) with its assumptions, a proof outline or a reference, a figure, the function that implements it and the test that checks it numerically.

## Models

### Fourier series and the Gibbs phenomenon

The square wave $\operatorname{sign} x$ on $(-\pi, \pi)$ has the Fourier series $\frac{4}{\pi}\sum_{k \text{ odd}} \frac{\sin kx}{k}$. Its partial sums converge in the mean square (Parseval) and at every point, but next to the jump they overshoot by a fixed fraction of the jump however many terms are taken ([src/fourier.c](src/fourier.c), theory in [docs/theory/01-fourier-gibbs.md](docs/theory/01-fourier-gibbs.md)).

![Partial sums next to the jump, rescaled](docs/theory/figures/gibbs-zoom.svg)

![Overshoot against the number of harmonics](docs/theory/figures/gibbs.svg)

What `make test` compares with theory (measured on the current code; $S_n$ has $n$ odd harmonics, integrals by the three-point Gauss–Legendre rule on 20 000 cells):

| Check | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| Overshoot $(\max S_n - 1)/2$ as a fraction of the jump, $n = 1000$ | 0.089489914 | $\mathrm{Si}(\pi)/\pi - 1/2 = 0.089489872$ | $4.7 \times 10^{-7}$ (relative) | 0.1 % |
| Place of the peak, $n = 1000$ | 0.001570796382 | $\pi/(2n) = 0.001570796327$ | $3.5 \times 10^{-8}$ (relative) | $1 \times 10^{-6}$ |
| Order of the excess of the overshoot, $n = 100 \to 1000$ | 2.000005 | 2 | $2.4 \times 10^{-6}$ (relative) | 2 % |
| Excess $\times\, 24 n^2$, $n = 100$ | 1.000011 | 1 | $1.1 \times 10^{-5}$ | 1 % |
| Coefficients $b_k$, $k = 1, 3, \dots, 15$ | largest relative error $9.4 \times 10^{-15}$ | $4/(\pi k)$ | — | $1 \times 10^{-9}$ |
| Mean-square error $\int (f - S_n)^2$, $n = 1, 4, 16, 64$ | largest relative error $1.3 \times 10^{-13}$ | Parseval: $2\pi - \frac{16}{\pi}\sum_{j \le n} (2j-1)^{-2}$ | — | $1 \times 10^{-8}$ |
| $n \int (f - S_n)^2$, $n = 64$ | 1.273213643 | $4/\pi = 1.273239545$ | $2.0 \times 10^{-5}$ (relative) | $1 \times 10^{-4}$ |

The peak moves towards the jump as $\pi/(2n)$ but keeps its height of about 8.95 % of the jump: the series converges at every point, never uniformly near the jump. The height is the midpoint rule for $\frac{2}{\pi}\int_0^{\pi} \frac{\sin t}{t}\,\mathrm{d}t$, which is why the excess falls exactly as $1/(24 n^2)$.

### Picard iteration

Integrating $y' = f(t, y)$ with a guess on the right and repeating converges to the only solution when $f$ is Lipschitz in $y$, with an error of at most $K(Lt)^n/n!$. For $y' = y$ the guesses are the Taylor polynomials of $e^t$ ([src/picard.c](src/picard.c), theory in [docs/theory/02-picard.md](docs/theory/02-picard.md)).

![Error of the iterates against n](docs/theory/figures/picard-error.svg)

| Check | Measured | Theory | Tolerance |
|---|---|---|---|
| Excess of the error over $(e^T - 1)\,t^n/n!$, $n \le 20$, on $[0, 1]$ and $[0, 2]$ | at most $1.8 \times 10^{-15}$ | $\le 0$ | $1 \times 10^{-13}$ (rounding) |
| Iterates of $y' = y$ against the Taylor polynomials, $n \le 20$ | $8.9 \times 10^{-16}$ | 0 | $1 \times 10^{-13}$ |
| 20th iterate of $y' = y^2$ on $[0, 1/4]$ against $1/(1 - t)$ | $2.2 \times 10^{-16}$ | 0 | $1 \times 10^{-12}$ |
| 40th iterate of $y' = 2\sqrt{\lvert y \rvert}$ from $\varphi_0 = t$ against $t^2$ | $6.1 \times 10^{-12}$ | 0 | $1 \times 10^{-3}$ |

The last equation has no Lipschitz constant at $y = 0$, and the limit depends on the guess: from $\varphi_0 = 0$ the iterates stay at 0, which is a solution as well.

### Linear stability of fixed points

The eigenvalues of the Jacobian at a fixed point say whether its neighbours come back or leave and whether they turn: saddle, node, spiral or centre. The tests compare this with the type that 16 orbits show when they are followed forwards and backwards in time, without looking at the eigenvalues ([src/stability.c](src/stability.c), theory in [docs/theory/03-linear-stability.md](docs/theory/03-linear-stability.md)).

![Orbits of the damped pendulum](docs/theory/figures/pendulum.svg)

| Check | Measured | Theory | Tolerance |
|---|---|---|---|
| Type shown by the orbits, 84 matrices with 42 pairs of trace and determinant | 84 of 84 as the eigenvalues say | all | exact |
| Angular frequency of a small swing of the pendulum, $c = 0.3$ | 0.988685992 | $\sqrt{1 - c^2/4} = 0.988685997$ | $1 \times 10^{-5}$ (relative) |
| Growth rate away from the top | 0.861187421 | $-c/2 + \sqrt{1 + c^2/4} = 0.861187421$ | $1 \times 10^{-6}$ (relative) |
| $x' = -y - xr^2$, $y' = x - yr^2$: radius at $t = 40$ from 0.1 | 0.074535599 | $0.1/\sqrt{1.8} = 0.074535599$ | $1 \times 10^{-8}$ (relative) |

The last system has a centre as linear part, yet its orbits spiral in: with eigenvalues on the imaginary axis the linear part decides nothing.

### The Lorenz system

Three equations without a random term whose orbits cannot be forecast for long: the distance of neighbours grows like $e^{\lambda_1 t}$ with the largest Lyapunov exponent $\lambda_1 \approx 0.906$ ([src/lorenz.c](src/lorenz.c), theory in [docs/theory/04-lorenz.md](docs/theory/04-lorenz.md)).

![The Lorenz attractor](docs/theory/figures/lorenz-attractor.svg)

![Distance of neighbouring orbits](docs/theory/figures/lorenz-separation.svg)

For $\sigma = 10$, $\rho = 28$, $\beta = 8/3$; the reference values are those of Viswanath (1998), $0.90566 \pm 0.00007$:

| Check | Measured | Reference | Tolerance |
|---|---|---|---|
| $\lambda_1$ from three starts, $T = 10^4$ | 0.90473, 0.90641, 0.90744 | 0.906 | 2 % |
| $\lambda_3$ | $-14.5713$, $-14.5731$, $-14.5743$ | $-14.57233$ | 0.2 % |
| $\lambda_1 + \lambda_2 + \lambda_3$ | $-13.6666665$ | $-41/3$ (theorem) | $1 \times 10^{-4}$ (relative) |
| Rate at which 190 pairs of orbits separate from $10^{-8}$ to $10^{-3}$ | 0.90533 | 0.90566 | 10 % |

### The logistic map and the Feigenbaum constant

Repeating $x \mapsto rx(1 - x)$ gives cycles of period 1, 2, 4, 8, … as $r$ grows, and the intervals between the doublings shrink by a factor that tends to 4.669… for every map with a quadratic maximum ([src/doubling.c](src/doubling.c), theory in [docs/theory/05-period-doubling.md](docs/theory/05-period-doubling.md)).

![Attractor of the logistic map against r](docs/theory/figures/logistic-attractor.svg)

| Check | Measured | Reference | Tolerance |
|---|---|---|---|
| Doublings at $r_1$, $r_2$, $r_3$ | 3, 3.449489742783178, 3.544090359551923 | 3, $1 + \sqrt 6$, OEIS A086181 | $1 \times 10^{-12}$ (relative) |
| $\delta_3$, $\delta_4$, …, $\delta_{10}$ of the logistic map | 4.65625, 4.66824, …, 4.66920155 | 4.669 | 0.5 % |
| $\delta_{10}$ of $r\sin\pi x$ | 4.66920081 | 4.66920161 (OEIS A006890) | $1 \times 10^{-6}$ (relative) |
| Lyapunov exponent at $r = 4$, $10^6$ steps | 0.69314704 | $\ln 2 = 0.69314718$ | $1 \times 10^{-3}$ (relative) |

### The Mandelbrot set and its area

The points $c$ for which $z \mapsto z^2 + c$ keeps the orbit of 0 bounded. Its two largest parts have the areas $3\pi/8$ and $\pi/16$; the whole area is known only by counting, and the program states the error of its count ([src/mandelbrot.c](src/mandelbrot.c), theory in [docs/theory/06-mandelbrot.md](docs/theory/06-mandelbrot.md)).

![The Mandelbrot set](docs/theory/figures/mandelbrot.svg)

Grids of $n \times n$ points on the upper half, 16 for each $n$, against $1.5065918849 \pm 0.0000000028$ (Förstemann 2012):

| Check | Measured | Stated error | Distance from the reference |
|---|---|---|---|
| Area, $n = 64$ | 1.510429 | 0.0186 | 0.0038 |
| Area, $n = 256$ | 1.506895 | 0.0038 | 0.0003 |
| Area, $n = 1024$ | 1.506655 | 0.0009 | 0.00006 |

Beside $-\frac34$ the number of steps to leave counts $\pi$: at $-\frac34 + 10^{-6}i$ it is 3141593.

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (a few seconds)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Analysis and differential equations: Residue theorem for real integrals, Conformal maps preserve angles, Heat equation and the maximum principle.

## License

MIT, see [LICENSE](LICENSE).
