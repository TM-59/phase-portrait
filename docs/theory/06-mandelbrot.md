# 6. The Mandelbrot set and its area

For which complex numbers $c$ does the orbit $0, c, c^2 + c, \dots$ of $z \mapsto z^2 + c$ stay bounded? The set $M$ of these $c$ has a boundary so rough that no formula for its area is known; the best value, $1.50659\ldots$, comes from counting points. The two largest parts of $M$, however, have areas that can be written down. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S16 — An orbit that leaves the disc of radius 2 never comes back

**Statement.** $c \in M$ if and only if $\lvert z_n \rvert \le 2$ for all $n$, where $z_0 = 0$ and $z_{n+1} = z_n^2 + c$. Close to $M$ an orbit can take any time to leave: at $c = -\frac34 + i\varepsilon$ the number of steps $N$ satisfies $N\varepsilon \to \pi$, and at $c = \frac14 + \varepsilon$ it satisfies $N\sqrt\varepsilon \to \pi$.

![The Mandelbrot set](figures/mandelbrot.svg)

*Figure: the points that stay for 1000 steps (dark), and bands of points that leave after more than 50, 20, 10 and 5 steps.*

**Assumptions and where they break.** A computer can prove that $c$ is outside $M$ (one $\lvert z_n \rvert > 2$, up to rounding) but by waiting alone never that it is inside. A finite number of steps therefore makes $M$ too large, most of all beside the points where two parts touch.

**Proof outline.** If $\lvert z_n \rvert > 2$ and $\lvert z_n \rvert \ge \lvert c \rvert$, then $\lvert z_{n+1} \rvert \ge \lvert z_n \rvert(\lvert z_n \rvert - 1)$, so the modulus grows geometrically; if $\lvert c \rvert > 2$ this starts with $z_1 = c$. For the second part, with $c = \frac14 + \varepsilon$ and $z = \frac12 + w$ a step is $w \mapsto w + w^2 + \varepsilon$; for small $\varepsilon$ this follows $w' = w^2 + \varepsilon$, which goes from $-\infty$ to $\infty$ in the time $\pi/\sqrt\varepsilon$. Near $-\frac34$ two steps give a similar equation. See Klebanoff, *Fractals* 9 (2001) 393–402.

**Code.** `mandelbrot_escape` in `src/mandelbrot.c` returns the number of steps, or 0 when the orbit has not left; it stops early when the orbit returns to exactly the same numbers.

**Numerical check.** `test_known_orbits`: the orbits of $0, -1, -2, i, \frac14$ stay, those of $1, -2.1, 2.1i$ leave after 3, 1 and 1 steps. `test_steps_at_the_cusps_count_pi`: for $\varepsilon = 10^{-2}, \dots, 10^{-6}$, $\lvert N\varepsilon - \pi \rvert \le 3\varepsilon$ beside $-\frac34$ and $\lvert N\sqrt\varepsilon - \pi \rvert \le 3\sqrt\varepsilon$ beside $\frac14$.

## S17 — The cardioid and the disc of period 2

**Statement.** The set of $c$ for which $z^2 + c$ has an attracting fixed point is the inside of the cardioid $c = \frac12 e^{it} - \frac14 e^{2it}$, with area $\frac{3\pi}{8}$. The set with an attracting cycle of period 2 is the disc $\lvert c + 1 \rvert < \frac14$, with area $\frac{\pi}{16}$. Both are parts of $M$, so its area is at least $\frac{7\pi}{16} = 1.3744\ldots$

![The cardioid and the disc of period 2](figures/mandelbrot-bulbs.svg)

*Figure: the two regions of known area (red and orange) and the rest of $M$ (dark), which makes up less than a tenth of the area.*

**Assumptions and where they break.** The attracting cycles of all periods fill the inside of $M$ only if a famous conjecture (density of hyperbolicity) is true. Whether the boundary of $M$ has area 0 is not known either.

**Proof outline.** A fixed point $z$ has the multiplier $2z = \mu$, so $c = z - z^2 = \frac{\mu}{2} - \frac{\mu^2}{4}$, and $\lvert \mu \rvert = 1$ is the cardioid; $\frac12\oint (x\,\mathrm{d}y - y\,\mathrm{d}x) = \pi\sum_k k\lvert a_k \rvert^2 = \pi\big(\frac14 + \frac{2}{16}\big)$. The cycle of period 2 solves $z^2 + z + c + 1 = 0$ and has the multiplier $4z_1z_2 = 4(c + 1)$. An attracting cycle attracts the critical point 0 (Fatou), so its orbit is bounded. See Devaney, *An Introduction to Chaotic Dynamical Systems*, section 3.8.

**Code.** `mandelbrot_bulb` decides by two polynomial inequalities.

**Numerical check.** `test_bulbs_are_where_the_cycles_attract`: on 160 000 points the inequalities agree with the multipliers $\lvert 1 - \sqrt{1 - 4c} \rvert$ and $\lvert 4(c + 1) \rvert$, none of the points inside leaves within 2000 steps, and their numbers give the two areas within 1 % and 2 %. `test_area_of_the_cardioid`: the integral along the curve is $\frac{3\pi}{8}$ within a relative $1 \times 10^{-13}$, and points moved off the curve by 0.1 % are inside or outside as they should be.

## S18 — The area by counting, and a bound from above

**Statement.** Let $n \times n$ points form a grid over $[-2, \frac12] \times [0, \frac54]$ that is moved at random by a fraction of a cell. The number of its points in the upper half of $M$, times twice the area of a cell, has the area $A$ of $M$ as its mean, and the mean over several grids has a standard error $s$ that can be read off their scatter. Points that have not left after $L$ steps although they are not in $M$ make the count too large; the area of the points that leave between $L/2$ and $L$ steps is a measure $x$ for it. The program states

$$\lvert \hat A - A \rvert \le 3s + x .$$

From above, with the map $\psi(z) = z + b_0 + b_1/z + b_2/z^2 + \dots$ of $\lvert z \rvert > 1$ onto the complement of $M$, for every $N$

$$A \le \pi\Big(1 - \sum_{m=1}^{N} m\,b_m^2\Big), \qquad b_0 = -\tfrac12,\ b_1 = \tfrac18,\ b_2 = -\tfrac14,\ b_3 = \tfrac{15}{128},\ b_4 = 0, \dots$$

![Error of the estimated area](figures/mandelbrot-area.svg)

*Figure: $\log_{10}$ of the stated error and of the distance from 1.5065918849 for grids with $n = 32, \dots, 1024$.*

**Assumptions and where they break.** The reference value $1.5065918849 \pm 0.0000000028$ is itself a count, by Förstemann (2012) with $2^{21} \times 2^{21}$ points; no proof is known that comes near it. The best proved bounds are far apart: $\frac{7\pi}{16} \approx 1.374$ from S17 (more with further discs) and $1.68288$ from five million coefficients (Bittner and others 2014). The term $x$ is a good measure if the area that leaves after $L$ steps falls like $1/L$, as it does here, but that is an observation. The factor 3 covers the scatter in about 99 of 100 cases for 16 grids.

**Proof outline.** A uniformly moved grid is an unbiased quadrature rule for any set (Cranley and Patterson 1976). If the area that is left at $L$ is $C/L$, then what leaves between $L/2$ and $L$ is $C/L$ as well. The upper bound is Gronwall's area theorem with the terms after $N$, which are not negative, left out. The coefficients follow from $p_{n+1} = p_n^2 + c$ for the polynomials $p_n(c) = z_{n+1}$, because $p_n(\psi(z)) = z^{2^n}(1 + O(z^{1 - 2^{n+1}}))$; see Ewing and Schober (1992).

**Code.** `mandelbrot_area` counts, with the points of S17 decided at once; `mandelbrot_laurent` computes the coefficients by the recurrence of Ewing and Schober and `mandelbrot_area_bound` the bound.

**Numerical check.** `test_area_converges_within_the_stated_error`: for $n = 64, 128, \dots, 1024$ with $L = 32n$ and 16 grids each, the distance from 1.5065918849 is at most the stated error; the stated error at $n = 1024$ is at most $1 \times 10^{-3}$ and at most an eighth of that at $n = 64$, and the estimate there is within $5 \times 10^{-4}$ of 1.5066. (The first run had $L = 8n$. All estimates were within their stated errors, but at $n = 1024$ that error was $1.25 \times 10^{-3}$, above the limit of $1 \times 10^{-3}$ fixed before. The limit was kept and the number of steps raised.) `test_area_theorem_bounds`: the first eight coefficients are the fractions of OEIS A054670 and A054671 within $1 \times 10^{-15}$; the bounds with $N = 8, 16, \dots, 2048$ fall and stay above 1.68288.

## References

- T. Förstemann, Numerical estimation of the area of the Mandelbrot set (2012); value and error as reported by [R. P. Munafo](https://www.mrob.com/pub/muency/forstemannthorsten.html).
- J. H. Ewing and G. Schober, The area of the Mandelbrot set, *Numerische Mathematik* 61 (1992) 59–72.
- D. Bittner, L. Cheong, D. Gates and H. D. Nguyen, New approximations for the area of the Mandelbrot set, *Involve* 10 (2017) 555–572, [arXiv:1410.1212](https://arxiv.org/abs/1410.1212).
- A. Klebanoff, π in the Mandelbrot set, *Fractals* 9 (2001) 393–402.
- R. L. Devaney, *An Introduction to Chaotic Dynamical Systems*, 2nd ed., Addison-Wesley 1989.
- OEIS: [A054670](https://oeis.org/A054670), [A054671](https://oeis.org/A054671) (numerators and denominators of $b_m$).
