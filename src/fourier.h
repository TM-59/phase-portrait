/* Fourier series of 2 pi-periodic functions and the Gibbs phenomenon of the square wave.
 * Theory: docs/theory/01-fourier-gibbs.md. */
#ifndef FOURIER_H
#define FOURIER_H

enum { FOURIER_COS = 0, FOURIER_SIN = 1 };

/* The peak of a partial sum next to the jump, as found by gibbs_peak. */
typedef struct {
    double x;         /* place of the largest value of S_n on (0, pi / n) */
    double value;     /* S_n(x) */
    double overshoot; /* (value - 1) / 2: the overshoot as a fraction of the jump 2 */
} GibbsPeak;

/* The square wave: -1 on (-pi, 0), 1 on (0, pi), 0 at the jumps, extended with period 2 pi. */
double square_wave(double x);

/* The Fourier coefficient a_k (kind FOURIER_COS) or b_k (kind FOURIER_SIN) of f,
 * (1 / pi) times the integral of f(x) cos kx or f(x) sin kx over (-pi, pi), by the composite
 * three-point Gauss-Legendre rule on cells equal cells (cells even, so 0 is a cell edge). */
double fourier_coefficient(double (*f)(double), int k, int kind, int cells);

/* S_n(x) = (4 / pi) sum_{j = 1..n} sin((2j - 1) x) / (2j - 1), the partial sum of the square
 * wave with n odd harmonics. */
double square_partial_sum(int n, double x);

/* The integral of (square_wave - S_n)^2 over (-pi, pi), by the same rule as fourier_coefficient. */
double mean_square_error(int n, int cells);

/* The largest value of S_n on (0, pi / n), located by golden-section search. */
GibbsPeak gibbs_peak(int n);

/* The limit of the overshoot fraction, Si(pi) / pi - 1 / 2, from the power series of Si. */
double gibbs_limit(void);

#endif
