/* The Fourier series of the square wave against theory: docs/theory/01-fourier-gibbs.md (S01-S03).
 * The coefficients, Parseval's sum and Si(pi) are written out here again, independently of
 * src/fourier.c, so a wrong formula there cannot pass. */
#include "../src/fourier.h"
#include "check.h"

#include <math.h>

static const int CELLS = 20000;

static double pi(void)
{
    return acos(-1.0);
}

/* Si(pi) by the composite Simpson rule on 2000 intervals (sin t / t is 1 at t = 0). */
static double si_pi(void)
{
    const int m = 2000;
    double h = pi() / m, sum = 1.0 + sin(pi()) / pi();
    for (int i = 1; i < m; i++) {
        double t = i * h;
        sum += (i % 2 ? 4.0 : 2.0) * sin(t) / t;
    }
    return sum * h / 3;
}

/* The larger of m and d, and NaN when either is NaN (fmax would drop it and let a NaN pass). */
static double worse(double m, double d)
{
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

/* worse keeps a NaN held in either argument, so an error seeded with NaN for a refused call stays
 * NaN after finite values are folded in. */
static void test_worse_keeps_nan(void)
{
    CHECK(isnan(worse(NAN, 1.0)));
    CHECK(isnan(worse(1.0, NAN)));
    CHECK(worse(1.0, 2.0) == 2.0);
    CHECK(worse(2.0, 1.0) == 2.0);
}

static double overshoot_limit(void)
{
    return si_pi() / pi() - 0.5;
}

/* S01: b_k = 4 / (pi k) for odd k; every other coefficient vanishes. */
static void test_square_wave_coefficients(void)
{
    CHECK(square_wave(1.0) == 1.0 && square_wave(-1.0) == -1.0 && square_wave(0.0) == 0.0);
    CHECK(square_wave(1.0 + 2 * pi()) == 1.0);
    for (int k = 1; k <= 15; k += 2) {
        CHECK_REL(fourier_coefficient(square_wave, k, FOURIER_SIN, CELLS), 4 / (pi() * k), 1e-9);
    }
    double zero = 0;
    for (int k = 0; k <= 16; k++) {
        zero = worse(zero, fabs(fourier_coefficient(square_wave, k, FOURIER_COS, CELLS)));
        if (k % 2 == 0) {
            zero = worse(zero, fabs(fourier_coefficient(square_wave, k, FOURIER_SIN, CELLS)));
        }
    }
    CHECK_LE(zero, 1e-12);
}

/* S02: the mean-square error equals 2 pi minus pi times the sum of the squared coefficients. */
static void test_parseval_mean_square_error(void)
{
    const int ns[4] = {1, 4, 16, 64};
    for (int i = 0; i < 4; i++) {
        double sum = 0;
        for (int j = 1; j <= ns[i]; j++) {
            sum += 16 / (pi() * pi() * (2.0 * j - 1) * (2.0 * j - 1));
        }
        CHECK_REL(mean_square_error(ns[i], CELLS), 2 * pi() - pi() * sum, 1e-8);
    }
    CHECK_REL(64 * mean_square_error(64, CELLS), 4 / pi(), 1e-4);
}

/* S03: the overshoot tends to Si(pi) / pi - 1/2 of the jump, at x = pi / (2n). */
static void test_gibbs_overshoot_limit(void)
{
    CHECK_REL(si_pi(), 1.851937051982466, 1e-12);
    CHECK_REL(gibbs_limit(), overshoot_limit(), 1e-12);
    CHECK_REL(overshoot_limit(), 0.0895, 1e-3);
    GibbsPeak p = gibbs_peak(1000);
    CHECK_REL(p.overshoot, overshoot_limit(), 1e-3);
    CHECK_REL(p.x, pi() / 2000, 1e-6);
    CHECK_REL(p.value, square_partial_sum(1000, pi() / 2000), 1e-12);
    CHECK_REL(gibbs_peak(100).overshoot, overshoot_limit(), 1e-3);
    CHECK_REL(gibbs_peak(10000).overshoot, overshoot_limit(), 1e-3);
}

/* S03: the excess of the overshoot over its limit is 1 / (24 n^2) to leading order. */
static void test_gibbs_excess_falls_as_n_squared(void)
{
    double e100 = gibbs_peak(100).overshoot - overshoot_limit();
    double e1000 = gibbs_peak(1000).overshoot - overshoot_limit();
    CHECK_REL(log10(e100 / e1000), 2.0, 0.02);
    CHECK_REL(24 * 100.0 * 100.0 * e100, 1.0, 0.01);
}

/* S03: at pi / 2 the partial sums converge (Leibniz), next to the jump the peak stays. */
static void test_pointwise_convergence_away_from_the_jump(void)
{
    const int ns[3] = {10, 100, 1000};
    for (int i = 0; i < 3; i++) {
        int n = ns[i];
        CHECK_LE(fabs(square_partial_sum(n, pi() / 2) - 1), 4 / (pi() * (2.0 * n + 1)));
        CHECK(gibbs_peak(n).value - 1 >= 0.17);
    }
}

int main(void)
{
    RUN(test_square_wave_coefficients);
    RUN(test_parseval_mean_square_error);
    RUN(test_gibbs_overshoot_limit);
    RUN(test_gibbs_excess_falls_as_n_squared);
    RUN(test_pointwise_convergence_away_from_the_jump);
    RUN(test_worse_keeps_nan);
    CHECK_DONE();
}
