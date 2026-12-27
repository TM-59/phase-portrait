/* Period doubling against theory: docs/theory/05-period-doubling.md (S13-S15). The bifurcation points
 * are those of OEIS A086180, A086181 and A098587 and Feigenbaum's constant that of A006890, written
 * down before the first run. */
#include "../src/doubling.h"
#include "check.h"

#include <math.h>

enum { COUNT = 11 };
static const double DELTA = 4.669201609102990;

/* S13: the fixed point is 1 - 1/r with the multiplier 2 - r; the cycle of period 2 has the multiplier
 * 4 + 2r - r^2. */
static void test_first_bifurcations_are_known_exactly(void)
{
    double b[3] = {NAN, NAN, NAN};
    CHECK(period_doubling(logistic_map, 2, 3, b) == 3);
    CHECK_REL(b[0], 3, 1e-12);
    CHECK_REL(b[1], 1 + sqrt(6), 1e-12);
    CHECK_REL(b[2], 3.544090359551922, 1e-12);
    double x = 0.7, r = 2.7;
    CHECK(cycle_solve(logistic_map, 1, -0.9, &x, &r) == 0);
    CHECK_REL(r, 2.9, 1e-12);
    CHECK_REL(x, 1 - 1 / 2.9, 1e-12);
    x = 0.5;
    r = 3.24;
    CHECK(cycle_solve(logistic_map, 2, 0, &x, &r) == 0);
    CHECK_REL(r, 1 + sqrt(5), 1e-12);
}

/* S13: between two bifurcations an orbit settles on a cycle of the period 2^n. */
static void test_attractor_has_the_period_between_the_bifurcations(void)
{
    double b[7] = {NAN, NAN, NAN, NAN, NAN, NAN, NAN};
    CHECK(period_doubling(logistic_map, 2, 7, b) == 7);
    for (int n = 1; n < 7; n++) {
        double r = b[n - 1] + 0.5 * (b[n] - b[n - 1]);
        CHECK(attractor_period(logistic_map, r, 1024) == 1 << n);
    }
    CHECK(attractor_period(logistic_map, 3.83, 1024) == 3);
    CHECK(attractor_period(logistic_map, 4 - 1e-6, 1024) == 0);
}

/* The ratios (b[n] - b[n - 1]) / (b[n + 1] - b[n]) for n = 1 .. COUNT - 2. */
static void ratios(MapFamily f, double superstable, double d[COUNT])
{
    double b[COUNT];
    for (int n = 0; n < COUNT; n++) {
        b[n] = d[n] = NAN;
    }
    CHECK(period_doubling(f, superstable, COUNT, b) == COUNT);
    for (int n = 1; n < COUNT - 1; n++) {
        d[n] = (b[n] - b[n - 1]) / (b[n + 1] - b[n]);
        printf("  period %4d: r = %.15f, ratio %.9f\n", 1 << n, b[n], d[n]);
    }
}

/* S14: all ratios but the first are within 0.5 % of 4.669 for the logistic map, all but the first two
 * for the sine map, and the last is Feigenbaum's constant. */
static void test_ratios_tend_to_feigenbaums_constant(void)
{
    double d[COUNT];
    ratios(logistic_map, 2, d);
    for (int n = 2; n < COUNT - 1; n++) {
        CHECK_REL(d[n], 4.669, 0.005);
    }
    CHECK_REL(d[COUNT - 2], DELTA, 1e-6);
    ratios(sine_map, 0.5, d);
    for (int n = 3; n < COUNT - 1; n++) {
        CHECK_REL(d[n], 4.669, 0.005);
    }
    CHECK_REL(d[COUNT - 2], DELTA, 1e-6);
}

/* S14: the bifurcations accumulate at r = 3.56994567... */
static void test_bifurcations_accumulate(void)
{
    double b[COUNT];
    for (int n = 0; n < COUNT; n++) {
        b[n] = NAN;
    }
    CHECK(period_doubling(logistic_map, 2, COUNT, b) == COUNT);
    double last = b[COUNT - 1], step = last - b[COUNT - 2];
    CHECK_REL(last + step / (DELTA - 1), 3.569945671870945, 1e-10);
}

/* S15: ln 2 at r = 4, half the logarithm of the multiplier on a cycle of period 2. */
static void test_lyapunov_exponent(void)
{
    CHECK_REL(map_lyapunov(logistic_map, 4, 0.3, 1000000), log(2), 1e-3);
    CHECK_REL(map_lyapunov(logistic_map, 3.2, 0.3, 10000), 0.5 * log(4 + 2 * 3.2 - 3.2 * 3.2), 1e-9);
    CHECK_REL(map_lyapunov(logistic_map, 2.5, 0.3, 10000), log(0.5), 1e-9);
    CHECK(map_lyapunov(logistic_map, 3.83, 0.3, 100000) < 0); /* the window of period 3 */
    CHECK(map_lyapunov(logistic_map, 3.9, 0.3, 100000) > 0);
}

int main(void)
{
    RUN(test_first_bifurcations_are_known_exactly);
    RUN(test_attractor_has_the_period_between_the_bifurcations);
    RUN(test_ratios_tend_to_feigenbaums_constant);
    RUN(test_bifurcations_accumulate);
    RUN(test_lyapunov_exponent);
    CHECK_DONE();
}
