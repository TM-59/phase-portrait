/* The Lorenz system against theory: docs/theory/04-lorenz.md (S10-S12). The reference values and
 * their uncertainty are those of Viswanath's thesis; they were written down before the first run. */
#include "../src/lorenz.h"
#include "check.h"

#include <math.h>
#include <stddef.h>

static const Lorenz CLASSIC = {10, 28, 8.0 / 3};
static const double H = 0.002;

/* S10: volumes shrink at the constant rate sigma + 1 + beta, along any orbit. */
static void test_volume_shrinks_at_the_constant_rate(void)
{
    double x[3] = {1, 1, 1}, v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (int k = 0; k < 500; k++) { /* time 1 */
        lorenz_step(&CLASSIC, H, x, 3, v);
    }
    double det = v[0][0] * (v[1][1] * v[2][2] - v[1][2] * v[2][1]) -
                 v[0][1] * (v[1][0] * v[2][2] - v[1][2] * v[2][0]) +
                 v[0][2] * (v[1][0] * v[2][1] - v[1][1] * v[2][0]);
    CHECK_REL(log(fabs(det)), -(10 + 1 + 8.0 / 3), 1e-4);
}

/* The largest distance from C+ in the time interval (from, to) of an orbit that starts 1e-3 away. */
static double wobble(double rho, double from, double to)
{
    const Lorenz p = {10, rho, 8.0 / 3};
    double c = sqrt(p.beta * (rho - 1)), x[3] = {c + 1e-3, c, rho - 1}, far = 0;
    for (long k = 0; k * H < to; k++) {
        lorenz_step(&p, H, x, 0, NULL);
        if (k * H >= from) {
            far = worse(far, hypot(hypot(x[0] - c, x[1] - c), x[2] - (rho - 1)));
        }
    }
    return far;
}

/* S10: C+ is a fixed point that loses its stability at rho = 470 / 19, where the characteristic
 * polynomial l^3 + a2 l^2 + a1 l + a0 has a2 a1 = a0. */
static void test_fixed_points_lose_stability_at_the_critical_rho(void)
{
    double rho = lorenz_critical_rho(10, 8.0 / 3), beta = 8.0 / 3;
    CHECK_REL(rho, 470.0 / 19, 1e-14);
    CHECK_REL((10 + beta + 1) * beta * (rho + 10), 2 * beta * 10 * (rho - 1), 1e-14);
    double c = sqrt(beta * 27), x[3] = {c, c, 27};
    lorenz_step(&CLASSIC, H, x, 0, NULL);
    CHECK_LE(fabs(x[0] - c) + fabs(x[1] - c) + fabs(x[2] - 27), 1e-13);
    CHECK_LE(wobble(24, 90, 100), 0.5 * wobble(24, 0, 10));
    CHECK_LE(2 * wobble(25.5, 0, 10), wobble(25.5, 90, 100));
}

/* S11: three starts, time 10^4 each. */
static void test_largest_exponent(void)
{
    const double starts[3][3] = {{1, 1, 1}, {-5, 3, 20}, {0.1, -8, 35}};
    double mean = 0;
    for (int s = 0; s < 3; s++) {
        double x[3] = {starts[s][0], starts[s][1], starts[s][2]}, l[3];
        lorenz_exponents(&CLASSIC, H, 50, 1e4, x, l);
        CHECK_REL(l[0], 0.906, 0.02);
        CHECK_LE(fabs(l[1]), 0.01);
        CHECK_REL(l[2], -14.57233, 0.002);
        CHECK_REL(l[0] + l[1] + l[2], -(10 + 1 + 8.0 / 3), 1e-4);
        mean += l[0] / 3;
    }
    CHECK_REL(mean, 0.90566, 0.01);
}

/* S11: for rho = 10 every orbit ends in a fixed point, and the largest exponent is the largest real
 * part of the eigenvalues there. */
static void test_exponent_is_negative_without_chaos(void)
{
    const Lorenz p = {10, 10, 8.0 / 3};
    /* the real root of l^3 + a2 l^2 + a1 l + a0; the pair has the real part -(a2 + root) / 2 */
    double a2 = 10 + p.beta + 1, a1 = p.beta * 20, a0 = 20 * p.beta * 9, l = -a2;
    for (int i = 0; i < 50; i++) {
        l -= (((l + a2) * l + a1) * l + a0) / ((3 * l + 2 * a2) * l + a1);
    }
    double x[3] = {1, 1, 1}, e[3];
    lorenz_exponents(&p, H, 50, 2000, x, e);
    CHECK_REL(e[0], -(a2 + l) / 2, 5e-3);
    CHECK_REL(e[2], l, 5e-3);
}

/* S12: 190 pairs of orbits, 1e-10 apart at the start; the rate at which the distance grows from 1e-8
 * to 1e-3. */
static void test_neighbours_separate_at_the_largest_exponent(void)
{
    double x[3] = {1, 1, 1}, total = 0;
    int reached = 0;
    for (int k = 0; k < 200; k++) {
        for (int i = 0; i < 2500; i++) { /* time 5 between the pairs, 50 before the first */
            lorenz_step(&CLASSIC, H, x, 0, NULL);
        }
        if (k < 10) {
            continue;
        }
        double t = lorenz_separation_time(&CLASSIC, H, x, 1e-10, 1e-8, 1e-3);
        reached += t > 0;
        total += t;
    }
    CHECK(reached == 190);
    CHECK_REL(190 * log(1e5) / total, 0.90566, 0.1);
}

int main(void)
{
    RUN(test_volume_shrinks_at_the_constant_rate);
    RUN(test_fixed_points_lose_stability_at_the_critical_rho);
    RUN(test_largest_exponent);
    RUN(test_exponent_is_negative_without_chaos);
    RUN(test_neighbours_separate_at_the_largest_exponent);
    CHECK_DONE();
}
