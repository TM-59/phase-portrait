/* Picard iteration against theory: docs/theory/02-picard.md (S04-S06). The Taylor polynomials, the
 * exact solutions and the bounds are written out here again, independently of src/picard.c. */
#include "../src/picard.h"
#include "check.h"

#include <math.h>

enum { N = PICARD_NODES, STEPS = 20 };

static double growth(double t, double y)
{
    (void)t;
    return y;
}

static double square(double t, double y)
{
    (void)t;
    return y * y;
}

static double root(double t, double y)
{
    (void)t;
    return 2 * sqrt(fabs(y));
}

static double factorial(int n)
{
    double p = 1;
    for (int k = 2; k <= n; k++) {
        p *= k;
    }
    return p;
}

/* 1 + t + ... + t^n / n!, summed from the small terms. */
static double taylor(double t, int n)
{
    double sum = 0;
    for (int k = n; k >= 0; k--) {
        sum += pow(t, k) / factorial(k);
    }
    return sum;
}

/* The points are increasing from 0 to T, and a step integrates polynomials exactly. */
static void test_picard_integration(void)
{
    double t[N], phi[N], worst = 0;
    picard_nodes(2, t);
    CHECK(t[0] == 0 && fabs(t[N - 1] - 2) < 1e-15);
    for (int i = 1; i < N; i++) {
        CHECK(t[i] > t[i - 1]);
    }
    for (int k = 0; k <= 32; k++) { /* y' = y with phi = t^k gives 3 + t^(k + 1) / (k + 1) */
        for (int i = 0; i < N; i++) {
            phi[i] = pow(t[i] / 2, k);
        }
        picard_step(growth, 2, 3, phi, phi);
        for (int i = 0; i < N; i++) {
            worst = worse(worst, fabs(phi[i] - 3 - 2 * pow(t[i] / 2, k + 1) / (k + 1)));
        }
    }
    CHECK_LE(worst, 1e-13);
}

/* S04: from phi_0 = 1 the iterates of y' = y are the Taylor polynomials of e^t. */
static void test_iterates_are_taylor_polynomials(void)
{
    double t[N], phi[N], worst = 0;
    picard_nodes(1, t);
    for (int i = 0; i < N; i++) {
        phi[i] = 1;
    }
    for (int n = 1; n <= STEPS; n++) {
        picard_step(growth, 1, 1, phi, phi);
        for (int i = 0; i < N; i++) {
            worst = worse(worst, fabs(phi[i] - taylor(t[i], n)));
        }
    }
    CHECK_LE(worst, 1e-13);
}

/* S04: the error at every node is at most (e^T - 1) t^n / n!, and at most t^n / n! for T = 1, n >= 1.
 * The excess over the bound may only be rounding. */
static void test_error_stays_below_the_factorial_bound(void)
{
    for (int T = 1; T <= 2; T++) {
        double t[N], phi[N], excess = 0, plain = 0, last = 0;
        picard_nodes(T, t);
        for (int i = 0; i < N; i++) {
            phi[i] = 1;
        }
        for (int n = 0; n <= STEPS; n++) {
            last = 0;
            for (int i = 0; i < N; i++) {
                double error = fabs(phi[i] - exp(t[i])), b = pow(t[i], n) / factorial(n);
                excess = worse(excess, error - (exp(T) - 1) * b);
                CHECK(fabs(picard_bound(exp(T) - 1, 1, t[i], n) - (exp(T) - 1) * b) <= 1e-13);
                if (T == 1 && n >= 1) {
                    plain = worse(plain, error - b);
                }
                last = worse(last, error);
            }
            picard_step(growth, T, 1, phi, phi);
        }
        CHECK_LE(excess, 1e-13);
        CHECK_LE(plain, 1e-13);
        CHECK_LE(last, 1e-12); /* 2^21 / 21! = 4e-14 */
    }
}

/* S05: y' = y^2, y(0) = 1 on [0, 1/4]: the iterates stay in |y - 1| <= 1, where L = 4, and converge
 * to 1 / (1 - t) within (4 t)^n / n!. */
static void test_nonlinear_equation_on_the_guaranteed_interval(void)
{
    double t[N], phi[N], excess = 0, away = 0, last = 0;
    picard_nodes(0.25, t);
    for (int i = 0; i < N; i++) {
        phi[i] = 1;
    }
    for (int n = 0; n <= STEPS; n++) {
        last = 0;
        for (int i = 0; i < N; i++) {
            double error = fabs(phi[i] - 1 / (1 - t[i]));
            excess = worse(excess, error - pow(4 * t[i], n) / factorial(n));
            away = worse(away, fabs(phi[i] - 1));
            last = worse(last, error);
        }
        picard_step(square, 0.25, 1, phi, phi);
    }
    CHECK_LE(excess, 1e-13);
    CHECK_LE(away, 1);
    CHECK_LE(last, 1e-12);
}

/* S06: y' = 2 sqrt|y|, y(0) = 0 has the solutions 0 and t^2, and the start decides the limit. */
static void test_without_lipschitz_the_start_decides(void)
{
    double t[N], zero[N] = {0}, phi[N], largest = 0, c = 1, p = 1, worst = 0, last = 0;
    picard_nodes(1, t);
    for (int i = 0; i < N; i++) {
        phi[i] = t[i];
    }
    for (int n = 1; n <= 40; n++) {
        picard_step(root, 1, 0, zero, zero);
        picard_step(root, 1, 0, phi, phi);
        p = p / 2 + 1; /* c t^p goes to 2 sqrt(c) t^(p / 2 + 1) / (p / 2 + 1) */
        c = 2 * sqrt(c) / p;
        last = 0;
        for (int i = 0; i < N; i++) {
            largest = worse(largest, fabs(zero[i]));
            worst = worse(worst, fabs(phi[i] - c * pow(t[i], p)));
            last = worse(last, fabs(phi[i] - t[i] * t[i]));
        }
    }
    CHECK(largest == 0);
    CHECK_LE(worst, 1e-3);
    CHECK_LE(last, 1e-3);
}

int main(void)
{
    RUN(test_picard_integration);
    RUN(test_iterates_are_taylor_polynomials);
    RUN(test_error_stays_below_the_factorial_bound);
    RUN(test_nonlinear_equation_on_the_guaranteed_interval);
    RUN(test_without_lipschitz_the_start_decides);
    CHECK_DONE();
}
