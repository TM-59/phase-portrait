/* Fourier series of the square wave and the Gibbs phenomenon. Theory: docs/theory/01-fourier-gibbs.md. */
#include "fourier.h"

#include <math.h>

#define PI 3.14159265358979323846

double square_wave(double x)
{
    double r = remainder(x, 2 * PI); /* in [-pi, pi] */
    if (r == 0 || fabs(r) == PI) {
        return 0;
    }
    return r > 0 ? 1 : -1;
}

/* Integral of g over (-pi, pi) by the three-point Gauss-Legendre rule on each of cells cells. */
static double integrate(double (*g)(double, const void *), const void *ctx, int cells)
{
    static const double node = 0.77459666924148337704; /* sqrt(3 / 5) */
    double h = 2 * PI / cells, sum = 0;
    for (int i = 0; i < cells; i++) {
        double mid = -PI + (i + 0.5) * h, half = h / 2;
        sum += half * (5 * g(mid - half * node, ctx) + 8 * g(mid, ctx) +
                       5 * g(mid + half * node, ctx)) / 9;
    }
    return sum;
}

typedef struct {
    double (*f)(double);
    int k, kind;
} Coefficient;

static double coefficient_integrand(double x, const void *ctx)
{
    const Coefficient *c = ctx;
    return c->f(x) * (c->kind == FOURIER_SIN ? sin(c->k * x) : cos(c->k * x));
}

double fourier_coefficient(double (*f)(double), int k, int kind, int cells)
{
    if (!f || k < 0 || cells < 2 || cells % 2) {
        return NAN;
    }
    Coefficient c = {f, k, kind};
    return integrate(coefficient_integrand, &c, cells) / PI;
}

double square_partial_sum(int n, double x)
{
    double sum = 0;
    for (int j = n; j >= 1; j--) { /* smallest terms first */
        sum += sin((2 * j - 1) * x) / (2 * j - 1);
    }
    return 4 / PI * sum;
}

static double error_integrand(double x, const void *ctx)
{
    double d = square_wave(x) - square_partial_sum(*(const int *)ctx, x);
    return d * d;
}

double mean_square_error(int n, int cells)
{
    if (n < 0 || cells < 2 || cells % 2) {
        return NAN;
    }
    return integrate(error_integrand, &n, cells);
}

GibbsPeak gibbs_peak(int n)
{
    GibbsPeak p = {NAN, NAN, NAN};
    if (n < 1) {
        return p;
    }
    /* S_n is unimodal on (0, pi / n): it rises to its maximum and falls (S03). */
    const double inv = 0.61803398874989484820; /* (sqrt 5 - 1) / 2 */
    double a = 0, b = PI / n;
    double c = b - inv * (b - a), d = a + inv * (b - a);
    double fc = square_partial_sum(n, c), fd = square_partial_sum(n, d);
    while (b - a > 1e-13 * (PI / n)) {
        if (fc > fd) {
            b = d;
            d = c;
            fd = fc;
            c = b - inv * (b - a);
            fc = square_partial_sum(n, c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + inv * (b - a);
            fd = square_partial_sum(n, d);
        }
    }
    p.x = (a + b) / 2;
    p.value = square_partial_sum(n, p.x);
    p.overshoot = (p.value - 1) / 2;
    return p;
}

double gibbs_limit(void)
{
    /* Si(pi) = sum_k (-1)^k pi^(2k+1) / ((2k+1) (2k+1)!); the terms fall below 1e-17 by k = 15. */
    double term = PI, si = 0; /* term = (-1)^k pi^(2k+1) / (2k+1)! */
    for (int k = 0; k < 30; k++) {
        si += term / (2 * k + 1);
        term *= -PI * PI / ((2.0 * k + 2) * (2.0 * k + 3));
    }
    return si / PI - 0.5;
}
