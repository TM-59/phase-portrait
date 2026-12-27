/* Period doubling of maps with one maximum. */
#include "doubling.h"

#include <math.h>

static const double PI = 3.14159265358979323846;

MapValue logistic_map(double x, double r)
{
    return (MapValue){r * x * (1 - x), r * (1 - 2 * x), x * (1 - x), -2 * r, 1 - 2 * x};
}

MapValue sine_map(double x, double r)
{
    double s = sin(PI * x), c = PI * cos(PI * x);
    return (MapValue){r * s, r * c, s, -r * PI * PI * s, c};
}

int cycle_solve(MapFamily f, int period, double multiplier, double *x, double *r)
{
    double x0 = *x, r0 = *r, before = INFINITY;
    for (int step = 0; step < 100; step++) {
        /* The iterate y of x0 and its derivatives by x0, r, x0 x0 and x0 r. */
        double y = x0, a = 1, b = 0, c = 0, e = 0;
        for (int k = 0; k < period; k++) {
            MapValue m = f(y, r0);
            e = (m.fxx * b + m.fxr) * a + m.fx * e;
            c = m.fxx * a * a + m.fx * c;
            b = m.fx * b + m.fr;
            a = m.fx * a;
            y = m.f;
        }
        /* Solve y - x0 = 0 and a - multiplier = 0 to first order. */
        double g1 = y - x0, g2 = a - multiplier, det = (a - 1) * e - b * c;
        double dx = -(g1 * e - g2 * b) / det, dr = -((a - 1) * g2 - c * g1) / det;
        if (!isfinite(dx) || !isfinite(dr)) {
            return -1;
        }
        x0 += dx;
        r0 += dr;
        /* Stop at the level of rounding: a small step that no longer shrinks. */
        double size = fabs(dx) + fabs(dr);
        if (size < 1e-9 && size >= before / 2) {
            *x = x0;
            *r = r0;
            return 0;
        }
        before = size;
    }
    return -1;
}

/* Newton's method in r alone for f^period(1/2) = 1/2, where the multiplier is 0. */
static int superstable_solve(MapFamily f, int period, double *r)
{
    double r0 = *r, before = INFINITY;
    for (int step = 0; step < 100; step++) {
        double y = 0.5, b = 0;
        for (int k = 0; k < period; k++) {
            MapValue m = f(y, r0);
            b = m.fx * b + m.fr;
            y = m.f;
        }
        double dr = -(y - 0.5) / b;
        if (!isfinite(dr)) {
            return -1;
        }
        r0 += dr;
        if (fabs(dr) < 1e-9 && fabs(dr) >= before / 2) {
            *r = r0;
            return 0;
        }
        before = fabs(dr);
    }
    return -1;
}

int period_doubling(MapFamily f, double superstable, int count, double bifurcation[])
{
    enum { PARTS = 8 };
    double middle = superstable;
    if (count > 16) {
        return 0;
    }
    for (int n = 0; n < count; n++) {
        int period = 1 << n;
        double x = 0.5, r = middle;
        /* From the superstable cycle follow the multiplier from 0 to -1. */
        for (int k = 1; k <= PARTS; k++) {
            if (cycle_solve(f, period, -(double)k / PARTS, &x, &r) != 0) {
                return n;
            }
        }
        if (r <= middle || (n > 0 && r <= bifurcation[n - 1])) {
            return n;
        }
        bifurcation[n] = r;
        /* A first guess for the next superstable cycle; its factor only has to be roughly right. */
        double guess = r + (r - middle) / 4.5;
        if (superstable_solve(f, 2 * period, &guess) != 0 || guess <= r) {
            return n + 1;
        }
        middle = guess;
    }
    return count;
}

int attractor_period(MapFamily f, double r, int limit)
{
    double x = 0.5;
    for (long k = 0; k < 200000; k++) {
        x = f(x, r).f;
    }
    double y = x;
    for (int p = 1; p <= limit; p++) {
        y = f(y, r).f;
        if (fabs(y - x) < 1e-9) {
            return p;
        }
    }
    return 0;
}

double map_lyapunov(MapFamily f, double r, double x0, long n)
{
    double x = x0, sum = 0;
    for (int k = 0; k < 1000; k++) {
        x = f(x, r).f;
    }
    for (long k = 0; k < n; k++) {
        MapValue m = f(x, r);
        sum += log(fabs(m.fx));
        x = m.f;
    }
    return sum / n;
}
