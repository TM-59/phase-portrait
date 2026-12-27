/* The Lorenz system and its Lyapunov exponents. */
#include "lorenz.h"

#include <math.h>

/* dx = f(x) and dv = Df(x) v for each tangent vector. */
static void field(const Lorenz *p, int count, double s[4][3], double d[4][3])
{
    double x = s[0][0], y = s[0][1], z = s[0][2];
    d[0][0] = p->sigma * (y - x);
    d[0][1] = x * (p->rho - z) - y;
    d[0][2] = x * y - p->beta * z;
    for (int k = 1; k <= count; k++) {
        double u = s[k][0], v = s[k][1], w = s[k][2];
        d[k][0] = p->sigma * (v - u);
        d[k][1] = (p->rho - z) * u - v - x * w;
        d[k][2] = y * u + x * v - p->beta * w;
    }
}

void lorenz_step(const Lorenz *p, double h, double x[3], int count, double v[][3])
{
    static const double at[4] = {0, 0.5, 0.5, 1}, weight[4] = {1, 2, 2, 1};
    double s0[4][3], s[4][3], d[4][3] = {{0}}, sum[4][3] = {{0}};
    for (int i = 0; i < 3; i++) {
        s0[0][i] = x[i];
        for (int k = 1; k <= count; k++) {
            s0[k][i] = v[k - 1][i];
        }
    }
    for (int stage = 0; stage < 4; stage++) {
        for (int k = 0; k <= count; k++) {
            for (int i = 0; i < 3; i++) {
                s[k][i] = s0[k][i] + at[stage] * h * d[k][i];
            }
        }
        field(p, count, s, d);
        for (int k = 0; k <= count; k++) {
            for (int i = 0; i < 3; i++) {
                sum[k][i] += weight[stage] * d[k][i];
            }
        }
    }
    for (int i = 0; i < 3; i++) {
        x[i] = s0[0][i] + h / 6 * sum[0][i];
        for (int k = 1; k <= count; k++) {
            v[k - 1][i] = s0[k][i] + h / 6 * sum[k][i];
        }
    }
}

double lorenz_critical_rho(double sigma, double beta)
{
    return sigma * (sigma + beta + 3) / (sigma - beta - 1);
}

/* Gram-Schmidt: makes the vectors orthonormal and adds the logarithms of their lengths to sum. */
static void orthonormalise(double v[3][3], double sum[3])
{
    for (int k = 0; k < 3; k++) {
        for (int j = 0; j < k; j++) {
            double dot = v[k][0] * v[j][0] + v[k][1] * v[j][1] + v[k][2] * v[j][2];
            for (int i = 0; i < 3; i++) {
                v[k][i] -= dot * v[j][i];
            }
        }
        double r = sqrt(v[k][0] * v[k][0] + v[k][1] * v[k][1] + v[k][2] * v[k][2]);
        for (int i = 0; i < 3; i++) {
            v[k][i] /= r;
        }
        sum[k] += log(r);
    }
}

void lorenz_exponents(const Lorenz *p, double h, double transient, double T, double x[3],
                      double lambda[3])
{
    enum { EVERY = 10 };
    double v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, sum[3];
    long skip = lround(transient / (EVERY * h)), blocks = lround(T / (EVERY * h));
    for (long b = -skip; b < blocks; b++) {
        if (b <= 0) {
            sum[0] = sum[1] = sum[2] = 0;
        }
        for (int i = 0; i < EVERY; i++) {
            lorenz_step(p, h, x, 3, v);
        }
        orthonormalise(v, sum);
    }
    for (int k = 0; k < 3; k++) {
        lambda[k] = sum[k] / (blocks * EVERY * h);
    }
}

double lorenz_separation_time(const Lorenz *p, double h, const double x[3], double d0, double d1,
                              double d2)
{
    double a[3] = {x[0], x[1], x[2]}, b[3] = {x[0] + d0, x[1], x[2]}, start = -1;
    for (long k = 1; k * h <= 1000; k++) {
        lorenz_step(p, h, a, 0, 0);
        lorenz_step(p, h, b, 0, 0);
        double d = hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]);
        if (start < 0 && d >= d1) {
            start = k * h;
        }
        if (d >= d2) {
            return k * h - start;
        }
    }
    return -1;
}
