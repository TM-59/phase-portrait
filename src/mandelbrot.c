/* The Mandelbrot set and its area. */
#include "mandelbrot.h"

#include <math.h>
#include <stdlib.h>

static const double PI = 3.14159265358979323846;

int mandelbrot_escape(double re, double im, int limit)
{
    double x = 0, y = 0, x2 = 0, y2 = 0, seen_x = 0, seen_y = 0;
    int next = 8;
    for (int n = 1; n <= limit; n++) {
        y = 2 * x * y + im;
        x = x2 - y2 + re;
        x2 = x * x;
        y2 = y * y;
        if (x2 + y2 > 4) {
            return n;
        }
        /* An orbit that comes back to exactly the same numbers repeats for ever. */
        if (x == seen_x && y == seen_y) {
            return 0;
        }
        if (n == next) {
            seen_x = x;
            seen_y = y;
            next *= 2;
        }
    }
    return 0;
}

int mandelbrot_bulb(double re, double im)
{
    double u = re - 0.25, q = u * u + im * im;
    if (q * (q + u) < im * im / 4) {
        return 1;
    }
    return (re + 1) * (re + 1) + im * im < 1.0 / 16 ? 2 : 0;
}

/* A random number in [0, 1): splitmix64. */
static double uniform(uint64_t *state)
{
    uint64_t z = (*state += 0x9e3779b97f4a7c15u);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9u;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebu;
    return (double)((z ^ (z >> 31)) >> 11) / 9007199254740992.0;
}

MandelbrotArea mandelbrot_area(int n, int limit, int grids, uint64_t seed)
{
    double h = 1.25 / n, mean = 0, squares = 0, late = 0;
    double cell = 2 * h * h * 2; /* cells of width 2 h and height h, and the mirror image */
    for (int g = 1; g <= grids; g++) {
        double sx = uniform(&seed), sy = uniform(&seed);
        long inside = 0, slow = 0;
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) {
                double re = -2 + 2 * h * (i + sx), im = h * (j + sy);
                if (mandelbrot_bulb(re, im)) {
                    inside++;
                    continue;
                }
                int e = mandelbrot_escape(re, im, limit);
                inside += e == 0;
                slow += e > limit / 2;
            }
        }
        double area = inside * cell, d = area - mean;
        mean += d / g;
        squares += d * (area - mean);
        late += slow * cell / grids;
    }
    double spread = sqrt(squares / (grids - 1) / grids);
    return (MandelbrotArea){mean, spread, late, 3 * spread + late};
}

int mandelbrot_laurent(int count, double b[])
{
    /* beta(n, m) with p_n(psi(z)) = z^(2^n) (beta(n, 0) + beta(n, 1) / z + ...), where p_n(c) is z_{n+1}
     * and psi the map. p_{n+1} = p_n^2 + c gives beta(n, m) from beta(n + 1, m). */
    int levels = 1;
    while ((2 << levels) - 1 <= count) {
        levels++;
    }
    double *beta = calloc((size_t)(levels + 1) * (count + 1), sizeof *beta);
    if (!beta) {
        return -1;
    }
#define BETA(n, m) beta[(size_t)(n) * (count + 1) + (m)]
    for (int n = 0; n <= levels; n++) {
        BETA(n, 0) = 1;
    }
    for (int m = 1; m <= count; m++) {
        for (int n = levels - 1; n >= 0; n--) {
            int first = (2 << n) - 1; /* 2^(n + 1) - 1; beta(n, m) = 0 for 0 < m < first */
            if (m < first) {
                continue;
            }
            double sum = BETA(n + 1, m) - BETA(0, m - first);
            for (int k = first; k <= m - first; k++) {
                sum -= BETA(n, k) * BETA(n, m - k);
            }
            BETA(n, m) = sum / 2;
        }
        b[m - 1] = BETA(0, m);
    }
#undef BETA
    free(beta);
    return 0;
}

double mandelbrot_area_bound(int count, const double b[])
{
    double sum = 0;
    for (int m = count - 1; m >= 1; m--) {
        sum += m * b[m] * b[m];
    }
    return PI * (1 - sum);
}
