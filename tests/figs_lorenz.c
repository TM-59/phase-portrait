/* The figures of docs/theory/04-lorenz.md. */
#include "../src/lorenz.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

static const Lorenz CLASSIC = {10, 28, 8.0 / 3};
static const double H = 0.002, REFERENCE = 0.90566;

static void run(double x[3], double time)
{
    for (long k = lround(time / H); k > 0; k--) {
        lorenz_step(&CLASSIC, H, x, 0, NULL);
    }
}

/* S10: x against z over 50 time units. */
static int attractor(void)
{
    enum { M = 5000 };
    static double px[M + 1], pz[M + 1];
    double x[3] = {1, 1, 1}, c = sqrt(CLASSIC.beta * (CLASSIC.rho - 1));
    double cx[2] = {-c, c}, cz[2] = {CLASSIC.rho - 1, CLASSIC.rho - 1};
    run(x, 50);
    for (int k = 0; k <= M; k++) {
        px[k] = x[0];
        pz[k] = x[2];
        run(x, 0.01);
    }
    Series s[2] = {{"orbit over 50 time units", px, pz, M + 1, "#1f77b4", SVG_LINE},
                   {"fixed points C- and C+", cx, cz, 2, "#d62728", SVG_DOTS}};
    Chart ch = {"Lorenz attractor, sigma = 10, rho = 28, beta = 8/3", "x", "z", -20, 20, 0, 50, NULL,
                0, 0};
    return svg_plot(fig_path("lorenz-attractor.svg"), &ch, s, 2);
}

/* S11: the running estimate of the largest exponent from three starts. */
static int exponent(void)
{
    enum { M = 40 };
    static const double starts[3][3] = {{1, 1, 1}, {-5, 3, 20}, {0.1, -8, 35}};
    static const char *colors[3] = {"#1f77b4", "#2ca02c", "#d62728"};
    static const char *names[3] = {"from (1, 1, 1)", "from (-5, 3, 20)", "from (0.1, -8, 35)"};
    static double t[M + 1], l1[3][M + 1], lx[2] = {1, 4}, ly[2];
    Series s[4];
    ly[0] = ly[1] = REFERENCE;
    s[0] = (Series){"reference 0.90566", lx, ly, 2, "#555555", SVG_LINE};
    for (int k = 0; k < 3; k++) {
        double x[3] = {starts[k][0], starts[k][1], starts[k][2]}, sum[3] = {0}, done = 0;
        run(x, 50);
        for (int i = 0; i <= M; i++) {
            double e[3], T = pow(10, 1 + 3.0 * i / M), part = round((T - done) / 0.02) * 0.02;
            /* The transient of 1 lets the tangent vectors align again; it moves the state as well. */
            lorenz_exponents(&CLASSIC, H, 1, part, x, e);
            done += part;
            for (int j = 0; j < 3; j++) {
                sum[j] += e[j] * part;
            }
            t[i] = log10(done);
            l1[k][i] = sum[0] / done;
        }
        fprintf(values,
                "| lorenz exponent | %s, T = %.0f | exponents %.5f, %.5f, %.5f, sum %.6f (-41/3 = "
                "%.6f) |\n",
                names[k], done, sum[0] / done, sum[1] / done, sum[2] / done,
                (sum[0] + sum[1] + sum[2]) / done, -41.0 / 3);
        s[k + 1] = (Series){names[k], t, l1[k], M + 1, colors[k], SVG_LINE};
    }
    Chart ch = {"Largest Lyapunov exponent from an orbit of length T", "log10 T", "estimate", 1, 4,
                0.7, 1.2, NULL, 0, 0};
    return svg_plot(fig_path("lorenz-exponent.svg"), &ch, s, 4);
}

/* S12: the distance of four pairs of orbits. */
static int separation(void)
{
    enum { M = 350, PAIRS = 4 };
    static const char *colors[PAIRS] = {"#1f77b4", "#2ca02c", "#d62728", "#9467bd"};
    static const char *names[PAIRS] = {"pair 1", "pair 2", "pair 3", "pair 4"};
    static double t[M + 1], d[PAIRS][M + 1], lx[2] = {0, 28}, ly[2];
    double x[3] = {1, 1, 1};
    Series s[PAIRS + 1];
    ly[0] = -10;
    ly[1] = -10 + 28 * REFERENCE / log(10);
    s[0] = (Series){"slope 0.90566 / ln 10", lx, ly, 2, "#555555", SVG_LINE};
    run(x, 50);
    for (int p = 0; p < PAIRS; p++) {
        double a[3] = {x[0], x[1], x[2]}, b[3] = {x[0] + 1e-10, x[1], x[2]};
        for (int k = 0; k <= M; k++) {
            t[k] = 0.1 * k;
            d[p][k] = log10(hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]));
            run(a, 0.1);
            run(b, 0.1);
        }
        s[p + 1] = (Series){names[p], t, d[p], M + 1, colors[p], SVG_LINE};
        run(x, 20);
    }
    Chart ch = {"Distance of orbits that start 1e-10 apart", "t", "log10 of the distance", 0, 35, -12,
                4, NULL, 0, 0};
    return svg_plot(fig_path("lorenz-separation.svg"), &ch, s, PAIRS + 1);
}

int figs_lorenz(void)
{
    return attractor() | exponent() | separation();
}
