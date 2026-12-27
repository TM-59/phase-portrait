/* The figures of docs/theory/02-picard.md. */
#include "../src/picard.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>

enum { N = PICARD_NODES, SHOWN = 5 };

static const char *COLORS[SHOWN] = {"#2ca02c", "#1f77b4", "#9467bd", "#ff7f0e", "#d62728"};
static const char *NAMES[SHOWN] = {"n = 0", "n = 1", "n = 2", "n = 3", "n = 4"};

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

/* The iterates 0 to 4 from phi (which is overwritten) and the exact solution y. */
static int iterates(const char *file, OdeRhs f, double T, double *phi, const double *y,
                    const char *solution, Chart c)
{
    static double t[N], it[SHOWN][N];
    Series s[SHOWN + 1];
    double y0 = phi[0];
    picard_nodes(T, t);
    for (int n = 0; n < SHOWN; n++) {
        for (int i = 0; i < N; i++) {
            it[n][i] = phi[i];
        }
        s[n] = (Series){NAMES[n], t, it[n], N, COLORS[n], SVG_LINE};
        picard_step(f, T, y0, phi, phi);
    }
    s[SHOWN] = (Series){solution, t, y, N, "#222222", SVG_DOTS};
    return svg_plot(fig_path(file), &c, s, SHOWN + 1);
}

/* S04: log10 of the largest error on [0, 1] against n. */
static int error(void)
{
    enum { M = 20 };
    static double t[N], phi[N], n[M + 1], e[M + 1], b[M + 1];
    picard_nodes(1, t);
    for (int i = 0; i < N; i++) {
        phi[i] = 1;
    }
    for (int k = 0; k <= M; k++) {
        double worst = 0;
        for (int i = 0; i < N; i++) {
            worst = fmax(worst, fabs(phi[i] - exp(t[i])));
        }
        n[k] = k;
        e[k] = log10(worst);
        b[k] = log10(picard_bound(1, 1, 1, k));
        fprintf(values, "| picard error | n = %d | largest error on [0, 1] %.3e, 1 / n! = %.3e |\n", k,
                worst, picard_bound(1, 1, 1, k));
        picard_step(growth, 1, 1, phi, phi);
    }
    Series s[2] = {{"1 / n!", n, b, M + 1, "#555555", SVG_LINE},
                   {"largest error of the n-th iterate", n, e, M + 1, "#d62728", SVG_DOTS}};
    Chart c = {"Error of Picard's iterates for y' = y on [0, 1]", "n", "log10 of the error", 0, 20,
               -20, 2, NULL, 0, 0};
    return svg_plot(fig_path("picard-error.svg"), &c, s, 2);
}

int figs_picard(void)
{
    double t[N], phi[N], y[N];
    picard_nodes(2, t);
    for (int i = 0; i < N; i++) {
        phi[i] = 1;
        y[i] = exp(t[i]);
    }
    int bad = iterates("picard-iterates.svg", growth, 2, phi, y, "e^t",
                       (Chart){"Picard iterates of y' = y, y(0) = 1", "t", "y", 0, 2, 0, 8, NULL, 0, 4});
    picard_nodes(0.6, t);
    for (int i = 0; i < N; i++) {
        phi[i] = 1;
        y[i] = 1 / (1 - t[i]);
    }
    bad |= iterates("picard-square.svg", square, 0.6, phi, y, "1 / (1 - t)",
                    (Chart){"Picard iterates of y' = y^2, y(0) = 1", "t", "y", 0, 0.6, 0.9, 2.6,
                            "h = 1/4", 0.25, 0});
    picard_nodes(1, t);
    for (int i = 0; i < N; i++) {
        phi[i] = t[i];
        y[i] = t[i] * t[i];
    }
    bad |= iterates("picard-root.svg", root, 1, phi, y, "t^2",
                    (Chart){"Iterates of y' = 2 sqrt|y|, y(0) = 0, from y = t", "t", "y", 0, 1, 0, 1.4,
                            NULL, 0, 0});
    return bad | error();
}
