/* Regenerates the figures of docs/theory and the measured values quoted there:
 *   ./theory_figs docs/theory/figures
 * Every curve is computed by src/fourier.c; the other models are in tests/figs_*.c. */
#include "../src/fourier.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define PI 3.14159265358979323846

static const int CELLS = 20000;
static char dir[512];
FILE *values;

const char *fig_path(const char *name)
{
    static char buf[600];
    snprintf(buf, sizeof buf, "%s/%s", dir, name);
    return buf;
}

/* S01: b_k against k with the curve 4 / (pi k) through the odd k. */
static int coefficients(void)
{
    enum { K = 16, M = 200 };
    static double kx[K], by[K], cx[M + 1], cy[M + 1];
    for (int k = 1; k <= K; k++) {
        kx[k - 1] = k;
        by[k - 1] = fourier_coefficient(square_wave, k, FOURIER_SIN, CELLS);
        double a = fourier_coefficient(square_wave, k, FOURIER_COS, CELLS);
        if (k % 2) {
            fprintf(values, "| coefficients | k = %d | b_k = %.12f (4 / (pi k) = %.12f), a_k = %.1e |\n",
                    k, by[k - 1], 4 / (PI * k), a);
        } else {
            fprintf(values, "| coefficients | k = %d | b_k = %.1e (theory 0), a_k = %.1e |\n", k,
                    by[k - 1], a);
        }
    }
    for (int j = 0; j <= M; j++) {
        cx[j] = 1 + (K - 1) * (double)j / M;
        cy[j] = 4 / (PI * cx[j]);
    }
    Series s[2] = {{"4 / (pi k)", cx, cy, M + 1, "#555555", SVG_LINE},
                   {"b_k by quadrature", kx, by, K, "#1f77b4", SVG_DOTS}};
    Chart c = {"Sine coefficients of the square wave", "k", "b_k", 0, 16, -0.1, 1.4, NULL, 0, 8};
    return svg_plot(fig_path("coefficients.svg"), &c, s, 2);
}

/* S02: the square wave and the partial sums S_1, S_3, S_10. */
static int partial_sums(void)
{
    enum { M = 800, N = 3 };
    const int ns[N] = {1, 3, 10};
    const char *colors[N] = {"#2ca02c", "#1f77b4", "#d62728"};
    const char *names[N] = {"S_1", "S_3", "S_10"};
    static double x[M + 1], f[M + 1], y[N][M + 1];
    for (int j = 0; j <= M; j++) {
        x[j] = -PI + 2 * PI * j / M;
        f[j] = square_wave(x[j]);
        for (int k = 0; k < N; k++) {
            y[k][j] = square_partial_sum(ns[k], x[j]);
        }
    }
    Series s[N + 1];
    s[0] = (Series){"square wave", x, f, M + 1, "#222222", SVG_LINE};
    for (int k = 0; k < N; k++) {
        s[k + 1] = (Series){names[k], x, y[k], M + 1, colors[k], SVG_LINE};
    }
    Chart c = {"Partial sums of the square wave", "x", "f(x) and S_n(x)", -PI, PI, -1.5, 2.1,
               NULL, 0, 6};
    return svg_plot(fig_path("partial-sums.svg"), &c, s, N + 1);
}

/* S02: log10 of the mean-square error against log10 n, with 4 / (pi n). */
static int mean_square(void)
{
    enum { N = 8 };
    static double nx[N], ey[N], lx[2], ly[2];
    for (int k = 0; k < N; k++) {
        int n = 1 << k;
        double e = mean_square_error(n, CELLS);
        nx[k] = log10(n);
        ey[k] = log10(e);
        fprintf(values, "| mean square | n = %d | E_n = %.12f, 4 / (pi n) = %.12f, n E_n = %.9f |\n",
                n, e, 4 / (PI * n), n * e);
    }
    lx[0] = 0;
    lx[1] = log10(1 << (N - 1));
    ly[0] = log10(4 / PI);
    ly[1] = log10(4 / (PI * (1 << (N - 1))));
    Series s[2] = {{"4 / (pi n), slope -1", lx, ly, 2, "#555555", SVG_LINE},
                   {"E_n by quadrature", nx, ey, N, "#1f77b4", SVG_DOTS}};
    Chart c = {"Mean-square error of the partial sums", "log10 n", "log10 E_n", 0, 0, 0, 0, NULL,
               0, 0};
    return svg_plot(fig_path("mean-square.svg"), &c, s, 2);
}

/* S03: S_n against n x / pi near the jump; the peaks coincide. */
static int gibbs_zoom(void)
{
    enum { M = 600, N = 3 };
    const int ns[N] = {5, 20, 200};
    const char *colors[N] = {"#2ca02c", "#1f77b4", "#d62728"};
    const char *names[N] = {"n = 5", "n = 20", "n = 200"};
    static double u[M + 1], y[N][M + 1], lx[2] = {0, 3}, ly[2] = {1, 1};
    Series s[N + 1];
    for (int k = 0; k < N; k++) {
        for (int j = 0; j <= M; j++) {
            u[j] = 3.0 * j / M;
            y[k][j] = square_partial_sum(ns[k], u[j] * PI / ns[k]);
        }
        GibbsPeak p = gibbs_peak(ns[k]);
        fprintf(values, "| gibbs zoom | n = %d | peak at n x / pi = %.9f, S_n = %.9f |\n", ns[k],
                p.x * ns[k] / PI, p.value);
        s[k] = (Series){names[k], u, y[k], M + 1, colors[k], SVG_LINE};
    }
    s[N] = (Series){"f = 1", lx, ly, 2, "#555555", SVG_LINE};
    Chart c = {"Partial sums next to the jump, rescaled", "n x / pi", "S_n(x)", 0, 3, 0, 1.6,
               "peak at n x / pi = 1/2", 0.5, 6};
    return svg_plot(fig_path("gibbs-zoom.svg"), &c, s, N + 1);
}

/* S03: the overshoot fraction against log10 n, with its limit. */
static int gibbs(void)
{
    enum { N = 9 };
    const int ns[N] = {1, 2, 5, 10, 20, 50, 100, 1000, 10000};
    static double nx[N], oy[N], lx[2] = {0, 4}, ly[2];
    ly[0] = ly[1] = gibbs_limit();
    for (int k = 0; k < N; k++) {
        GibbsPeak p = gibbs_peak(ns[k]);
        nx[k] = log10(ns[k]);
        oy[k] = p.overshoot;
        fprintf(values,
                "| gibbs | n = %d | overshoot %.12f (limit %.12f), excess %.3e, 24 n^2 excess "
                "%.6f, peak at x = %.12f (pi / (2n) = %.12f) |\n",
                ns[k], p.overshoot, ly[0], p.overshoot - ly[0],
                24.0 * ns[k] * ns[k] * (p.overshoot - ly[0]), p.x, PI / (2 * ns[k]));
    }
    Series s[2] = {{"limit Si(pi) / pi - 1/2", lx, ly, 2, "#555555", SVG_LINE},
                   {"(max S_n - 1) / 2", nx, oy, N, "#d62728", SVG_LINE_DOTS}};
    Chart c = {"Gibbs overshoot as a fraction of the jump", "log10 n", "overshoot / jump", 0, 4,
               0.08, 0.14, NULL, 0, 6};
    return svg_plot(fig_path("gibbs.svg"), &c, s, 2);
}

int main(int argc, char **argv)
{
    if (argc != 2 || strlen(argv[1]) >= sizeof dir) {
        fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
        return 2;
    }
    strcpy(dir, argv[1]);
    values = fopen(fig_path("values.md"), "w");
    if (!values) {
        perror("values.md");
        return 1;
    }
    fprintf(values, "# Measured values\n\nWritten by `make theory-figs` (tests/theory_figs.c); "
                    "do not edit by hand.\n\nSquare wave with jump 2 at x = 0; integrals by the "
                    "three-point Gauss-Legendre rule on %d cells.\n\n| Figure | Point | Value |\n"
                    "|---|---|---|\n",
            CELLS);
    int bad = coefficients() | partial_sums() | mean_square() | gibbs_zoom() | gibbs() |
              figs_picard() |
              figs_stability() |
              figs_lorenz() |
              figs_doubling() |
              figs_mandelbrot();
    if (fclose(values) != 0 || bad) {
        fprintf(stderr, "theory_figs: could not write every figure\n");
        return 1;
    }
    return 0;
}
