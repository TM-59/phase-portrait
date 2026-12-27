/* The figures of docs/theory/05-period-doubling.md. */
#include "../src/doubling.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

static const double DELTA = 4.669201609102990;

/* S13: the values of x that the orbit of 1/2 takes for 2.8 <= r <= 4. */
static int attractor(void)
{
    enum { COLS = 630, ROWS = 320 };
    static unsigned char cells[ROWS * COLS];
    static const char *colors[1] = {"#1f77b4"};
    for (int j = 0; j < COLS; j++) {
        double r = 2.8 + 1.2 * (j + 0.5) / COLS, x = 0.5;
        for (int k = 0; k < 2000; k++) {
            x = logistic_map(x, r).f;
        }
        for (int k = 0; k < 200; k++) {
            int row = (int)((1 - x) * ROWS);
            if (row >= 0 && row < ROWS) {
                cells[row * COLS + j] = 1;
            }
            x = logistic_map(x, r).f;
        }
    }
    Chart c = {"Attractor of x -> r x (1 - x)", "r", "x", 2.8, 4, 0, 1, NULL, 0, 6};
    return svg_raster(fig_path("logistic-attractor.svg"), &c, COLS, ROWS, cells, colors, 1);
}

/* S14: log10 of the relative distance of the ratios from delta. */
static int feigenbaum(void)
{
    enum { COUNT = 11 };
    static const MapFamily maps[2] = {logistic_map, sine_map};
    static const char *names[2] = {"r x (1 - x)", "r sin(pi x)"};
    static const char *colors[2] = {"#1f77b4", "#d62728"};
    static const double superstable[2] = {2, 0.5};
    static double n[COUNT], e[2][COUNT];
    Series s[2];
    for (int m = 0; m < 2; m++) {
        double b[COUNT];
        if (period_doubling(maps[m], superstable[m], COUNT, b) != COUNT) {
            return -1;
        }
        for (int i = 1; i < COUNT - 1; i++) {
            double d = (b[i] - b[i - 1]) / (b[i + 1] - b[i]);
            n[i - 1] = i + 1;
            e[m][i - 1] = log10(fabs(d / DELTA - 1));
            fprintf(values, "| feigenbaum | %s, n = %d | r_n = %.14f, delta_n = %.9f |\n", names[m],
                    i + 1, b[i], d);
        }
        s[m] = (Series){names[m], n, e[m], COUNT - 2, colors[m], SVG_LINE_DOTS};
    }
    Chart c = {"Distance of the ratios from 4.669201609", "n", "log10 |delta_n / delta - 1|", 2, 10, -8,
               0, NULL, 0, 8};
    return svg_plot(fig_path("feigenbaum.svg"), &c, s, 2);
}

/* S15: the exponent for 2.8 <= r <= 4. */
static int lyapunov(void)
{
    enum { M = 1200 };
    static double r[M + 1], l[M + 1], zero[2] = {0, 0}, ends[2] = {2.8, 4};
    for (int i = 0; i <= M; i++) {
        r[i] = 2.8 + 1.2 * i / M;
        l[i] = map_lyapunov(logistic_map, r[i], 0.3, 20000);
    }
    fprintf(values, "| logistic exponent | r = 4 | %.9f (ln 2 = %.9f) |\n", l[M], log(2));
    Series s[2] = {{"exponent 0", ends, zero, 2, "#555555", SVG_LINE},
                   {"mean of ln |f'| over 20000 steps", r, l, M + 1, "#1f77b4", SVG_LINE}};
    Chart c = {"Lyapunov exponent of the logistic map", "r", "exponent", 2.8, 4, -2, 1, NULL, 0, 6};
    return svg_plot(fig_path("logistic-lyapunov.svg"), &c, s, 2);
}

int figs_doubling(void)
{
    return attractor() | feigenbaum() | lyapunov();
}
