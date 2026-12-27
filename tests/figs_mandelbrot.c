/* The figures of docs/theory/06-mandelbrot.md. */
#include "../src/mandelbrot.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { COLS = 630, ROWS = 320 };
static const double XMIN = -3.2, XMAX = 1.72, YMAX = 1.25;

/* The point at the middle of a cell of the picture. */
static void point(int row, int col, double *re, double *im)
{
    *re = XMIN + (XMAX - XMIN) * (col + 0.5) / COLS;
    *im = YMAX - 2 * YMAX * (row + 0.5) / ROWS;
}

/* S16: the set and bands of equal escape time; S17: the two parts of known area. */
static int pictures(void)
{
    static unsigned char bands[ROWS * COLS], bulbs[ROWS * COLS];
    static const char *shades[5] = {"#dbe9f6", "#9ecae1", "#4292c6", "#08519c", "#1a1a1a"};
    static const char *parts[3] = {"#1a1a1a", "#d62728", "#ff7f0e"};
    for (int j = 0; j < ROWS; j++) {
        for (int i = 0; i < COLS; i++) {
            double re, im;
            point(j, i, &re, &im);
            int n = mandelbrot_escape(re, im, 1000);
            bands[j * COLS + i] = n == 0 ? 5 : (n > 5) + (n > 10) + (n > 20) + (n > 50);
            bulbs[j * COLS + i] = n == 0 ? 1 + mandelbrot_bulb(re, im) : 0;
        }
    }
    Chart c = {"The Mandelbrot set and escape after more than 5, 10, 20 and 50 steps", "Re c", "Im c",
               XMIN, XMAX, -YMAX, YMAX, NULL, 0, 0};
    int bad = svg_raster(fig_path("mandelbrot.svg"), &c, COLS, ROWS, bands, shades, 5);
    c.title = "Period 1 (red, 3 pi / 8) and period 2 (orange, pi / 16)";
    return bad | svg_raster(fig_path("mandelbrot-bulbs.svg"), &c, COLS, ROWS, bulbs, parts, 3);
}

/* S18: the stated error and the distance from the reference value against n. */
static int area(void)
{
    enum { M = 6, TERMS = 2048 };
    static double x[M], stated[M], distance[M], b[TERMS];
    for (int k = 0; k < M; k++) {
        int n = 32 << k;
        MandelbrotArea a = mandelbrot_area(n, 32 * n, 16, 2026);
        x[k] = log10(n);
        stated[k] = log10(a.error);
        distance[k] = log10(fabs(a.area - 1.5065918849));
        fprintf(values,
                "| mandelbrot area | n = %d, %d steps, 16 grids | %.6f, standard error %.1e, late "
                "%.1e, stated error %.1e, distance from 1.5065918849 %.1e |\n",
                n, 32 * n, a.area, a.spread, a.excess, a.error, fabs(a.area - 1.5065918849));
    }
    if (mandelbrot_laurent(TERMS, b) != 0) {
        return -1;
    }
    for (int count = 8; count <= TERMS; count *= 16) {
        fprintf(values, "| mandelbrot bound | %d coefficients | area <= %.6f |\n", count,
                mandelbrot_area_bound(count, b));
    }
    Series s[2] = {{"stated error 3 s + x", x, stated, M, "#1f77b4", SVG_LINE_DOTS},
                   {"distance from 1.5065918849", x, distance, M, "#d62728", SVG_DOTS}};
    Chart c = {"Area of the Mandelbrot set by counting", "log10 n", "log10 of the error", 1.4, 3.2,
               -6, -1, NULL, 0, 0};
    return svg_plot(fig_path("mandelbrot-area.svg"), &c, s, 2);
}

int figs_mandelbrot(void)
{
    return pictures() | area();
}
