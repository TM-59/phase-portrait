/* The figures of docs/theory/03-linear-stability.md. */
#include "../src/stability.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

#define PI 3.14159265358979323846

static const char *TYPE[7] = {"undecided",     "saddle",          "stable node", "unstable node",
                              "stable spiral", "unstable spiral", "centre"};

/* S07: the type that orbits show at 42 points of the trace-determinant plane. */
static int trace_determinant(void)
{
    enum { M = 100 };
    static const char *colors[7] = {"#000000", "#ff7f0e", "#1f77b4", "#d62728",
                                    "#17becf", "#e377c2", "#2ca02c"};
    static const double dets[6] = {-2, -1, 0.5, 1, 2.25, 4};
    static double x[7][42], y[7][42], px[M + 1], py[M + 1];
    static const double origin[2] = {0, 0};
    const Watch w = {1e-4, 1e3, 0.01, 100};
    int n[7] = {0};
    for (int trace = -3; trace <= 3; trace++) {
        for (int d = 0; d < 6; d++) {
            double a[4] = {0, 1, -dets[d], trace};
            Eigen2 e = eigen2(a);
            int t = watch_fixed_point(linear_field, a, origin, &w);
            x[t][n[t]] = trace;
            y[t][n[t]++] = dets[d];
            fprintf(values,
                    "| trace-determinant | trace %d, determinant %g | eigenvalues %.6f %+.6fi, %.6f "
                    "%+.6fi; orbits: %s |\n",
                    trace, dets[d], e.re[0], e.im[0], e.re[1], e.im[1], TYPE[t]);
        }
    }
    for (int i = 0; i <= M; i++) {
        px[i] = -4 + 8.0 * i / M;
        py[i] = px[i] * px[i] / 4;
    }
    Series s[7] = {{"determinant = trace^2 / 4", px, py, M + 1, "#555555", SVG_LINE}};
    for (int t = FP_SADDLE; t <= FP_CENTRE; t++) {
        s[t] = (Series){TYPE[t], x[t], y[t], n[t], colors[t], SVG_DOTS};
    }
    Chart c = {"Type of the origin of x' = Ax, from 16 orbits each", "trace", "determinant", -4, 4,
               -3, 5, NULL, 0, 8};
    return svg_plot(fig_path("trace-determinant.svg"), &c, s, 7);
}

static void pendulum(const double x[2], const void *ctx, double dx[2])
{
    double c = *(const double *)ctx, v = x[1];
    dx[1] = -sin(x[0]) - c * v;
    dx[0] = v;
}

/* S08: orbits of the damped pendulum and the two that end at the top. */
static int pendulum_orbits(void)
{
    enum { M = 1200, ORBITS = 6 };
    static const double start[ORBITS][2] = {{-3, 1}, {-3, 2.2}, {-3, 3}, {9, -1}, {9, -2.2}, {9, -3}};
    static const char *colors[2] = {"#1f77b4", "#d62728"};
    static double x[ORBITS + 2][M + 1], y[ORBITS + 2][M + 1];
    static const char *names[ORBITS + 2] = {
        "from (-3, 1)", "from (-3, 2.2)", "from (-3, 3)",       "from (9, -1)",
        "from (9, -2.2)", "from (9, -3)", "into the top, left", "into the top, right"};
    const double c = 0.3, l = -c / 2 - sqrt(1 + c * c / 4);
    Series s[ORBITS + 2];
    for (int k = 0; k < ORBITS + 2; k++) {
        double side = k == ORBITS ? -1e-4 : 1e-4;
        double p[2] = {PI + side, l * side}, h = -0.01;
        if (k < ORBITS) {
            p[0] = start[k][0];
            p[1] = start[k][1];
            h = 0.03;
        }
        for (int i = 0; i <= M; i++) {
            x[k][i] = p[0];
            y[k][i] = p[1];
            plane_step(pendulum, &c, h, p);
        }
        s[k] = (Series){names[k], x[k], y[k], M + 1, k < ORBITS ? colors[k / 3] : "#222222", SVG_LINE};
    }
    Chart ch = {"Damped pendulum, c = 0.3", "angle x", "x'", -PI, 3 * PI, -4, 4, "top", PI, 8};
    return svg_plot(fig_path("pendulum.svg"), &ch, s, ORBITS + 2);
}

/* x' = -y + a x r^2, y' = x + a y r^2. */
static void cubic(const double x[2], const void *ctx, double dx[2])
{
    double a = *(const double *)ctx, r2 = x[0] * x[0] + x[1] * x[1], u = x[0], v = x[1];
    dx[0] = -v + a * u * r2;
    dx[1] = u + a * v * r2;
}

/* S09: the radius against time for a = -1, 0, 1. */
static int centre(void)
{
    enum { M = 20, FINE = 100 };
    static const double as[3] = {-1, 0, 1};
    static const char *colors[3] = {"#1f77b4", "#2ca02c", "#d62728"};
    static const char *names[6] = {"a = -1", "a = 0", "a = 1", "integrated", "integrated", "integrated"};
    static double t[M + 1], r[3][M + 1], ft[FINE + 1], fr[3][FINE + 1];
    Series s[6];
    for (int k = 0; k < 3; k++) {
        double p[2] = {0.1, 0};
        for (int i = 0; i <= M; i++) {
            t[i] = 2.0 * i;
            r[k][i] = hypot(p[0], p[1]);
            for (int j = 0; j < 200; j++) {
                plane_step(cubic, &as[k], 0.01, p);
            }
        }
        for (int i = 0; i <= FINE; i++) {
            ft[i] = 40.0 * i / FINE;
            fr[k][i] = 0.1 / sqrt(1 - 0.02 * as[k] * ft[i]);
        }
        fprintf(values, "| centre | a = %g | r(40) = %.9f, formula %.9f |\n", as[k], r[k][M],
                fr[k][FINE]);
        s[k] = (Series){names[k], ft, fr[k], FINE + 1, colors[k], SVG_LINE};
        s[3 + k] = (Series){names[3 + k], t, r[k], M + 1, colors[k], SVG_DOTS};
    }
    Chart c = {"Radius of orbits whose linear part is a centre", "t", "r", 0, 40, 0, 0.25, NULL, 0, 0};
    return svg_plot(fig_path("centre.svg"), &c, s, 6);
}

int figs_stability(void)
{
    return trace_determinant() | pendulum_orbits() | centre();
}
