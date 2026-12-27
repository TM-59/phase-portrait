/* The Mandelbrot set against theory: docs/theory/06-mandelbrot.md (S16-S18). The reference value of
 * the area and its error are Foerstemann's; the bound on the error is the one the program states. */
#include "../src/mandelbrot.h"
#include "check.h"

#include <complex.h>
#include <math.h>

static const double PI = 3.14159265358979323846;
static const double AREA = 1.5065918849; /* +- 2.8e-9 */

/* S16: points whose orbits are known. */
static void test_known_orbits(void)
{
    CHECK(mandelbrot_escape(0, 0, 100000) == 0);     /* 0, 0, ... */
    CHECK(mandelbrot_escape(-1, 0, 100000) == 0);    /* 0, -1, 0, ... */
    CHECK(mandelbrot_escape(-2, 0, 100000) == 0);    /* -2, 2, 2, ... */
    CHECK(mandelbrot_escape(0, 1, 100000) == 0);     /* i, -1 + i, -i, -1 + i, ... */
    CHECK(mandelbrot_escape(0.25, 0, 100000) == 0);  /* grows to 1/2 */
    CHECK(mandelbrot_escape(1, 0, 100) == 3);        /* 1, 2, 5 */
    CHECK(mandelbrot_escape(-2.1, 0, 100) == 1);
    CHECK(mandelbrot_escape(0, 2.1, 100) == 1);
    CHECK(mandelbrot_escape(1, 0, 2) == 0);          /* not within two steps */
}

/* S16: the number of steps beside -3/4 and 1/4 is about pi / e and pi / sqrt(e). */
static void test_steps_at_the_cusps_count_pi(void)
{
    for (double e = 1e-2; e > 5e-7; e /= 10) {
        CHECK_LE(fabs(mandelbrot_escape(-0.75, e, 100000000) * e - PI), 3 * e);
        CHECK_LE(fabs(mandelbrot_escape(0.25 + e, 0, 100000000) * sqrt(e) - PI), 3 * sqrt(e));
    }
}

/* S17: inside the cardioid the fixed point attracts, inside the disc the cycle of period 2. */
static void test_bulbs_are_where_the_cycles_attract(void)
{
    enum { N = 400 };
    int wrong = 0, left = 0, count[3] = {0};
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            double re = -2 + 2.5 * (i + 0.31) / N, im = -1.25 + 2.5 * (j + 0.77) / N;
            double _Complex c = re + im * I;
            double one = cabs(1 - csqrt(1 - 4 * c)); /* |2 z| at the fixed point nearer to 0 */
            double two = cabs(4 * (c + 1));          /* |2 z1 2 z2| on the cycle of period 2 */
            int want = one < 1 ? 1 : two < 1 ? 2 : 0, got = mandelbrot_bulb(re, im);
            wrong += got != want;
            count[want]++;
            left += got && mandelbrot_escape(re, im, 2000) != 0;
        }
    }
    printf("  %d points, %d in the cardioid, %d in the disc\n", N * N, count[1], count[2]);
    CHECK(wrong == 0);
    CHECK(left == 0);
    double cell = 2.5 / N * 2.5 / N;
    CHECK_REL(count[1] * cell, 3 * PI / 8, 0.01);
    CHECK_REL(count[2] * cell, PI / 16, 0.02);
}

/* S17: the area inside c = e^(it) / 2 - e^(2it) / 4, by the trapezoidal rule. */
static void test_area_of_the_cardioid(void)
{
    enum { N = 64 };
    double sum = 0;
    for (int k = 0; k < N; k++) {
        double t = 2 * PI * k / N;
        double x = cos(t) / 2 - cos(2 * t) / 4, y = sin(t) / 2 - sin(2 * t) / 4;
        double dx = -sin(t) / 2 + sin(2 * t) / 2, dy = cos(t) / 2 - cos(2 * t) / 2;
        sum += (x * dy - y * dx) / 2 * 2 * PI / N;
        CHECK(mandelbrot_bulb(0.25 + 0.999 * (x - 0.25), 0.999 * y) == 1 || k == 0);
        CHECK(mandelbrot_bulb(0.25 + 1.001 * (x - 0.25), 1.001 * y) != 1);
    }
    CHECK_REL(sum, 3 * PI / 8, 1e-13);
}

/* S18: the estimate is within its stated error, which shrinks as the grid gets finer. */
static void test_area_converges_within_the_stated_error(void)
{
    double first = NAN, last = NAN;
    for (int n = 64; n <= 1024; n *= 2) {
        MandelbrotArea a = mandelbrot_area(n, 32 * n, 16, 2026);
        printf("  n = %4d, %5d steps: %.6f, spread %.1e, excess %.1e\n", n, 32 * n, a.area, a.spread,
               a.excess);
        CHECK_LE(fabs(a.area - AREA), a.error);
        CHECK_REL(a.error, 3 * a.spread + a.excess, 1e-14);
        if (n == 64) {
            first = a.error;
        }
        last = a.error;
        if (n == 1024) {
            CHECK_LE(fabs(a.area - 1.5066), 5e-4);
        }
    }
    CHECK_LE(last, 1e-3);
    CHECK_LE(last, first / 8);
}

/* S18: the first coefficients are known fractions, and the bounds fall towards the area from above. */
static void test_area_theorem_bounds(void)
{
    enum { N = 2048 };
    static double b[N];
    const double known[8] = {-1.0 / 2, 1.0 / 8,        -1.0 / 4,  15.0 / 128,
                             0,        -47.0 / 1024, -1.0 / 16, 987.0 / 32768};
    b[0] = NAN;
    CHECK(mandelbrot_laurent(N, b) == 0);
    double worst = 0;
    for (int m = 0; m < 8; m++) {
        worst = worse(worst, fabs(b[m] - known[m]));
    }
    CHECK_LE(worst, 1e-15);
    double before = PI;
    for (int count = 8; count <= N; count *= 2) {
        double a = mandelbrot_area_bound(count, b);
        CHECK(a < before && a > 1.68288); /* the bound of Bittner and others from 5 000 000 terms */
        before = a;
    }
    CHECK(7 * PI / 16 < AREA && AREA < before);
}

int main(void)
{
    RUN(test_known_orbits);
    RUN(test_steps_at_the_cusps_count_pi);
    RUN(test_bulbs_are_where_the_cycles_attract);
    RUN(test_area_of_the_cardioid);
    RUN(test_area_converges_within_the_stated_error);
    RUN(test_area_theorem_bounds);
    CHECK_DONE();
}
