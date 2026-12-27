/* Fixed points against theory: docs/theory/03-linear-stability.md (S07-S09). The expected types, the
 * exact orbits and the eigenvalues are written out here again, independently of src/stability.c. */
#include "../src/stability.h"
#include "check.h"

#include <math.h>
#include <stddef.h>

static const double PI = 3.14159265358979323846;
static const Watch FAR_AND_NEAR = {1e-4, 1e3, 0.01, 100};

/* The type that trace and determinant give (S07), for det != 0. */
static FixedPointType expected(double trace, double det)
{
    if (det < 0) {
        return FP_SADDLE;
    }
    if (trace == 0) {
        return FP_CENTRE;
    }
    if (trace * trace < 4 * det) {
        return trace < 0 ? FP_STABLE_SPIRAL : FP_UNSTABLE_SPIRAL;
    }
    return trace < 0 ? FP_STABLE_NODE : FP_UNSTABLE_NODE;
}

/* A <- S A S^-1 with S = (2 1; 1 1), exact for these entries. */
static void shear(double a[4])
{
    double b[4] = {2 * a[0] + a[2], 2 * a[1] + a[3], a[0] + a[2], a[1] + a[3]};
    a[0] = b[0] - b[1];
    a[1] = 2 * b[1] - b[0];
    a[2] = b[2] - b[3];
    a[3] = 2 * b[3] - b[2];
}

/* S07: 7 traces, 6 determinants, 2 matrices with each: the eigenvalues, the type from them and the
 * type that the orbits show. */
static void test_orbits_match_the_type_of_every_eigenvalue_case(void)
{
    const double dets[6] = {-2, -1, 0.5, 1, 2.25, 4};
    int cases = 0, by_eigenvalues = 0, by_orbits = 0, seen[7] = {0};
    double worst = 0;
    for (int trace = -3; trace <= 3; trace++) {
        for (int d = 0; d < 6; d++) {
            double a[4] = {0, 1, -dets[d], trace};
            FixedPointType want = expected(trace, dets[d]);
            for (int twice = 0; twice < 2; twice++) {
                Eigen2 e = eigen2(a);
                for (int i = 0; i < 2; i++) { /* l^2 - trace l + det = 0 */
                    double re = e.re[i], im = e.im[i];
                    worst = worse(worst, fabs(re * re - im * im - trace * re + dets[d]));
                    worst = worse(worst, fabs(2 * re * im - trace * im));
                }
                worst = worse(worst, fabs(e.re[0] + e.re[1] - trace));
                cases++;
                by_eigenvalues += classify_linear(a, 1e-12) == want;
                by_orbits +=
                    watch_fixed_point(linear_field, a, (double[2]){0, 0}, &FAR_AND_NEAR) == want;
                seen[want]++;
                shear(a);
            }
        }
    }
    printf("  %d matrices, %d by eigenvalues, %d by orbits\n", cases, by_eigenvalues, by_orbits);
    CHECK_LE(worst, 1e-14);
    CHECK(cases == 84);
    CHECK(by_eigenvalues == cases);
    CHECK(by_orbits == cases);
    for (int t = FP_SADDLE; t <= FP_CENTRE; t++) {
        CHECK(seen[t] > 0);
    }
}

/* S07: a zero eigenvalue is none of the types. */
static void test_zero_eigenvalue_is_undecided(void)
{
    double a[4] = {-1, 0, 0, 0};
    CHECK(classify_linear(a, 1e-12) == FP_UNDECIDED);
    CHECK(watch_fixed_point(linear_field, a, (double[2]){0, 0}, &FAR_AND_NEAR) == FP_UNDECIDED);
}

/* S07: x(t) = S e^{Dt} S^-1 x0 for a node, a spiral and a double eigenvalue, S = (2 1; 1 1). */
static void test_linear_orbits_are_exponentials(void)
{
    const double t = 2;
    const double forms[3][4] = {{-1, 0, 0, -3}, {-0.5, -2, 2, -0.5}, {0.5, 1, 0, 0.5}};
    const double flow[3][4] = {
        {exp(-t), 0, 0, exp(-3 * t)},
        {exp(-0.5 * t) * cos(2 * t), -exp(-0.5 * t) * sin(2 * t), exp(-0.5 * t) * sin(2 * t),
         exp(-0.5 * t) * cos(2 * t)},
        {exp(0.5 * t), t * exp(0.5 * t), 0, exp(0.5 * t)}};
    for (int c = 0; c < 3; c++) {
        double a[4], e[4], x[2] = {0.3, -0.7}, want[2];
        for (int i = 0; i < 4; i++) {
            a[i] = forms[c][i];
            e[i] = flow[c][i];
        }
        shear(a);
        shear(e);
        linear_field(x, e, want);
        for (int k = 0; k < 2000; k++) {
            plane_step(linear_field, a, t / 2000, x);
        }
        CHECK_LE(hypot(x[0] - want[0], x[1] - want[1]), 1e-9);
    }
}

/* The damped pendulum x'' = -sin x - c x'. */
static void pendulum(const double x[2], const void *ctx, double dx[2])
{
    double c = *(const double *)ctx, v = x[1];
    dx[1] = -sin(x[0]) - c * v;
    dx[0] = v;
}

/* Van der Pol's oscillator x'' = m (1 - x^2) x' - x. */
static void van_der_pol(const double x[2], const void *ctx, double dx[2])
{
    double m = *(const double *)ctx, u = x[0], v = x[1];
    dx[0] = v;
    dx[1] = m * (1 - u * u) * v - u;
}

/* S08: near a fixed point with no eigenvalue on the imaginary axis the nonlinear orbits show the
 * type of the Jacobian. */
static void test_nonlinear_fixed_points_have_the_type_of_the_jacobian(void)
{
    const double c = 0.3, one = 1, three = 3;
    const struct {
        PlaneField f;
        const double *ctx;
        double p, a21, a22;
        FixedPointType type;
    } cases[4] = {{pendulum, &c, 0, -1, -0.3, FP_STABLE_SPIRAL},
                  {pendulum, &c, acos(-1.0), 1, -0.3, FP_SADDLE},
                  {van_der_pol, &one, 0, -1, 1, FP_UNSTABLE_SPIRAL},
                  {van_der_pol, &three, 0, -1, 3, FP_UNSTABLE_NODE}};
    for (int k = 0; k < 4; k++) {
        double p[2] = {cases[k].p, 0}, a[4], off;
        jacobian2(cases[k].f, cases[k].ctx, p, a);
        off = worse(worse(fabs(a[0]), fabs(a[1] - 1)),
                    worse(fabs(a[2] - cases[k].a21), fabs(a[3] - cases[k].a22)));
        CHECK_LE(off, 1e-9);
        CHECK(classify_linear(a, 1e-6) == cases[k].type);
        CHECK(watch_fixed_point(cases[k].f, cases[k].ctx, p, &FAR_AND_NEAR) == cases[k].type);
    }
}

/* The time to the next crossing of x = 0 with x' > 0, with *x left at the crossing. */
static double next_crossing(const double *c, double x[2])
{
    const double h = 0.001;
    double t = 0, before[2];
    do {
        before[0] = x[0];
        before[1] = x[1];
        plane_step(pendulum, c, h, x);
        t += h;
    } while (!(before[0] < 0 && x[0] >= 0) && t < 100);
    double lo = 0, hi = h;
    for (int i = 0; i < 60; i++) {
        double mid = (lo + hi) / 2;
        x[0] = before[0];
        x[1] = before[1];
        plane_step(pendulum, c, mid, x);
        if (x[0] < 0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return t - h + hi;
}

/* S08: the rates of small orbits of the pendulum are the eigenvalues: -c/2 +- i sqrt(1 - c^2/4) at
 * the bottom, -c/2 +- sqrt(1 + c^2/4) at the top. */
static void test_rates_near_a_fixed_point_are_the_eigenvalues(void)
{
    const double c = 0.3;
    double x[2] = {0, 1e-3};
    double turn = next_crossing(&c, x), speed = x[1];
    turn = next_crossing(&c, x);
    CHECK_REL(2 * PI / turn, sqrt(1 - c * c / 4), 1e-5);
    CHECK_REL(log(x[1] / speed) / turn, -c / 2, 1e-5);
    for (int sign = -1; sign <= 1; sign += 2) {
        double l = -c / 2 + sign * sqrt(1 + c * c / 4), y[2] = {PI + 1e-5, l * 1e-5};
        for (int k = 0; k < 1000; k++) {
            plane_step(pendulum, &c, 0.001, y);
        }
        CHECK_REL(log((y[0] - PI) / 1e-5), l, 1e-6);
    }
}

/* x' = -y + a x r^2, y' = x + a y r^2. */
static void cubic(const double x[2], const void *ctx, double dx[2])
{
    double a = *(const double *)ctx, r2 = x[0] * x[0] + x[1] * x[1], u = x[0], v = x[1];
    dx[0] = -v + a * u * r2;
    dx[1] = u + a * v * r2;
}

/* S09: the linear part is a centre for every a, but r(t) = r0 / sqrt(1 - 2 a r0^2 t). */
static void test_a_centre_does_not_decide(void)
{
    const Watch slow = {0.1, 3, 0.01, 1000};
    const double as[3] = {-1, 0, 1}, r0 = 0.1, t = 40;
    const FixedPointType want[3] = {FP_STABLE_SPIRAL, FP_CENTRE, FP_UNSTABLE_SPIRAL};
    for (int k = 0; k < 3; k++) {
        double a[4], x[2] = {r0, 0}, origin[2] = {0, 0};
        jacobian2(cubic, &as[k], origin, a);
        CHECK(classify_linear(a, 1e-6) == FP_CENTRE);
        CHECK(watch_fixed_point(cubic, &as[k], origin, &slow) == want[k]);
        for (int i = 0; i < 4000; i++) {
            plane_step(cubic, &as[k], t / 4000, x);
        }
        CHECK_REL(hypot(x[0], x[1]), r0 / sqrt(1 - 2 * as[k] * r0 * r0 * t), 1e-8);
    }
}

int main(void)
{
    RUN(test_orbits_match_the_type_of_every_eigenvalue_case);
    RUN(test_zero_eigenvalue_is_undecided);
    RUN(test_linear_orbits_are_exponentials);
    RUN(test_nonlinear_fixed_points_have_the_type_of_the_jacobian);
    RUN(test_rates_near_a_fixed_point_are_the_eigenvalues);
    RUN(test_a_centre_does_not_decide);
    CHECK_DONE();
}
