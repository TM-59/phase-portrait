/* Types of fixed points in the plane. */
#include "stability.h"

#include <math.h>

static const double PI = 3.14159265358979323846;

void linear_field(const double x[2], const void *ctx, double dx[2])
{
    const double *a = ctx;
    double y0 = a[0] * x[0] + a[1] * x[1], y1 = a[2] * x[0] + a[3] * x[1];
    dx[0] = y0;
    dx[1] = y1;
}

Eigen2 eigen2(const double a[4])
{
    double half = (a[0] + a[3]) / 2, det = a[0] * a[3] - a[1] * a[2];
    double disc = half * half - det;
    if (disc < 0) {
        double w = sqrt(-disc);
        return (Eigen2){{half, half}, {w, -w}};
    }
    /* The root of larger modulus first, the other from the product, so that nothing cancels. */
    double big = half + (half < 0 ? -sqrt(disc) : sqrt(disc));
    double small = big != 0 ? det / big : 0;
    return (Eigen2){{fmax(big, small), fmin(big, small)}, {0, 0}};
}

FixedPointType classify_linear(const double a[4], double tol)
{
    double trace = a[0] + a[3], det = a[0] * a[3] - a[1] * a[2];
    if (det < -tol) {
        return FP_SADDLE;
    }
    if (det <= tol) {
        return FP_UNDECIDED;
    }
    if (fabs(trace) <= tol) {
        return FP_CENTRE;
    }
    if (trace * trace / 4 - det < -tol) {
        return trace < 0 ? FP_STABLE_SPIRAL : FP_UNSTABLE_SPIRAL;
    }
    return trace < 0 ? FP_STABLE_NODE : FP_UNSTABLE_NODE;
}

void jacobian2(PlaneField f, const void *ctx, const double x[2], double a[4])
{
    const double d = 1e-5;
    for (int j = 0; j < 2; j++) {
        double up[2] = {x[0], x[1]}, down[2] = {x[0], x[1]}, fu[2], fd[2];
        up[j] += d;
        down[j] -= d;
        f(up, ctx, fu);
        f(down, ctx, fd);
        for (int i = 0; i < 2; i++) {
            a[2 * i + j] = (fu[i] - fd[i]) / (up[j] - down[j]);
        }
    }
}

void plane_step(PlaneField f, const void *ctx, double h, double x[2])
{
    double k1[2], k2[2], k3[2], k4[2];
    f(x, ctx, k1);
    f((double[2]){x[0] + h / 2 * k1[0], x[1] + h / 2 * k1[1]}, ctx, k2);
    f((double[2]){x[0] + h / 2 * k2[0], x[1] + h / 2 * k2[1]}, ctx, k3);
    f((double[2]){x[0] + h * k3[0], x[1] + h * k3[1]}, ctx, k4);
    for (int i = 0; i < 2; i++) {
        x[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    }
}

enum { ARRIVED = 1, BOUNDED = 2, LEFT = 4 };

/* What one orbit does, with the angle it turns about p added up in *turn. */
static int follow(PlaneField f, const void *ctx, const double p[2], const Watch *w, double angle,
                  double h, double *turn)
{
    double x[2] = {p[0] + w->r0 * cos(angle), p[1] + w->r0 * sin(angle)};
    long steps = (long)(w->tmax / fabs(h));
    *turn = 0;
    for (long k = 0; k < steps; k++) {
        double u0 = x[0] - p[0], v0 = x[1] - p[1];
        plane_step(f, ctx, h, x);
        double u = x[0] - p[0], v = x[1] - p[1], r = hypot(u, v);
        *turn += atan2(u0 * v - v0 * u, u0 * u + v0 * v);
        if (r >= w->grow * w->r0) {
            return LEFT;
        }
        if (r <= w->r0 / w->grow) {
            return ARRIVED;
        }
    }
    return BOUNDED;
}

FixedPointType watch_fixed_point(PlaneField f, const void *ctx, const double p[2], const Watch *w)
{
    enum { STARTS = 16 };
    int forwards = 0, backwards = 0;
    double least = INFINITY; /* the smallest angle turned by an orbit */
    for (int k = 0; k < STARTS; k++) {
        double turn, angle = 0.1 + 2 * PI * k / STARTS;
        forwards |= follow(f, ctx, p, w, angle, w->h, &turn);
        least = fmin(least, fabs(turn));
        backwards |= follow(f, ctx, p, w, angle, -w->h, &turn);
    }
    /* Straight orbits along real eigenvectors cannot be crossed, so without rotation the angle
     * stays below pi. */
    if (forwards == LEFT && backwards == LEFT) {
        return FP_SADDLE;
    }
    if (forwards == ARRIVED && backwards == LEFT) {
        return least > PI ? FP_STABLE_SPIRAL : FP_STABLE_NODE;
    }
    if (forwards == LEFT && backwards == ARRIVED) {
        return least > PI ? FP_UNSTABLE_SPIRAL : FP_UNSTABLE_NODE;
    }
    if (forwards == BOUNDED && backwards == BOUNDED && least > PI) {
        return FP_CENTRE;
    }
    return FP_UNDECIDED;
}
