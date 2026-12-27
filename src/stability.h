/* Fixed points of plane systems x' = f(x): the eigenvalues of the Jacobian, the type they give, and
 * the type seen by following orbits. Theory: docs/theory/03-linear-stability.md. */
#ifndef STABILITY_H
#define STABILITY_H

/* The right-hand side: dx = f(x). ctx is passed through (parameters, or NULL). */
typedef void (*PlaneField)(const double x[2], const void *ctx, double dx[2]);

typedef enum {
    FP_UNDECIDED = 0, /* none of the types below: an eigenvalue 0, or orbits that disagree */
    FP_SADDLE,
    FP_STABLE_NODE,
    FP_UNSTABLE_NODE,
    FP_STABLE_SPIRAL,
    FP_UNSTABLE_SPIRAL,
    FP_CENTRE
} FixedPointType;

/* The two eigenvalues re[i] + i im[i]; the larger real part first when they are real. */
typedef struct {
    double re[2], im[2];
} Eigen2;

/* How watch_fixed_point follows an orbit. */
typedef struct {
    double r0;   /* distance of the starts from the fixed point */
    double grow; /* the orbit has left when the distance is grow * r0, arrived when it is r0 / grow */
    double h;    /* step of the Runge-Kutta method */
    double tmax; /* bounded when neither has happened by this time */
} Watch;

/* The linear field dx = A x; ctx points to the four entries of A, row by row. */
void linear_field(const double x[2], const void *ctx, double dx[2]);

/* The eigenvalues of the matrix a (row by row), from its trace and determinant. */
Eigen2 eigen2(const double a[4]);

/* The type of the origin of x' = A x. Numbers below tol count as 0 when signs are taken. */
FixedPointType classify_linear(const double a[4], double tol);

/* The Jacobian of f at x by central differences with step 1e-5. */
void jacobian2(PlaneField f, const void *ctx, const double x[2], double a[4]);

/* One step of size h of the classical Runge-Kutta method of order 4; h may be negative. */
void plane_step(PlaneField f, const void *ctx, double h, double x[2]);

/* The type of the fixed point p as 16 orbits show it, followed forwards and backwards in time.
 * Eigenvalues are not used. */
FixedPointType watch_fixed_point(PlaneField f, const void *ctx, const double p[2], const Watch *w);

#endif
