/* Period doubling of maps of an interval with one maximum, x -> f(x, r): the cycles of period 2^n,
 * the values of r where they lose their stability, and the Lyapunov exponent.
 * Theory: docs/theory/05-period-doubling.md. */
#ifndef DOUBLING_H
#define DOUBLING_H

/* The value and the derivatives of f that Newton's method needs. */
typedef struct {
    double f, fx, fr, fxx, fxr;
} MapValue;

/* A family of maps whose maximum is at x = 1/2 for every r. */
typedef MapValue (*MapFamily)(double x, double r);

/* f = r x (1 - x). */
MapValue logistic_map(double x, double r);

/* f = r sin(pi x). */
MapValue sine_map(double x, double r);

/* Newton's method for a cycle of the given period with the given multiplier (the derivative of the
 * iterated map), from *x and *r. Returns 0 and leaves the solution there, or -1 when it does not
 * converge. A cycle of a shorter period also solves the equation for period. */
int cycle_solve(MapFamily f, int period, double multiplier, double *x, double *r);

/* bifurcation[n], n = 0 .. count - 1: the value of r at which the stable cycle of period 2^n loses its
 * stability (multiplier -1) and one of period 2^(n + 1) appears. superstable is the value of r for
 * which 1/2 is a fixed point. Returns the number of values found; count is at most 16. */
int period_doubling(MapFamily f, double superstable, int count, double bifurcation[]);

/* The smallest period p <= limit of the attractor that the orbit of 1/2 reaches, or 0. */
int attractor_period(MapFamily f, double r, int limit);

/* The mean of ln |f_x| over n steps from x0, after 1000 steps that are not counted. */
double map_lyapunov(MapFamily f, double r, double x0, long n);

#endif
