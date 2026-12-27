/* The Lorenz system x' = sigma (y - x), y' = rho x - y - x z, z' = x y - beta z and its Lyapunov
 * exponents. Theory: docs/theory/04-lorenz.md. */
#ifndef LORENZ_H
#define LORENZ_H

typedef struct {
    double sigma, rho, beta;
} Lorenz;

/* One Runge-Kutta step of order 4 and size h of the state x together with count <= 3 tangent vectors
 * v, which follow v' = Df(x) v. count may be 0. */
void lorenz_step(const Lorenz *p, double h, double x[3], int count, double v[][3]);

/* The value of rho at which the fixed points C+- lose their stability,
 * sigma (sigma + beta + 3) / (sigma - beta - 1); it needs sigma > beta + 1. */
double lorenz_critical_rho(double sigma, double beta);

/* The three Lyapunov exponents, largest first, along the orbit of x over the time T: the mean growth
 * rates of three tangent vectors that are made orthogonal every 10 steps. The first time units
 * `transient` are not counted. x is left at the end of the orbit. */
void lorenz_exponents(const Lorenz *p, double h, double transient, double T, double x[3],
                      double lambda[3]);

/* Follows the orbits of x and of x + (d0, 0, 0) until their distance is d2, and returns the time it
 * took to grow from d1 to d2 (d0 < d1 < d2), or -1 when d2 is not reached within the time 1000. */
double lorenz_separation_time(const Lorenz *p, double h, const double x[3], double d0, double d1,
                              double d2);

#endif
