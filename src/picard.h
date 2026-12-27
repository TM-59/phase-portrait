/* Picard iteration for a scalar initial value problem y' = f(t, y), y(0) = y0 on [0, T].
 * An iterate is stored by its values at PICARD_NODES Chebyshev points of [0, T].
 * Theory: docs/theory/02-picard.md. */
#ifndef PICARD_H
#define PICARD_H

enum { PICARD_NODES = 33 };

/* The right-hand side f(t, y). */
typedef double (*OdeRhs)(double t, double y);

/* The points t_i = T (1 - cos(pi i / 32)) / 2, from t_0 = 0 to t_32 = T. */
void picard_nodes(double T, double t[PICARD_NODES]);

/* next(t) = y0 + the integral of f(s, phi(s)) over (0, t), at the nodes. The polynomial of degree 32
 * through the values of f(s, phi(s)) is integrated exactly. next may be phi. */
void picard_step(OdeRhs f, double T, double y0, const double phi[PICARD_NODES],
                 double next[PICARD_NODES]);

/* K (L t)^n / n!, the bound for the error of the n-th iterate at t when f has the Lipschitz constant
 * L in y and the error of the start is at most K. */
double picard_bound(double K, double L, double t, int n);

#endif
