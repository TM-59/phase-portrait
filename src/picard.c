/* Picard iteration on Chebyshev points. */
#include "picard.h"

#include <math.h>

enum { D = PICARD_NODES - 1 };

static const double PI = 3.14159265358979323846;

void picard_nodes(double T, double t[PICARD_NODES])
{
    for (int i = 0; i <= D; i++) {
        double s = sin(PI * i / (2 * D)); /* (1 - cos 2a) / 2 = sin^2 a, without cancellation */
        t[i] = T * s * s;
    }
}

void picard_step(OdeRhs f, double T, double y0, const double phi[PICARD_NODES],
                 double next[PICARD_NODES])
{
    double t[PICARD_NODES], g[PICARD_NODES], a[PICARD_NODES + 2] = {0}, b[PICARD_NODES + 1] = {0};
    picard_nodes(T, t);
    for (int i = 0; i <= D; i++) {
        g[i] = f(t[i], phi[i]);
    }
    /* g = sum of a_k T_k(x) with x = 2 t / T - 1 = -cos(pi i / D) at the node i. */
    for (int k = 0; k <= D; k++) {
        double sum = 0;
        for (int i = 0; i <= D; i++) {
            double w = (i == 0 || i == D) ? 0.5 : 1.0;
            sum += w * g[i] * cos(PI * ((k * i) % (2 * D)) / D);
        }
        a[k] = (k % 2 ? -1 : 1) * sum * ((k == 0 || k == D) ? 1.0 : 2.0) / D;
    }
    /* The integral of T_k is T_{k+1} / (2 (k + 1)) - T_{k-1} / (2 (k - 1)); b_0 makes it 0 at x = -1. */
    for (int k = 1; k <= D + 1; k++) {
        b[k] = ((k == 1 ? 2 * a[0] : a[k - 1]) - a[k + 1]) / (2 * k);
        b[0] += k % 2 ? b[k] : -b[k];
    }
    for (int i = 0; i <= D; i++) {
        double sum = 0;
        for (int k = D + 1; k >= 0; k--) {
            sum += (k % 2 ? -1 : 1) * b[k] * cos(PI * ((k * i) % (2 * D)) / D);
        }
        next[i] = i == 0 ? y0 : y0 + T / 2 * sum;
    }
}

double picard_bound(double K, double L, double t, int n)
{
    double b = K;
    for (int k = 1; k <= n; k++) {
        b *= L * t / k;
    }
    return b;
}
