/* The Mandelbrot set M = {c : the orbit 0, c, c^2 + c, ... of z -> z^2 + c stays bounded} and its area.
 * Theory: docs/theory/06-mandelbrot.md. */
#ifndef MANDELBROT_H
#define MANDELBROT_H

#include <stdint.h>

/* The smallest n <= limit with |z_n| > 2, where z_0 = 0 and z_n = z_{n-1}^2 + c, or 0 when there is
 * none (c is then counted as a point of M). */
int mandelbrot_escape(double re, double im, int limit);

/* 1 when c is inside the main cardioid, 2 when it is inside the disc of period 2, else 0. */
int mandelbrot_bulb(double re, double im);

/* An estimate of the area of M by counting. */
typedef struct {
    double area;    /* mean over the grids */
    double spread;  /* standard error of that mean */
    double excess;  /* area of the points that left between limit / 2 and limit steps */
    double error;   /* the stated error, 3 spread + excess */
} MandelbrotArea;

/* Counts the points of `grids` grids with n x n points on [-2, 1/2] x [0, 5/4], each moved by
 * a random fraction of a cell, that stay for limit steps; the lower half is the mirror image.
 * grids >= 2. */
MandelbrotArea mandelbrot_area(int n, int limit, int grids, uint64_t seed);

/* b[m], m = 0 .. count - 1: the coefficients of the map z + b_0 + b_1 / z + b_2 / z^2 + ... of
 * |z| > 1 onto the complement of M. Returns 0, or -1 when memory runs out. */
int mandelbrot_laurent(int count, double b[]);

/* pi (1 - sum of m b_m^2, 1 <= m < count): an upper bound for the area of M. */
double mandelbrot_area_bound(int count, const double b[]);

#endif
