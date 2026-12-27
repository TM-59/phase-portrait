# Measured values

Written by `make theory-figs` (tests/theory_figs.c); do not edit by hand.

Square wave with jump 2 at x = 0; integrals by the three-point Gauss-Legendre rule on 20000 cells.

| Figure | Point | Value |
|---|---|---|
| coefficients | k = 1 | b_k = 1.273239544735 (4 / (pi k) = 1.273239544735), a_k = 7.3e-17 |
| coefficients | k = 2 | b_k = 1.6e-19 (theory 0), a_k = -1.2e-17 |
| coefficients | k = 3 | b_k = 0.424413181578 (4 / (pi k) = 0.424413181578), a_k = 7.7e-17 |
| coefficients | k = 4 | b_k = 7.4e-17 (theory 0), a_k = -3.5e-18 |
| coefficients | k = 5 | b_k = 0.254647908947 (4 / (pi k) = 0.254647908947), a_k = 1.7e-16 |
| coefficients | k = 6 | b_k = -8.1e-17 (theory 0), a_k = 2.1e-17 |
| coefficients | k = 7 | b_k = 0.181891363534 (4 / (pi k) = 0.181891363534), a_k = -2.4e-17 |
| coefficients | k = 8 | b_k = 3.0e-17 (theory 0), a_k = 1.3e-16 |
| coefficients | k = 9 | b_k = 0.141471060526 (4 / (pi k) = 0.141471060526), a_k = 2.8e-17 |
| coefficients | k = 10 | b_k = 3.2e-16 (theory 0), a_k = 3.4e-17 |
| coefficients | k = 11 | b_k = 0.115749049521 (4 / (pi k) = 0.115749049521), a_k = 4.4e-17 |
| coefficients | k = 12 | b_k = 2.4e-17 (theory 0), a_k = 3.8e-17 |
| coefficients | k = 13 | b_k = 0.097941503441 (4 / (pi k) = 0.097941503441), a_k = 1.1e-17 |
| coefficients | k = 14 | b_k = -1.4e-16 (theory 0), a_k = -1.2e-17 |
| coefficients | k = 15 | b_k = 0.084882636316 (4 / (pi k) = 0.084882636316), a_k = 2.4e-17 |
| coefficients | k = 16 | b_k = 6.8e-18 (theory 0), a_k = 1.3e-17 |
| mean square | n = 1 | E_n = 1.190227128239, 4 / (pi n) = 1.273239544735, n E_n = 1.190227128 |
| mean square | n = 2 | E_n = 0.624342886134, 4 / (pi n) = 0.636619772368, n E_n = 1.248685772 |
| mean square | n = 4 | E_n = 0.316686636958, 4 / (pi n) = 0.318309886184, n E_n = 1.266746548 |
| mean square | n = 8 | E_n = 0.158948829698, 4 / (pi n) = 0.159154943092, n E_n = 1.271590638 |
| mean square | n = 16 | E_n = 0.079551602728, 4 / (pi n) = 0.079577471546, n E_n = 1.272825644 |
| mean square | n = 32 | E_n = 0.039785498863, 4 / (pi n) = 0.039788735773, n E_n = 1.273135964 |
| mean square | n = 64 | E_n = 0.019893963169, 4 / (pi n) = 0.019894367886, n E_n = 1.273213643 |
| mean square | n = 128 | E_n = 0.009947133350, 4 / (pi n) = 0.009947183943, n E_n = 1.273233069 |
| gibbs zoom | n = 5 | peak at n x / pi = 0.500000004, S_n = 1.182328209 |
| gibbs zoom | n = 20 | peak at n x / pi = 0.500000006, S_n = 1.179188137 |
| gibbs zoom | n = 200 | peak at n x / pi = 0.500000015, S_n = 1.178981828 |
| gibbs | n = 1 | overshoot 0.136619772368 (limit 0.089489872236), excess 4.713e-02, 24 n^2 excess 1.131118, peak at x = 1.570796337332 (pi / (2n) = 1.570796326795) |
| gibbs | n = 2 | overshoot 0.100210877438 (limit 0.089489872236), excess 1.072e-02, 24 n^2 excess 1.029216, peak at x = 0.785398170960 (pi / (2n) = 0.785398163397) |
| gibbs | n = 5 | overshoot 0.091164104429 (limit 0.089489872236), excess 1.674e-03, 24 n^2 excess 1.004539, peak at x = 0.314159267581 (pi / (2n) = 0.314159265359) |
| gibbs | n = 10 | overshoot 0.089907009809 (limit 0.089489872236), excess 4.171e-04, 24 n^2 excess 1.001130, peak at x = 0.157079632921 (pi / (2n) = 0.157079632679) |
| gibbs | n = 20 | overshoot 0.089594068304 (limit 0.089489872236), excess 1.042e-04, 24 n^2 excess 1.000282, peak at x = 0.078539817219 (pi / (2n) = 0.078539816340) |
| gibbs | n = 50 | overshoot 0.089506539655 (limit 0.089489872236), excess 1.667e-05, 24 n^2 excess 1.000045, peak at x = 0.031415926718 (pi / (2n) = 0.031415926536) |
| gibbs | n = 100 | overshoot 0.089494038950 (limit 0.089489872236), excess 4.167e-06, 24 n^2 excess 1.000011, peak at x = 0.015707963294 (pi / (2n) = 0.015707963268) |
| gibbs | n = 1000 | overshoot 0.089489913903 (limit 0.089489872236), excess 4.167e-08, 24 n^2 excess 1.000000, peak at x = 0.001570796382 (pi / (2n) = 0.001570796327) |
| gibbs | n = 10000 | overshoot 0.089489872653 (limit 0.089489872236), excess 4.167e-10, 24 n^2 excess 1.000004, peak at x = 0.000157079634 (pi / (2n) = 0.000157079633) |
| picard error | n = 0 | largest error on [0, 1] 1.718e+00, 1 / n! = 1.000e+00 |
| picard error | n = 1 | largest error on [0, 1] 7.183e-01, 1 / n! = 1.000e+00 |
| picard error | n = 2 | largest error on [0, 1] 2.183e-01, 1 / n! = 5.000e-01 |
| picard error | n = 3 | largest error on [0, 1] 5.162e-02, 1 / n! = 1.667e-01 |
| picard error | n = 4 | largest error on [0, 1] 9.948e-03, 1 / n! = 4.167e-02 |
| picard error | n = 5 | largest error on [0, 1] 1.615e-03, 1 / n! = 8.333e-03 |
| picard error | n = 6 | largest error on [0, 1] 2.263e-04, 1 / n! = 1.389e-03 |
| picard error | n = 7 | largest error on [0, 1] 2.786e-05, 1 / n! = 1.984e-04 |
| picard error | n = 8 | largest error on [0, 1] 3.059e-06, 1 / n! = 2.480e-05 |
| picard error | n = 9 | largest error on [0, 1] 3.029e-07, 1 / n! = 2.756e-06 |
| picard error | n = 10 | largest error on [0, 1] 2.731e-08, 1 / n! = 2.756e-07 |
| picard error | n = 11 | largest error on [0, 1] 2.261e-09, 1 / n! = 2.505e-08 |
| picard error | n = 12 | largest error on [0, 1] 1.729e-10, 1 / n! = 2.088e-09 |
| picard error | n = 13 | largest error on [0, 1] 1.229e-11, 1 / n! = 1.606e-10 |
| picard error | n = 14 | largest error on [0, 1] 8.149e-13, 1 / n! = 1.147e-11 |
| picard error | n = 15 | largest error on [0, 1] 5.018e-14, 1 / n! = 7.647e-13 |
| picard error | n = 16 | largest error on [0, 1] 2.665e-15, 1 / n! = 4.779e-14 |
| picard error | n = 17 | largest error on [0, 1] 8.882e-16, 1 / n! = 2.811e-15 |
| picard error | n = 18 | largest error on [0, 1] 8.882e-16, 1 / n! = 1.562e-16 |
| picard error | n = 19 | largest error on [0, 1] 8.882e-16, 1 / n! = 8.221e-18 |
| picard error | n = 20 | largest error on [0, 1] 8.882e-16, 1 / n! = 4.110e-19 |
| trace-determinant | trace -3, determinant -2 | eigenvalues 0.561553 +0.000000i, -3.561553 +0.000000i; orbits: saddle |
| trace-determinant | trace -3, determinant -1 | eigenvalues 0.302776 +0.000000i, -3.302776 +0.000000i; orbits: saddle |
| trace-determinant | trace -3, determinant 0.5 | eigenvalues -0.177124 +0.000000i, -2.822876 +0.000000i; orbits: stable node |
| trace-determinant | trace -3, determinant 1 | eigenvalues -0.381966 +0.000000i, -2.618034 +0.000000i; orbits: stable node |
| trace-determinant | trace -3, determinant 2.25 | eigenvalues -1.500000 +0.000000i, -1.500000 +0.000000i; orbits: stable node |
| trace-determinant | trace -3, determinant 4 | eigenvalues -1.500000 +1.322876i, -1.500000 -1.322876i; orbits: stable spiral |
| trace-determinant | trace -2, determinant -2 | eigenvalues 0.732051 +0.000000i, -2.732051 +0.000000i; orbits: saddle |
| trace-determinant | trace -2, determinant -1 | eigenvalues 0.414214 +0.000000i, -2.414214 +0.000000i; orbits: saddle |
| trace-determinant | trace -2, determinant 0.5 | eigenvalues -0.292893 +0.000000i, -1.707107 +0.000000i; orbits: stable node |
| trace-determinant | trace -2, determinant 1 | eigenvalues -1.000000 +0.000000i, -1.000000 +0.000000i; orbits: stable node |
| trace-determinant | trace -2, determinant 2.25 | eigenvalues -1.000000 +1.118034i, -1.000000 -1.118034i; orbits: stable spiral |
| trace-determinant | trace -2, determinant 4 | eigenvalues -1.000000 +1.732051i, -1.000000 -1.732051i; orbits: stable spiral |
| trace-determinant | trace -1, determinant -2 | eigenvalues 1.000000 +0.000000i, -2.000000 +0.000000i; orbits: saddle |
| trace-determinant | trace -1, determinant -1 | eigenvalues 0.618034 +0.000000i, -1.618034 +0.000000i; orbits: saddle |
| trace-determinant | trace -1, determinant 0.5 | eigenvalues -0.500000 +0.500000i, -0.500000 -0.500000i; orbits: stable spiral |
| trace-determinant | trace -1, determinant 1 | eigenvalues -0.500000 +0.866025i, -0.500000 -0.866025i; orbits: stable spiral |
| trace-determinant | trace -1, determinant 2.25 | eigenvalues -0.500000 +1.414214i, -0.500000 -1.414214i; orbits: stable spiral |
| trace-determinant | trace -1, determinant 4 | eigenvalues -0.500000 +1.936492i, -0.500000 -1.936492i; orbits: stable spiral |
| trace-determinant | trace 0, determinant -2 | eigenvalues 1.414214 +0.000000i, -1.414214 +0.000000i; orbits: saddle |
| trace-determinant | trace 0, determinant -1 | eigenvalues 1.000000 +0.000000i, -1.000000 +0.000000i; orbits: saddle |
| trace-determinant | trace 0, determinant 0.5 | eigenvalues 0.000000 +0.707107i, 0.000000 -0.707107i; orbits: centre |
| trace-determinant | trace 0, determinant 1 | eigenvalues 0.000000 +1.000000i, 0.000000 -1.000000i; orbits: centre |
| trace-determinant | trace 0, determinant 2.25 | eigenvalues 0.000000 +1.500000i, 0.000000 -1.500000i; orbits: centre |
| trace-determinant | trace 0, determinant 4 | eigenvalues 0.000000 +2.000000i, 0.000000 -2.000000i; orbits: centre |
| trace-determinant | trace 1, determinant -2 | eigenvalues 2.000000 +0.000000i, -1.000000 +0.000000i; orbits: saddle |
| trace-determinant | trace 1, determinant -1 | eigenvalues 1.618034 +0.000000i, -0.618034 +0.000000i; orbits: saddle |
| trace-determinant | trace 1, determinant 0.5 | eigenvalues 0.500000 +0.500000i, 0.500000 -0.500000i; orbits: unstable spiral |
| trace-determinant | trace 1, determinant 1 | eigenvalues 0.500000 +0.866025i, 0.500000 -0.866025i; orbits: unstable spiral |
| trace-determinant | trace 1, determinant 2.25 | eigenvalues 0.500000 +1.414214i, 0.500000 -1.414214i; orbits: unstable spiral |
| trace-determinant | trace 1, determinant 4 | eigenvalues 0.500000 +1.936492i, 0.500000 -1.936492i; orbits: unstable spiral |
| trace-determinant | trace 2, determinant -2 | eigenvalues 2.732051 +0.000000i, -0.732051 +0.000000i; orbits: saddle |
| trace-determinant | trace 2, determinant -1 | eigenvalues 2.414214 +0.000000i, -0.414214 +0.000000i; orbits: saddle |
| trace-determinant | trace 2, determinant 0.5 | eigenvalues 1.707107 +0.000000i, 0.292893 +0.000000i; orbits: unstable node |
| trace-determinant | trace 2, determinant 1 | eigenvalues 1.000000 +0.000000i, 1.000000 +0.000000i; orbits: unstable node |
| trace-determinant | trace 2, determinant 2.25 | eigenvalues 1.000000 +1.118034i, 1.000000 -1.118034i; orbits: unstable spiral |
| trace-determinant | trace 2, determinant 4 | eigenvalues 1.000000 +1.732051i, 1.000000 -1.732051i; orbits: unstable spiral |
| trace-determinant | trace 3, determinant -2 | eigenvalues 3.561553 +0.000000i, -0.561553 +0.000000i; orbits: saddle |
| trace-determinant | trace 3, determinant -1 | eigenvalues 3.302776 +0.000000i, -0.302776 +0.000000i; orbits: saddle |
| trace-determinant | trace 3, determinant 0.5 | eigenvalues 2.822876 +0.000000i, 0.177124 +0.000000i; orbits: unstable node |
| trace-determinant | trace 3, determinant 1 | eigenvalues 2.618034 +0.000000i, 0.381966 +0.000000i; orbits: unstable node |
| trace-determinant | trace 3, determinant 2.25 | eigenvalues 1.500000 +0.000000i, 1.500000 +0.000000i; orbits: unstable node |
| trace-determinant | trace 3, determinant 4 | eigenvalues 1.500000 +1.322876i, 1.500000 -1.322876i; orbits: unstable spiral |
| centre | a = -1 | r(40) = 0.074535599, formula 0.074535599 |
| centre | a = 0 | r(40) = 0.100000000, formula 0.100000000 |
| centre | a = 1 | r(40) = 0.223606797, formula 0.223606798 |
| lorenz exponent | from (1, 1, 1), T = 10000 | exponents 0.90543, -0.00030, -14.57180, sum -13.666667 (-41/3 = -13.666667) |
| lorenz exponent | from (-5, 3, 20), T = 10000 | exponents 0.90436, 0.00125, -14.57227, sum -13.666667 (-41/3 = -13.666667) |
| lorenz exponent | from (0.1, -8, 35), T = 10000 | exponents 0.90655, 0.00060, -14.57382, sum -13.666667 (-41/3 = -13.666667) |
| feigenbaum | r x (1 - x), n = 2 | r_n = 3.44948974278318, delta_n = 4.751446218 |
| feigenbaum | r x (1 - x), n = 3 | r_n = 3.54409035955192, delta_n = 4.656251018 |
| feigenbaum | r x (1 - x), n = 4 | r_n = 3.56440726609543, delta_n = 4.668242236 |
| feigenbaum | r x (1 - x), n = 5 | r_n = 3.56875941954383, delta_n = 4.668739469 |
| feigenbaum | r x (1 - x), n = 6 | r_n = 3.56969160980140, delta_n = 4.669132151 |
| feigenbaum | r x (1 - x), n = 7 | r_n = 3.56989125937812, delta_n = 4.669183004 |
| feigenbaum | r x (1 - x), n = 8 | r_n = 3.56993401837398, delta_n = 4.669198082 |
| feigenbaum | r x (1 - x), n = 9 | r_n = 3.56994317604840, delta_n = 4.669200804 |
| feigenbaum | r x (1 - x), n = 10 | r_n = 3.56994513734217, delta_n = 4.669201553 |
| feigenbaum | r sin(pi x), n = 2 | r_n = 0.83326635374569, delta_n = 4.470898651 |
| feigenbaum | r sin(pi x), n = 3 | r_n = 0.85860905990212, delta_n = 4.628708562 |
| feigenbaum | r sin(pi x), n = 4 | r_n = 0.86408417370872, delta_n = 4.660516215 |
| feigenbaum | r sin(pi x), n = 5 | r_n = 0.86525896069663, delta_n = 4.667351596 |
| feigenbaum | r sin(pi x), n = 6 | r_n = 0.86551066382286, delta_n = 4.668804534 |
| feigenbaum | r sin(pi x), n = 7 | r_n = 0.86556457550933, delta_n = 4.669116692 |
| feigenbaum | r sin(pi x), n = 8 | r_n = 0.86557612195163, delta_n = 4.669183409 |
| feigenbaum | r sin(pi x), n = 9 | r_n = 0.86557859485563, delta_n = 4.669197711 |
| feigenbaum | r sin(pi x), n = 10 | r_n = 0.86557912447638, delta_n = 4.669200814 |
| logistic exponent | r = 4 | 0.693110564 (ln 2 = 0.693147181) |
| mandelbrot area | n = 32, 1024 steps, 16 grids | 1.501083, standard error 1.1e-02, late 5.7e-03, stated error 3.8e-02, distance from 1.5065918849 5.5e-03 |
| mandelbrot area | n = 64, 2048 steps, 16 grids | 1.510429, standard error 5.5e-03, late 2.1e-03, stated error 1.9e-02, distance from 1.5065918849 3.8e-03 |
| mandelbrot area | n = 128, 4096 steps, 16 grids | 1.507783, standard error 3.0e-03, late 9.8e-04, stated error 9.9e-03, distance from 1.5065918849 1.2e-03 |
| mandelbrot area | n = 256, 8192 steps, 16 grids | 1.506895, standard error 1.1e-03, late 3.6e-04, stated error 3.8e-03, distance from 1.5065918849 3.0e-04 |
| mandelbrot area | n = 512, 16384 steps, 16 grids | 1.506595, standard error 5.7e-04, late 2.1e-04, stated error 1.9e-03, distance from 1.5065918849 3.4e-06 |
| mandelbrot area | n = 1024, 32768 steps, 16 grids | 1.506655, standard error 2.7e-04, late 1.1e-04, stated error 9.2e-04, distance from 1.5065918849 6.3e-05 |
| mandelbrot bound | 8 coefficients | area <= 2.443702 |
| mandelbrot bound | 128 coefficients | area <= 2.027808 |
| mandelbrot bound | 2048 coefficients | area <= 1.854613 |
