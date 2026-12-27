# 3. Linear stability of fixed points

What happens near a point where a system of differential equations stands still? If the Jacobian there has no eigenvalue on the imaginary axis, its eigenvalues answer the question: they say whether neighbours come back or leave, whether they turn, and how fast. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S07 — The six types in the trace–determinant plane

**Statement.** Let $A$ be a real $2 \times 2$ matrix with trace $\tau$ and determinant $\Delta \ne 0$. Its eigenvalues are $\lambda_{1,2} = \frac{\tau}{2} \pm \sqrt{\frac{\tau^2}{4} - \Delta}$, and the origin of $x' = Ax$ is

| Condition | Eigenvalues | Type |
|---|---|---|
| $\Delta < 0$ | real, of opposite sign | saddle |
| $\Delta > 0$, $\tau^2 \ge 4\Delta$ | real, of the sign of $\tau$ | node, stable for $\tau < 0$ |
| $\Delta > 0$, $0 < \tau^2 < 4\Delta$ | complex, real part $\tau/2$ | spiral, stable for $\tau < 0$ |
| $\Delta > 0$, $\tau = 0$ | $\pm i\sqrt{\Delta}$ | centre |

![Types in the trace-determinant plane](figures/trace-determinant.svg)

*Figure: 42 matrices by trace and determinant, coloured by the type that 16 orbits of each show, with the parabola $\Delta = \tau^2/4$ between nodes and spirals.*

**Assumptions and where they break.** $\Delta \ne 0$: with an eigenvalue 0 there is a line of fixed points and none of the types applies. On the parabola the eigenvalues coincide; the orbits are those of a node, but with only one straight direction when $A$ is not a multiple of the identity.

**Proof outline.** The characteristic polynomial is $\lambda^2 - \tau\lambda + \Delta$. In a basis of (generalised) eigenvectors the solution is $e^{\lambda_1 t}, e^{\lambda_2 t}$ times constants, $e^{\tau t/2}$ times a rotation by $t\sqrt{\Delta - \tau^2/4}$, or $e^{\lambda t}$ times a shear that grows like $t$. An orbit cannot cross the straight orbits along real eigenvectors, so it turns by less than $\pi$ in all; with complex eigenvalues it turns for ever. In reversed time both eigenvalues change sign, so the orbits of a saddle leave in both directions of time. See Hirsch, Smale and Devaney, *Differential Equations, Dynamical Systems, and an Introduction to Chaos*, chapters 3 and 4.

**Code.** `eigen2` and `classify_linear` in `src/stability.c` evaluate the formulas. `watch_fixed_point` does not use them: it follows 16 orbits of any field forwards and backwards with the Runge–Kutta steps of `plane_step` until the distance has changed by a given factor or a time is over, adds up the angle they turn, and names the type from what they did; `linear_field` is $x' = Ax$.

**Numerical check.** `test_orbits_match_the_type_of_every_eigenvalue_case`: for $\tau = -3, \dots, 3$ and $\Delta = -2, -1, \frac12, 1, \frac94, 4$, each with a companion matrix and a similar matrix (84 in all), the type from the eigenvalues and the type from the orbits both equal the table, and the eigenvalues satisfy the characteristic equation within $1 \times 10^{-14}$. `test_zero_eigenvalue_is_undecided`: $\operatorname{diag}(-1, 0)$ gets no type. `test_linear_orbits_are_exponentials`: integrated orbits of a node, a spiral and a double eigenvalue equal the closed forms within $1 \times 10^{-9}$.

## S08 — The linear part decides when no eigenvalue is on the imaginary axis

**Statement.** Let $f(p) = 0$, $f$ continuously differentiable, and let no eigenvalue of $A = Df(p)$ have real part 0. Then the orbits of $x' = f(x)$ near $p$ correspond one to one to those of $x' = Ax$ (Hartman–Grobman): $p$ attracts its neighbours if both real parts are negative and repels some if one is positive. For smooth $f$ small orbits turn and grow at the rates $\operatorname{Im}\lambda$ and $\operatorname{Re}\lambda$.

For the damped pendulum $x'' = -\sin x - c x'$ the bottom has $\lambda = -\frac{c}{2} \pm i\sqrt{1 - \frac{c^2}{4}}$ and the top $\lambda = -\frac{c}{2} \pm \sqrt{1 + \frac{c^2}{4}}$.

![Orbits of the damped pendulum](figures/pendulum.svg)

*Figure: orbits of the pendulum with $c = 0.3$. They spiral into the bottom at $x = 0$ and $x = 2\pi$; the top at $x = \pi$ is a saddle, and the two orbits that end there (black) separate the two.*

**Assumptions and where they break.** The theorem is local and says nothing about how near is near. The one-to-one correspondence is continuous but need not be smooth, so it alone does not carry the spiral from $A$ to $f$; for a twice differentiable field in the plane the angle does behave as in the linear system (Hartman's theorem for the plane). With a real part 0 everything can happen, S09.

**Proof outline.** With $x = p + u$, $u' = Au + g(u)$ and $\lvert g(u) \rvert = o(\lvert u \rvert)$. For negative real parts there is a quadratic form $V$ with $\dot V \le -\varepsilon V$ under $A$, and near 0 the remainder cannot undo it (Lyapunov's first method). For the general case see Hartman, *Ordinary Differential Equations*, chapter IX. An orbit of amplitude $\varepsilon$ feels an error of relative size $\varepsilon^2$ in the pendulum, whose field has no quadratic terms at its fixed points.

**Code.** `jacobian2` takes central differences; the type comes from `classify_linear` and, independently, from `watch_fixed_point` on the nonlinear field.

**Numerical check.** `test_nonlinear_fixed_points_have_the_type_of_the_jacobian`: for the bottom and the top of the pendulum ($c = 0.3$) and the origin of van der Pol's oscillator with $\mu = 1$ and $\mu = 3$, the Jacobian is exact within $1 \times 10^{-9}$ and the orbits show its type: stable spiral, saddle, unstable spiral, unstable node. `test_rates_near_a_fixed_point_are_the_eigenvalues`: the angular frequency and the decay rate of a swing of amplitude $10^{-3}$ equal $\sqrt{1 - c^2/4}$ and $-c/2$ within a relative $1 \times 10^{-5}$; along the eigenvectors at the top the distance changes at the rates $\lambda_{1,2}$ within a relative $1 \times 10^{-6}$.

## S09 — A centre decides nothing

**Statement.** The system

$$x' = -y + a x (x^2 + y^2), \qquad y' = x + a y (x^2 + y^2)$$

has the Jacobian $\begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$ at the origin for every $a$, a centre. Its orbits have $r(t) = r_0/\sqrt{1 - 2 a r_0^2 t}$: they spiral in for $a < 0$, out for $a > 0$, and are circles only for $a = 0$.

![Radius of the orbits against time](figures/centre.svg)

*Figure: the radius of the orbit from $r_0 = 0.1$ for $a = -1, 0, 1$, integrated (dots) and by the formula (lines).*

**Assumptions and where they break.** The orbits for $a > 0$ reach infinity at $t = 1/(2 a r_0^2)$. The approach for $a < 0$ is like $1/\sqrt{t}$, slower than any exponential, which is why no eigenvalue can show it.

**Proof outline.** In polar coordinates $r' = a r^3$ and $\theta' = 1$; separate the variables. See Strogatz, *Nonlinear Dynamics and Chaos*, example 6.3.2.

**Code.** `jacobian2`, `classify_linear` and `watch_fixed_point`, with starts at distance 0.1 that are followed until the distance has changed by a factor 3.

**Numerical check.** `test_a_centre_does_not_decide`: for $a = -1, 0, 1$ the linear part is a centre each time, the orbits show a stable spiral, a centre and an unstable spiral, and $r(40)$ from $r_0 = 0.1$ equals the formula within a relative $1 \times 10^{-8}$.

## References

- M. W. Hirsch, S. Smale and R. L. Devaney, *Differential Equations, Dynamical Systems, and an Introduction to Chaos*, 3rd ed., Academic Press 2013, chapters 3, 4 and 8.
- P. Hartman, *Ordinary Differential Equations*, 2nd ed., SIAM 2002, chapters VIII and IX.
- S. H. Strogatz, *Nonlinear Dynamics and Chaos*, Perseus Books 1994, chapters 5 and 6.
