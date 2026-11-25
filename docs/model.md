# Model documentation

## V1 — 1D transient conduction (slab or cylindrical rod)

### Governing equation
rho cp dT/dt = (1/r^m) d/dr ( r^m k dT/dr ) + q''',  m = 0 (slab), 1 (cylinder)

BC: dT/dr = 0 at r = 0; -k dT/dr = h (T - T_inf) at r = R. Initial T uniform.
Standard heat-conduction equation; see e.g. Incropera & DeWitt, *Fundamentals of
Heat and Mass Transfer*, Ch. 2-3.

### Discretisation (`src/conduction.f90`)
- Cell-centred finite volume, N uniform cells of width dr = R/N.
- Cell capacity C_i = rho cp V_i, exact cell volume V_i (per m^2 or per m length x 2 pi).
- Face conductance G = k A_f / dr (A_f = r_f^m times 1 or 2 pi).
- Surface: half-cell conduction in series with convection, U = 1/(dr/(2k) + 1/h).
- Time: theta method, C_i (T' - T)/dt = theta L(T') + (1 - theta) L(T);
  theta = 0 explicit, 1 backward Euler, 0.5 Crank-Nicolson. Tridiagonal system
  solved by the Thomas algorithm.
- Explicit stability bound (theta < 0.5): dt <= 2 / (lambda_max (1 - 2 theta)),
  lambda_max bounded by Gershgorin (2 max_i sum(G)/C_i). For the slab this
  reproduces the classical Fo <= 1/2 (checked in the tests).
- Energy balance: sum C_i (T'_i - T_i) = dt Q_gen - loss exactly (to round-off),
  where loss uses the same theta weighting as the scheme.

### Assumptions / limitations (V1)
- Constant properties; uniform source; uniform grid; fixed h and T_inf.
- Per unit area (slab) or per unit length (cylinder). No gap, cladding or
  temperature-dependent properties yet.
- Analytical reference for the transient slab is the Carslaw & Jaeger /
  Incropera series (roots of zeta tan zeta = Bi, 200 terms); the cylinder is
  checked against the steady solution only, not a transient Bessel series.

### Verification results (`make test`, release build, 2026-11-24)
| Check | Result |
| --- | --- |
| Slab transient vs series, Bi=1, Fo=0.3, N=200 | max err 7.9e-7 |
| Slab transient vs series, Bi=10, Fo=0.3, N=200 | max err 2.7e-6 |
| Cylinder steady with source (N=100) | rel. err 2.0e-5 |
| Steady-state loss = generation | rel. err 3e-14 |
| Spatial order (CN) | 2.00 (N = 10..80) |
| Temporal order explicit / implicit / CN | 1.04 / 1.04 / 2.00 |
| Energy-balance closure (theta = 0, 0.5, 1) | <= 6e-12 relative |
| Explicit limit vs 0.5 dr^2/alpha | agrees to 1e-15 |
| Explicit stable at 0.9 dt_max, unstable at 1.1 dt_max | confirmed |

Temporal orders are measured against the same scheme on the same grid with
dt = 1e-5 (self-convergence), so spatial error cancels.
