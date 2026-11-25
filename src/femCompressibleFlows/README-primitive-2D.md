# Primitive-variable compressible Navier–Stokes (2D)

`calcStiffnessAndResidual2D` uses nodal unknowns `(p, ux, uy, T)` with
absolute pressure and temperature. Density is evaluated as `p/(gas_constant*T)`;
`fluid_properties.rho` is retained for input compatibility, not used as a
constant density in the equations. The former Euler assembly is commented out
immediately above the new implementation.

The test equations conserve mass, both momentum components and total energy.
The time derivative is `(dU/dY) Ydot`, where
`U=(rho, rho*ux, rho*uy, p/(gamma-1)+rho*(ux^2+uy^2)/2)`.
Viscous fluxes are integrated by parts; inviscid terms remain in strong form.
Stress uses Stokes' hypothesis, including symmetric shear and the `-2/3 mu div(u)`
term. Energy includes viscous work and Fourier conduction. Body forces are
accelerations and include their total-energy work.

Optional `fluid_properties` entries (SI defaults):

```yaml
gas_constant: 287.05
gamma: 1.4
prandtl: 0.72
# thermal_conductivity: 0.025 # optional positive override, W/(m K)
```

With no conductivity override, `k = mu*cp/prandtl`. Both viscosity and
conductivity are constant. This is a calorically perfect gas formulation.

SUPG uses the full strong residual, including stress divergence, viscous
work/dissipation and heat-flux divergence. Its conservative-space operator is
`tau*(Ni,x Ax + Ni,y Ay)`, with `Ax = Fx,Y * U,Y^-1` and similarly for `Ay`.
The operators and scalar tau are frozen at the preceding time-step solution;
the physical residual and its tangent use the current state. Tau includes
temporal, acoustic/advection and viscous/thermal scales, multiplied by
`stabilisation_parameters.tau_SUPG` (default 1, zero disables SUPG).

Mapped basis Hessians used only in the strong viscous residual are obtained by
central differentiation of the existing mapped-gradient API in reference space,
then transformed with the inverse geometry map. This retains geometry-curvature
terms for nonaffine and higher-order elements. The reference increment is 1e-5.
The tangent uses Eigen automatic differentiation of the physical residual,
including EOS and viscous work; the frozen test operator is not differentiated.

`wall` constrains velocity components only. With no temperature constraint,
a stationary no-slip wall is adiabatic (zero natural heat flux). A prescribed
wall temperature is supplied with a `T` boundary condition. Nonzero natural
viscous traction or heat flux boundary loads are not implemented here.
The 3D assembly is unchanged.

Discontinuity capturing adds the conservative weak diffusion term
`integral nu_DC * (Ni,x U,x + Ni,y U,y) dV`, where `U,x = U,Y * Y,x`.
The coefficient uses the preceding accepted state, its time derivative and
conservative gradients, with the current prescribed body force. The strong
residual R includes all physical viscous/source terms and excludes artificial
diffusion itself. With fixed equation scales S,

```
nu_DC = min(0.5 * tau_DC * h * ||S^-1 R|| / ||S^-1 grad U||,
            0.5 * h * (|u_previous| + c_previous))
```

The norms are regularised at 1e-12 times their local dimensional scales. The
residual norm is regularised to remain exactly zero for R=0. Equation scales
are `(rho, rho*a, rho*a, rho*a^2)`, where `a=sqrt(|u|^2+c^2)`, evaluated at the
previous state. This avoids combining raw dimensional mass/momentum/energy
residuals. The coefficient is nonnegative and bounded; exact solutions have
zero artificial viscosity when the lagged residual is zero. The coefficient
is frozen for the time step, as is the SUPG test operator. The diffusion flux
uses the current conservative gradient and its exact primitive-variable
Newton tangent. Lagging only the sensor avoids extra nonlinearity in Newton.

```yaml
stabilisation_parameters:
  tau_SUPG: 1.0
  tau_DC: 1.0  # default; zero disables discontinuity capturing exactly
```

This is an isotropic residual-over-gradient artificial-viscosity model,
following the conservative diffusion approach described in
[Hughes, Scovazzi and Tezduyar, section 7, equation 49](https://www.ices.utexas.edu/media/reports/2008/0804.pdf).
The norm scaling, regularisation and scalar cap above specify this
implementation. The artificial viscosity is additional to physical viscosity;
it does not guarantee positivity or a resolved shock profile on every mesh.
Compressible input accepts `mu: 0` for the inviscid limit; positive viscosity
validation in the other fluid solvers is retained.

Pressure and temperature must stay positive at nodes and integration points.
The 2D implicit solver backtracks Newton corrections until the state is valid
and the residual decreases. `solver.newton_line_search` defaults to `true`;
setting it to `false` explicitly selects undamped Newton updates. If no step is accepted, it retries at a reduced
time step without changing accepted solution histories. The configured minimum
time step must allow these retries. A successful reduced step is retained.
The optional time-step growth block is currently disabled.
The NACA0012 case starts at 1e-6 s because of the impulsive no-slip startup on
its highly stretched mesh. Temperature boundary conditions are read explicitly,
including `wall` combined with `T` for isothermal walls.

Tests (uniform state, heat conduction, shear dissipation, Couette heat balance,
body-force work, SUPG/DC tangent finite differences, DC conservation/scaling and lagged-flux linearisation,
configuration parsing and inviscid operators):

```sh
cmake -S tests/femCompressibleFlows -B /tmp/mphyfem-compressible-tests
cmake --build /tmp/mphyfem-compressible-tests
ctest --test-dir /tmp/mphyfem-compressible-tests --output-on-failure
```
