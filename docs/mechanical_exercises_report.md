# Section 21 — Mechanical systems

Source: [course chapter 21](https://jschoeberl.github.io/IntroSC/ODEs/mechanical.html).
The `Newmark` branch was merged into `main` before creating
`mechanical-exercises-20-21`. This report covers distance constraints, the
exact Jacobian, mechanical structures, long-time pendulum energy and the
Verlet stability threshold. All measurements come from the C++ implementation.

## Reproduce

From the repository root:

```sh
cmake -S . -B build -DFETCHCONTENT_UPDATES_DISCONNECTED=ON
cmake --build build -j 4
ctest --test-dir build --output-on-failure
PYTHONPATH=build/mechsystem ./build/validation-venv/bin/python -B mechsystem/test_bindings.py
./build/mechsystem/test_mass_spring
(cd mechsystem && ../build/validation-venv/bin/python -B test_mass_spring.py)
./build/mechanical_experiments demos/mechanical_results
python3 -B demos/plot_mechanical.py
python3 -B -m unittest discover -s tests -p test_mechanical_plot.py -v
```

The Python executable above is the environment used for these measurements;
use the Python configured by CMake if your environment differs. Configuration
requires the existing pybind11 dependency and the initialized `nanoblas`
submodule. Catch2 is already pinned by the project; no new dependency was added.
CSV files under `demos/mechanical_results` include positions of every mass,
energy, constraint residuals and multipliers. Five SVGs are generated from them.

## Distance constraints and consistent initial conditions

`DistanceConstraint { length, connectors }` joins two masses or a mass and a
fixed anchor. `MassSpringSystem<D>` holds the constraints and extends its
state by one multiplier per constraint:

$$
x=(x_1,\ldots,x_N,\lambda_1,\ldots,\lambda_q),
\qquad \dim x=DN+q.
$$

For a connector pair let $d=p_1-p_2$ and $c=|d|^2-l^2$.
`MSS_Function` adds $2\lambda d$ to the force on endpoint 1 and
$-2\lambda d$ to endpoint 2. Every physical force is divided by the receiving
mass. Algebraic rows return $c(x)$. Thus the mass operator is
`Projector(dim,0,positionDimension())`, not identity.

`initializeAcceleration()` checks $c(x_0)=0$ and $Bv_0=0$, where
$B=\partial c/\partial x$. It then solves the initial acceleration/multiplier
system

$$
\begin{pmatrix}I&-M^{-1}B^T\\B&0\end{pmatrix}
\begin{pmatrix}a_0\\\lambda_0\end{pmatrix}
=
\begin{pmatrix}a_{\rm free}\\-2|v_1-v_2|^2\end{pmatrix}.
$$

The multiplier's velocity and acceleration are auxiliary numerical states,
not physical velocities. They are retained between simulation chunks.
Independent constraints are required; redundant constraints can make this
initialization singular.

Python bindings now support both 2D and 3D, coordinate/velocity tuples,
constraints, energy and the `rhoinf` parameter. They compare the current model
and state to an initialization snapshot: an external mass/position/velocity
change triggers reinitialization, while unchanged continuation retains the
full generalized-alpha history. For example:

```python
from mass_spring import MassSpringSystem2d, Fix, Mass, DistanceConstraint
system = MassSpringSystem2d()
system.gravity = (0, -9.81)
anchor = system.add(Fix((0, 0)))
bob = system.add(Mass(1, (1, 0)))
system.add(DistanceConstraint(1, (anchor, bob)))
system[bob].vel = (0, 0.5)  # tangent to the constraint
system.simulate(0.1, 20, rhoinf=0.8)
print(system.getState(), system.energy)
```

## Exact mechanical Jacobian

For each spring, with $r=|d|$, the force derivative uses

$$
K=k\left[(1-l/r)I+(l/r^3)dd^T\right].
$$

Its four physical blocks are $-K/m_1$, $K/m_1$, $K/m_2$, $-K/m_2$;
fixed endpoints contribute no unknown block. Constraint forces contribute
$\pm2\lambda I/m_i$ physical blocks, $\pm2d/m_i$ multiplier columns and
$\pm2d^T$ algebraic rows. Gravity has zero position derivative.

Regression tests compare **all entries** against centered finite differences
in both 2D and 3D, including unequal masses, fixed and movable endpoints,
multiple constraints and nonzero multipliers. The tests also check the
consistent initial acceleration, distance preservation, Verlet's second
order and its `N+1` force evaluations for `N` steps. Python tests cover
continued simulation and mutations after initialization.

## Newmark, generalized-alpha and Verlet

Newmark uses `gamma=1/2`, `beta=1/4`. Its initial acceleration now solves
`mass(a0)=rhs(x0)` instead of incorrectly assuming identity mass. For singular
DAE mass operators, supply consistent acceleration to `SolveODE_Alpha`.

The inherited generalized-alpha implementation deliberately retains the
**endpoint-force-weighted variant**:

$$
M[(1-\alpha_m)a_{n+1}+\alpha_m a_n]
=(1-\alpha_f)F(x_{n+1})+\alpha_f F(x_n).
$$

This is not $F((1-\alpha_f)x_{n+1}+\alpha_f x_n)$ for nonlinear forces.
Its algebraic rows preserve initially satisfied distance constraints.
`rhoinf=1` supplies no high-frequency damping; `rhoinf=0.8` damps it.

`SolveODE_Verlet` performs velocity-Verlet, caching acceleration between steps:

$$
v_{n+1/2}=v_n+\tfrac h2a_n,\quad
x_{n+1}=x_n+h v_{n+1/2},\quad
v_{n+1}=v_{n+1/2}+\tfrac h2a(x_{n+1}).
$$

It is explicit and receives acceleration directly. It cannot enforce the
singular DAE constraint system without a separate constrained-Verlet algorithm.

## Pendulum energy over 1000 periods

We solve $\alpha''=-9.81\sin\alpha$, starting at $(\alpha,v)=(0.5,0)$.
Energy is $E=v^2/2+9.81(1-\cos\alpha)$. The nonlinear period is computed from
$4K(\sin(0.25))/\sqrt{9.81}$ by Simpson quadrature; it is about `2.0378679`.
All four methods use 100 steps per period, 100,000 steps in total,
`h=0.02037867915` and `T=2037.867915`.

| Method | Initial energy | Final energy | Maximum relative energy error |
|---|---:|---:|---:|
| Explicit Euler | 1.20091507 | 1860.28915 | 1555.8826 |
| Implicit Euler | 1.20091507 | `1.1924e-17` | 1 |
| Crank–Nicolson | 1.20091507 | 1.20088557 | `4.15195e-5` |
| Störmer–Verlet | 1.20091507 | 1.20006250 | `9.97721e-4` |

Euler adds energy or damps it away. Verlet has bounded oscillatory error in
this experiment. Crank–Nicolson has a smaller bounded measured energy error,
but is **not exactly energy preserving for this nonlinear pendulum**; it is
also not the symplectic implicit midpoint method. No universal long-time
energy guarantee is inferred from one finite run.

![Pendulum energy](pictures/mechanical_energy.svg)

## Verlet stability and the chain eigenvalues

The stability test uses six unit masses and seven springs of stiffness 100,
rest length 1, between anchors at 0 and 7 in one dimension. Linearization
about equilibrium yields eigenvalues

$$
\lambda_j=4k\sin^2\!\left(\frac{j\pi}{2(N+1)}\right),\quad
\lambda_{\max}=380.19377358.
$$

Verlet requires $h\sqrt{\lambda_{\max}}<2$ for robust bounded oscillation,
so the critical supremum is `hcrit=0.1025716863`. The initial displacement is
`0.001` times the highest eigenvector, with zero initial velocity. Each run
attempts 3000 steps; a dedicated instability exception stops at a displacement
energy ratio above `1e6`. Other solver/programming failures are not relabeled
as physical instability.

| h / hcrit | Outcome | Completed steps |
|---:|---|---:|
| 0.5 | bounded | 3000 |
| 0.9 | bounded | 3000 |
| 0.99 | bounded | 3000 |
| 1.0 | bounded for this special zero-velocity mode | 3000 |
| 1.01 | unstable | 26 |
| 1.1 | unstable | 9 |

At equality the amplification has a repeated root; generic data can grow
linearly, so the special bounded equality run is not a general stability
claim. The plotted diagnostic is **displacement energy**
$\frac12\lambda_{\max}\|x-x_{\rm eq}\|^2/E(0)$, not total kinetic-plus-potential
energy. The scan brackets the threshold and agrees with the analytic spectrum;
it does not determine an optimal nonlinear step for every structure.

![Verlet threshold](pictures/mechanical_stability.svg)

## Constrained pendulum: rho=1 versus rho=0.8

Both runs use the same consistent initial state, unit length/mass, angle 0.5,
zero velocity, `h=0.005`, `T=10`. The figure plots the **signed** residual
$c(x)$ and the multiplier; CSVs also retain the maximum absolute residual.

| rhoinf | Maximum absolute residual over all steps | Sampled multiplier range |
|---:|---:|---:|
| 1 | `1.02e-14` | `[-8.561,-1.611]` |
| 0.8 | `4.29e-13` | `[-6.106,-4.304]` |

Both preserve distance to solver precision. Without damping the multiplier
has larger alternating oscillations, while physical positions remain close.
A longer trial with `rhoinf=1`, `T=20` and the same step lost Newton convergence
around `t=11.2`; the saved comparison deliberately uses the common completed
interval `T=10`. This is a limitation of the undamped auxiliary multiplier
history and absolute Newton tolerance, not evidence that constraints or
multipliers remain robust indefinitely. Reducing `rhoinf` is the course's
recommended damping mechanism.

![Constraints and multipliers](pictures/mechanical_constraints.svg)

## Mechanical structures

The runner also builds and simulates:

- A five-mass, two-dimensional spring chain under gravity (`k=100`, `T=2`).
- A rigid double pendulum with two unit-length constraints (`T=5`).
- A three-mass triangulated crane boom attached to three fixed supports
  (`k=200`, `T=2`), with a vertical initial velocity exciting vibration.
- A three-mass rigid spinning top anchored at the origin, with three
  intermass and three anchor distance constraints (`T=1`). Its axis is tilted
  by 0.3 rad and its initial velocities are a consistent rotation at speed 10.

All use `rhoinf=0.8`. The rigid double pendulum's maximum distance residual
is `4.44e-15`; the top's is `5.48e-15`. The top's vertical angular momentum
changes from `28.66009467` to `28.66009056` (relative change about `1.44e-7`),
while its energy changes from `178.1155529` to `178.1154916`. Gravity can change
other angular-momentum components; these finite-run measurements do not imply
exact discrete conservation. The crane energy remains near `0.02`, with
vibration visible in its trajectories.

![Structure trajectories](pictures/mechanical_trajectories.svg)

![Structure energy](pictures/mechanical_structures.svg)

## Validation and remaining boundaries

The original C++/Python mechanical examples build and run. Targeted C++
regressions, seven Python binding tests and four data/figure tests pass.
The integrated project validation passes 53 C++ tests and 37 Python tests
(30 figure/data tests plus seven binding tests) before merging the exercise branch.
The inherited interactive `mass_spring.ipynb` renderer needs `pythreejs`;
its browser visualization was not executed in this validation.
Invalid step counts/dimensions, nonfinite inputs, inconsistent constraints and
coincident spring endpoints are rejected. The exact direction of a positive
rest-length spring at zero separation is undefined; no arbitrary direction
is invented. Dense Newton solves remain intended for small educational models,
not large sparse or redundant constrained systems.
