# Automatic differentiation

This report documents the Legendre-polynomial exercise (18.5) and the
AutoDiff/pendulum exercise (18.6). The CSV data is saved in `demos/`; the
generated SVG plots are saved in `docs/pictures/`.

## AutoDiff operators and elementary functions

The `AutoDiff` type was extended with the following arithmetic operators:

| Operator | Supported forms |
|---|---|
| Addition | `a + b`, including an `AutoDiff` and a scalar in either order |
| Subtraction | `a - b`, including an `AutoDiff` and a scalar in either order, and unary `-a` |
| Multiplication | `a * b`, including an `AutoDiff` and a scalar in either order |
| Division | `a / b`, including an `AutoDiff` and a scalar in either order |

It also supports the elementary functions `sin`, `cos`, `exp`, and `log` for
AutoDiff values. Their derivatives are propagated by the chain rule:

$$
\begin{aligned}
(\sin u)' &= \cos(u)u', &
(\cos u)' &= -\sin(u)u', \\
(\exp u)' &= \exp(u)u', &
(\log u)' &= \frac{u'}{u}.
\end{aligned}
$$

The arithmetic operators propagate gradients using the sum, difference,
product, and quotient rules. These operations are exercised by the demo and
focused AutoDiff tests.

## Legendre polynomials

The recurrence

$$
P_0(x)=1,\qquad P_1(x)=x,\qquad
P_n(x)=\frac{2n-1}{n}xP_{n-1}(x)-\frac{n-1}{n}P_{n-2}(x)
$$

was evaluated for orders 0 through 5 at 201 evenly spaced points over the
requested interval $-1 \leq x \leq 1$. Each independent-variable value is
seeded as an `AutoDiff<1>`, so the derivative of each polynomial is computed
automatically at the same time as its value. The plot has one panel for
$P_0,\ldots,P_5$ and a second panel for their derivatives.

At the sample point `x = 0.3`, the computed values are:

| Order | `P_n(0.3)` | `P_n'(0.3)` |
|---:|---:|---:|
| 0 | 1 | 0 |
| 1 | 0.3 | 1 |
| 2 | -0.365 | 0.9 |
| 3 | -0.3825 | -0.825 |
| 4 | 0.0729375 | -1.7775 |
| 5 | 0.34538625 | -0.1685625 |

![Legendre polynomials and their AutoDiff derivatives](pictures/legendre.svg)

The sampled values and derivatives are in
[`demos/legendre.csv`](../demos/legendre.csv).

### Interpretation

The derivative plot gives the slope of each polynomial at every point: a
positive derivative means the curve is increasing, a negative derivative
means it is decreasing, and a zero derivative marks a horizontal tangent.
For example, at $x=0.3$, $P_2'(x)=0.9$ while $P_3'(x)=-0.825$, so $P_2$ is
increasing and $P_3$ is decreasing there. $P_0$ is constant, which is why its
derivative is zero everywhere; $P_1(x)=x$ has constant derivative one.
AutoDiff obtains these slopes by propagating derivatives through the
recurrence, without a separate formula for each polynomial.

## AutoDiff and the pendulum

The pendulum state is `x = (alpha, omega)`, where `omega = alpha'`. Its
first-order right-hand side is

$$
f(\alpha,\omega) =
\begin{pmatrix}
\omega \\
-(g/l)\sin(\alpha)
\end{pmatrix},
\qquad
J(\alpha,\omega) =
\begin{pmatrix}
0 & 1 \\
-(g/l)\cos(\alpha) & 0
\end{pmatrix}.
$$

The demo uses `l = 2`, `g = 9.81`, and the sample state
`(alpha, omega) = (0.4, -0.2)`. The results are:

```text
Pendulum RHS = [-0.2, -1.9101]
Pendulum Jacobian = [[0, 1], [-4.5178, 0]]
```

The phase-plane plot shows the vector field for the same pendulum parameters;
the highlighted point is the sample state used for the printed result.

![Pendulum phase-plane vector field](pictures/pendulum.svg)

### Interpretation

At the highlighted state, the angular velocity is $-0.2$ rad/s and the
angular acceleration is approximately $-1.9101$ rad/s$^2$. Both are negative,
so the angle is decreasing and is accelerating further in the negative
direction at that instant. The acceleration opposes the positive angular
displacement, as expected for a restoring pendulum torque.

The Jacobian describes how the right-hand side changes with the state. Its
entry $J_{0,1}=1$ expresses that the rate of change of angle is the angular
velocity. The entry $J_{1,0}\approx-4.5178$ is the sensitivity of angular
acceleration to angle at the sample state; the negative sign is consistent
with the restoring force near the bottom equilibrium. The zero $J_{1,1}$
shows that this ideal pendulum model has no direct dependence of angular
acceleration on angular velocity (no damping). The Jacobian is computed by
AutoDiff, while the plotted arrows show the direction of the state derivative
throughout the displayed phase plane.

The demo also prints the AutoDiff checks supplied for this exercise:

```text
adx = Value: 1, Deriv: [1, 0]
ady = Value: 2, Deriv: [0, 1]
prod = Value: 2, Deriv: [2, 1]
func1(adx, ady) = Value: 0.909297, Deriv: [0.909297, -0.416147]
numdiff df/dx = 0.909297
numdiff df/dy = -0.416147
addx = Value: Value: 2, Deriv: [1], Deriv: [Value: 1, Deriv: [0]]
addx*addx = Value: Value: 4, Deriv: [4], Deriv: [Value: 4, Deriv: [2]]
sin(addx) = Value: Value: 0.909297, Deriv: [-0.416147], Deriv: [Value: -0.416147, Deriv: [-0.909297]]
```
## Automated test results

The focused tests in [`tests/test_autodiff.cpp`](../tests/test_autodiff.cpp)
check arithmetic with scalar operands and gradient propagation, the
derivatives of `cos`, `exp`, and `log`, nested differentiation, Legendre
polynomial values and derivatives, and the pendulum Jacobian. All four focused
AutoDiff, Legendre, and pendulum tests passed when run with the Debug build.

## Check the tests and regenerate the results

Run these commands from the repository root in the VS Code PowerShell
terminal. The executable writes the CSV into `demos/`; the plotting script
reads it from there and creates both SVG plots in `docs/pictures/`.

```powershell
cmake -S . -B build
cmake --build build --config Debug --target ode_tests
ctest --test-dir build -C Debug --output-on-failure -R "AutoDiff|Legendre|Pendulum"
cmake --build build --config Debug --target demo_autodiff
.\build\Debug\demo_autodiff.exe
python .\demos\plot_legendre.py
```

Outputs:

- `demos/legendre.csv` — polynomial values and AutoDiff derivatives.
- `docs/pictures/legendre.svg` — plots of orders 0–5 and their derivatives.
- `docs/pictures/pendulum.svg` — pendulum phase-plane vector field.
