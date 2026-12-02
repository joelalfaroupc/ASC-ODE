# Automatic differentiation exercises

The AutoDiff implementation in `src/autodiff.hpp` supports addition,
subtraction, multiplication, division, unary negation, scalar operands, and
the `sin`, `cos`, `exp`, and `log` functions. Derivatives are propagated using
the corresponding rules of calculus; nested `AutoDiff` types can be used to
compute higher derivatives.

## Legendre polynomials

`src/legendre.hpp` evaluates the Legendre polynomials through a requested order
for either ordinary numbers or AutoDiff values. The `demo_autodiff` executable
samples orders 0 through 5 at 201 points in `[-1, 1]`, writing values and
derivatives to `demos/legendre.csv` when run from the repository root. Generate
the plots with:

```powershell
python .\demos\plot_legendre.py
```

This creates `docs/pictures/legendre.svg` with separate panels for the
polynomials and their AutoDiff derivatives, as well as
`docs/pictures/pendulum.svg`.

## Pendulum

`PendulumAD` in `src/ode_models.hpp` represents the first-order system

$$
\begin{pmatrix}\alpha'\\\alpha''\end{pmatrix}
=
\begin{pmatrix}\omega\\-(g/l)\sin(\alpha)\end{pmatrix},
\qquad \omega = \alpha'.
$$

Its `T_evaluate` function is shared between ordinary evaluation and the
AutoDiff-based Jacobian calculation. The `demo_autodiff` executable prints a
sample right-hand side and Jacobian, and the tests check its analytic entries.

Run the focused tests with the normal CMake test target:

```powershell
cmake --build build --config Debug --target ode_tests
ctest --test-dir build -C Debug --output-on-failure
```
