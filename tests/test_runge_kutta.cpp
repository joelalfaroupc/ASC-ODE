#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <explicitRK.hpp>
#include <gauss_autodiff.hpp>
#include <implicitRK.hpp>
#include <legendre.hpp>
#include <ode_models.hpp>

using namespace ASC_ode;
using Catch::Approx;

namespace
{
  void checkTableau(const Vector<> &c, const Matrix<> &expected_a,
                    const Vector<> &expected_b)
  {
    const auto [a, b] = computeABfromC(c);
    for (size_t i = 0; i < c.size(); ++i)
    {
      CAPTURE(i);
      REQUIRE(b(i) == Approx(expected_b(i)).margin(2e-13));
      for (size_t j = 0; j < c.size(); ++j)
      {
        CAPTURE(j);
        REQUIRE(a(i, j) == Approx(expected_a(i, j)).margin(2e-13));
      }
    }
  }

  struct RK4Tableau
  {
    Matrix<> a{{0.0, 0.0, 0.0, 0.0}, {0.5, 0.0, 0.0, 0.0},
               {0.0, 0.5, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}};
    Vector<> b{1.0/6, 1.0/3, 1.0/3, 1.0/6};
    Vector<> c{0.0, 0.5, 0.5, 1.0};
  };

  class DerivativeForbidden : public NonlinearFunction
  {
  public:
    mutable int evaluations = 0;
    size_t dimX() const override { return 1; }
    size_t dimF() const override { return 1; }
    void evaluate(VectorView<double> x, VectorView<double> f) const override
    {
      ++evaluations;
      f(0) = x(0);
    }
    void evaluateDeriv(VectorView<double>, MatrixView<double>) const override
    {
      throw std::logic_error("Explicit RK must not request a Jacobian");
    }
  };

  class RectangularFunction : public NonlinearFunction
  {
  public:
    size_t dimX() const override { return 1; }
    size_t dimF() const override { return 2; }
    void evaluate(VectorView<double> x, VectorView<double> f) const override
    {
      f(0) = x(0);
      f(1) = 0.0;
    }
    void evaluateDeriv(VectorView<double>, MatrixView<double> df) const override
    {
      df = 0.0;
      df(0,0) = 1.0;
    }
  };

  double rk4Amplification(double h)
  {
    return 1 + h + h*h/2 + h*h*h/6 + h*h*h*h/24;
  }

  double oscillatorError(TimeStepper &stepper, int steps)
  {
    Vector<> y{1.0, 0.0};
    const double h = 2 * std::acos(-1.0) / steps;
    for (int i = 0; i < steps; ++i)
      stepper.doStep(h, y);
    return std::hypot(y(0) - 1.0, y(1));
  }
}

TEST_CASE("Collocation recovers both two-stage course tableaux", "[rk][tableau]")
{
  const double root3 = std::sqrt(3.0);
  SECTION("Gauss-Legendre 2")
  {
    Vector<> c{0.5-root3/6, 0.5+root3/6};
    Matrix<> a{{0.25, 0.25-root3/6}, {0.25+root3/6, 0.25}};
    Vector<> b{0.5, 0.5};
    checkTableau(c, a, b);
  }
  SECTION("Radau IIA 2")
  {
    Vector<> c{1.0/3, 1.0};
    Matrix<> a{{5.0/12, -1.0/12}, {3.0/4, 1.0/4}};
    Vector<> b{3.0/4, 1.0/4};
    checkTableau(c, a, b);
  }
}

// Independent reference coefficients, not computed from collocation moments:
// Gauss: https://juliagni.github.io/RungeKutta.jl/stable/gauss/
// Radau: Hairer, Table III.4, https://www.unige.ch/~hairer/poly/chap3.pdf
TEST_CASE("Collocation recovers the analytic three-stage tableaux", "[rk][tableau]")
{
  SECTION("Gauss-Legendre 3")
  {
    const double r = std::sqrt(15.0);
    Vector<> c{0.5-r/10, 0.5, 0.5+r/10};
    Matrix<> a{{5.0/36, 2.0/9-r/15, 5.0/36-r/30},
               {5.0/36+r/24, 2.0/9, 5.0/36-r/24},
               {5.0/36+r/30, 2.0/9+r/15, 5.0/36}};
    Vector<> b{5.0/18, 4.0/9, 5.0/18};
    checkTableau(c, a, b);
  }
  SECTION("Radau IIA 3")
  {
    const double r = std::sqrt(6.0);
    Vector<> c{(4-r)/10, (4+r)/10, 1.0};
    Matrix<> a{{(88-7*r)/360, (296-169*r)/1800, (-2+3*r)/225},
               {(296+169*r)/1800, (88+7*r)/360, (-2-3*r)/225},
               {(16-r)/36, (16+r)/36, 1.0/9}};
    Vector<> b{(16-r)/36, (16+r)/36, 1.0/9};
    checkTableau(c, a, b);
  }
}

TEST_CASE("Gauss and Radau have orders 2s and 2s-1 before roundoff", "[rk][convergence]")
{
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  for (int stages = 1; stages <= 3; ++stages)
    for (bool radau : {false, true})
    {
      Vector<> c(stages), weights(stages);
      if (radau) GaussRadau(c, weights);
      else GaussLegendre(c, weights);
      const auto [a, b] = computeABfromC(c);
      ImplicitRungeKutta stepper(rhs, a, b, c);
      const int coarse_steps = radau && stages == 1 ? 512 : 16;
      const double coarse = oscillatorError(stepper, coarse_steps);
      const double fine = oscillatorError(stepper, 2 * coarse_steps);
      const double order = std::log2(coarse/fine);
      const double expected = radau ? 2*stages-1 : 2*stages;
      CAPTURE(stages, radau, coarse_steps, coarse, fine, order, expected);
      REQUIRE(std::isfinite(coarse));
      REQUIRE(fine > 1e-12);
      REQUIRE(fine < coarse);
      REQUIRE(std::abs(order-expected) < 0.15);
    }
}

TEST_CASE("Classical explicit RK4 has fourth-order convergence", "[rk][convergence][explicit]")
{
  RK4Tableau tableau;
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  ExplicitRungeKutta stepper(rhs, tableau.a, tableau.b, tableau.c);
  const double coarse = oscillatorError(stepper, 32);
  const double fine = oscillatorError(stepper, 64);
  const double order = std::log2(coarse/fine);
  CAPTURE(coarse, fine, order);
  REQUIRE(fine < coarse);
  REQUIRE(std::abs(order-4.0) < 0.05);
}

TEST_CASE("Explicit RK stages need no Jacobian and retain no old state", "[rk][explicit][state]")
{
  RK4Tableau tableau;
  auto rhs = std::make_shared<DerivativeForbidden>();
  ExplicitRungeKutta stepper(rhs, tableau.a, tableau.b, tableau.c);
  Vector<> y{0.7};
  double expected = y(0);
  for (double h : {0.1, 0.04, 0.0, 0.2})
  {
    const int previous_evaluations = rhs->evaluations;
    expected *= rk4Amplification(h);
    REQUIRE_NOTHROW(stepper.doStep(h, y));
    REQUIRE(y(0) == Approx(expected).margin(1e-13));
    REQUIRE(rhs->evaluations - previous_evaluations == (h == 0.0 ? 0 : 4));
  }
  y(0) = -0.3;
  stepper.doStep(0.07, y);
  REQUIRE(y(0) == Approx(-0.3*rk4Amplification(0.07)).margin(1e-13));
}

TEST_CASE("Generic explicit tableaux reproduce Euler and explicit midpoint", "[rk][explicit]")
{
  auto rhs = std::make_shared<DerivativeForbidden>();
  SECTION("Euler")
  {
    Matrix<> a{{0.0}};
    Vector<> b{1.0}, c{0.0}, y{1.0};
    ExplicitRungeKutta stepper(rhs, a, b, c);
    stepper.doStep(0.2, y);
    REQUIRE(y(0) == Approx(1.2));
  }
  SECTION("Midpoint")
  {
    Matrix<> a{{0.0, 0.0}, {0.5, 0.0}};
    Vector<> b{0.0, 1.0}, c{0.0, 0.5}, y{1.0};
    ExplicitRungeKutta stepper(rhs, a, b, c);
    stepper.doStep(0.2, y);
    REQUIRE(y(0) == Approx(1.22));
  }
}

TEST_CASE("Explicit RK rejects invalid tableaux before stepping", "[rk][explicit][validation]")
{
  auto rhs = std::make_shared<DerivativeForbidden>();
  RK4Tableau t;
  SECTION("Nonzero diagonal")
  {
    t.a(0,0) = 1.0;
    REQUIRE_THROWS_AS(ExplicitRungeKutta(rhs, t.a, t.b, t.c), std::invalid_argument);
  }
  SECTION("Nonzero upper triangle")
  {
    t.a(0,1) = 0.1;
    REQUIRE_THROWS_AS(ExplicitRungeKutta(rhs, t.a, t.b, t.c), std::invalid_argument);
  }
  SECTION("Matrix dimensions")
  {
    Matrix<> a(3,4);
    a = 0.0;
    REQUIRE_THROWS_AS(ExplicitRungeKutta(rhs, a, t.b, t.c), std::invalid_argument);
  }
  SECTION("Weight dimensions")
  {
    Vector<> b{1.0};
    REQUIRE_THROWS_AS(ExplicitRungeKutta(rhs, t.a, b, t.c), std::invalid_argument);
  }
  SECTION("Node dimensions")
  {
    Vector<> c{0.0};
    REQUIRE_THROWS_AS(ExplicitRungeKutta(rhs, t.a, t.b, c), std::invalid_argument);
  }
  SECTION("Empty tableau")
  {
    Matrix<> a(0,0);
    Vector<> b(0), c(0);
    REQUIRE_THROWS_AS(ExplicitRungeKutta(rhs, a, b, c), std::invalid_argument);
  }
  SECTION("Nonfinite lower coefficient")
  {
    t.a(2,1) = std::numeric_limits<double>::quiet_NaN();
    REQUIRE_THROWS_AS(ExplicitRungeKutta(rhs, t.a, t.b, t.c), std::invalid_argument);
  }
  SECTION("Nonfinite weight")
  {
    t.b(0) = std::numeric_limits<double>::infinity();
    REQUIRE_THROWS_AS(ExplicitRungeKutta(rhs, t.a, t.b, t.c), std::invalid_argument);
  }
  SECTION("Nonfinite node")
  {
    t.c(0) = std::numeric_limits<double>::quiet_NaN();
    REQUIRE_THROWS_AS(ExplicitRungeKutta(rhs, t.a, t.b, t.c), std::invalid_argument);
  }
  SECTION("Rectangular RHS")
  {
    REQUIRE_THROWS_AS(ExplicitRungeKutta(std::make_shared<RectangularFunction>(), t.a, t.b, t.c),
                      std::invalid_argument);
  }
  SECTION("Null RHS")
  {
    REQUIRE_THROWS_AS(ExplicitRungeKutta(nullptr, t.a, t.b, t.c), std::invalid_argument);
  }
}

TEST_CASE("AutoDiff Newton Gauss quadrature matches supplied nodes and integrates moments", "[rk][gauss][autodiff]")
{
  for (int stages = 1; stages <= 8; ++stages)
  {
    Vector<> nodes(stages), weights(stages), reference_nodes(stages), reference_weights(stages);
    GaussLegendreAutoDiff(nodes, weights);
    GaussLegendre(reference_nodes, reference_weights);
    for (int j = 0; j < stages; ++j)
    {
      CAPTURE(stages, j);
      REQUIRE(nodes(j) > 0.0);
      REQUIRE(nodes(j) < 1.0);
      REQUIRE(weights(j) > 0.0);
      if (j > 0) REQUIRE(nodes(j) > nodes(j-1));
      REQUIRE(nodes(j) == Approx(reference_nodes(j)).margin(3e-14));
      REQUIRE(weights(j) == Approx(reference_weights(j)).margin(3e-13));
      std::vector<double> values;
      LegendrePolynomials(stages, 2*nodes(j)-1, values);
      REQUIRE(std::abs(values.back()) < 2e-13);
    }
    for (int degree = 0; degree < 2*stages; ++degree)
    {
      double moment = 0.0;
      for (int j = 0; j < stages; ++j)
        moment += weights(j)*std::pow(nodes(j), degree);
      CAPTURE(stages, degree, moment);
      REQUIRE(moment == Approx(1.0/(degree+1)).margin(3e-13));
    }
  }
}

TEST_CASE("AutoDiff Gauss quadrature rejects invalid output dimensions", "[rk][gauss][validation]")
{
  Vector<> empty(0), one(1), two(2);
  REQUIRE_THROWS_AS(GaussLegendreAutoDiff(empty, empty), std::invalid_argument);
  REQUIRE_THROWS_AS(GaussLegendreAutoDiff(one, two), std::invalid_argument);
}

TEST_CASE("Explicit RK rejects invalid step inputs without changing the state", "[rk][explicit][validation]")
{
  RK4Tableau tableau;
  auto rhs = std::make_shared<DerivativeForbidden>();
  ExplicitRungeKutta stepper(rhs, tableau.a, tableau.b, tableau.c);
  Vector<> y{0.7};
  for (double h : {std::numeric_limits<double>::infinity(),
                   std::numeric_limits<double>::quiet_NaN()})
  {
    REQUIRE_THROWS_AS(stepper.doStep(h, y), std::invalid_argument);
    REQUIRE(y(0) == 0.7);
  }
  Vector<> wrong_size{1.0, 2.0};
  REQUIRE_THROWS_AS(stepper.doStep(0.1, wrong_size), std::invalid_argument);
  REQUIRE(wrong_size(0) == 1.0);
  REQUIRE(wrong_size(1) == 2.0);
  REQUIRE(rhs->evaluations == 0);
}

TEST_CASE("Supplied Gauss and Radau quadrature recover analytic nodes and weights", "[rk][gauss][radau]")
{
  for (int stages : {2, 3})
    for (bool radau : {false, true})
    {
      Vector<> c(stages), b(stages), expected_c(stages), expected_b(stages);
      if (radau)
      {
        GaussRadau(c, b);
        if (stages == 2)
        {
          expected_c(0) = 1.0/3;
          expected_c(1) = 1.0;
          expected_b(0) = 3.0/4;
          expected_b(1) = 1.0/4;
        }
        else
        {
          const double r = std::sqrt(6.0);
          expected_c(0) = (4-r)/10;
          expected_c(1) = (4+r)/10;
          expected_c(2) = 1.0;
          expected_b(0) = (16-r)/36;
          expected_b(1) = (16+r)/36;
          expected_b(2) = 1.0/9;
        }
      }
      else
      {
        GaussLegendre(c, b);
        if (stages == 2)
        {
          expected_c(0) = 0.5-std::sqrt(3.0)/6;
          expected_c(1) = 0.5+std::sqrt(3.0)/6;
          expected_b(0) = expected_b(1) = 0.5;
        }
        else
        {
          expected_c(0) = 0.5-std::sqrt(15.0)/10;
          expected_c(1) = 0.5;
          expected_c(2) = 0.5+std::sqrt(15.0)/10;
          expected_b(0) = expected_b(2) = 5.0/18;
          expected_b(1) = 4.0/9;
        }
      }
      for (int j = 0; j < stages; ++j)
      {
        CAPTURE(stages, radau, j);
        REQUIRE(c(j) == Approx(expected_c(j)).margin(3e-14));
        REQUIRE(b(j) == Approx(expected_b(j)).margin(3e-13));
      }
    }
}

TEST_CASE("Radau quadrature integrates moments through degree 2s-2", "[rk][radau]")
{
  for (int stages = 1; stages <= 3; ++stages)
  {
    Vector<> c(stages), b(stages);
    GaussRadau(c, b);
    REQUIRE(c(stages-1) == 1.0);
    for (int degree = 0; degree <= 2*stages-2; ++degree)
    {
      double moment = 0.0;
      for (int j = 0; j < stages; ++j)
        moment += b(j)*std::pow(c(j), degree);
      CAPTURE(stages, degree, moment);
      REQUIRE(moment == Approx(1.0/(degree+1)).margin(3e-13));
    }
  }
}
