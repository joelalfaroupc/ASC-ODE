#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <autodiff.hpp>
#include <legendre.hpp>
#include <ode_models.hpp>

using namespace ASC_ode;
using Catch::Approx;

TEST_CASE("AutoDiff supports arithmetic with constants and gradients", "[autodiff]")
{
  const AutoDiff<2> x = Variable<0>(0.4);
  const AutoDiff<2> y = Variable<1>(2.0);
  const auto numerator = x * x + 3.0 * x - 2;
  const auto quotient = numerator / y;

  REQUIRE(quotient.value() == Approx((0.4 * 0.4 + 3.0 * 0.4 - 2.0) / 2.0));
  REQUIRE(quotient.deriv()[0] == Approx((2.0 * 0.4 + 3.0) / 2.0));
  REQUIRE(quotient.deriv()[1] == Approx(-(0.4 * 0.4 + 3.0 * 0.4 - 2.0) / 4.0));

  const auto reversed = 5.0 - x;
  REQUIRE(reversed.value() == Approx(4.6));
  REQUIRE(reversed.deriv()[0] == Approx(-1.0));
  REQUIRE((-x).deriv()[0] == Approx(-1.0));
}

TEST_CASE("AutoDiff elementary functions propagate derivatives", "[autodiff]")
{
  const AutoDiff<1> x = Variable<0>(0.7);
  const auto cosine = cos(x);
  const auto exponential = exp(x);
  const auto logarithm = log(x);

  REQUIRE(cosine.value() == Approx(std::cos(0.7)));
  REQUIRE(cosine.deriv()[0] == Approx(-std::sin(0.7)));
  REQUIRE(exponential.value() == Approx(std::exp(0.7)));
  REQUIRE(exponential.deriv()[0] == Approx(std::exp(0.7)));
  REQUIRE(logarithm.value() == Approx(std::log(0.7)));
  REQUIRE(logarithm.deriv()[0] == Approx(1.0 / 0.7));

  const AutoDiff<1, AutoDiff<1>> nested{
    Variable<0, AutoDiff<1>>(AutoDiff<1>(Variable<0>(2.0)))};
  REQUIRE(sin(nested * nested).deriv()[0].deriv()[0].value()
          == Approx(2.0 * std::cos(4.0) - 16.0 * std::sin(4.0)));
}

TEST_CASE("Legendre polynomials and their AutoDiff derivatives are evaluated", "[autodiff][legendre]")
{
  AutoDiff<1> x = Variable<0>(0.3);
  std::vector<AutoDiff<1>> polynomials;
  LegendrePolynomials(5, x, polynomials);

  REQUIRE(polynomials.size() == 6);
  REQUIRE(polynomials[0].value() == Approx(1.0));
  REQUIRE(polynomials[1].value() == Approx(0.3));
  REQUIRE(polynomials[2].value() == Approx((3.0 * 0.3 * 0.3 - 1.0) / 2.0));
  REQUIRE(polynomials[1].deriv()[0] == Approx(1.0));
  REQUIRE(polynomials[2].deriv()[0] == Approx(3.0 * 0.3));
  REQUIRE(polynomials[3].deriv()[0] == Approx((15.0 * 0.3 * 0.3 - 3.0) / 2.0));

  LegendrePolynomials(-1, x, polynomials);
  REQUIRE(polynomials.empty());
}

TEST_CASE("Pendulum AutoDiff Jacobian matches its vector field", "[autodiff][pendulum]")
{
  PendulumAD pendulum(2.5);
  Vector<> x = {0.4, -0.2};
  Vector<> f(2);
  Matrix<> jacobian(2, 2);

  pendulum.evaluate(x, f);
  pendulum.evaluateDeriv(x, jacobian);

  REQUIRE(f(0) == Approx(-0.2));
  REQUIRE(f(1) == Approx(-9.81 / 2.5 * std::sin(0.4)));
  REQUIRE(jacobian(0, 0) == Approx(0.0));
  REQUIRE(jacobian(0, 1) == Approx(1.0));
  REQUIRE(jacobian(1, 0) == Approx(-9.81 / 2.5 * std::cos(0.4)));
  REQUIRE(jacobian(1, 1) == Approx(0.0));
}
