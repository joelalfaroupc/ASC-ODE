#include <cmath>
#include <memory>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <implicitRK.hpp>
#include <ode_models.hpp>

using namespace ASC_ode;
using Catch::Approx;

TEST_CASE("Gauss-Legendre tableau reconstruction matches supplied coefficients", "[rk][integration]")
{
  const auto [a, b] = computeABfromC(Gauss2c);
  for (int i = 0; i < 2; ++i)
  {
    REQUIRE(b(i) == Approx(Gauss2b(i)).margin(1e-13));
    for (int j = 0; j < 2; ++j)
      REQUIRE(a(i, j) == Approx(Gauss2a(i, j)).margin(1e-13));
  }
}

TEST_CASE("Implicit RK integrates the shared mass-spring model", "[rk][integration]")
{
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  ImplicitRungeKutta stepper(rhs, Gauss2a, Gauss2b, Gauss2c);
  Vector<> y = {1.0, 0.0};
  for (int i = 0; i < 10; ++i)
    stepper.doStep(0.1, y);
  REQUIRE(y(0) == Approx(std::cos(1.0)).margin(2e-7));
  REQUIRE(y(1) == Approx(-std::sin(1.0)).margin(2e-7));
}
