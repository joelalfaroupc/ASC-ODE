#ifndef ASC_ODE_RK_METHODS_HPP
#define ASC_ODE_RK_METHODS_HPP
#include <array>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <explicitRK.hpp>
#include <implicitRK.hpp>

inline constexpr std::array<std::string_view, 8> rk_method_names = {
  "rk2", "rk4", "gauss1", "gauss2", "gauss3", "radau1", "radau2", "radau3"
};
inline int rk_order(std::string_view name)
{
  if (name == "rk2") return 2;
  if (name == "rk4") return 4;
  for (int s = 1; s <= 3; ++s)
  {
    if (name == std::string("gauss") + std::to_string(s)) return 2*s;
    if (name == std::string("radau") + std::to_string(s)) return 2*s-1;
  }
  throw std::invalid_argument("Unknown RK method");
}
inline std::unique_ptr<ASC_ode::TimeStepper> make_rk_stepper(
    std::string_view name, std::shared_ptr<ASC_ode::NonlinearFunction> rhs)
{
  using namespace ASC_ode;
  if (name == "rk2")
  {
    Matrix<> a{{0.0, 0.0}, {0.5, 0.0}};
    Vector<> b{0.0, 1.0}, c{0.0, 0.5};
    return std::make_unique<ExplicitRungeKutta>(rhs, a, b, c);
  }
  if (name == "rk4")
  {
    Matrix<> a{{0.0, 0.0, 0.0, 0.0}, {0.5, 0.0, 0.0, 0.0},
               {0.0, 0.5, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}};
    Vector<> b{1.0/6, 1.0/3, 1.0/3, 1.0/6}, c{0.0, 0.5, 0.5, 1.0};
    return std::make_unique<ExplicitRungeKutta>(rhs, a, b, c);
  }
  for (int stages = 1; stages <= 3; ++stages)
  {
    const bool gauss = name == std::string("gauss") + std::to_string(stages);
    const bool radau = name == std::string("radau") + std::to_string(stages);
    if (!gauss && !radau) continue;
    Vector<> c(stages), weights(stages);
    if (gauss) GaussLegendre(c, weights);
    else GaussRadau(c, weights);
    const auto [a, b] = computeABfromC(c);
    return std::make_unique<ImplicitRungeKutta>(rhs, a, b, c);
  }
  throw std::invalid_argument("Unknown RK method");
}
#endif
