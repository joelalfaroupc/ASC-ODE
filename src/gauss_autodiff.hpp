#ifndef ASC_ODE_GAUSS_AUTODIFF_HPP
#define ASC_ODE_GAUSS_AUTODIFF_HPP

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>
#include "autodiff.hpp"
#include "legendre.hpp"
#include "Newton.hpp"

namespace ASC_ode
{
  namespace detail
  {
    // Reuse the existing Newton solver; its Jacobian comes from AutoDiff.
    class LegendreRootFunction : public NonlinearFunction
    {
      int m_degree;
    public:
      explicit LegendreRootFunction(int degree) : m_degree(degree) {}
      size_t dimX() const override { return 1; }
      size_t dimF() const override { return 1; }
      void evaluate(VectorView<double> x, VectorView<double> f) const override
      {
        std::vector<double> p;
        LegendrePolynomials(m_degree, x(0), p);
        f(0) = p.back();
      }
      void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
      {
        std::vector<AutoDiff<1>> p;
        LegendrePolynomials(m_degree, AutoDiff<1>(Variable<0>(x(0))), p);
        df(0, 0) = p.back().deriv()[0];
      }
    };
  }

  // Gauss-Legendre nodes and weights on [0,1], ascending, computed independently
  // from the supplied GaussLegendre routine, with the section 19 initial guesses.
  inline void GaussLegendreAutoDiff(VectorView<> x, VectorView<> w)
  {
    if (x.size() == 0 || x.size() != w.size())
      throw std::invalid_argument("Gauss outputs must have equal nonzero sizes");
    const int s = static_cast<int>(x.size());
    auto polynomial = std::make_shared<detail::LegendreRootFunction>(s);
    for (int j = 0; j < s; ++j)
    {
      Vector<> root = {std::cos(std::numbers::pi * (j + 0.75) / (s + 0.5))};
      NewtonSolver(polynomial, root, 1e-13, 30);
      if (!std::isfinite(root(0)) || std::abs(root(0)) >= 1.0)
        throw std::domain_error("Invalid Legendre root");
      x(j) = 0.5 * (root(0) + 1.0);
    }
    std::sort(x.data(), x.data() + x.size());
    for (int j = 0; j < s; ++j)
    {
      const double root = 2.0 * x(j) - 1.0;
      std::vector<AutoDiff<1>> p;
      LegendrePolynomials(s, AutoDiff<1>(Variable<0>(root)), p);
      const double derivative = p.back().deriv()[0];
      w(j) = 1.0 / ((1.0 - root * root) * derivative * derivative);
    }
  }
}
#endif
