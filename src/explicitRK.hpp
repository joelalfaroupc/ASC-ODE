#ifndef ASC_ODE_EXPLICIT_RK_HPP
#define ASC_ODE_EXPLICIT_RK_HPP

#include <cmath>
#include <stdexcept>
#include "timestepper.hpp"

namespace ASC_ode
{
  // Autonomous y' = f(y). For time-dependent equations, include time in y
  // with t' = 1, as RCCircuit does. c is validated for constructor compatibility.
  class ExplicitRungeKutta : public TimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b;
    size_t m_stages, m_n;
    Vector<> m_k, m_stage;
  public:
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
                      const Matrix<> &a, const Vector<> &b, const Vector<> &c)
      : TimeStepper(rhs), m_a(a), m_b(b), m_stages(b.size()),
        m_n(rhs ? rhs->dimX() : 0), m_k(m_stages * m_n), m_stage(m_n)
    {
      if (!rhs || m_n == 0 || rhs->dimF() != m_n)
        throw std::invalid_argument("RK requires a nonempty square RHS");
      if (m_stages == 0 || c.size() != m_stages
          || a.rows() != m_stages || a.cols() != m_stages)
        throw std::invalid_argument("Incompatible Butcher tableau dimensions");
      for (size_t i = 0; i < m_stages; ++i)
      {
        if (!std::isfinite(b(i)) || !std::isfinite(c(i)))
          throw std::invalid_argument("Butcher coefficients must be finite");
        for (size_t j = 0; j < m_stages; ++j)
          if (!std::isfinite(a(i, j)) || (j >= i && a(i, j) != 0.0))
            throw std::invalid_argument("Explicit RK requires strictly lower triangular A");
      }
    }

    void doStep(double tau, VectorView<double> y) override
    {
      if (y.size() != m_n || !std::isfinite(tau))
        throw std::invalid_argument("Invalid RK state dimension or time step");
      if (tau == 0.0) return;
      // Keep the old y unchanged until every slope has been evaluated.
      for (size_t i = 0; i < m_stages; ++i)
      {
        m_stage = y;
        for (size_t j = 0; j < i; ++j)
          m_stage += tau * m_a(i, j) * m_k.range(j * m_n, (j + 1) * m_n);
        m_rhs->evaluate(m_stage, m_k.range(i * m_n, (i + 1) * m_n));
      }
      for (size_t i = 0; i < m_stages; ++i)
        y += tau * m_b(i) * m_k.range(i * m_n, (i + 1) * m_n);
    }
  };
}
#endif
