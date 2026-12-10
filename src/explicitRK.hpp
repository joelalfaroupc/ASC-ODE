#ifndef ASC_ODE_EXPLICIT_RK_HPP
#define ASC_ODE_EXPLICIT_RK_HPP

#include <cmath>
#include <stdexcept>
#include "embedded.hpp"

namespace ASC_ode
{
  // Autonomous y' = f(y). For time-dependent equations, include time in y
  // with t' = 1, as RCCircuit does. c is validated for constructor compatibility.
  class ExplicitRungeKutta : public EmbeddedTimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b;
    size_t m_stages, m_n;
    Vector<> m_k, m_stage;
    Vector<> m_bhat, m_cached_state;
    int m_lower_order = 0;
    bool m_fsal = false, m_cache_valid = false;
  public:
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
                      const Matrix<> &a, const Vector<> &b, const Vector<> &c)
      : EmbeddedTimeStepper(rhs), m_a(a), m_b(b), m_stages(b.size()),
        m_n(rhs ? rhs->dimX() : 0), m_k(m_stages * m_n), m_stage(m_n),
        m_bhat(0), m_cached_state(m_n)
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

    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
                      const Matrix<> &a, const Vector<> &b, const Vector<> &c,
                      const Vector<> &bhat, int lower_order)
      : ExplicitRungeKutta(rhs,a,b,c)
    {
      if(bhat.size()!=m_stages || lower_order<=0)
        throw std::invalid_argument("Invalid embedded weights or lower order");
      for(size_t i=0;i<m_stages;++i)
        if(!std::isfinite(bhat(i)))
          throw std::invalid_argument("Embedded weights must be finite");
      m_bhat=Vector<>(bhat); m_lower_order=lower_order;
      m_fsal=c(m_stages-1)==1.0 && b(m_stages-1)==0.0;
      for(size_t i=0;i<m_stages;++i)
        m_fsal=m_fsal && a(m_stages-1,i)==b(i);
    }

    int order() const override { return m_lower_order; }

    void doStep(double tau, VectorView<double> y) override
    {
      calculateStages(tau,y,false);
      if(tau==0) return;
      for(size_t i=0;i<m_stages;++i)
        y+=tau*m_b(i)*m_k.range(i*m_n,(i+1)*m_n);
      m_cache_valid=false;
    }

    double doStepWithError(double tau, VectorView<double> y) override
    {
      if(m_lower_order==0)
        throw std::logic_error("This tableau has no embedded error estimate");
      if(y.size()!=m_n || !std::isfinite(tau))
        throw std::invalid_argument("Invalid RK state dimension or time step");
      bool reuse=m_cache_valid && m_fsal;
      for(size_t i=0;i<m_n && reuse;++i) reuse=y(i)==m_cached_state(i);
      calculateStages(tau,y,reuse);
      m_error=0.0;
      if(tau==0) return 0.0;
      for(size_t i=0;i<m_stages;++i) {
        m_error+=tau*(m_b(i)-m_bhat(i))*m_k.range(i*m_n,(i+1)*m_n);
        y+=tau*m_b(i)*m_k.range(i*m_n,(i+1)*m_n);
      }
      if(m_fsal) {
        m_cached_state=y;
        m_k.range(0,m_n)=m_k.range((m_stages-1)*m_n,m_stages*m_n);
        m_cache_valid=true;
      }
      return norm(m_error);
    }

  private:
    void calculateStages(double tau, VectorView<double> y, bool reuse_first)
    {
      if(y.size()!=m_n || !std::isfinite(tau))
        throw std::invalid_argument("Invalid RK state dimension or time step");
      if(tau==0.0) return;
      // Never retain a partial stage cache when a RHS evaluation throws.
      m_cache_valid=false;
      for(size_t i=reuse_first?1:0;i<m_stages;++i) {
        m_stage=y;
        for(size_t j=0;j<i;++j)
          m_stage+=tau*m_a(i,j)*m_k.range(j*m_n,(j+1)*m_n);
        m_rhs->evaluate(m_stage,m_k.range(i*m_n,(i+1)*m_n));
      }
    }
  };
}
#endif
