#ifndef ASC_ODE_ADAPTIVE_HPP
#define ASC_ODE_ADAPTIVE_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include "explicitRK.hpp"

namespace ASC_ode {

class EmbeddedExplicitRungeKutta : public ExplicitRungeKutta {
public:
  EmbeddedExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
                            const Matrix<> &a, const Vector<> &b, const Vector<> &c,
                            const Vector<> &bhat, int lower_order)
    : ExplicitRungeKutta(rhs,a,b,c,bhat,lower_order) {}
};

class BogackiShampine : public EmbeddedExplicitRungeKutta {
public:
  explicit BogackiShampine(std::shared_ptr<NonlinearFunction> rhs)
    : EmbeddedExplicitRungeKutta(rhs,
        Matrix<>{{0.0,0.0,0.0,0.0},{0.5,0.0,0.0,0.0},
                 {0.0,0.75,0.0,0.0},{2.0/9,1.0/3,4.0/9,0.0}},
        Vector<>{2.0/9,1.0/3,4.0/9,0.0}, Vector<>{0.0,0.5,0.75,1.0},
        Vector<>{7.0/24,0.25,1.0/3,0.125},2) {}
};

// Both methods start from the same state; only the higher-order result is committed.
class EmbeddedStepperPair : public EmbeddedTimeStepper {
  std::shared_ptr<TimeStepper> m_low, m_high;
  int m_order;
  Vector<> m_ylow, m_yhigh;
public:
  EmbeddedStepperPair(std::shared_ptr<NonlinearFunction> rhs,
                      std::shared_ptr<TimeStepper> low,
                      std::shared_ptr<TimeStepper> high, int lower_order=1)
    : EmbeddedTimeStepper(rhs), m_low(std::move(low)), m_high(std::move(high)),
      m_order(lower_order), m_ylow(dimension()), m_yhigh(dimension()) {
    if(!m_low || !m_high || lower_order<=0)
      throw std::invalid_argument("A pair requires two steppers and a positive lower order");
  }
  int order() const override { return m_order; }
  double doStepWithError(double tau, VectorView<double> y) override {
    if(y.size()!=dimension() || !std::isfinite(tau))
      throw std::invalid_argument("Invalid embedded pair state or time step");
    m_error=0.0;
    if(tau==0) return 0;
    m_ylow=y; m_yhigh=y;
    m_low->doStep(tau,m_ylow);
    m_high->doStep(tau,m_yhigh);
    m_error=m_yhigh-m_ylow;
    y=m_yhigh;
    return norm(m_error);
  }
};

struct AdaptiveOptions {
  double tol=1e-6;
  // If either is nonzero, use the RMS component-scaled error, compared with one.
  double atol=0.0, rtol=0.0;
  double safety=0.9, min_factor=0.2, max_factor=5.0;
  size_t max_attempts=10000000;
  double min_step=0.0;
};
struct AdaptiveStats {
  size_t accepted=0, rejected=0, newton_failures=0;
  double final_time=0.0, min_step=0.0, max_step=0.0;
};

inline AdaptiveStats SolveODE_Adaptive(
    EmbeddedTimeStepper &stepper, double tend, double tau,
    const AdaptiveOptions &options, VectorView<double> y,
    std::function<void(double,VectorView<double>)> callback=nullptr) {
  const bool scaled=options.atol>0 || options.rtol>0;
  if(!std::isfinite(tend) || tend<0 || !std::isfinite(tau) || tau<=0
     || y.size()!=stepper.dimension() || stepper.order()<=0
     || !std::isfinite(options.tol) || options.tol<=0
     || !std::isfinite(options.atol) || options.atol<0
     || !std::isfinite(options.rtol) || options.rtol<0
     || !std::isfinite(options.safety) || options.safety<=0 || options.safety>=1
     || !std::isfinite(options.min_factor) || options.min_factor<=0 || options.min_factor>=1
     || !std::isfinite(options.max_factor) || options.max_factor<=1
     || !std::isfinite(options.min_step) || options.min_step<0 || options.max_attempts==0)
    throw std::invalid_argument("Invalid adaptive integration parameters");
  for(size_t i=0;i<y.size();++i)
    if(!std::isfinite(y(i))) throw std::invalid_argument("Initial state must be finite");
  AdaptiveStats stats;
  Vector<> candidate(y.size());
  double t=0;
  size_t attempts=0;
  while(t<tend) {
    if(++attempts>options.max_attempts)
      throw std::runtime_error("Adaptive solver exceeded its attempt limit");
    const double remaining=tend-t;
    const double h=std::min(tau,remaining);
    if(!std::isfinite(h) || h<=0 || t+h==t
       || (h<options.min_step && remaining>options.min_step))
      throw std::runtime_error("Adaptive time step underflow");
    candidate=y;
    double returned_error;
    try { returned_error=stepper.doStepWithError(h,candidate); }
    catch(const std::domain_error &) {
      ++stats.rejected; ++stats.newton_failures;
      tau=h*0.5;
      continue;
    }
    double ratio=0;
    const auto error=stepper.errorVector();
    bool finite=std::isfinite(returned_error) && returned_error>=0;
    for(size_t i=0;i<y.size();++i) {
      finite=finite && std::isfinite(candidate(i)) && std::isfinite(error(i));
      if(scaled) {
        const double scale=options.atol+options.rtol*std::abs(y(i));
        if(!std::isfinite(scale) || scale<=0)
          throw std::invalid_argument("Scaled error denominator must be positive and finite");
        ratio=std::hypot(ratio,error(i)/scale);
      }
    }
    if(scaled) ratio/=std::sqrt(static_cast<double>(y.size()));
    else ratio=returned_error/(h*options.tol);
    if(!finite || !std::isfinite(ratio)) ratio=std::numeric_limits<double>::infinity();
    const bool accept=ratio<=1;
    if(accept) {
      y=candidate;
      t=h==remaining ? tend : t+h;
      ++stats.accepted; stats.final_time=t;
      if(stats.accepted==1) stats.min_step=h;
      else stats.min_step=std::min(stats.min_step,h);
      stats.max_step=std::max(stats.max_step,h);
      if(callback) callback(t,y);
    } else ++stats.rejected;
    const double exponent=1.0/(stepper.order()+(scaled?1:0));
    double factor=ratio==0 ? options.max_factor : std::pow(options.safety/ratio,exponent);
    factor=std::clamp(factor,options.min_factor,options.max_factor);
    if(!accept) factor=std::min(factor,0.9);
    tau=h*factor;
  }
  return stats;
}

inline AdaptiveStats SolveODE_Adaptive(
    EmbeddedTimeStepper &stepper, double tend, double tau, double tol,
    VectorView<double> y,
    std::function<void(double,VectorView<double>)> callback=nullptr) {
  AdaptiveOptions options; options.tol=tol;
  return SolveODE_Adaptive(stepper,tend,tau,options,y,callback);
}
}
#endif
