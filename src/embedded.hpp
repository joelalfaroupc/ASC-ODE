#ifndef ASC_ODE_EMBEDDED_HPP
#define ASC_ODE_EMBEDDED_HPP

#include <stdexcept>
#include "timestepper.hpp"

namespace ASC_ode {
// The signed high-minus-low error is retained for component-scaled tolerances.
class EmbeddedTimeStepper : public TimeStepper {
protected:
  Vector<> m_error;
public:
  explicit EmbeddedTimeStepper(std::shared_ptr<NonlinearFunction> rhs)
    : TimeStepper(rhs), m_error(rhs ? rhs->dimX() : 0) {
    if (!rhs || rhs->dimX()==0 || rhs->dimX()!=rhs->dimF())
      throw std::invalid_argument("Embedded stepper requires a nonempty square RHS");
    m_error=0.0;
  }
  virtual double doStepWithError(double tau, VectorView<double> y)=0;
  virtual int order() const=0;
  void doStep(double tau, VectorView<double> y) override { doStepWithError(tau,y); }
  VectorView<double> errorVector() const { return m_error; }
  size_t dimension() const { return m_error.size(); }
};
}
#endif
