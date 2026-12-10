#ifndef ASC_ODE_VERLET_HPP
#define ASC_ODE_VERLET_HPP
#include "Newmark.hpp"
namespace ASC_ode {
// Acceleration-form velocity Verlet. Explicit: not applicable directly to DAEs.
inline void SolveODE_Verlet(double tend,int steps,VectorView<> x,VectorView<> dx,
                           std::shared_ptr<NonlinearFunction> rhs,
                           std::function<void(double,VectorView<>)> callback=nullptr) {
  ValidateSecondOrder(tend,steps,x,dx,rhs);
  if(tend==0) return;
  const double dt=tend/steps;Vector<> a(x.size());rhs->evaluate(x,a);
  for(int i=0;i<steps;++i) {
    dx+=(dt/2)*a;x+=dt*dx;rhs->evaluate(x,a);dx+=(dt/2)*a;
    if(callback)callback((i+1)*dt,x);
  }
}
}
#endif
