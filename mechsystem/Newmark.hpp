#ifndef NEWMARK_HPP
#define NEWMARK_HPP

#include <functional>
#include <cmath>
#include <stdexcept>

#include <Newton.hpp>


// Newmark and generalized alpha:
// https://miaodi.github.io/finite%20element%20method/newmark-generalized/

namespace ASC_ode
{
  inline void ValidateSecondOrder(double tend, int steps, VectorView<> x, VectorView<> dx,
                                 const std::shared_ptr<NonlinearFunction> &rhs,
                                 const std::shared_ptr<NonlinearFunction> &mass = nullptr)
  {
    if (!std::isfinite(tend) || tend < 0 || steps <= 0 || x.size() == 0
        || dx.size() != x.size() || !rhs || rhs->dimX() != x.size() || rhs->dimF() != x.size()
        || (mass && (mass->dimX() != x.size() || mass->dimF() != x.size())))
      throw std::invalid_argument("Invalid second-order solver input");
    for (size_t i=0; i<x.size(); ++i)
      if (!std::isfinite(x(i)) || !std::isfinite(dx(i)))
        throw std::invalid_argument("Second-order state must be finite");
  }

  // Newmark method for  mass(x'') = rhs(x).
  // The unknown in every step is the new acceleration, the new position and
  // velocity are expressions of the function algebra in it.
  inline void SolveODE_Newmark(double tend, int steps,
                               VectorView<double> x, VectorView<double> dx,
                               std::shared_ptr<NonlinearFunction> rhs,
                               std::shared_ptr<NonlinearFunction> mass,
                               std::function<void(double,VectorView<double>)> callback = nullptr)
  {
    ValidateSecondOrder(tend, steps, x, dx, rhs, mass);
    if (!mass) throw std::invalid_argument("A mass operator is required");
    if (tend == 0) return;
    double dt = tend/steps;
    double gamma = 0.5;
    double beta = 0.25;

    Vector<> a(x.size());
    Vector<> v(x.size());

    auto xold = std::make_shared<ConstantFunction>(x);
    auto vold = std::make_shared<ConstantFunction>(dx);
    auto aold = std::make_shared<ConstantFunction>(x);
    // Solve mass(a0)=rhs(x0), rather than assuming identity mass.
    // Singular DAE mass operators require consistent a0: use SolveODE_Alpha instead.
    rhs->evaluate(x, aold->get());
    a = aold->get();
    NewtonSolver(mass - aold, a);
    aold->set(a);

    auto anew = std::make_shared<IdentityFunction>(a.size());
    auto vnew = vold + dt*((1-gamma)*aold+gamma*anew);
    auto xnew = xold + dt*vold + dt*dt/2 * ((1-2*beta)*aold+2*beta*anew);

    auto equ = Compose(mass, anew) - Compose(rhs, xnew);

    for (int i = 0; i < steps; i++)
      {
        NewtonSolver (equ, a);
        xnew -> evaluate (a, x);
        vnew -> evaluate (a, v);

        xold->set(x);
        vold->set(v);
        aold->set(a);
        if (callback) callback((i+1)*dt, x);
      }
    dx = v;
  }


  // Generalized alpha method for  mass(x'') = rhs(x).
  // rhoinf in [0,1] controls the damping of high frequencies, rhoinf = 1 means no damping.
  inline void SolveODE_Alpha (double tend, int steps, double rhoinf,
                              VectorView<double> x, VectorView<double> dx, VectorView<double> ddx,
                              std::shared_ptr<NonlinearFunction> rhs,
                              std::shared_ptr<NonlinearFunction> mass,
                              std::function<void(double,VectorView<double>)> callback = nullptr)
  {
    ValidateSecondOrder(tend, steps, x, dx, rhs, mass);
    if (!mass || ddx.size() != x.size() || !std::isfinite(rhoinf) || rhoinf < 0 || rhoinf > 1)
      throw std::invalid_argument("Invalid generalized-alpha mass, acceleration or rhoinf");
    for(size_t i=0;i<ddx.size();++i)
      if(!std::isfinite(ddx(i))) throw std::invalid_argument("Initial acceleration must be finite");
    if(tend == 0) return;
    double dt = tend/steps;
    double alpham = (2*rhoinf-1)/(rhoinf+1);
    double alphaf = rhoinf/(rhoinf+1);
    double gamma = 0.5-alpham+alphaf;
    double beta = 0.25 * (1-alpham+alphaf)*(1-alpham+alphaf);

    Vector<> a(x.size());
    Vector<> v(x.size());

    auto xold = std::make_shared<ConstantFunction>(x);
    auto vold = std::make_shared<ConstantFunction>(dx);
    auto aold = std::make_shared<ConstantFunction>(ddx);

    auto anew = std::make_shared<IdentityFunction>(a.size());
    auto vnew = vold + dt*((1-gamma)*aold+gamma*anew);
    auto xnew = xold + dt*vold + dt*dt/2 * ((1-2*beta)*aold+2*beta*anew);

    // Force-weighted variant: not F((1-alphaf)*xnew+alphaf*xold) for nonlinear F.
    auto equ = Compose(mass, (1-alpham)*anew+alpham*aold) - (1-alphaf)*Compose(rhs,xnew) - alphaf*Compose(rhs, xold);

    a = ddx;

    for (int i = 0; i < steps; i++)
      {
        NewtonSolver (equ, a);
        xnew -> evaluate (a, x);
        vnew -> evaluate (a, v);

        xold->set(x);
        vold->set(v);
        aold->set(a);
        if (callback) callback((i+1)*dt, x);
      }
    dx = v;
    ddx = a;
  }
}

#endif // NEWMARK_HPP
