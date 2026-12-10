#ifndef ASC_ODE_ADAPTIVE_MODELS_HPP
#define ASC_ODE_ADAPTIVE_MODELS_HPP

#include <cmath>
#include <stdexcept>
#include <nonlinfunc.hpp>

namespace ASC_ode
{
  // Rotating barycentric coordinates: (x1, x2, x1', x2').
  class ArenstorfOrbit : public NonlinearFunction
  {
  public:
    static constexpr double mu = 0.012277471;
    static constexpr double period = 17.06521656015796;
    static constexpr double kilometres_per_unit = 384000.0;
    mutable size_t evaluations = 0;
    size_t dimX() const override { return 4; }
    size_t dimF() const override { return 4; }
    static Vector<> initialState() { return {0.994, 0.0, 0.0, -2.0015851063790825}; }
    void evaluate(VectorView<double> x, VectorView<double> f) const override
    {
      ++evaluations;
      const double r1 = std::hypot(x(0)+mu, x(1));
      const double r2 = std::hypot(x(0)-(1-mu), x(1));
      if (r1 == 0 || r2 == 0) throw std::domain_error("Collision in Arenstorf orbit");
      const double n1 = r1*r1*r1, n2 = r2*r2*r2;
      f(0) = x(2);
      f(1) = x(3);
      f(2) = x(0)+2*x(3)-(1-mu)*(x(0)+mu)/n1-mu*(x(0)-(1-mu))/n2;
      f(3) = x(1)-2*x(2)-(1-mu)*x(1)/n1-mu*x(1)/n2;
    }
    void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
    {
      df = 0.0;
      df(0,2) = df(1,3) = 1.0;
      df(2,0) = df(3,1) = 1.0;
      df(2,3) = 2.0;
      df(3,2) = -2.0;
      for (int body = 0; body < 2; ++body)
      {
        const double mass = body == 0 ? 1-mu : mu;
        const double rx = x(0)+(body == 0 ? mu : -(1-mu));
        const double ry = x(1), r = std::hypot(rx, ry);
        if (r == 0) throw std::domain_error("Collision in Arenstorf orbit");
        const double r3 = r*r*r, r5 = r3*r*r;
        df(2,0) -= mass*(1/r3-3*rx*rx/r5);
        df(2,1) += mass*3*rx*ry/r5;
        df(3,0) += mass*3*rx*ry/r5;
        df(3,1) -= mass*(1/r3-3*ry*ry/r5);
      }
    }
  };

  // Five-concentration Oregonator from section 20 of the course.
  class Oregonator : public NonlinearFunction
  {
  public:
    static constexpr double k1=1.34, k2=1.6e9, k3=8.0e3, k4=4.0e7, k5=1.0;
    mutable size_t evaluations = 0;
    size_t dimX() const override { return 5; }
    size_t dimF() const override { return 5; }
    static Vector<> initialState() { return {0.05, 1e-4, 1e-10, 0.1, 1e-4}; }
    void evaluate(VectorView<double> c, VectorView<double> f) const override
    {
      ++evaluations;
      const double r1=k1*c(0)*c(1), r2=k2*c(1)*c(2), r3=k3*c(0)*c(2);
      const double r4=k4*c(2)*c(2), r5=k5*c(4);
      f(0) = -r1-r3+r4;
      f(1) = -r1-r2+r5;
      f(2) = r1-r2+r3-2*r4;
      f(3) = r1+2*r2+r4;
      f(4) = r3-r5;
    }
    void evaluateDeriv(VectorView<double> c, MatrixView<double> df) const override
    {
      df = 0.0;
      df(0,0)=-k1*c(1)-k3*c(2); df(0,1)=-k1*c(0); df(0,2)=-k3*c(0)+2*k4*c(2);
      df(1,0)=-k1*c(1); df(1,1)=-k1*c(0)-k2*c(2); df(1,2)=-k2*c(1); df(1,4)=k5;
      df(2,0)=k1*c(1)+k3*c(2); df(2,1)=k1*c(0)-k2*c(2); df(2,2)=-k2*c(1)+k3*c(0)-4*k4*c(2);
      df(3,0)=k1*c(1); df(3,1)=k1*c(0)+2*k2*c(2); df(3,2)=2*k2*c(1)+2*k4*c(2);
      df(4,0)=k3*c(2); df(4,2)=k3*c(0); df(4,4)=-k5;
    }
  };
}
#endif
