#ifndef Newton_h
#define Newton_h

#include <cmath>
#include <functional>
#include <stdexcept>

#include "nonlinfunc.hpp"
#include <inverse.hpp>

namespace ASC_ode
{
  // Recoverable nonlinear-solve failure; adaptive drivers may retry a smaller step.
  class NewtonFailure : public std::domain_error
  {
  public:
    using std::domain_error::domain_error;
  };

  // Newton's method for func(x) = 0: x is the initial guess, and returns the solution.
  // Throws if not converged within maxsteps.
  // inline: a non-template function defined in a header, included by several .cpp files
  inline void NewtonSolver (std::shared_ptr<NonlinearFunction> func, VectorView<double> x,
                            double tol = 1e-10, int maxsteps = 10,
                            std::function<void(int,double,VectorView<double>)> callback = nullptr)
  {
    Vector<double> res(func->dimF());
    Matrix<double> fprime(func->dimF(), func->dimX());

    for (int i = 0; i < maxsteps; i++)
      {
        func->evaluate(x, res);
        double err= norm(res);
        if (err < tol) return;

        func->evaluateDeriv(x, fprime);

        try { calcInverse(fprime); }
        catch (const std::runtime_error &e)
          { throw NewtonFailure(e.what()); }
        // The small dense inverse may divide by an exactly zero pivot without throwing.
        for (size_t row = 0; row < fprime.rows(); ++row)
          for (size_t col = 0; col < fprime.cols(); ++col)
            if (!std::isfinite(fprime(row, col)))
              throw NewtonFailure("Newton Jacobian inverse is not finite");
        x -= fprime*res;

        if (callback)
          callback(i, err, x);
      }

    throw NewtonFailure("Newton did not converge");
  }

}

#endif
