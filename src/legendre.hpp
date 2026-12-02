#ifndef ASC_ODE_LEGENDRE_HPP
#define ASC_ODE_LEGENDRE_HPP

#include <vector>

namespace ASC_ode
{
  template <typename T>
  void LegendrePolynomials(int n, T x, std::vector<T>& polynomials)
  {
    if (n < 0)
      {
        polynomials.clear();
        return;
      }

    polynomials.resize(n + 1);
    polynomials[0] = T(1);
    if (n == 0) return;

    polynomials[1] = x;
    for (int k = 2; k <= n; ++k)
      polynomials[k] = (T(2 * k - 1) * x * polynomials[k - 1]
                        - T(k - 1) * polynomials[k - 2]) / T(k);
  }
}

#endif
