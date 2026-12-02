#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#include <autodiff.hpp>
#include <legendre.hpp>
#include <ode_models.hpp>


using namespace ASC_ode;


template <typename T>
T func1 (T x, T y)
{
  return x * sin(y);
}



int main()
{
  double x = 1, y = 2;
  AutoDiff<2> adx = Variable<0>(x);
  AutoDiff<2> ady = Variable<1>(y);

  std::cout << "adx = " << adx << std::endl;
  std::cout << "ady = " << ady << std::endl;

  AutoDiff<2> prod = adx * ady;
  std::cout << "prod = " << prod << std::endl;

  std::cout << "func1(adx, ady) = " << func1(adx, ady) << std::endl;

  double eps = 1e-8;
  std::cout << "numdiff df/dx = " << (func1(x + eps, y) - func1(x-eps, y)) / (2*eps) << std::endl;
  std::cout << "numdiff df/dy = " << (func1(x, y + eps) - func1(x, y-eps)) / (2*eps) << std::endl;


  {
    // we can do second derivatives:
    AutoDiff<1, AutoDiff<1>> addx{
      Variable<0, AutoDiff<1>>(AutoDiff<1>(Variable<0>(2.0)))};
    std::cout << "addx = " << addx << std::endl;
    // func = x*x
    // func' = 2*x
    // func'' = 2
    std::cout << "addx*addx = " << addx * addx << std::endl;

    std::cout << "sin(addx) = " << sin(addx) << std::endl;
  }

  std::ofstream legendre_file("demos/legendre.csv");
  if (!legendre_file)
    throw std::runtime_error("Cannot open demos/legendre.csv");
  legendre_file << std::setprecision(17) << "x";
  for (int k = 0; k <= 5; ++k)
    legendre_file << ",P" << k;
  for (int k = 0; k <= 5; ++k)
    legendre_file << ",dP" << k;
  legendre_file << '\n';

  for (int i = 0; i <= 200; ++i)
    {
      const double point = -1.0 + 2.0 * i / 200.0;
      const AutoDiff<1> x_ad = Variable<0>(point);
      std::vector<AutoDiff<1>> polynomials;
      LegendrePolynomials(5, x_ad, polynomials);

      legendre_file << point;
      for (const auto& polynomial : polynomials)
        legendre_file << ',' << polynomial.value();
      for (const auto& polynomial : polynomials)
        legendre_file << ',' << polynomial.deriv()[0];
      legendre_file << '\n';
    }
  legendre_file.flush();
  if (!legendre_file)
    throw std::runtime_error("Failed to write demos/legendre.csv");
  std::cout << "Wrote Legendre polynomials and derivatives to demos/legendre.csv\n";

  PendulumAD pendulum(2.0);
  Vector<> state = {0.4, -0.2};
  Vector<> rhs(2);
  Matrix<> jacobian(2, 2);
  pendulum.evaluate(state, rhs);
  pendulum.evaluateDeriv(state, jacobian);
  std::cout << "Pendulum RHS = [" << rhs(0) << ", " << rhs(1) << "]\n";
  std::cout << "Pendulum Jacobian = [[" << jacobian(0, 0) << ", "
            << jacobian(0, 1) << "], [" << jacobian(1, 0) << ", "
            << jacobian(1, 1) << "]]\n";
  return 0;
}