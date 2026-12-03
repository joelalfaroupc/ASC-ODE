#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <string>
#include <gauss_autodiff.hpp>
#include <ode_models.hpp>
#include "rk_methods.hpp"

using namespace ASC_ode;
namespace fs = std::filesystem;

std::ofstream csv(const fs::path& directory, const char* name, const char* header)
{
  std::ofstream file(directory/name);
  if (!file) throw std::runtime_error("Cannot write " + (directory/name).string());
  file.exceptions(std::ios::badbit | std::ios::failbit);
  file << std::setprecision(17) << header << '\n';
  return file;
}

void convergence(const fs::path& directory)
{
  auto file = csv(directory, "convergence.csv", "method,expected_order,N,tau,error,order");
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  const double end = 2*std::numbers::pi;
  for (auto name : rk_method_names)
  {
    double previous = 0;
    for (int n = 8; n <= 16384; n *= 2)
    {
      auto method = make_rk_stepper(name, rhs);
      Vector<> y{1.0, 0.0};
      const double h = end/n;
      for (int i = 0; i < n; ++i) method->doStep(h, y);
      const double error = std::hypot(y(0)-1.0, y(1));
      if (!std::isfinite(error)) throw std::runtime_error("Non-finite convergence result");
      file << name << ',' << rk_order(name) << ',' << n << ',' << h << ',' << error << ',';
      // A zero error is retained, never replaced with an artificial log floor.
      if (previous > 0 && error > 0) file << std::log2(previous/error);
      file << '\n';
      previous = error;
    }
  }
}

void massspring(const fs::path& directory)
{
  auto file = csv(directory, "massspring.csv", "method,end_time,requested_tau,tau,final_error,energy_ratio");
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  for (double end : {4*std::numbers::pi, 40*std::numbers::pi})
    for (double requested : {0.4, 0.2, 0.1})
      for (auto name : rk_method_names)
      {
        const int n = static_cast<int>(std::ceil(end/requested));
        const double h = end/n;
        auto method = make_rk_stepper(name, rhs);
        Vector<> y{1.0, 0.0};
        for (int i = 0; i < n; ++i) method->doStep(h, y);
        file << name << ',' << end << ',' << requested << ',' << h << ','
             << std::hypot(y(0)-std::cos(end), y(1)+std::sin(end)) << ','
             << y(0)*y(0)+y(1)*y(1) << '\n';
      }
}

void rc(const fs::path& directory)
{
  auto file = csv(directory, "rc.csv", "problem,method,tau,max_error,final_error,completed_steps,status");
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (bool stiff : {false, true})
    for (double h : {1e-3, 1e-4, 1e-5})
      for (auto name : rk_method_names)
      {
        auto rhs = std::make_shared<RCCircuit>(stiff ? 100.0 : 1.0, stiff ? 1e-6 : 1.0);
        auto method = make_rk_stepper(name, rhs);
        Vector<> y{0.0, 0.0};
        const int n = static_cast<int>(std::lround(0.02/h));
        double error = 0;
        int completed = 0;
        std::string status = "ok";
        try
        {
          for (int i = 0; i < n; ++i)
          {
            method->doStep(h, y);
            completed = i+1;
            if (!std::isfinite(y(0)) || !std::isfinite(y(1)))
            {
              status = "nonfinite";
              break;
            }
            error = std::max(error, std::abs(y(0)-rhs->exactVoltage(completed*h)));
          }
        }
        catch (const std::exception& error)
        {
          std::cerr << "RC solver failure: problem=" << (stiff ? "stiff" : "nonstiff")
                    << " method=" << name << " tau=" << h << " reason=" << error.what() << std::endl;
          status = "solver_failure";
        }
        const double final_error = status == "ok" ? std::abs(y(0)-rhs->exactVoltage(0.02)) : nan;
        file << (stiff ? "stiff" : "nonstiff") << ',' << name << ',' << h << ','
             << (status == "ok" ? error : nan) << ',' << final_error << ',' << completed << ',' << status << '\n';
      }
}

void tableaux(const fs::path& directory)
{
  auto file = csv(directory, "tableaux.csv", "family,stages,row,c,b,a0,a1,a2");
  for (bool gauss : {true, false})
    for (int s : {2, 3})
    {
      Vector<> c(s), w(s);
      if (gauss) GaussLegendre(c, w); else GaussRadau(c, w);
      auto [a, b] = computeABfromC(c);
      for (int j = 0; j < s; ++j)
      {
        file << (gauss ? "gauss" : "radau") << ',' << s << ',' << j << ',' << c(j) << ',' << b(j);
        for (int k = 0; k < 3; ++k)
        {
          file << ',';
          if (k < s) file << a(j,k);
        }
        file << '\n';
      }
    }
}

void gauss_nodes(const fs::path& directory)
{
  auto file = csv(directory, "gauss_nodes.csv", "stages,node,c_ad,c_reference,weight_ad,weight_reference,node_error,weight_error");
  for (int s = 1; s <= 8; ++s)
  {
    Vector<> c(s), w(s), reference(s), reference_w(s);
    GaussLegendreAutoDiff(c, w);
    GaussLegendre(reference, reference_w);
    for (int j = 0; j < s; ++j)
      file << s << ',' << j << ',' << c(j) << ',' << reference(j) << ',' << w(j) << ',' << reference_w(j)
           << ',' << std::abs(c(j)-reference(j)) << ',' << std::abs(w(j)-reference_w(j)) << '\n';
  }
}

void pendulum(const fs::path& directory)
{
  auto file = csv(directory, "pendulum.csv", "method,tau,reference_error,energy_ratio,reference_self_difference");
  auto rhs = std::make_shared<PendulumAD>(2.0);
  const double end = 8.0;
  Vector<> references[2] = {Vector<>{0.4, 0.0}, Vector<>{0.4, 0.0}};
  for (int run = 0; run < 2; ++run)
  {
    const int n = 4096*(run+1);
    auto method = make_rk_stepper("gauss3", rhs);
    for (int i = 0; i < n; ++i) method->doStep(end/n, references[run]);
  }
  const double self_difference = std::hypot(references[0](0)-references[1](0), references[0](1)-references[1](1));
  const double initial_energy = 9.81/2*(1-std::cos(0.4));
  for (auto name : rk_method_names)
  {
    Vector<> y{0.4, 0.0};
    auto method = make_rk_stepper(name, rhs);
    for (int i = 0; i < 160; ++i) method->doStep(0.05, y);
    const double energy = y(1)*y(1)/2 + 9.81/2*(1-std::cos(y(0)));
    file << name << ",0.05," << std::hypot(y(0)-references[1](0), y(1)-references[1](1)) << ','
         << energy/initial_energy << ',' << self_difference << '\n';
  }
}

int main(int argc, char** argv)
{
  try
  {
    if (argc > 2) throw std::invalid_argument("Usage: rk_experiments [output-directory]");
    const fs::path directory = argc == 2 ? argv[1] : "demos/rk_results";
    fs::create_directories(directory);
    convergence(directory);
    massspring(directory);
    rc(directory);
    tableaux(directory);
    gauss_nodes(directory);
    pendulum(directory);
    std::cout << "Wrote RK experiments to " << directory << '\n';
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
