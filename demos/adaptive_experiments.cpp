#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <adaptive.hpp>
#include <ode_models.hpp>
#include "adaptive_models.hpp"
#include "rk_methods.hpp"

using namespace ASC_ode;
namespace fs = std::filesystem;

namespace
{
  std::ofstream csv(const fs::path& directory, const char* name, const char* header)
  {
    std::ofstream file(directory/name);
    if (!file) throw std::runtime_error("Cannot write " + (directory/name).string());
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file << std::setprecision(17) << header << '\n';
    return file;
  }
  void checkDerivative(NonlinearFunction& rhs, Vector<> x)
  {
    Matrix<> jac(rhs.dimF(), rhs.dimX());
    rhs.evaluateDeriv(x, jac);
    Vector<> left(x), right(x), fl(rhs.dimF()), fr(rhs.dimF());
    for (size_t j=0; j<x.size(); ++j)
    {
      const double eps = 1e-5*std::max(std::abs(x(j)), 1e-9);
      left=x; right=x; left(j)-=eps; right(j)+=eps;
      rhs.evaluate(left,fl); rhs.evaluate(right,fr);
      for (size_t i=0; i<rhs.dimF(); ++i)
      {
        const double numerical=(fr(i)-fl(i))/(2*eps);
        if (std::abs(numerical-jac(i,j)) > 2e-4*std::max(1.0,std::abs(jac(i,j))))
          throw std::runtime_error("Adaptive model Jacobian check failed");
      }
    }
  }
  class QuadraticGrowth : public NonlinearFunction
  {
  public:
    size_t dimX() const override { return 1; }
    size_t dimF() const override { return 1; }
    void evaluate(VectorView<double> y, VectorView<double> f) const override { f(0)=y(0)*y(0); }
    void evaluateDeriv(VectorView<double> y, MatrixView<double> df) const override { df(0,0)=2*y(0); }
  };
  void validation(const fs::path& directory)
  {
    auto checks=csv(directory,"validation.csv","check,result");
    ArenstorfOrbit orbit;
    checkDerivative(orbit, Vector<>{0.4,0.2,0.1,-0.3});
    Oregonator chemical;
    checkDerivative(chemical, Vector<>{0.03,2e-5,3e-7,0.1,4e-5});
    checks << "arenstorf_jacobian,passed\noregonator_jacobian,passed\n";
    auto file=csv(directory,"tolerance.csv","tol,accepted,rejected,error,final_time");
    auto rhs=std::make_shared<MassSpring>(1.0,1.0);
    for (double tol : {1e-3,1e-4,1e-5,1e-6,1e-7})
    {
      BogackiShampine method(rhs);
      Vector<> y{1.0,0.0};
      auto stats=SolveODE_Adaptive(method,6.0,0.1,tol,y);
      const double error=std::hypot(y(0)-std::cos(6.0),y(1)+std::sin(6.0));
      file<<tol<<','<<stats.accepted<<','<<stats.rejected<<','<<error<<','<<stats.final_time<<'\n';
    }
    // Both methods have order two; Heun has the smaller leading error here.
    // This isolates error proportional to tol rather than BS's superlinear behavior.
    auto proportional=csv(directory,"tolerance_proportional.csv","tol,accepted,rejected,error,final_time");
    auto quadratic=std::make_shared<QuadraticGrowth>();
    Matrix<> midpoint_a{{0.0,0.0},{0.5,0.0}}, heun_a{{0.0,0.0},{1.0,0.0}};
    Vector<> midpoint_b{0.0,1.0}, midpoint_c{0.0,0.5}, heun_b{0.5,0.5}, heun_c{0.0,1.0};
    for(double tol : {1e-3,1e-4,1e-5,1e-6,1e-7})
    {
      auto low=std::make_shared<ExplicitRungeKutta>(quadratic,midpoint_a,midpoint_b,midpoint_c);
      auto high=std::make_shared<ExplicitRungeKutta>(quadratic,heun_a,heun_b,heun_c);
      EmbeddedStepperPair method(quadratic,low,high,2);
      Vector<> y{1.0};
      const auto stats=SolveODE_Adaptive(method,0.5,0.01,tol,y);
      proportional<<tol<<','<<stats.accepted<<','<<stats.rejected<<','<<std::abs(y(0)-2)<<','<<stats.final_time<<'\n';
    }
  }
  void arenstorf(const fs::path& directory)
  {
    auto summary=csv(directory,"arenstorf_summary.csv","method,tol,steps,rejected,rhs_evaluations,position_error_km,seconds,min_tau,max_tau,status");
    bool accurate=false;
    for (double tol : {1e-6,1e-7,1e-8,1e-9,1e-10,1e-11})
    {
      auto rhs=std::make_shared<ArenstorfOrbit>();
      BogackiShampine method(rhs);
      auto y=ArenstorfOrbit::initialState();
      auto trajectory=csv(directory,"arenstorf.csv","t,tau,x,y,vx,vy");
      trajectory<<"0,0,"<<y(0)<<','<<y(1)<<','<<y(2)<<','<<y(3)<<'\n';
      double old_t=0;
      const auto start=std::chrono::steady_clock::now();
      const auto stats=SolveODE_Adaptive(method,ArenstorfOrbit::period,1e-3,tol,y,
        [&](double t,VectorView<double> state)
        {
          trajectory<<t<<','<<t-old_t;
          for (size_t j=0;j<4;++j) trajectory<<','<<state(j);
          trajectory<<'\n'; old_t=t;
        });
      const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
      const double error=ArenstorfOrbit::kilometres_per_unit*std::hypot(y(0)-0.994,y(1));
      summary<<"bs32,"<<tol<<','<<stats.accepted<<','<<stats.rejected<<','<<rhs->evaluations<<','<<error<<','<<seconds<<','<<stats.min_step<<','<<stats.max_step<<",ok\n";
      std::cout<<"Arenstorf tol="<<tol<<" steps="<<stats.accepted<<" error_km="<<error<<std::endl;
      if(error<1) { accurate=true; break; }
    }
    if(!accurate) throw std::runtime_error("Arenstorf accuracy target not met");
    // Doubling sweep, not a claim of the globally smallest admissible N.
    bool rk_accurate=false;
    for (int n=1024; n<=1048576; n*=2)
    {
      auto rhs=std::make_shared<ArenstorfOrbit>();
      auto method=make_rk_stepper("rk4",rhs);
      auto y=ArenstorfOrbit::initialState();
      const double tau=ArenstorfOrbit::period/n;
      const auto start=std::chrono::steady_clock::now();
      for(int i=0;i<n;++i) method->doStep(tau,y);
      const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
      const double error=ArenstorfOrbit::kilometres_per_unit*std::hypot(y(0)-0.994,y(1));
      summary<<"rk4,0,"<<n<<",0,"<<rhs->evaluations<<','<<error<<','<<seconds<<','<<tau<<','<<tau<<','<<(std::isfinite(error)?"ok":"nonfinite")<<'\n';
      std::cout<<"RK4 N="<<n<<" error_km="<<error<<std::endl;
      if(error<1) { rk_accurate=true; break; }
    }
    if(!rk_accurate) throw std::runtime_error("RK4 accuracy target not met in doubling sweep");
  }
  void oregonator(const fs::path& directory, double end)
  {
    auto summary=csv(directory,"oregonator_summary.csv","method,end_time,atol,rtol,accepted,rejected,newton_failures,rhs_evaluations,seconds,min_tau,max_tau,c1,c2,c3,c4,c5,status");
    for (const std::string name : {"bs32","ie_radau2"})
    {
      auto rhs=std::make_shared<Oregonator>();
      std::unique_ptr<EmbeddedTimeStepper> method;
      if(name=="bs32") method=std::make_unique<BogackiShampine>(rhs);
      else
      {
        Matrix<> a{{5.0/12,-1.0/12},{3.0/4,1.0/4}};
        Vector<> b{3.0/4,1.0/4}, c{1.0/3,1.0};
        method=std::make_unique<EmbeddedStepperPair>(rhs,std::make_shared<ImplicitEuler>(rhs),
            std::make_shared<ImplicitRungeKutta>(rhs,a,b,c),1);
      }
      auto y=Oregonator::initialState();
      auto trajectory=csv(directory, ("oregonator_"+name+".csv").c_str(),"t,tau,c1,c2,c3,c4,c5");
      trajectory<<"0,0";
      for(size_t j=0;j<5;++j) trajectory<<','<<y(j);
      trajectory<<'\n';
      double old_t=0,next_output=1e-7;
      AdaptiveOptions options;
      options.atol=1e-14; options.rtol=1e-6; options.max_attempts=100000000;
      const auto start=std::chrono::steady_clock::now();
      const auto stats=SolveODE_Adaptive(*method,end,1e-7,options,y,
        [&](double t,VectorView<double> state)
        {
          for(size_t j=0;j<5;++j)
            if(!(state(j)>0) || !std::isfinite(state(j)))
              throw std::runtime_error("Oregonator nonpositive concentration");
          if(t>=next_output || t==end)
          {
            trajectory<<t<<','<<t-old_t;
            for(size_t j=0;j<5;++j) trajectory<<','<<state(j);
            trajectory<<'\n';
            next_output = t < 0.01 ? std::max(t*1.2, t+1e-7) : t+0.05;
          }
          old_t=t;
        });
      const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
      summary<<name<<','<<end<<','<<options.atol<<','<<options.rtol<<','<<stats.accepted<<','<<stats.rejected<<','<<stats.newton_failures<<','<<rhs->evaluations<<','<<seconds<<','<<stats.min_step<<','<<stats.max_step;
      for(size_t j=0;j<5;++j) summary<<','<<y(j);
      summary<<",ok\n";
      std::cout<<"Oregonator "<<name<<" T="<<end<<" accepted="<<stats.accepted<<" rejected="<<stats.rejected<<" seconds="<<seconds<<std::endl;
    }
  }
}
int main(int argc,char** argv)
{
  try
  {
    const fs::path directory=argc>1?argv[1]:"demos/adaptive_results";
    const std::string mode=argc>2?argv[2]:"all";
    fs::create_directories(directory);
    validation(directory);
    if(mode=="all" || mode=="orbit") arenstorf(directory);
    if(mode=="all" || mode=="chemical" || mode=="smoke") oregonator(directory,mode=="smoke"?0.02:300.0);
    if(mode!="all" && mode!="orbit" && mode!="chemical" && mode!="smoke" && mode!="validation")
      throw std::invalid_argument("Mode must be all, orbit, chemical, smoke, or validation");
    return 0;
  }
  catch(const std::exception& error) { std::cerr<<error.what()<<'\n'; return 1; }
}
