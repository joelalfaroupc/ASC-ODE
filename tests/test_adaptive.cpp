#include <cmath>
#include <limits>
#include <memory>
#include <vector>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <adaptive.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;
using Catch::Approx;

namespace {
class Exponential : public NonlinearFunction {
public:
  mutable int evaluations = 0;
  size_t dimX() const override { return 1; }
  size_t dimF() const override { return 1; }
  void evaluate(VectorView<double> x, VectorView<double> f) const override {
    ++evaluations; f(0)=x(0);
  }
  void evaluateDeriv(VectorView<double>, MatrixView<double> df) const override { df(0,0)=1; }
};
class FailingStepper : public EmbeddedTimeStepper {
public:
  int calls=0;
  explicit FailingStepper(std::shared_ptr<NonlinearFunction> rhs) : EmbeddedTimeStepper(rhs) {}
  int order() const override { return 1; }
  double doStepWithError(double tau, VectorView<double> y) override {
    ++calls;
    if(tau>0.125) { y(0)=1000; throw std::domain_error("Newton did not converge"); }
    y(0)+=tau; m_error=0.0; return 0;
  }
};
class NonfiniteStepper : public EmbeddedTimeStepper {
public:
  explicit NonfiniteStepper(std::shared_ptr<NonlinearFunction> rhs) : EmbeddedTimeStepper(rhs) {}
  int order() const override { return 1; }
  double doStepWithError(double tau, VectorView<double> y) override {
    m_error=0.0;
    if(tau>0.1) y(0)=std::numeric_limits<double>::infinity();
    else y(0)+=tau;
    return 0;
  }
};
class UnequalComponents : public EmbeddedTimeStepper {
public:
  explicit UnequalComponents(std::shared_ptr<NonlinearFunction> rhs) : EmbeddedTimeStepper(rhs) {}
  int order() const override { return 1; }
  double doStepWithError(double tau, VectorView<double> y) override {
    m_error(0)=tau*tau; y(0)+=tau; return norm(m_error);
  }
};
}

TEST_CASE("Bogacki-Shampine shares stages and has orders three and two", "[adaptive][order]") {
  auto rhs=std::make_shared<Exponential>();
  BogackiShampine bs(rhs);
  REQUIRE(bs.order()==2);
  double errors_high[2], errors_low[2];
  for(int refinement=0;refinement<2;++refinement) {
    const int n=64*(1<<refinement);
    Vector<> high{1.0}, low{1.0};
    for(int i=0;i<n;++i) {
      bs.doStepWithError(1.0/n,high);
      Vector<> estimate=low;
      bs.doStepWithError(1.0/n,estimate);
      low=estimate-bs.errorVector();
    }
    errors_high[refinement]=std::abs(high(0)-std::exp(1.0));
    errors_low[refinement]=std::abs(low(0)-std::exp(1.0));
  }
  REQUIRE(std::log2(errors_high[0]/errors_high[1])==Approx(3.0).margin(0.06));
  REQUIRE(std::log2(errors_low[0]/errors_low[1])==Approx(2.0).margin(0.06));
}
TEST_CASE("Bogacki-Shampine FSAL is state aware including rollback", "[adaptive][fsal]") {
  auto rhs=std::make_shared<Exponential>(); BogackiShampine bs(rhs); Vector<> y{1.0};
  bs.doStepWithError(0.1,y); REQUIRE(rhs->evaluations==4);
  bs.doStepWithError(0.05,y); REQUIRE(rhs->evaluations==7);
  y(0)=1.0; bs.doStepWithError(0.01,y); REQUIRE(rhs->evaluations==11);
  int previous=rhs->evaluations; double value=y(0);
  REQUIRE(bs.doStepWithError(0,y)==0); REQUIRE(y(0)==value); REQUIRE(rhs->evaluations==previous);
}
TEST_CASE("Adaptive solver lands exactly at end and tolerance reduces error", "[adaptive][tolerance]") {
  auto rhs=std::make_shared<Exponential>(); double errors[2];
  for(int r=0;r<2;++r) {
    BogackiShampine bs(rhs); Vector<> y{1.0}; std::vector<double> times;
    auto stats=SolveODE_Adaptive(bs,1.0,0.7,r==0?1e-4:1e-5,y,
      [&](double t,VectorView<double>){times.push_back(t);});
    REQUIRE(stats.final_time==1.0); REQUIRE(times.back()==1.0);
    REQUIRE(stats.accepted==times.size()); REQUIRE(stats.rejected>0);
    double previous=0; for(double t:times){REQUIRE(t>previous); REQUIRE(t<=1);previous=t;}
    errors[r]=std::abs(y(0)-std::exp(1.0));
  }
  REQUIRE(errors[1]<errors[0]/8);
  REQUIRE(errors[1]>errors[0]/60); // propagated high-order error scales faster than tol
}
TEST_CASE("Adaptive retry restores state after Newton and nonfinite failures", "[adaptive][rollback]") {
  auto rhs=std::make_shared<Exponential>(); Vector<> y{0.0}; FailingStepper bad(rhs);
  auto stats=SolveODE_Adaptive(bad,0.3,0.3,1e-4,y);
  REQUIRE(y(0)==Approx(0.3)); REQUIRE(stats.newton_failures>0); REQUIRE(stats.rejected>=stats.newton_failures);
  y(0)=0; NonfiniteStepper nonfinite(rhs);
  auto finite=SolveODE_Adaptive(nonfinite,0.3,0.3,1e-4,y);
  REQUIRE(finite.rejected>0); REQUIRE(y(0)==Approx(0.3));
}
TEST_CASE("Independent embedded pair keeps the high-order solution and error vector", "[adaptive][pair]") {
  auto rhs=std::make_shared<Exponential>();
  auto low=std::make_shared<ExplicitEuler>(rhs); auto high=std::make_shared<ImprovedEuler>(rhs);
  EmbeddedStepperPair pair(rhs,low,high,1); Vector<> y{1.0};
  REQUIRE(pair.doStepWithError(0.1,y)==Approx(0.005));
  REQUIRE(y(0)==Approx(1.105)); REQUIRE(pair.errorVector()(0)==Approx(0.005));
  auto ie=std::make_shared<ImplicitEuler>(rhs);
  Matrix<> a{{5.0/12,-1.0/12},{3.0/4,1.0/4}}; Vector<> b{0.75,0.25},c{1.0/3,1.0};
  auto radau=std::make_shared<ImplicitRungeKutta>(rhs,a,b,c);
  EmbeddedStepperPair stiff(rhs,ie,radau,1); y(0)=1;
  auto stats=SolveODE_Adaptive(stiff,0.2,0.1,1e-4,y);
  REQUIRE(stats.final_time==0.2); REQUIRE(y(0)==Approx(std::exp(0.2)).margin(1e-6));
}
TEST_CASE("Adaptive scaled tolerance and bounds are enforced", "[adaptive][scaled][validation]") {
  auto rhs=std::make_shared<Exponential>(); UnequalComponents pair(rhs); Vector<> y{0};
  AdaptiveOptions options; options.atol=1e-3; options.rtol=0;
  auto stats=SolveODE_Adaptive(pair,0.1,0.1,options,y);
  REQUIRE(stats.rejected>0); REQUIRE(stats.max_step<=std::sqrt(options.atol)); REQUIRE(y(0)==Approx(0.1));
  BogackiShampine bs(rhs);
  for(double bad:{0.0,-1.0,std::numeric_limits<double>::infinity()})
    REQUIRE_THROWS_AS(SolveODE_Adaptive(bs,1.0,0.1,bad,y),std::invalid_argument);
  REQUIRE_THROWS_AS(SolveODE_Adaptive(bs,1.0,0.0,1e-4,y),std::invalid_argument);
  REQUIRE_THROWS_AS(SolveODE_Adaptive(bs,-1.0,0.1,1e-4,y),std::invalid_argument);
  auto empty=SolveODE_Adaptive(bs,0.0,0.1,1e-4,y); REQUIRE(empty.accepted==0); REQUIRE(empty.final_time==0);
  options.max_attempts=1; options.atol=1e-12;
  REQUIRE_THROWS_AS(SolveODE_Adaptive(pair,1.0,0.1,options,y),std::runtime_error);
  REQUIRE_THROWS_AS(bs.doStepWithError(std::numeric_limits<double>::quiet_NaN(),y),std::invalid_argument);
}

namespace {
class TwoScaleFunction : public NonlinearFunction {
public:
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  void evaluate(VectorView<double> x, VectorView<double> f) const override {
    f(0)=x(0); f(1)=-100*x(1);
  }
  void evaluateDeriv(VectorView<double>, MatrixView<double> df) const override {
    df=0.0; df(0,0)=1; df(1,1)=-100;
  }
};
}
TEST_CASE("FSAL rejects a short state before inspecting cached components", "[adaptive][fsal][validation]") {
  auto rhs=std::make_shared<TwoScaleFunction>(); BogackiShampine bs(rhs);
  Vector<> y{1.0,1e-8}; bs.doStepWithError(0.001,y);
  Vector<> short_state{y(0)};
  REQUIRE_THROWS_AS(bs.doStepWithError(0.01,short_state),std::invalid_argument);
  REQUIRE(short_state(0)==y(0));
}
TEST_CASE("Scaled control resolves a small fast component", "[adaptive][scaled]") {
  auto rhs=std::make_shared<TwoScaleFunction>(); BogackiShampine bs(rhs);
  AdaptiveOptions options; options.atol=1e-16; options.rtol=1e-5;
  Vector<> y{1.0,1e-8}; auto stats=SolveODE_Adaptive(bs,0.1,0.1,options,y);
  REQUIRE(stats.rejected>0); REQUIRE(stats.final_time==0.1);
  REQUIRE(y(0)==Approx(std::exp(0.1)).epsilon(2e-6));
  REQUIRE(y(1)==Approx(1e-8*std::exp(-10.0)).margin(5e-16));
}
TEST_CASE("Adaptive parameter and state validation fails without mutation", "[adaptive][validation]") {
  auto rhs=std::make_shared<Exponential>(); BogackiShampine bs(rhs); Vector<> y{1.0};
  AdaptiveOptions options; options.atol=-1;
  REQUIRE_THROWS_AS(SolveODE_Adaptive(bs,1,0.1,options,y),std::invalid_argument);
  REQUIRE(y(0)==1);
  options=AdaptiveOptions{}; options.min_step=0.01; options.tol=1e-30;
  REQUIRE_THROWS_AS(SolveODE_Adaptive(bs,1,0.1,options,y),std::runtime_error);
  REQUIRE(y(0)==1);
  Vector<> wrong{1.0,2.0};
  REQUIRE_THROWS_AS(SolveODE_Adaptive(bs,1,0.1,1e-5,wrong),std::invalid_argument);
  y(0)=std::numeric_limits<double>::quiet_NaN();
  REQUIRE_THROWS_AS(SolveODE_Adaptive(bs,1,0.1,1e-5,y),std::invalid_argument);
}
TEST_CASE("Plain explicit RK cannot silently supply a missing embedded estimate", "[adaptive][validation]") {
  auto rhs=std::make_shared<Exponential>(); Matrix<> a{{0.0}}; Vector<> b{1.0},c{0.0},y{1.0};
  ExplicitRungeKutta ordinary(rhs,a,b,c);
  REQUIRE_THROWS_AS(ordinary.doStepWithError(0.1,y),std::logic_error);
  REQUIRE_THROWS_AS(SolveODE_Adaptive(ordinary,1,0.1,1e-5,y),std::invalid_argument);
  Vector<> bad_weights{1.0,0.0};
  REQUIRE_THROWS_AS(EmbeddedExplicitRungeKutta(rhs,a,b,c,bad_weights,1),std::invalid_argument);
}

TEST_CASE("Adaptive implicit pair retries a real singular Newton Jacobian", "[adaptive][newton][rollback]") {
  auto rhs=std::make_shared<Exponential>();
  auto low=std::make_shared<ImplicitEuler>(rhs);
  Matrix<> a{{5.0/12,-1.0/12},{3.0/4,1.0/4}}; Vector<> b{0.75,0.25},c{1.0/3,1.0};
  auto high=std::make_shared<ImplicitRungeKutta>(rhs,a,b,c);
  EmbeddedStepperPair pair(rhs,low,high,1); Vector<> y{1};
  REQUIRE_THROWS_AS(pair.doStepWithError(1.0,y),NewtonFailure);
  REQUIRE(y(0)==1);
  auto stats=SolveODE_Adaptive(pair,1.0,1.0,1e-3,y);
  REQUIRE(stats.newton_failures>=1); REQUIRE(stats.rejected>=stats.newton_failures);
  REQUIRE(stats.final_time==1); REQUIRE(y(0)==Approx(std::exp(1.0)).margin(2e-6));
}
