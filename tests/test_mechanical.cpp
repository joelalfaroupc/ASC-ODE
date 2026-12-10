#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include "../mechsystem/mass_spring.hpp"
#include "../mechsystem/Newmark.hpp"
#include "../mechsystem/Verlet.hpp"
#include <cmath>
#include <memory>
using Catch::Approx;

namespace {
class LinearForce : public NonlinearFunction {
public:
  mutable int calls = 0;
  size_t dimX() const override { return 1; }
  size_t dimF() const override { return 1; }
  void evaluate(VectorView<> x, VectorView<> f) const override { ++calls; f(0)=-4*x(0); }
  void evaluateDeriv(VectorView<>, MatrixView<double> df) const override { df(0,0)=-4; }
};
template<int D> void checkDerivative() {
  MassSpringSystem<D> mss;
  Vec<D> p0=0.0,p1=0.0,p2=0.0;
  p1(0)=1.2; p1(1)=0.3; p2(0)=2.1; p2(1)=-0.4;
  if constexpr(D==3) { p1(2)=0.7; p2(2)=-0.5; }
  auto f=mss.addFix({p0}); auto a=mss.addMass({2,p1}); auto b=mss.addMass({3,p2});
  mss.addSpring({1,7,{f,a}}); mss.addSpring({0.8,11,{a,b}});
  mss.addConstraint({norm(p1-p2),{a,b},0.4});
  mss.addConstraint({norm(p1),{f,a},-0.7});
  MSS_Function<D> rhs(mss);
  Vector<> x(mss.dimension()),v(x.size()),acc(x.size()); mss.getState(x,v,acc);
  Matrix<> jac(x.size(),x.size()); rhs.evaluateDeriv(x,jac);
  for(size_t j=0;j<x.size();++j) {
    Vector<> left=x,right=x,fl(x.size()),fr(x.size()); left(j)-=1e-6;right(j)+=1e-6;
    rhs.evaluate(left,fl);rhs.evaluate(right,fr);
    for(size_t i=0;i<x.size();++i) {
      CAPTURE(D,i,j,jac(i,j)); REQUIRE(jac(i,j)==Approx((fr(i)-fl(i))/2e-6).margin(2e-7));
    }
  }
}
}
TEST_CASE("Mechanical exact Jacobian includes all spring and constraint blocks", "[mechanical]") {
  checkDerivative<2>(); checkDerivative<3>();
}
TEST_CASE("Newmark initializes acceleration with the supplied mass", "[mechanical]") {
  auto rhs=std::make_shared<LinearForce>();
  auto mass=2.0*std::make_shared<IdentityFunction>(1);
  Vector<> x{1.0},v{0.0}; SolveODE_Newmark(0.1,1,x,v,rhs,mass);
  REQUIRE(x(0)==Approx((1-0.005)/(1+0.005)).margin(1e-12));
  REQUIRE(v(0)==Approx(-0.1*(1+x(0))).margin(1e-12));
}
TEST_CASE("Verlet reuses acceleration and preserves second order", "[mechanical]") {
  auto rhs=std::make_shared<LinearForce>();
  auto error=[&](int n) { Vector<> x{1.0},v{0.0}; SolveODE_Verlet(1.0,n,x,v,rhs);return std::hypot(x(0)-std::cos(2.0),v(0)+2*std::sin(2.0)); };
  const double e1=error(40),e2=error(80); REQUIRE(std::log2(e1/e2)==Approx(2).margin(0.02));
  rhs->calls=0; Vector<> x{1.0},v{0.0}; SolveODE_Verlet(1.0,10,x,v,rhs); REQUIRE(rhs->calls==11);
}
TEST_CASE("DAE pendulum starts consistently and preserves distance", "[mechanical]") {
  MassSpringSystem<2> mss; mss.setGravity({0,-9.81});
  auto f=mss.addFix({{0,0}}); auto m=mss.addMass({2,{1,0},{0,0.5}});
  mss.addConstraint({1,{f,m}}); mss.initializeAcceleration();
  REQUIRE(mss.constraints()[0].lambda==Approx(-0.25).margin(1e-12));
  REQUIRE(mss.masses()[0].acc(0)==Approx(-0.25));
  REQUIRE(mss.masses()[0].acc(1)==Approx(-9.81));
  Vector<> x(mss.dimension()),v(x.size()),a(x.size());mss.getState(x,v,a);
  auto rhs=std::make_shared<MSS_Function<2>>(mss);
  auto mass=std::make_shared<Projector>(x.size(),0,mss.positionDimension());
  double maxc=0;
  SolveODE_Alpha(2,400,0.8,x,v,a,rhs,mass,[&](double,VectorView<> state){maxc=std::max(maxc,std::abs(state(0)*state(0)+state(1)*state(1)-1));});
  REQUIRE(maxc<1e-10); mss.setState(x,v,a); REQUIRE(std::isfinite(mss.energy()));
}
TEST_CASE("Mechanical solvers reject invalid inputs and zero time is a no-op", "[mechanical]") {
  auto rhs=std::make_shared<LinearForce>();auto mass=std::make_shared<IdentityFunction>(1);
  Vector<> x{1.0},v{2.0},a{3.0};
  REQUIRE_THROWS_AS(SolveODE_Newmark(1,0,x,v,rhs,mass),std::invalid_argument);
  REQUIRE_THROWS_AS(SolveODE_Alpha(1,10,1.1,x,v,a,rhs,mass),std::invalid_argument);
  REQUIRE_THROWS_AS(SolveODE_Verlet(-1,10,x,v,rhs),std::invalid_argument);
  SolveODE_Newmark(0,1,x,v,rhs,mass);SolveODE_Alpha(0,1,0.8,x,v,a,rhs,mass);SolveODE_Verlet(0,1,x,v,rhs);
  REQUIRE(x(0)==1);REQUIRE(v(0)==2);REQUIRE(a(0)==3);REQUIRE(rhs->calls==0);
}
TEST_CASE("Distance constraints reject inconsistent initial data", "[mechanical]") {
  MassSpringSystem<2> mss;auto f=mss.addFix({{0,0}});auto m=mss.addMass({1,{1,0},{1,0}});mss.addConstraint({1,{f,m}});
  REQUIRE_THROWS_AS(mss.initializeAcceleration(),std::invalid_argument);
  mss.masses()[0].vel=0.0;mss.masses()[0].pos(0)=2;
  REQUIRE_THROWS_AS(mss.initializeAcceleration(),std::invalid_argument);
}
