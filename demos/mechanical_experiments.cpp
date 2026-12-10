// Reproducible section-21 experiments. CSV output includes failed runs explicitly.
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <mass_spring.hpp>
#include <Newmark.hpp>
#include <Verlet.hpp>
#include <ode_models.hpp>
#include <timestepper.hpp>
using namespace ASC_ode;
namespace fs = std::filesystem;

std::ofstream output(const fs::path &dir, const std::string &name)
{
  std::ofstream file(dir/name);
  if (!file) throw std::runtime_error("Cannot open experiment output");
  file << std::setprecision(17);
  return file;
}

// Exact nonlinear period 4 K(sin(amplitude/2))/sqrt(g/l), Simpson quadrature.
double pendulumPeriod(double amplitude)
{
  const int n = 4096;
  const double pi = std::acos(-1.0), h = pi/(2*n), k = std::sin(amplitude/2);
  double sum = 0;
  for (int i=0; i<=n; ++i)
  {
    double f = 1/std::sqrt(1-k*k*std::pow(std::sin(i*h),2));
    sum += (i==0 || i==n ? 1 : i%2 ? 4 : 2)*f;
  }
  return 4*h*sum/(3*std::sqrt(9.81));
}

class AngularAcceleration : public NonlinearFunction
{
public:
  size_t dimX() const override { return 1; }
  size_t dimF() const override { return 1; }
  void evaluate(VectorView<double> x, VectorView<double> f) const override { f(0)=-9.81*std::sin(x(0)); }
  void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override { df(0,0)=-9.81*std::cos(x(0)); }
};

void pendulumEnergy(const fs::path &dir)
{
  auto file=output(dir,"pendulum_energy.csv");
  file << "method,t,periods,energy,energy_ratio\n";
  auto summary=output(dir,"energy_summary.csv");
  summary << "method,steps,tau,end_time,initial_energy,final_energy,max_relative_error\n";
  auto rhs=std::make_shared<PendulumAD>(1.0);
  auto acc=std::make_shared<AngularAcceleration>();
  const double amplitude=.5, period=pendulumPeriod(amplitude), h=period/100;
  const int steps=100000;
  auto energy=[](double x,double v) { return .5*v*v+9.81*(1-std::cos(x)); };
  for (std::string name : {"explicit_euler","implicit_euler","crank_nicolson","verlet"})
  {
    std::unique_ptr<TimeStepper> stepper;
    if (name=="explicit_euler") stepper=std::make_unique<ExplicitEuler>(rhs);
    if (name=="implicit_euler") stepper=std::make_unique<ImplicitEuler>(rhs);
    if (name=="crank_nicolson") stepper=std::make_unique<CrankNicolson>(rhs);
    Vector<> y{amplitude,0.0}, x{amplitude}, v{0.0};
    const double initial=energy(amplitude,0), end=steps*h;
    double maximum=0, e=initial;
    file << name << ",0,0," << initial << ",1\n";
    // One Verlet solve retains the acceleration for reuse between all steps.
    if (name=="verlet")
    {
      SolveODE_Verlet(end,steps,x,v,acc,[&](double t,VectorView<double> position) {
        // Recover staggered algorithm's full velocity from its previous value:
        // v_{n+1}=v_n+h/2*(a_n+a_{n+1}); callback x has updated positions.
        y(1)+=h/2*(-9.81*std::sin(y(0))-9.81*std::sin(position(0)));
        y(0)=position(0);
        e=energy(y(0),y(1));
        maximum=std::max(maximum,std::abs(e/initial-1));
        int i=static_cast<int>(std::llround(t/h));
        if (i%20==0 || i==steps) file << name << ',' << t << ',' << t/period << ',' << e << ',' << e/initial << '\n';
      });
      e=energy(x(0),v(0));
    }
    else
      for(int i=1;i<=steps;++i)
      {
        stepper->doStep(h,y);
        e=energy(y(0),y(1));
        maximum=std::max(maximum,std::abs(e/initial-1));
        if(i%20==0) file << name << ',' << i*h << ',' << i/100.0 << ',' << e << ',' << e/initial << '\n';
      }
    summary << name << ',' << steps << ',' << h << ',' << end << ',' << initial << ',' << e << ',' << maximum << '\n';
  }
}

class Instability : public std::runtime_error { public: using std::runtime_error::runtime_error; };

void chainStability(const fs::path &dir)
{
  const int n=6;
  const double pi=std::acos(-1.0), k=100, largest=4*k*std::pow(std::sin(n*pi/(2*(n+1))),2);
  const double critical=2/std::sqrt(largest);
  auto file=output(dir,"chain_stability.csv");
  file << "tau,critical_tau,lambda_max,ratio,max_energy_ratio,completed_steps,status\n";
  for(double ratio : {.5,.9,.99,1.0,1.01,1.1})
  {
    MassSpringSystem<1> mss;
    auto previous=mss.addFix({{0.0}});
    for(int i=0;i<n;++i)
    {
      auto next=mss.addMass({1.0,{i+1+.001*std::sin((i+1)*n*pi/(n+1))}});
      mss.addSpring({1.0,k,{previous,next}});
      previous=next;
    }
    auto end=mss.addFix({{double(n+1)}});
    mss.addSpring({1.0,k,{previous,end}});
    mss.initializeAcceleration();
    Vector<> x(n),v(n),a(n);
    mss.getState(x,v,a);
    auto rhs=std::make_shared<MSS_Function<1>>(mss);
    const double h=ratio*critical, e0=mss.energy();
    double maximum=1;
    int completed=0;
    std::string status="bounded";
    try
    {
      SolveODE_Verlet(3000*h,3000,x,v,rhs,[&](double,VectorView<double> pos) {
        // Track the linearized displacement energy in the highest eigenmode.
        double displacement=0;
        for(int i=0;i<n;++i) displacement+=std::pow(pos(i)-(i+1),2);
        maximum=std::max(maximum,.5*largest*displacement/e0);
        ++completed;
        if(!std::isfinite(maximum) || maximum>1e6) throw Instability("unstable linearized mode");
      });
    }
    catch(const Instability&) { status="unstable"; }
    file << h << ',' << critical << ',' << largest << ',' << ratio << ',' << maximum << ',' << completed << ',' << status << '\n';
  }
}

template<int D> double constraintError(MassSpringSystem<D> &mss)
{
  double maximum=0;
  auto position=[&](Connector c) { return c.type==Connector::FIX ? mss.fixes()[c.nr].pos : mss.masses()[c.nr].pos; };
  for(const auto &c:mss.constraints())
  {
    const double length=norm(position(c.connectors[0])-position(c.connectors[1]));
    maximum=std::max(maximum,std::abs(length*length-c.length*c.length));
  }
  return maximum;
}

template<int D> void simulateStructure(const fs::path &dir, const std::string &name,
                                      MassSpringSystem<D> &mss, double rho, double tend, int steps)
{
  auto file=output(dir,name+".csv");
  file << "t,energy,constraint_error,constraint_value,lambda,lz";
  for(size_t i=0;i<mss.masses().size();++i)
    for(int j=0;j<D;++j) file << ",x" << i << '_' << j;
  file << '\n';
  mss.initializeAcceleration();
  Vector<> x(mss.dimension()),v(mss.dimension()),a(mss.dimension());
  mss.getState(x,v,a);
  auto rhs=std::make_shared<MSS_Function<D>>(mss);
  auto mass=std::make_shared<Projector>(mss.dimension(),0,mss.positionDimension());
  double maxconstraint=0;
  auto record=[&](double t) {
    const double error=constraintError(mss);
    maxconstraint=std::max(maxconstraint,error);
    double lz=0;
    if constexpr(D>=2)
      for(const auto &m:mss.masses()) lz+=m.mass*(m.pos(0)*m.vel(1)-m.pos(1)*m.vel(0));
    double signed_constraint=0;
    if(!mss.constraints().empty())
    {
      auto &c=mss.constraints()[0];
      const double length=norm(mss.position(c.connectors[0],x)-mss.position(c.connectors[1],x));
      signed_constraint=length*length-c.length*c.length;
    }
    file << t << ',' << mss.energy() << ',' << error << ',' << signed_constraint << ','
         << (mss.constraints().empty()?0:mss.constraints()[0].lambda) << ',' << lz;
    for(const auto &m:mss.masses()) for(int j=0;j<D;++j) file << ',' << m.pos(j);
    file << '\n';
  };
  record(0);
  for(int i=1;i<=steps;++i)
  {
    SolveODE_Alpha(tend/steps,1,rho,x,v,a,rhs,mass);
    mss.setState(x,v,a);
    if(i%5==0 || i==steps) record(i*tend/steps);
    else maxconstraint=std::max(maxconstraint,constraintError(mss));
  }
  std::cout << name << ": max constraint = " << maxconstraint << ", final energy = " << mss.energy() << '\n';
}

void daePendulum(const fs::path &dir)
{
  for(double rho : {1.0,.8})
  {
    MassSpringSystem<2> mss;
    mss.setGravity({0,-9.81});
    auto fix=mss.addFix({{0,0}});
    auto m=mss.addMass({1.0,{std::sin(.5),-std::cos(.5)}});
    mss.addConstraint({1.0,{fix,m}});
    simulateStructure(dir,rho==1.0?"dae_rho1":"dae_rho08",mss,rho,10,2000);
  }
}

void structures(const fs::path &dir)
{
  MassSpringSystem<2> chain;
  chain.setGravity({0,-9.81});
  auto previous=chain.addFix({{0,0}});
  for(int i=0;i<5;++i)
  {
    auto next=chain.addMass({1.0,{double(i+1),0}});
    chain.addSpring({1.0,100.0,{previous,next}});
    previous=next;
  }
  simulateStructure(dir,"spring_chain",chain,.8,2,1000);

  MassSpringSystem<2> rigid;
  rigid.setGravity({0,-9.81});
  previous=rigid.addFix({{0,0}});
  Vec<2> pos{0,0};
  for(double angle : {.5,.7})
  {
    pos=pos+Vec<2>{std::sin(angle),-std::cos(angle)};
    auto next=rigid.addMass({1.0,pos});
    rigid.addConstraint({1.0,{previous,next}});
    previous=next;
  }
  simulateStructure(dir,"rigid_double_pendulum",rigid,.8,5,2500);

  // Triangulated cantilever boom: three movable nodes and three fixed supports.
  MassSpringSystem<3> crane;
  std::vector<Connector> nodes;
  std::vector<Vec<3>> positions{{0,-.5,0},{0,.5,0},{0,0,1},{1,0,1},{2,-.4,1},{2,.4,1}};
  for(int i=0;i<3;++i) nodes.push_back(crane.addFix({positions[i]}));
  for(int i=3;i<6;++i) nodes.push_back(crane.addMass({1.0,positions[i],{0,0,i==5?.2:0.0}}));
  for(int i=0;i<6;++i) for(int j=std::max(3,i+1);j<6;++j)
    crane.addSpring({norm(positions[i]-positions[j]),200.0,{nodes[i],nodes[j]}});
  simulateStructure(dir,"crane",crane,.8,2,2000);

  MassSpringSystem<3> top;
  top.setGravity({0,0,-9.81});
  auto anchor=top.addFix({{0,0,0}});
  std::vector<Connector> rotor;
  const double pi=std::acos(-1.0),omega=10;
  for(int i=0;i<3;++i)
  {
    const double angle=2*pi*i/3;
    const double tilt=.3, px=std::cos(angle), py=std::sin(angle);
    Vec<3> p{std::cos(tilt)*px+std::sin(tilt),py,-std::sin(tilt)*px+std::cos(tilt)};
    Vec<3> velocity{-omega*py*std::cos(tilt),omega*px,omega*py*std::sin(tilt)};
    rotor.push_back(top.addMass({1.0,p,velocity}));
    top.addConstraint({std::sqrt(2.0),{anchor,rotor.back()}});
  }
  for(int i=0;i<3;++i) for(int j=i+1;j<3;++j)
    top.addConstraint({std::sqrt(3.0),{rotor[i],rotor[j]}});
  simulateStructure(dir,"spinning_top",top,.8,1,2000);
}

int main(int argc,char **argv)
{
  try
  {
    fs::path dir=argc>1?argv[1]:"demos/mechanical_results";
    fs::create_directories(dir);
    pendulumEnergy(dir);
    chainStability(dir);
    daePendulum(dir);
    structures(dir);
    std::cout << "Wrote mechanical results to " << dir << '\n';
  }
  catch(const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
