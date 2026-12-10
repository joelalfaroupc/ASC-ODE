#ifndef MASS_SPRING_HPP
#define MASS_SPRING_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <nonlinfunc.hpp>
#include <inverse.hpp>

using namespace ASC_ode;
using namespace nanoblas;

template<int D> class Mass {
public:
  double mass;
  Vec<D> pos;
  Vec<D> vel=0.0;
  Vec<D> acc=0.0;
};
template<int D> class Fix { public: Vec<D> pos; };
class Connector {
public:
  enum CONTYPE { FIX=1, MASS=2 };
  CONTYPE type;
  size_t nr;
};
inline std::ostream &operator<<(std::ostream &out,const Connector &c) {
  return out << "type = " << int(c.type) << ", nr = " << c.nr;
}
class Spring {
public:
  double length;
  double stiffness;
  std::array<Connector,2> connectors;
};
class DistanceConstraint {
public:
  double length;
  std::array<Connector,2> connectors;
  // lambda is a position-like variable in the DAE. Its derivatives are auxiliary.
  double lambda=0.0, dlambda=0.0, ddlambda=0.0;
};

template<int D> class MassSpringSystem {
  std::vector<Fix<D>> m_fixes;
  std::vector<Mass<D>> m_masses;
  std::vector<Spring> m_springs;
  std::vector<DistanceConstraint> m_constraints;
  Vec<D> m_gravity=0.0;
  bool m_acceleration_initialized=false;
  std::vector<double> m_acceleration_snapshot;
  // A mutable container/reference may change physical data without a setter.
  // Compare exact values at simulation boundaries, not a collision-prone hash.
  std::vector<double> accelerationSnapshot() const {
    std::vector<double> values;
    for(int j=0;j<D;++j)values.push_back(m_gravity(j));
    values.push_back(double(m_fixes.size()));values.push_back(double(m_masses.size()));
    values.push_back(double(m_springs.size()));values.push_back(double(m_constraints.size()));
    for(const auto &f:m_fixes)for(int j=0;j<D;++j)values.push_back(f.pos(j));
    for(const auto &m:m_masses) {
      values.push_back(m.mass);
      for(int j=0;j<D;++j) {values.push_back(m.pos(j));values.push_back(m.vel(j));values.push_back(m.acc(j));}
    }
    for(const auto &s:m_springs) {
      values.push_back(s.length);values.push_back(s.stiffness);
      for(auto c:s.connectors){values.push_back(double(c.type));values.push_back(double(c.nr));}
    }
    for(const auto &c:m_constraints) {
      values.push_back(c.length);values.push_back(c.lambda);values.push_back(c.dlambda);values.push_back(c.ddlambda);
      for(auto endpoint:c.connectors){values.push_back(double(endpoint.type));values.push_back(double(endpoint.nr));}
    }
    return values;
  }
  void recordAccelerationState() {m_acceleration_snapshot=accelerationSnapshot();m_acceleration_initialized=true;}
  void checkConnector(Connector c) const {
    if((c.type!=Connector::FIX && c.type!=Connector::MASS)
       || c.nr >= (c.type==Connector::FIX ? m_fixes.size() : m_masses.size()))
      throw std::invalid_argument("Invalid mechanical connector");
  }
  void checkPair(std::array<Connector,2> c) const {
    checkConnector(c[0]);checkConnector(c[1]);
    if(c[0].type==c[1].type && c[0].nr==c[1].nr)
      throw std::invalid_argument("A connection needs distinct endpoints");
  }
public:
  void setGravity(Vec<D> g) { for(int j=0;j<D;++j) if(!std::isfinite(g(j))) throw std::invalid_argument("Gravity must be finite");m_gravity=g;m_acceleration_initialized=false; }
  Vec<D> getGravity() const { return m_gravity; }
  Connector addFix(Fix<D> f) { m_fixes.push_back(f);m_acceleration_initialized=false;return {Connector::FIX,m_fixes.size()-1}; }
  Connector addMass(Mass<D> m) {
    if(!std::isfinite(m.mass)||m.mass<=0) throw std::invalid_argument("Mass must be finite and positive");
    m_masses.push_back(m);m_acceleration_initialized=false;return {Connector::MASS,m_masses.size()-1};
  }
  size_t addSpring(Spring s) {
    checkPair(s.connectors);
    if(!std::isfinite(s.length)||s.length<0||!std::isfinite(s.stiffness)||s.stiffness<=0)
      throw std::invalid_argument("Invalid spring length or stiffness");
    m_springs.push_back(s);m_acceleration_initialized=false;return m_springs.size()-1;
  }
  size_t addConstraint(DistanceConstraint c) {
    checkPair(c.connectors);
    if(!std::isfinite(c.length)||c.length<=0 || (c.connectors[0].type==Connector::FIX && c.connectors[1].type==Connector::FIX))
      throw std::invalid_argument("Invalid distance constraint");
    m_constraints.push_back(c);m_acceleration_initialized=false;return m_constraints.size()-1;
  }
  auto &fixes() { return m_fixes; } const auto &fixes() const { return m_fixes; }
  auto &masses() { return m_masses; } const auto &masses() const { return m_masses; }
  auto &springs() { return m_springs; } const auto &springs() const { return m_springs; }
  auto &constraints() { return m_constraints; } const auto &constraints() const { return m_constraints; }
  size_t positionDimension() const { return D*m_masses.size(); }
  size_t dimension() const { return positionDimension()+m_constraints.size(); }
  void checkState(VectorView<> x) const {
    if(x.size()!=dimension()) throw std::invalid_argument("Invalid mechanical state dimension");
    for(size_t i=0;i<x.size();++i) if(!std::isfinite(x(i))) throw std::invalid_argument("Mechanical state must be finite");
  }
  Vec<D> position(Connector c,VectorView<> x) const {
    checkConnector(c);
    if(c.type==Connector::FIX) return m_fixes[c.nr].pos;
    return Vec<D>(x.range(D*c.nr,D*(c.nr+1)));
  }
  Vec<D> velocity(Connector c) const {
    if(c.type==Connector::FIX) return Vec<D>(0.0);
    return m_masses[c.nr].vel;
  }
  void getState(VectorView<> x,VectorView<> v,VectorView<> a) const {
    if(x.size()!=dimension()||v.size()!=dimension()||a.size()!=dimension()) throw std::invalid_argument("Invalid mechanical state dimension");
    for(size_t i=0;i<m_masses.size();++i) {
      x.range(D*i,D*(i+1))=m_masses[i].pos;v.range(D*i,D*(i+1))=m_masses[i].vel;a.range(D*i,D*(i+1))=m_masses[i].acc;
    }
    for(size_t i=0;i<m_constraints.size();++i) {
      x(positionDimension()+i)=m_constraints[i].lambda;
      v(positionDimension()+i)=m_constraints[i].dlambda;
      a(positionDimension()+i)=m_constraints[i].ddlambda;
    }
  }
  void setState(VectorView<> x,VectorView<> v,VectorView<> a) {
    checkState(x);checkState(v);checkState(a);
    for(size_t i=0;i<m_masses.size();++i) {
      m_masses[i].pos=x.range(D*i,D*(i+1));m_masses[i].vel=v.range(D*i,D*(i+1));m_masses[i].acc=a.range(D*i,D*(i+1));
    }
    for(size_t i=0;i<m_constraints.size();++i) {
      m_constraints[i].lambda=x(positionDimension()+i);
      m_constraints[i].dlambda=v(positionDimension()+i);
      m_constraints[i].ddlambda=a(positionDimension()+i);
    }
    recordAccelerationState();
  }
  double energy() const {
    Vector<> x(dimension()),v(dimension()),a(dimension());getState(x,v,a);
    double e=0;
    for(auto &m:m_masses) for(int j=0;j<D;++j) e+=0.5*m.mass*m.vel(j)*m.vel(j)-m.mass*m_gravity(j)*m.pos(j);
    for(auto &s:m_springs) { double ext=norm(position(s.connectors[0],x)-position(s.connectors[1],x))-s.length;e+=0.5*s.stiffness*ext*ext; }
    return e;
  }
  bool accelerationInitialized() const { return m_acceleration_initialized && m_acceleration_snapshot==accelerationSnapshot(); }
  void initializeAcceleration();
};

template<int D> std::ostream &operator<<(std::ostream &out,const MassSpringSystem<D> &mss) {
  out << "fixes:\n";for(auto &f:mss.fixes())out << f.pos << '\n';
  out << "masses:\n";for(auto &m:mss.masses())out << "m = " << m.mass << ", pos = " << m.pos << '\n';
  out << "springs:\n";for(auto &s:mss.springs())out << "length = " << s.length << ", stiffness = " << s.stiffness << ", C1 = " << s.connectors[0] << ", C2 = " << s.connectors[1] << '\n';
  out << "constraints:\n";for(auto &c:mss.constraints())out << "length = " << c.length << ", lambda = " << c.lambda << '\n';
  return out;
}

// Mass rows contain acceleration M^-1 F; algebraic rows contain c(x).
// The mass operator must be Projector(dim,0,positionDimension()) for constraints.
template<int D> class MSS_Function : public NonlinearFunction {
  MassSpringSystem<D> &mss;
  void addForce(VectorView<> f,Connector c,Vec<D> force) const {
    if(c.type==Connector::MASS) {
      const double mass=mss.masses()[c.nr].mass;
      if(!std::isfinite(mass)||mass<=0) throw std::invalid_argument("Mass must be finite and positive");
      f.range(D*c.nr,D*(c.nr+1))+=1.0/mass*force;
    }
  }
public:
  MSS_Function(MassSpringSystem<D> &system):mss(system) {}
  size_t dimX() const override { return mss.dimension(); }
  size_t dimF() const override { return mss.dimension(); }
  void evaluate(VectorView<> x,VectorView<> f) const override {
    mss.checkState(x);if(f.size()!=dimF()) throw std::invalid_argument("Invalid force dimension");f=0.0;
    for(size_t i=0;i<mss.masses().size();++i) {
      if(!std::isfinite(mss.masses()[i].mass)||mss.masses()[i].mass<=0)
        throw std::invalid_argument("Mass must be finite and positive");
      f.range(D*i,D*(i+1))=mss.getGravity();
    }
    for(auto &s:mss.springs()) {
      auto [c1,c2]=s.connectors;Vec<D> d=mss.position(c1,x)-mss.position(c2,x);double r=norm(d);
      if(r==0) throw std::domain_error("Spring endpoints coincide; force direction undefined");
      Vec<D> force=(-s.stiffness*(1-s.length/r))*d;
      addForce(f,c1,force);addForce(f,c2,-1.0*force);
    }
    for(size_t k=0;k<mss.constraints().size();++k) {
      auto &c=mss.constraints()[k];auto [c1,c2]=c.connectors;Vec<D> d=mss.position(c1,x)-mss.position(c2,x);
      const double lambda=x(mss.positionDimension()+k);
      addForce(f,c1,2*lambda*d);addForce(f,c2,-2*lambda*d);
      double d2=0;for(int j=0;j<D;++j)d2+=d(j)*d(j);
      f(mss.positionDimension()+k)=d2-c.length*c.length;
    }
  }
  void evaluateDeriv(VectorView<> x,MatrixView<double> df) const override {
    mss.checkState(x);if(df.rows()!=dimF()||df.cols()!=dimX())throw std::invalid_argument("Invalid mechanical Jacobian dimension");df=0.0;
    // Force on endpoint i is -s_i*k*(1-l/r)*d, d=p1-p2, s=(+1,-1).
    for(auto &spring:mss.springs()) {
      const auto c=spring.connectors;Vec<D> d=mss.position(c[0],x)-mss.position(c[1],x);const double r=norm(d);
      if(r==0) throw std::domain_error("Spring endpoints coincide; derivative undefined");
      for(int e=0;e<2;++e) if(c[e].type==Connector::MASS)
        for(int h=0;h<2;++h) if(c[h].type==Connector::MASS)
          for(int i=0;i<D;++i)for(int j=0;j<D;++j) {
            const double block=spring.stiffness*((i==j ? 1-spring.length/r : 0)+spring.length*d(i)*d(j)/(r*r*r));
            df(D*c[e].nr+i,D*c[h].nr+j)+=(e==h ? -1.0 : 1.0)*block/mss.masses()[c[e].nr].mass;
          }
    }
    for(size_t k=0;k<mss.constraints().size();++k) {
      const auto c=mss.constraints()[k].connectors;Vec<D> d=mss.position(c[0],x)-mss.position(c[1],x);
      size_t row=mss.positionDimension()+k;double lambda=x(row);
      for(int e=0;e<2;++e)if(c[e].type==Connector::MASS) {
        const double sign=e==0 ? 1.0 : -1.0;const double mass=mss.masses()[c[e].nr].mass;
        for(int i=0;i<D;++i) {
          df(D*c[e].nr+i,row)+=sign*2*d(i)/mass;
          df(row,D*c[e].nr+i)+=sign*2*d(i);
        }
        for(int h=0;h<2;++h)if(c[h].type==Connector::MASS)
          for(int i=0;i<D;++i)df(D*c[e].nr+i,D*c[h].nr+i)+=(e==h ? 1.0 : -1.0)*2*lambda/mass;
      }
    }
  }
};

template<int D> void MassSpringSystem<D>::initializeAcceleration() {
  if(m_masses.empty()) throw std::invalid_argument("A simulation needs at least one mass");
  Vector<> x(dimension()),v(dimension()),a(dimension()),f(dimension());getState(x,v,a);
  x.range(positionDimension(),dimension())=0.0;
  MSS_Function<D> rhs(*this);rhs.evaluate(x,f);
  if(m_constraints.empty()) { for(size_t i=0;i<m_masses.size();++i)m_masses[i].acc=f.range(D*i,D*(i+1));recordAccelerationState();return; }
  Matrix<> jac(dimension(),dimension());rhs.evaluateDeriv(x,jac);
  // I*a - M^-1 B^T*lambda = a_free; B*a = -2 |v1-v2|^2.
  Matrix<> system(dimension(),dimension());system=0.0;Vector<> target(dimension());target=f;
  for(size_t i=0;i<positionDimension();++i) {
    system(i,i)=1;
    for(size_t k=0;k<m_constraints.size();++k)system(i,positionDimension()+k)=-jac(i,positionDimension()+k);
  }
  for(size_t k=0;k<m_constraints.size();++k) {
    const auto &c=m_constraints[k];Vec<D> d=position(c.connectors[0],x)-position(c.connectors[1],x);
    Vec<D> dv=velocity(c.connectors[0])-velocity(c.connectors[1]);double tangent=0,dv2=0;
    for(int j=0;j<D;++j){tangent+=2*d(j)*dv(j);dv2+=dv(j)*dv(j);}
    if(std::abs(f(positionDimension()+k))>1e-9*std::max(1.0,c.length*c.length)||std::abs(tangent)>1e-9*std::max(1.0,norm(d)*norm(dv)))
      throw std::invalid_argument("Constraint initial position or velocity is inconsistent");
    for(size_t i=0;i<positionDimension();++i)system(positionDimension()+k,i)=jac(positionDimension()+k,i);
    target(positionDimension()+k)=-2*dv2;
  }
  calcInverse(system);Vector<> solution=system*target;
  for(size_t i=0;i<solution.size();++i)if(!std::isfinite(solution(i)))throw std::domain_error("Dependent constraints give a singular initialization system");
  for(size_t i=0;i<m_masses.size();++i)m_masses[i].acc=solution.range(D*i,D*(i+1));
  for(size_t k=0;k<m_constraints.size();++k) { m_constraints[k].lambda=solution(positionDimension()+k);m_constraints[k].dlambda=0;m_constraints[k].ddlambda=0; }
  recordAccelerationState();
}
#endif
