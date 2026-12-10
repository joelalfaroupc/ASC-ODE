#include <sstream>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl_bind.h>
#include "mass_spring.hpp"
#include "Newmark.hpp"
namespace py=pybind11;
PYBIND11_MAKE_OPAQUE(std::vector<Mass<2>>);
PYBIND11_MAKE_OPAQUE(std::vector<Mass<3>>);
PYBIND11_MAKE_OPAQUE(std::vector<Fix<2>>);
PYBIND11_MAKE_OPAQUE(std::vector<Fix<3>>);
PYBIND11_MAKE_OPAQUE(std::vector<Spring>);
PYBIND11_MAKE_OPAQUE(std::vector<DistanceConstraint>);
namespace {
template<int D> std::array<double,D> toArray(Vec<D> v) {
  std::array<double,D> result;for(int j=0;j<D;++j)result[j]=v(j);return result;
}
template<int D> Vec<D> toVec(std::array<double,D> a) {
  Vec<D> result;for(int j=0;j<D;++j)result(j)=a[j];return result;
}
template<int D> void bindDimension(py::module_ &m,const char *suffix) {
  const auto name=[&](const char *prefix){return std::string(prefix)+suffix;};
  py::class_<Mass<D>>(m,name("Mass").c_str())
    .def_property("mass",[](const Mass<D> &p){return p.mass;},[](Mass<D> &p,double value){
      if(!std::isfinite(value)||value<=0)throw std::invalid_argument("Mass must be finite and positive");p.mass=value;})
    .def_property("pos",[](const Mass<D> &p){return toArray<D>(p.pos);},[](Mass<D> &p,std::array<double,D> v){p.pos=toVec<D>(v);})
    .def_property("vel",[](const Mass<D> &p){return toArray<D>(p.vel);},[](Mass<D> &p,std::array<double,D> v){p.vel=toVec<D>(v);})
    .def_property_readonly("acc",[](const Mass<D> &p){return toArray<D>(p.acc);});
  m.def("Mass",[](double mass,std::array<double,D> position){return Mass<D>{mass,toVec<D>(position)};});
  py::class_<Fix<D>>(m,name("Fix").c_str()).def_property_readonly("pos",[](const Fix<D> &p){return toArray<D>(p.pos);});
  m.def("Fix",[](std::array<double,D> position){return Fix<D>{toVec<D>(position)};});
  py::bind_vector<std::vector<Mass<D>>>(m,name("Masses").c_str());
  py::bind_vector<std::vector<Fix<D>>>(m,name("Fixes").c_str());
  py::class_<MassSpringSystem<D>>(m,name("MassSpringSystem").c_str())
    .def(py::init<>())
    .def("__str__",[](const MassSpringSystem<D> &s){std::ostringstream out;out<<s;return out.str();})
    .def_property("gravity",[](const MassSpringSystem<D> &s){return toArray<D>(s.getGravity());},[](MassSpringSystem<D> &s,std::array<double,D> g){s.setGravity(toVec<D>(g));})
    .def("add",&MassSpringSystem<D>::addMass)
    .def("add",&MassSpringSystem<D>::addFix)
    .def("add",&MassSpringSystem<D>::addSpring)
    .def("add",&MassSpringSystem<D>::addConstraint)
    .def_property_readonly("masses",[](MassSpringSystem<D> &s)->auto&{return s.masses();},py::return_value_policy::reference_internal)
    .def_property_readonly("fixes",[](MassSpringSystem<D> &s)->auto&{return s.fixes();},py::return_value_policy::reference_internal)
    .def_property_readonly("springs",[](MassSpringSystem<D> &s)->auto&{return s.springs();},py::return_value_policy::reference_internal)
    .def_property_readonly("constraints",[](MassSpringSystem<D> &s)->auto&{return s.constraints();},py::return_value_policy::reference_internal)
    .def("__getitem__",[](MassSpringSystem<D> &s,Connector c)->py::object {
      if(c.type==Connector::FIX)return py::cast(&s.fixes().at(c.nr),py::return_value_policy::reference);
      if(c.type==Connector::MASS)return py::cast(&s.masses().at(c.nr),py::return_value_policy::reference);
      throw std::invalid_argument("Invalid connector type");
    },py::keep_alive<0,1>())
    .def("getState",[](const MassSpringSystem<D> &s){Vector<> x(s.dimension()),v(x.size()),a(x.size());s.getState(x,v,a);return std::vector<double>(x);})
    .def("initializeAcceleration",&MassSpringSystem<D>::initializeAcceleration)
    .def_property_readonly("energy",&MassSpringSystem<D>::energy)
    .def("simulate",[](MassSpringSystem<D> &s,double tend,int steps,double rhoinf){
      if(!s.accelerationInitialized())s.initializeAcceleration();
      Vector<> x(s.dimension()),v(x.size()),a(x.size());s.getState(x,v,a);
      auto rhs=std::make_shared<MSS_Function<D>>(s);
      auto mass=std::make_shared<Projector>(s.dimension(),0,s.positionDimension());
      SolveODE_Alpha(tend,steps,rhoinf,x,v,a,rhs,mass);s.setState(x,v,a);
    },py::arg("tend"),py::arg("steps"),py::arg("rhoinf")=0.8);
}
}
PYBIND11_MODULE(mass_spring,m) {
  m.doc()="Mass-spring and distance-constrained mechanical systems";
  py::class_<Connector>(m,"Connector").def_readonly("type",&Connector::type).def_readonly("nr",&Connector::nr);
  py::enum_<Connector::CONTYPE>(m,"ConnectorType").value("FIX",Connector::FIX).value("MASS",Connector::MASS);
  py::class_<Spring>(m,"Spring")
    .def(py::init([](double length,double stiffness,std::array<Connector,2> c){return Spring{length,stiffness,c};}))
    .def_readonly("length",&Spring::length).def_readonly("stiffness",&Spring::stiffness).def_readonly("connectors",&Spring::connectors);
  py::class_<DistanceConstraint>(m,"DistanceConstraint")
    .def(py::init([](double length,std::array<Connector,2> c){return DistanceConstraint{length,c};}))
    .def_readonly("length",&DistanceConstraint::length).def_readonly("connectors",&DistanceConstraint::connectors)
    .def_readonly("lambda_value",&DistanceConstraint::lambda);
  py::bind_vector<std::vector<Spring>>(m,"Springs");
  py::bind_vector<std::vector<DistanceConstraint>>(m,"DistanceConstraints");
  bindDimension<2>(m,"2d");bindDimension<3>(m,"3d");
}
