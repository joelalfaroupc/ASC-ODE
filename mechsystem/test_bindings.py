"""Regression checks for the 2D/3D mechanics Python bindings (built module on PYTHONPATH)."""
import math
import unittest
from mass_spring import Mass, Fix, Spring, DistanceConstraint, MassSpringSystem2d, MassSpringSystem3d

class MechanicalBindingsTests(unittest.TestCase):
    def test_coordinates_velocity_and_mass_references(self):
        for cls, point in ((MassSpringSystem2d, (1.0, 0.0)), (MassSpringSystem3d, (1.0, 0.0, 0.0))):
            s=cls();c=s.add(Mass(2,point));self.assertEqual(tuple(s[c].pos),point)
            s.masses[0].mass=3;self.assertEqual(s[c].mass,3)
            velocity=tuple(0.2 if j==1 else 0 for j in range(len(point)))
            s[c].vel=velocity;self.assertEqual(tuple(s.masses[0].vel),velocity)
    def test_constrained_pendulum_and_continuation(self):
        s=MassSpringSystem2d();s.gravity=(0,-9.81)
        f=s.add(Fix((0,0)));m=s.add(Mass(1,(1,0)));s.add(DistanceConstraint(1,(f,m)))
        s.simulate(0.2,100,0.8);s.simulate(0.2,100,0.8)
        x,y,lagrange=s.getState();self.assertAlmostEqual(x*x+y*y,1,places=9)
        self.assertTrue(math.isfinite(lagrange));self.assertTrue(math.isfinite(s.energy))
    def test_chunked_simulation_preserves_alpha_history(self):
        def pendulum():
            s=MassSpringSystem2d();s.gravity=(0,-9.81)
            f=s.add(Fix((0,0)));m=s.add(Mass(1,(1,0)));s.add(DistanceConstraint(1,(f,m)))
            return s
        one=pendulum();split=pendulum();one.simulate(0.4,200)
        split.simulate(0.2,100);split.simulate(0.2,100)
        for a,b in zip(one.getState(),split.getState()):self.assertAlmostEqual(a,b,places=11)
    def test_mutation_after_simulate_reinitializes_acceleration(self):
        s=MassSpringSystem2d();f=s.add(Fix((0,0)));m=s.add(Mass(1,(1.2,0)));s.add(Spring(1,10,(f,m)))
        s.simulate(0.1,10);s[m].mass=4;s[m].pos=(1.3,0);s[m].vel=(0,0)
        fresh=MassSpringSystem2d();ff=fresh.add(Fix((0,0)));mm=fresh.add(Mass(4,(1.3,0)));fresh.add(Spring(1,10,(ff,mm)))
        s.simulate(0.1,10);fresh.simulate(0.1,10)
        for a,b in zip(s.getState(),fresh.getState()):self.assertAlmostEqual(a,b,places=12)
    def test_mutated_constrained_velocity_must_be_consistent(self):
        s=MassSpringSystem2d();f=s.add(Fix((0,0)));m=s.add(Mass(1,(1,0)));s.add(DistanceConstraint(1,(f,m)))
        s.simulate(0.1,10);s[m].vel=s[m].pos
        with self.assertRaises(ValueError):s.simulate(0.1,10)
    def test_existing_3d_spring_example(self):
        s=MassSpringSystem3d();s.gravity=(0,0,-9.81)
        f=s.add(Fix((0,0,0)));m=s.add(Mass(1,(1,0,0)));s.add(Spring(1,10,(f,m)))
        s.simulate(0.1,10);self.assertEqual(len(s.getState()),3);self.assertLess(s.getState()[2],0)
    def test_invalid_mass_and_constraints(self):
        s=MassSpringSystem2d()
        with self.assertRaises(ValueError):s.add(Mass(-1,(1,0)))
        f=s.add(Fix((0,0)));m=s.add(Mass(1,(2,0)));s.add(DistanceConstraint(1,(f,m)))
        with self.assertRaises(ValueError):s.simulate(1,100)

if __name__ == '__main__':
    unittest.main()
