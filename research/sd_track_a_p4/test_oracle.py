"""Static synthetic witnesses only. Never import an engine or advance a state."""
import hashlib
import itertools
import json
from dataclasses import fields, replace
from fractions import Fraction
from math import fsum, isfinite, nextafter, pi, sqrt
from pathlib import Path
import unittest
from research.sd_track_a_p4 import oracle as o

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MANIFEST = '5db70822dba8975d59fa466a9c5c2c81d9a719af4f0e708422df9b86f722e02e'


def read(name):
    return json.loads((HERE/'fixtures'/name).read_text())


def F(x):
    return float(Fraction(x))


def setUpModule():
    manifest = (HERE/'INPUTS.sha256').read_bytes()
    if hashlib.sha256(manifest).hexdigest() != MANIFEST:
        raise ValueError('manifest mismatch')
    for line in manifest.decode().splitlines():
        digest, path = line.split()
        if hashlib.sha256((HERE/path).read_bytes()).hexdigest() != digest:
            raise ValueError(path)
    for path, blob in read('source.json')['blobs'].items():
        if path.startswith('research/'):
            raw = (ROOT/path).read_bytes()
            if hashlib.sha1(b'blob %d\0'%len(raw)+raw).hexdigest() != blob:
                raise ValueError(path)


def beam(x, energy, v, mu=1.):
    # Convert given energy fractions to number density and canonical momenta.
    eps = sqrt(2*x.u/(1-v*v))
    return o.Bin('hot_d', energy/eps, sqrt(x.G)*eps*v*mu,
                 x.H*(eps*v)**2*(1-mu*mu))


def angular(x, key):
    d = read('P4-angular-witness-v1.json')
    return [beam(x, F(e), F(d['speed']), F(mu)) for e, mu in d[key]['bins']]


class Oracle(unittest.TestCase):
    def close(self, a, b):
        self.assertTrue(isfinite(a) and isfinite(b))
        self.assertLessEqual(abs(a-b), 1e-13 + 1e-12*abs(b), (a,b))

    def near(self, a, b):
        for x, y in zip(a, b, strict=True):
            self.close(x, y)

    def test_AB_stress_and_geometry(self):
        d = read('P4-witness-v1.json')
        x = o.Point(lapse=1.5)
        out = []
        for k in 'AB':
            rows = [beam(x, F(e), F(v)) for e, v in d[k]['streams']]
            _, m = o.project(x, rows)
            self.near((m.rest,m.E,m.Sr,m.Pr,m.Pt,m.trace), map(F,d[k]['expected']))
            self.close(m.charge, -.04*m.trace)
            self.close(m.geometry()['rho'], 1/(8*pi))
            with self.assertRaises(AssertionError):
                self.close(m.Pr, m.Sr**2/m.E)
            out.append(o.sources(x,m))
        for k in ('K','Aa'):
            self.close((out[0][k+'_rate']-out[1][k+'_rate'])/x.lapse,
                       F(d['A_minus_B'][k+'_rate_over_lapse']))

    def test_CD_third_moments(self):
        d = read('P4-angular-witness-v1.json')
        x = o.Point()
        for k in 'CD':
            _, m = o.project(x, angular(x,k))
            self.near((m.rest,m.E,m.Sr,m.Pr,m.Pt,m.trace), (.8,1,0,.12,.12,.64))
            self.near((m.Fr,m.Ft), (F(d[k]['radial_pressure_flux']),
                                    F(d[k]['each_tangential_pressure_flux'])))
            self.close(m.Fr+2*m.Ft, 0)
            with self.assertRaises(AssertionError):
                self.close(m.Fr, 0)

    def test_exchange_and_faults(self):
        d = read('P4-angular-witness-v1.json')['both_for_D_species']
        for k, sb, sp, sg in itertools.product('CD', (-1,1), (-1,1), (-1,1)):
            x = o.Point(4.,9.,1.5,sb/4,sp/5,-sg/3)
            _, m = o.project(x, angular(x,k))
            s = o.sources(x,m)
            self.close(m.charge, F(d['charge']))
            self.close(s['energy_flux'], sb*F(d['energy_flux']))
            self.close(s['momentum_flux'], F(d['covariant_momentum_flux']))
            self.close(s['Pi_forcing'], F(d['Pi_forcing']))
            for key, expected in [('energy', sp*F(d['matter_energy_exchange'])),
                                  ('momentum', sg*F(d['matter_covariant_momentum_exchange']))]:
                a,b = s['matter_'+key], s['scalar_'+key]
                self.near((a,b,a+b),(expected,-expected,0))
                for bad in ((0,b),(a,0),(-a,b),(a,-b),(2*a,b),(a,2*b),(2*a,2*b)):
                    with self.assertRaises(AssertionError):
                        self.near(bad,(expected,-expected))

    def test_species_charge(self):
        d = read('P4-species-witness-v1.json')
        def forbidden(*args):
            self.fail('unexpected family call')
        got = []
        for row in d['rows']:
            w = F(row['free_S_energy_fraction'])
            bins = [o.Bin(k,n,0.,0.) for k,n in
                    [('free_s',w/2),('cold_d',(1-w)/sqrt(2))] if n]
            _, m = o.project(o.Point(), bins, forbidden)
            self.near((m.rest,m.E,m.Sr,m.Pr,m.Pt,m.charge),(1,1,0,0,0,F(row['charge'])))
            got.append(m.charge)
        self.close(got[-1]-got[0], F(d['pure_S_minus_pure_D_charge']))
        with self.assertRaises(AssertionError):
            self.close(got[-1],got[0])

    def test_angular_refinement_and_P3_limit(self):
        a,r,w,q = 2.,3.,3.,1.5
        x = o.Point(G=a*a,H=(a*r)**2,u=1.01,Pi=.2)
        eps = sqrt(2*x.u+(q/a)**2)
        rho = w*eps/a**3
        pressure = w*(q/a)**2/(3*a**3*eps)
        for n in (2,3,4):
            rule = o.directions(n)
            for j in range(2*n):
                self.close(fsum(weight*mu**j for mu,weight in rule),0 if j%2 else 1/(j+1))
            if n==2:
                with self.assertRaises(AssertionError):
                    self.close(fsum(weight*mu**4 for mu,weight in rule),1/5)
            _, m = o.project(x,o.isotropic_hot(a,r,w,q,n))
            self.near((m.E,m.Pr,m.Pt,m.Sr,m.trace,m.Fr,m.Ft),
                      (rho,pressure,pressure,0,rho-3*pressure,0,0))
            self.close(o.sources(x,m)['matter_energy']/x.volume,.04*x.Pi*(rho-3*pressure))

    def test_held_support(self):
        from research.sd_track_a_join1.table import family
        h = o.Bin('held',.25,0,0,90.405)
        for u in (1.01,1.02,1.025,1.03):
            E,_,Eu,_=family(h.J,u)
            _,m=o.project(o.Point(u=u),[h],family)
            self.near((m.E,m.charge,m.Pr),(.25*E,-.02*u*Eu,0))
        for u,j in [(nextafter(1.03,2.),h.J),(1.03,nextafter(90.38,0.)),
                    (1.03,nextafter(90.43,91.)),(.97,h.J),(1.,80.)]:
            with self.assertRaises(ValueError):
                o.project(o.Point(u=u),[replace(h,J=j)],family)
        for u in (.96,1.05):
            o.project(o.Point(u=u),[o.Bin('free_s',1.,0,0)])

    def test_split_permutation_and_ownership(self):
        from research.sd_track_a_join1.table import family
        x=o.Point(G=2.,H=3.,u=1.025)
        bins=[o.Bin('held',.01,.25,0,90.405),o.Bin('free_s',.3,-.25,0),
              o.Bin('cold_d',.5,.15,0),o.Bin('hot_d',.12,-.5,1.)]
        split=[replace(z,N=z.N/2) for z in reversed(bins) for _ in range(2)]
        sectors, a=o.project(x,bins,family)
        other,b=o.project(x,split,family)
        self.assertEqual(set(sectors),set(o.KINDS))
        for key in [*o.KINDS,None]:
            l,r=(a,b) if key is None else (sectors[key],other[key])
            self.near((getattr(l,f.name) for f in fields(l)),(getattr(r,f.name) for f in fields(r)))
        with self.assertRaises(ValueError):
            o.project(x,bins,family,occupied=('held',))

    def test_flat_spherical_and_mass_force(self):
        z=o.Bin('hot_d',1.,1.,4.)
        x=o.Point(H=4.,H_r=4.)
        _,_,e,s,f=o.kinematics(x,z)
        self.close(e,2.)
        self.close(f,4/(e*8))
        self.close(2*z.p*f-2*z.L2*s/8,0)
        y=replace(x,lapse=1.5,phi_r=-1/3)
        self.close(o.kinematics(y,z)[4],1.5*f+1.5*.04*2/(3*e))

    def test_centre_and_shell(self):
        for r0,r1 in [(0.,.25),(.25,.75)]:
            inside,outside,source=o.flat_shell(r0,r1,.125)
            self.close(outside-inside-source,0)
            if r0==0:
                self.close(inside,0)
        x=o.Point()
        z=beam(x,.5,-.6)
        pair=[z,o.centre_partner(z)]
        _,m=o.project(x,pair)
        self.near((m.Sr,m.Fr,m.Ft),(0,0,0))
        self.close(o.project(x,[pair[0]])[1].Pr,o.project(x,[pair[1]])[1].Pr)
        with self.assertRaises(ValueError):
            o.centre_partner(replace(z,L2=.1))

    def test_face_signs_and_common_trace(self):
        for sign in (-1,1):
            x=o.Point(G=4.,H=9.,lapse=1.5,shift=.25)
            z=beam(x,1.,sign*.6)
            _,m=o.project(x,[z])
            s=o.sources(x,m)
            self.close(m.Sr,sign*1.2)
            self.close(m.geometry()['j'],sign*1.2/(8*pi))
            left,right=([z],[]) if sign==1 else ([],[z])
            transfers=o.face(x,left,right)
            self.assertEqual(o.face(x,right,left),())
            ((key,l,r),)=o.shared_face_updates(transfers)
            self.assertEqual(key,z)
            self.assertTrue(sign*r[0]>0)
            self.near(r[2:],(s['energy_flux'],s['momentum_flux']))
            self.near([a+b for a,b in zip(l,r,strict=True)],(0,0,0,0))
        x=o.Point(shift=.75)
        z=beam(x,1.,.6)
        self.assertEqual(o.face(x,[z],[]),())
        self.assertLess(o.face(x,[],[z])[0][1][0],0)
        self.assertEqual(o.face(x,[],[]),())

    def test_invalid(self):
        for kw in [dict(G=0),dict(H=0),dict(u=0),dict(u=float('inf')),dict(Pi=float('nan'))]:
            with self.assertRaises(ValueError):
                o.Point(**kw)
        for row in [('cold_d',-1,0,0),('held',1,0,0),('hot_d',1,0,-1),
                    ('unknown',1,0,0),('free_s',1,True,0),('cold_d',1,0,0,1)]:
            with self.assertRaises(ValueError):
                o.Bin(*row)
