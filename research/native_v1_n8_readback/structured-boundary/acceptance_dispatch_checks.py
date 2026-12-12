"""Run beside acceptance_inert_checks.py with the same two root variables."""
import unittest
from types import SimpleNamespace as NS
from unittest.mock import patch

import numpy as np
import acceptance_inert_checks as fixture
from engine import production_kernel as k, cmc_gauge

ORDER = ("constraints", "explicit", "primary_l3", "primary_l2", "matter_l3")


class LastLeaf(Exception):
    """Stop before downstream numerical reporting."""


class Routing(unittest.TestCase):
    def setUp(self):
        self.case = fixture.Acceptance()
        self.addCleanup(self.case.doCleanups)
        self.case.setUp()
        self.kernel = k.V55ProductionKernel()

    def test_bad_rosters(self):
        for names in (ORDER[1:], ORDER[:1] + ORDER, ORDER + ORDER[:1], ORDER[:-1]):
            def bad(state, token, count):
                for name in names:
                    count(name)
                return {}
            with self.subTest(names=names), self.assertRaisesRegex(ValueError, "diagnostic geometry"):
                self.case.run_accept(bad)

    def test_guards_before_binding(self):
        def check(state, token, count):
            with patch.object(k._wall, "bind", side_effect=AssertionError):
                for t, c, msg in ((token, None, "together"), (None, count, "together"),
                                  (object(), count, "unverified")):
                    with self.assertRaisesRegex(ValueError, msg):
                        self.kernel._diagnostics_core(state, profiles=False,
                                                      scored_endpoint=t, diagnostic_geometry=c)
                state.geometry.alpha = state.geometry.alpha + 1
                self.kernel._diagnostics_core(state, profiles=False,
                                              scored_endpoint=token, diagnostic_geometry=count)
        before = self.case.g.geometry.alpha.copy()
        with self.assertRaisesRegex(ValueError, "operands changed"):
            self.case.run_accept(check)
        np.testing.assert_array_equal(before, self.case.g.geometry.alpha)

    def test_prepared_and_legacy(self):
        z = np.zeros(8)
        grid = NS(n=8, dr=1., centers=np.arange(8)+.5, r_max=8.,
                  cell_derivative_fourth=lambda *a, **kw: z,
                  cell_second_derivative_fourth=lambda *a, **kw: z)
        metric = NS(alpha=1., beta=0., gamma_rr=1., gamma_rr_inv=1.,
                    gamma_thth=1., gamma_thth_inv=1., sqrt_gamma=1.)
        events = []

        def leaf(name, value=None):
            def call(*args, **kwargs):
                self.assertIs(args[1], scored_geometry)
                events.append(name)
                if name == "matter_l3":
                    raise LastLeaf
                return value
            return call

        vacuum = NS(constraints=leaf("constraints", dict(hamiltonian=z, momentum=z)),
                    primary_l3_rhs=leaf("primary_l3"), primary_l2_rhs=leaf("primary_l2"))
        moving = NS(moving_puncture_explicit_rhs=leaf("explicit", dict(a=z, b=z, X=z)))
        scored_geometry = None
        def exercise(state, token, count):
            nonlocal scored_geometry
            scored_geometry = state.geometry
            self.assertEqual(scored_geometry.alpha.tobytes(), token.alpha_bytes)
            for obj, values in (
                (k.adapter, dict(vendor_modules=(None, vacuum, moving))),
                (k._wall, dict(bind=grid, is_lattice_wall=True, wall_face_fluxes=np.zeros((9, 3)))),
                (cmc_gauge, dict(_proper_volume_weights=(z+1, 8.))),
                (self.kernel, dict(_electromagnetic_projection=None)),
                (k, dict(metric_slice_from_q=None, assemble_total_stress_energy=NS(rho=z,j=z,pr=z,pt=z),
                         areal_radius_derivative=z, trapping_indicator_from_areal_radius=z,
                         misner_sharp_mass_from_chi=z, dm_density=z, proper_volume_mean_lapse=1.,
                         _metric_arrays=[metric]*8, matter_primitives=[NS(v_r=0.)]*8,
                         _valencia_flux=z, _reconstructed_primitive=None, _hll_flux=z,
                         geometry_metric_derivatives=NS(radial=dict(alpha=z,beta=z,rr=z,thth=z)),
                         _valencia_source=(0.,0.)))):
                for name, value in values.items():
                    self.enterContext(patch.object(obj, name, return_value=value))
            self.enterContext(patch.object(k.adapter, "primary_l3_with_matter", leaf("matter_l3")))

            def record(name):
                events.append("count:" + name)
                count(name)
            with self.assertRaises(LastLeaf):
                self.kernel._diagnostics_core(state, profiles=False, scored_endpoint=token,
                                              diagnostic_geometry=record)
            self.assertEqual(events, [s for n in ORDER for s in ("count:"+n, n)])
            events.clear()
            with patch.object(k._wall, "solve_wall_lapse", return_value=(None, 1.)) as refresh:
                with self.assertRaises(LastLeaf):
                    self.kernel._diagnostics_core(state, profiles=False)
                refresh.assert_called_once()
            self.assertEqual(events, list(ORDER))
            raise LastLeaf

        with self.assertRaises(LastLeaf):
            self.case.run_accept(exercise)


if __name__ == "__main__":
    unittest.main()
