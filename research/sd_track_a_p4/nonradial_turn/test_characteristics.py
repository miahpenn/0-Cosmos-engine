"""Independent flat-orbit and continuum-measure checks, not yet executed."""
import json
import math
import unittest

from research.sd_track_a_p4.nonradial_turn.characteristics import (
    Cubic, Packet, advance, oriented_roots,
)

FACES = (2.5, 3.0)
LOW, HIGH = -0.25, 0.25


def orbit(t, label):
    x = t - label
    r = math.sqrt(4 + x * x / 2)
    return r, x / r


def cdf(s):
    if s <= LOW:
        return 0.0
    if s >= HIGH:
        return 1.0
    x = 4 * s
    return 0.5 + (15 * x - 10 * x**3 + 3 * x**5) / 16


def quantile(u):
    # Independent of implementation event bisection.
    lo, hi = LOW, HIGH
    for _ in range(54):
        md = (lo + hi) / 2
        if cdf(md) < u:
            lo = md
        else:
            hi = md
    return (lo + hi) / 2


def inside(t, r):
    if r <= 2:
        return 0.0
    transit = math.sqrt(2 * (r * r - 4))
    return cdf(t + transit) - cdf(t - transit)


def follow(ident, label, weight, q, start, end, faces=FACES):
    dt = 2.0**-q
    packet = Packet(ident, weight, 2.0, 8.0, *orbit(start, label))
    start_packet = packet
    count = int((end - start) / dt)
    if count * dt != end - start:
        raise ValueError("fixture must land exactly on end")
    rows, turns, terms = [], [], []
    for n in range(count):
        result = advance(packet, start + n * dt, dt, faces)
        packet = result.packet
        assert (packet.id, packet.mass2, packet.l2, packet.weight) == (
            start_packet.id, start_packet.mass2, start_packet.l2, start_packet.weight)
        if result.turn is not None:
            turns.append(result.turn)
        rows.extend(result.crossings)
        terms.append(result.impulse)
    return packet, turns, rows, tuple(map(math.fsum, zip(*terms)))


class CharacteristicTests(unittest.TestCase):
    def test_double_crossing_and_touch_have_distinct_classifications(self):
        curve = Cubic(2.25, 2.25, -1.0, 1.0)
        self.assertEqual(oriented_roots(curve, 33 / 16), ((0.25, -1), (0.75, 1)))
        self.assertEqual(oriented_roots(curve, 2.0), ())
        self.assertEqual(oriented_roots(Cubic(2, 3, 1, 1), 3), ((1.0, 1),))
        self.assertEqual(oriented_roots(Cubic(3, 4, 1, 1), 3), ())

    def test_exact_turn_seed_does_not_cross_the_turn_face(self):
        result = advance(Packet(0, 1, 2, 8, 2, 0), 0, 1/16, (2.0,))
        self.assertEqual(result.crossings, ())
        self.assertIsNone(result.turn)  # t=0 belongs to the prior step
        self.assertGreater(result.packet.r, 2)
        self.assertGreater(result.packet.p, 0)

    def test_single_packet_refinement_and_independent_impulse(self):
        all_errors = []
        for q in range(3, 9):
            packet, turns, rows, impulses = follow(0, 0, 1, q, -4, 4)
            self.assertEqual(len(turns), 1)
            turn_t, turn_r = turns[0]
            self.assertEqual(len(rows), 4)
            errors = [abs(turn_t), abs(turn_r - 2)]
            for face, impulse in zip(FACES, impulses):
                pair = [row for row in rows if row.face == face]
                self.assertEqual([row.direction for row in pair], [-1, 1])
                transit = math.sqrt(2 * (face**2 - 4))
                expected_p = transit / face
                for row in pair:
                    self.assertEqual(row.number, row.direction)
                    self.assertEqual(row.rest, row.direction * math.sqrt(2))
                    self.assertEqual(row.angular, row.direction * 8)
                    self.assertGreater(row.momentum, 0)
                    errors.extend((abs(row.t - row.direction * transit),
                                   abs(row.momentum - expected_p),
                                   abs(row.energy - row.direction * 2)))
                errors.append(abs(impulse - 2 * expected_p))
                errors.append(abs(impulse - math.fsum(row.momentum for row in pair)))
            all_errors.append(errors)
            exact_r, exact_p = orbit(4, 0)
            energy = math.sqrt(packet.mass2 + packet.p**2 + packet.l2 / packet.r**2)
            print(json.dumps({
                "q": q, "turn_t_error": errors[0], "turn_r_error": errors[1],
                "crossing_and_impulse_errors": {
                    str(face): dict(zip((
                        "in_t", "in_p", "in_E", "out_t", "out_p", "out_E",
                        "force_vs_oracle", "force_vs_ledger",
                    ), errors[2 + 8*i:10 + 8*i]))
                    for i, face in enumerate(FACES)
                },
                "endpoint_t": 4, "endpoint_r_error": abs(packet.r - exact_r),
                "endpoint_p_error": abs(packet.p - exact_p),
                "endpoint_energy_error": abs(energy - 2),
            }, sort_keys=True))
        # Over the last three halvings, second order predicts 64x. Allow
        # phase variation in roots/quadrature, but not a first-order trend.
        for index, (coarse, fine) in enumerate(zip(all_errors[2], all_errors[-1])):
            with self.subTest(observable=index):
                self.assertLess(fine, 5e-6)
                self.assertLessEqual(fine, coarse / 20 + 2e-12)

    def test_fold_packets_against_same_labels_then_continuum(self):
        # Hold dt fixed while changing M. Use integrated shell count first.
        # The finite-M envelope is absolute, not fractional near empty shells.
        q = 8
        etas = (2**-9, 2**-8, 2**-7)
        bounds = tuple((2 + eta, 2 + 2 * eta) for eta in etas)
        for m in (64, 256, 1024):
            probs = [(i + 0.5) / m for i in range(m)]
            labels = list(map(quantile, probs))
            residual = max(abs(cdf(label) - u) for label, u in zip(labels, probs))
            weight = 1 / m
            exact = [orbit(0, label) for label in labels]
            packets = [follow(i, label, weight, q, -1, 0, ())[0]
                       for i, label in enumerate(labels)]
            self.assertEqual(math.fsum(p.weight for p in packets), 1.0)
            e_r = max(abs(p.r - r) for p, (r, _) in zip(packets, exact))
            e_p = max(abs(p.p - p0) for p, (_, p0) in zip(packets, exact))
            self.assertLess(e_r, etas[0] / 64)
            self.assertLess(e_p, 2e-5)
            below_turn = math.fsum(p.weight for p in packets if p.r < 2)
            label_bound = 2 / m + 4 * residual + 1e-14
            for eta in etas:
                upper = 2 + eta
                seen = math.fsum(p.weight for p in packets if 2 <= p.r < upper)
                lower_bound = max(0., inside(0, upper - e_r) -
                                  inside(0, 2 + e_r) - label_bound)
                upper_bound = min(1., inside(0, upper + e_r) -
                                  inside(0, 2 - e_r) + label_bound)
                self.assertLessEqual(lower_bound, seen)
                self.assertLessEqual(seen, upper_bound)
                print(json.dumps({
                    "packets": m, "eta": eta, "max_r_error": e_r, "max_p_error": e_p,
                    "stock_below_turn": below_turn, "enclosed_stock": seen,
                    "enclosed_oracle": inside(0, upper),
                    "enclosed_bounds": [lower_bound, upper_bound],
                }, sort_keys=True))
            for lo, hi in bounds:
                with self.subTest(m=m, lo=lo):
                    target = inside(0, hi) - inside(0, lo)
                    exact_count = math.fsum(weight for r, _ in exact if lo <= r < hi)
                    actual = math.fsum(p.weight for p in packets if lo <= p.r < hi)
                    label_bound = 2 / m + 4 * residual + 1e-14
                    self.assertLessEqual(abs(exact_count - target), label_bound)
                    # Count same-label orbits near either cut, including ties.
                    edge = math.fsum(weight for r, _ in exact
                                     if min(abs(r-lo), abs(r-hi)) <= e_r)
                    self.assertLessEqual(abs(actual - exact_count), edge)
                    trajectory_bound = math.fsum(
                        inside(0, x + e_r) - inside(0, x - e_r) for x in (lo, hi))
                    self.assertLessEqual(abs(actual - target), label_bound + trajectory_bound)
                    # Exact spherical volume, evaluated in cancellation-safe form.
                    vol = (hi - lo) * (hi*hi + hi*lo + lo*lo) / 3
                    self.assertLessEqual(abs(actual / vol - target / vol),
                                         (label_bound + trajectory_bound) / vol)
                    if target == 0:
                        self.assertEqual(exact_count, 0)
                        print(json.dumps({"packets": m, "empty_annulus": [lo, hi],
                                          "stock": actual}, sort_keys=True))
                    elif m == 1024:
                        self.assertLess(label_bound + trajectory_bound, target / 8)

    def test_directional_measure_against_continuum(self):
        face = 3.0
        transit = math.sqrt(10)
        for m in (32, 128):
            labels = [quantile((i + 0.5) / m) for i in range(m)]
            residual = max(abs(cdf(label) - (i + 0.5) / m)
                           for i, label in enumerate(labels))
            by_direction = {-1: [], 1: []}
            for i, label in enumerate(labels):
                _, _, rows, _ = follow(i, label, 1/m, 7, -4, 4, (face,))
                self.assertEqual([(row.packet_id, row.direction) for row in rows],
                                 [(i, -1), (i, 1)])
                for row in rows:
                    by_direction[row.direction].append((row.number, row.t,
                                                        label + row.direction * transit))
            for direction, rows in by_direction.items():
                et = max(abs(t_num - t_exact) for _, t_num, t_exact in rows)
                self.assertLess(et, 3e-5)
                bound = 1/(2*m) + 15/4 * et + residual + 1e-14
                self.assertEqual(math.fsum(n for n, _, _ in rows), direction)
                for j in range(-8, 9):
                    t = direction * transit + j / 32
                    seen = math.fsum(n for n, t_num, _ in rows if t_num <= t)
                    self.assertLessEqual(abs(seen - direction * cdf(j / 32)), bound)
