#!/usr/bin/env python
# -*- coding: utf-8 -*-

import math
import unittest
from proteindf_bridge.atomgroup import AtomGroup
from proteindf_bridge.atom import Atom
from proteindf_bridge.position import Position
from proteindf_bridge.superposer import Superposer


class TestSuperposer(unittest.TestCase):
    def setUp(self):
        self.ag1 = AtomGroup("mol1")
        self.ag1.set_atom("A1", Atom(name="A1", xyz=Position([1.0, 1.0, 1.0])))
        self.ag1.set_atom("A2", Atom(name="A2", xyz=Position([1.0, -1.0, -1.0])))
        self.ag1.set_atom("A3", Atom(name="A3", xyz=Position([-1.0, 1.0, -1.0])))
        self.ag1.set_atom("A4", Atom(name="A4", xyz=Position([-1.0, -1.0, 1.0])))

        # 平行移動したもの (x+1.0, y+2.0, z+3.0)
        self.ag2 = AtomGroup("mol2")
        self.ag2.set_atom("A1", Atom(name="A1", xyz=Position([2.0, 3.0, 4.0])))
        self.ag2.set_atom("A2", Atom(name="A2", xyz=Position([2.0, 1.0, 2.0])))
        self.ag2.set_atom("A3", Atom(name="A3", xyz=Position([0.0, 3.0, 2.0])))
        self.ag2.set_atom("A4", Atom(name="A4", xyz=Position([0.0, 1.0, 4.0])))

    def test_rmsd(self):
        sp = Superposer(self.ag1, self.ag2)
        self.assertAlmostEqual(sp.rmsd, 0.0, places=5)

    def test_superimpose(self):
        sp = Superposer(self.ag1, self.ag2)
        superimposed = sp.superimpose(self.ag1)
        self.assertEqual(superimposed.get_number_of_atoms(), 4)
        for key in ["A1", "A2", "A3", "A4"]:
            p1 = superimposed.get_atom(key).xyz
            p2 = self.ag2.get_atom(key).xyz
            dist = p1.distance_from(p2)
            self.assertAlmostEqual(dist, 0.0, places=4)


def _rotate_about_axis(p, axis, angle):
    """Rotate point p by `angle` radians around `axis` (Rodrigues' formula)."""
    n = math.sqrt(sum(c * c for c in axis))
    k = [c / n for c in axis]
    s, c = math.sin(angle), math.cos(angle)
    dot = sum(k[i] * p[i] for i in range(3))
    cross = [
        k[1] * p[2] - k[2] * p[1],
        k[2] * p[0] - k[0] * p[2],
        k[0] * p[1] - k[1] * p[0],
    ]
    return [p[i] * c + cross[i] * s + k[i] * dot * (1.0 - c) for i in range(3)]


class TestSuperposerCoplanar(unittest.TestCase):
    """Three points are always coplanar (rank-2 covariance). The fit must still be a proper
    rotation: it used to produce NaN, or a non-orthogonal matrix, for such point sets."""

    TRIANGLE = [[0.0, 0.0, 0.0], [1.52, 0.0, 0.0], [2.2, 1.33, 0.0]]
    PROBE = [0.6, 0.9, 0.95]  # a point above the plane (like a hydrogen)
    SHIFT = [5.0, -3.0, 7.5]
    CASES = [
        ([1.0, 2.0, 3.0], 1.1),
        ([0.0, 0.0, 1.0], 2.6),
        ([1.0, 0.0, 0.0], -0.7),
        ([-2.0, 1.0, 0.5], 3.0),
        ([0.3, -1.0, 2.0], 0.05),
    ]

    def _make_group(self, name, points):
        ag = AtomGroup(name)
        for i, p in enumerate(points):
            ag.set_atom("P%d" % i, Atom(name="P%d" % i, xyz=Position(p)))
        return ag

    def test_three_coplanar_points_is_proper_rotation(self):
        for axis, angle in self.CASES:
            moved = [
                [q[i] + self.SHIFT[i] for i in range(3)]
                for q in (_rotate_about_axis(p, axis, angle) for p in self.TRIANGLE)
            ]
            sp = Superposer(
                self._make_group("a", self.TRIANGLE), self._make_group("b", moved)
            )
            self.assertFalse(math.isnan(sp.rmsd), "axis %s angle %s" % (axis, angle))
            self.assertAlmostEqual(sp.rmsd, 0.0, places=6)

            # the point outside the plane must land where the true rotation puts it
            probe_group = self._make_group("probe", [self.PROBE])
            got = sp.superimpose(probe_group).get_atom("P0").xyz
            q = _rotate_about_axis(self.PROBE, axis, angle)
            expected = Position([q[i] + self.SHIFT[i] for i in range(3)])
            self.assertAlmostEqual(
                got.distance_from(expected), 0.0, places=5,
                msg="axis %s angle %s" % (axis, angle),
            )


if __name__ == "__main__":
    unittest.main()
