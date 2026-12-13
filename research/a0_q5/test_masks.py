import unittest
from fractions import Fraction as F
from .masks import masks, decide


class TestMasks(unittest.TestCase):
    def test_intermediate_failure(self):
        for band, core in (("D2",(60,61)), ("S3",(89,90,91,92))):
            keys = masks(band)
            self.assertEqual(keys[0], core)
            self.assertEqual(keys[-1], (core[0]-1, *core, core[-1]+1))
            data = {}
            for cells in keys:
                left, right = core[0]-1 in cells, core[-1]+1 in cells
                data[cells] = ((9+3*left,)*2, (1000+100*left+200*right,)*2)
            result = decide(band, data)
            self.assertEqual(result["status"], "INDETERMINATE")
            self.assertEqual([r["signed"][0] for r in result["masks"]], [-1,1,-3,-1])
            self.assertEqual(result["union"]["signed"], (-1,-1))

    def test_limits(self):
        tiny = F(1,10**90)
        for i, o, expected in [
            ((1,1),(100,100),"MET"),
            ((1+tiny,2),(100,100),"NOT MET"),
            ((1,2),(100,100),"INDETERMINATE"),
            ((1,1),(99,101),"INDETERMINATE"),
            ((0,0),(tiny,1),"MET")]:
            data = dict.fromkeys(masks("D2"), (i,o))
            self.assertEqual(decide("D2",data)["status"], expected)

    def test_single_zero_lower_overrides_excess(self):
        keys = masks("D2")
        data = dict.fromkeys(keys, ((2,2),(100,100)))
        data[keys[2]] = ((2,2),(0,100))
        self.assertEqual(decide("D2",data)["status"], "INDETERMINATE")

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            decide("S3", {})
        for pair in ((-1,0),(2,1),(True,1),(1.0,1)):
            with self.assertRaises((ValueError,TypeError)):
                decide("S3",dict.fromkeys(masks("S3"), (pair,(1,1))))
