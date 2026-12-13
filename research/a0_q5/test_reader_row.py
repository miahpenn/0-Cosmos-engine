import unittest
from fractions import Fraction as F
from .reader_row import masks, report

GOOD = ((1,1),(100,100))


def gram(cells, a, g):
    return sum(a.get(j,0)*a.get(k,0)*g.get((j,k),int(j==k))
               for j in cells for k in cells)


class Rows(unittest.TestCase):
    def test_missing(self):
        for band in ("S3","D2"):
            keys = masks(band)
            for bits in range(15):
                data = {k:GOOD for i,k in enumerate(keys) if bits & (1<<i)}
                row = report(band, data)
                self.assertEqual(row["status"], "INDETERMINATE")
                self.assertEqual(row["missing"], [k for k in keys if k not in data])
                self.assertNotIn("union",row)
                self.assertNotIn("envelope",row)
            self.assertEqual(report(band,None),report(band,{}))

    def test_malformed_even_if_incomplete(self):
        key = masks("D2")[0]
        for bad in (None, False, (), ((1,0),(1,1)), ((1,1),(-1,1)),
                    ((True,1),(1,1)), ((1.,1),(1,1)), ({1,2},(1,1))):
            with self.assertRaises((ValueError,TypeError)):
                report("D2",{key:bad})
        for bad in ([], False, {(60.,61):GOOD}, {(59,):GOOD},
                    dict.fromkeys(masks("S3"),GOOD)):
            with self.assertRaises((TypeError,ValueError)):
                report("D2",bad)

    def test_complete(self):
        for pair, status in [(GOOD,"MET"), (((2,2),(100,100)),"NOT MET"),
                             (((2,2),(0,100)),"INDETERMINATE")]:
            row = report("D2",dict.fromkeys(masks("D2"),pair))
            self.assertEqual(row["status"],status)
            self.assertEqual(bool(row["reason"]),status=="INDETERMINATE")

    def test_cross_term(self):
        for band in ("D2","S3"):
            keys = masks(band)
            c = keys[0][0]
            a = {c:3,c-1:1}
            cross = {(c,c-1):F(1,2),(c-1,c):F(1,2)}
            for g, signs, status in [(cross,[-3,1,-3,1],"INDETERMINATE"),
                                     ({},[-3,-2,-3,-2],"MET")]:
                data = {k:((gram(k,a,g),)*2,(1200,1200)) for k in keys}
                row = report(band,data)
                self.assertEqual([x["signed"] for x in row["masks"]],
                                 [(s,s) for s in signs])
                self.assertEqual(row["status"],status)
