"""Fast finite checks for the geometric restrictions and interpolation routine."""
import json
import sys
import unittest
from fractions import Fraction
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from bounds import FREQ, LONG, SHORT, SCALE, stencil
from nodes import check_constants, load_design
from verify_all import slab_minima


class CertificateTests(unittest.TestCase):
    def test_constants_and_monomials(self):
        check_constants()
        matrix, den, norm = stencil()
        self.assertEqual(norm, Fraction(493, 315))
        for power in range(8):
            for k, row in enumerate(matrix):
                moment = sum(c * (j - 3)**power for j, c in enumerate(row))
                self.assertEqual(moment * comb(7, power), den * comb(k, power))

    def test_tensor_minimum(self):
        # Distinct signs force the three different physical endpoint choices.
        v = [[[1000 + 2*z - 3*x + 7*y for y in range(-3, SHORT+4)]
              for x in range(-3, LONG+4)] for z in range(-3, FREQ+4)]
        self.assertEqual(slab_minima(v), [Fraction(1000 + 2*k - 3*LONG, SCALE) for k in range(FREQ)])

    def test_geometry(self):
        raw = (ROOT / "submission" / "aperture.json").read_bytes()
        self.assertEqual(sum(map(len, load_design(raw))), 3*12100)
        design = json.loads(raw)
        cells = design["rectangles"]
        occupied = {(a,c) for a,b,c,d in cells}
        a,c = next((i,j) for i in range(90) for j in range(90) if (i,j) not in occupied)
        for bad in [cells[1], [0,2,0,1], [219,220,1,2], [False,1,0,1],
                    [0.0,1,0,1], [a,a+1,c,c+1]]:
            cells[0] = bad
            with self.assertRaises(ValueError):
                load_design(json.dumps(design).encode())
        for bad in [raw.replace(b'"version":2', b'"version":2,"version":2', 1),
                    raw.replace(b'"version":2', b'"version":3', 1), raw + b' '*1048576,
                    json.dumps(dict(design, rectangles=cells[1:])).encode()]:
            with self.assertRaises(ValueError):
                load_design(bad)


if __name__ == "__main__":
    unittest.main()
