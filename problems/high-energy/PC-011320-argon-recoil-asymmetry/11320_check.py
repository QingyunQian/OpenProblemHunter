"""Exact rational checks of the conservative window and branch inequalities."""
from fractions import Fraction as F

d0 = F("-0.0043")
me = F("0.511")
T = F("0.618")
for E in [F("0.811"), F("0.813")]:
    a, b = T / E, me * T / (2 * E**2)
    assert 0 < a < 1 and F("0.23") < b < F("0.25")
    assert F("0.93") < a * (2-a) < 1
    assert T * F("0.9") < 2 * E**2 / (me + 2 * E)
print("Line energies and recoil endpoints passed.")
boxes = [
    (("-0.08", "-0.03"), ("-0.52", "-0.48"), "0.25", "0.36"),
    (("-0.53", "-0.45"), ("-0.13", "-0.03"), "-0.39", "-0.20"),
]
for vb, ab, umin, umax in boxes:
    for v in map(F, vb):
        for a in map(F, ab):
            L = 2 + v + a + d0
            assert L > F("1.33")
            assert F(umin) < (v - a + d0) / L < F(umax)
print("All linear-fractional rectangle extrema passed.")
lower = F("0.6")*F("0.25")*(F("0.46")+F("0.93")*F("0.25")) / (2*(1+F("0.36")**2))
upper = -F("0.6")*min(s*(F("0.46")-s) for s in [F("0.20"), F("0.39")]) / (2*(1+F("0.39")**2+F("0.5")*F("0.39")))
assert lower > F("0.045") and upper < -F("0.006")
budget = F("0.015") / (1 - F("0.015"))
assert lower - budget > F("0.029") and upper + budget < F("0.010")
print("Reference and distorted asymmetry gaps passed.")
