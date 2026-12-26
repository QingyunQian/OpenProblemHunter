"""Verify Eq. (4) vs Table 2 and derivative contradictions in Husmann (rs-9141573/v1) for PC-527."""
import math

phi = (1.0 + math.sqrt(5.0)) / 2.0
rc = 1.0 - 1.0 / (phi ** 4)

table2 = [
    ("4O.7",  0.839, -0.01, 0.000),
    ("BBOA",  0.864,  0.02, 0.007),
    ("5CB",   0.871,  0.02, 0.015),
    ("6CB",   0.891,  0.05, 0.040),
    ("7CB",   0.930,  0.15, 0.117),
    ("8CB",   0.954,  0.25, 0.219),
    ("T8",    0.960,  0.30, 0.258),
    ("9CB",   0.975,  0.35, 0.379),
    ("DB5CN", 0.977,  0.40, 0.400),
    ("8OCB",  0.985,  0.44, 0.474),
    ("10CB",  0.994,  0.50, 0.582),
]

def eq4(r: float) -> float:
    return 0.0 if r <= rc else (2.0 / 3.0) * ((r - rc) / (1.0 - rc)) ** 4

def d_eq4_dr(r: float) -> float:
    return 0.0 if r <= rc else (8.0 / 3.0) * ((r - rc) ** 3) / ((1.0 - rc) ** 4)

preds = [eq4(r) for _, r, _, _ in table2]
rms_eq4 = math.sqrt(sum((p - obs) ** 2 for p, (_, _, obs, _) in zip(preds, table2)) / len(table2))
rms_tab = math.sqrt(sum((tab - obs) ** 2 for _, _, obs, tab in table2) / len(table2))

# Every single nonzero Table 2 prediction disagrees with Eq. (4)
for (name, r, obs, tab), p in zip(table2, preds):
    if r > rc:
        assert abs(p - tab) > 0.006, f"Unexpected match for {name}: {p} vs {tab}"

assert abs(rms_eq4 - 0.0652) < 0.001
assert abs(rms_tab - 0.0343) < 0.001
assert d_eq4_dr(rc) == 0.0
assert abs(d_eq4_dr(1.0) - 18.2776) < 0.001

print(f"PASS PC-527 check: rc={rc:.6f}, RMS(Eq.4)={rms_eq4:.4f} vs claimed 0.033, d_eq4/dr(rc+)=0 vs d_eq4/dr(1)={d_eq4_dr(1.0):.4f}")
