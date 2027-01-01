"""Propagate the four linear priors using the problem's low-concentration fit."""
from decimal import Decimal as D

rows = [
    ("NGC z3", "2.288", "0.150"),
    ("SGC z3", "2.449", "0.145"),
    ("NGC z1", "2.172", "0.130"),
    ("SGC z1", "2.209", "0.140"),
]
for name, mean, error in rows:
    center = D("1.37") - D("0.55") * D(mean)
    width = D("0.55") * D(error)
    print(f"{name}: center={center:.5f}, sigma={width:.5f}, includes_zero={abs(center) <= width}")
