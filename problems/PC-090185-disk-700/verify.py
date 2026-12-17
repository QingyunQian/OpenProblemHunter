"""Integer-only verification of the 700-point text witness, Python 3.8+."""
from math import isqrt
from pathlib import Path
import re

S = 10**20
U = 10**22


def fixed(token):
    if re.fullmatch(r"-?[01]\.[0-9]{20}", token) is None:
        raise ValueError("expected a signed or unsigned fixed-point decimal")
    return int(token.replace(".", ""))


def decimal(t):
    return f"{t // U}.{t % U:022d}"


def verify(path):
    lines = path.read_text(encoding="ascii").splitlines()
    if len(lines) != 700:
        raise ValueError("wrong count")
    points = []
    radius2 = 0
    lower = 0
    count = 0
    for line in lines:
        x, y = map(fixed, line.split())
        radius2 = max(radius2, x*x + y*y)
        if radius2 > S*S:
            raise ValueError("outside disk")
        for a, b in points:
            d = (x-a)**2 + (y-b)**2
            if d == 0:
                raise ValueError("collision")
            k = isqrt((U*S)**2 // d)
            if not k*k*d <= (U*S)**2 < (k+1)**2*d:
                raise ArithmeticError("invalid enclosure")
            lower += k
            count += 1
        points.append((x, y))
    upper = lower + count
    threshold = 356599638937 * (U // 10**6)
    if count != 244650 or upper >= threshold:
        raise ValueError("not certified")
    print("N =", len(points), "pairs =", count)
    print("max squared radius =", radius2, "/", S*S)
    print(decimal(lower), "<= E <", decimal(upper))
    print("PASS   E < 356599.638937")


if __name__ == "__main__":
    verify(Path(__file__).resolve().parent / "submission" / "n700.txt")
