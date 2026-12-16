"""Build the PC-90115 improvement using the pinned submission for tier two."""
import argparse
from hashlib import sha256
import json
from pathlib import Path


class Expr:
    def __init__(self, nodes, op, *inputs, name=None):
        self.nodes = nodes
        self.index = len(nodes)
        nodes.append(dict(op=op, name=name) if name else
                     dict(op=op, args=[x.index for x in inputs]))

    def __mul__(self, other):
        return Expr(self.nodes, "mul", self, other)

    def __add__(self, other):
        return Expr(self.nodes, "add", self, other)

    def __sub__(self, other):
        return Expr(self.nodes, "sub", self, other)

    def __truediv__(self, other):
        return Expr(self.nodes, "div", self, other)


def fourth(x):
    y = x*x
    return y*y


def alternating():
    nodes = []
    pairs = [10*i+j for i in range(1, 7) for j in range(i+1, 7)]
    a, b = [{k: Expr(nodes, "input", name=f"{kind}_{k//10}_{k%10}")
             for k in pairs} for kind in ("ang", "sq")]

    # Cross products already required by the three denominators.
    p, q = a[12]*b[45], a[45]*b[12]
    r, t = a[23]*b[56], a[56]*b[23]
    u = (a[12]-a[45])*(b[12]-b[45]) + (p+q)
    v = (a[23]-a[56])*(b[23]-b[56]) + (r+t)
    z = a[13]*b[13] + a[46]*b[46]
    w = u-v
    d14, d36 = a[14]*b[14], a[36]*b[36]
    # Twice the unsigned bracket sums, i.e. -2 times each Mandelstam.
    s123 = (u+v)+z
    s345 = (w-z)-(d36+d36)
    minus_s561 = (w+z)+(d14+d14)

    x = a[12]*b[24] + a[13]*b[34]
    y = a[13]*b[16] + a[23]*b[26]
    k = a[15]*b[12] + a[56]*b[26]
    n1 = fourth(a[13]*b[46])
    n2 = fourth(a[35]*b[26])
    n3 = fourth(a[15]*b[24])
    t1 = n1 / (((p*r)*x)*s123)
    t2 = n2 / (((a[34]*b[16])*q*k)*s345)
    t3 = n3 / (((a[16]*b[34])*t*(k*x))*minus_s561)
    half = (t1+t2)/y - t3
    answer = half+half
    return {"nodes": nodes, "outputs": [answer.index]}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("challenger", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raw = args.challenger.read_bytes()
    if sha256(raw).hexdigest() != "e68e6c268d83ca3954ed7d1ca0fa6c1e29fdaac861ee3c1d8787b695850e2ee5":
        raise ValueError("use challenger_submission.json at d9de6e4")
    obj = json.loads(raw)
    obj["submissions"]["tier1_nmhv_135"] = alternating()
    args.output.write_text(json.dumps(obj, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
