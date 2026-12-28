# SPDX-License-Identifier: Apache-2.0
"""Matched B, Delta comparison at fixed strip and torus cutoffs."""
import sine, flat
import numpy as np


def yields(a):
    k = np.r_[16:21, 28:33]
    return (.5*(abs(a[:10])**2 + abs(a[10:])**2)*(k/6)**2).reshape(2, 5).sum(-1)


if __name__ == "__main__":
    for field in (.55, .1):
        for gap in (0., .25):
            sine.gap = gap
            values = []
            for pol in (1, 2):
                strip, _ = sine.run(44, 48, 144, 20, pol, 0, 1, hz=field)
                torus = flat.flat(48, 20, 48, 22, 144, pol, 0, 1, hz=field, gap=gap)
                values.append((yields(strip[:, 0]), yields(torus)))
            plus, minus = np.array(values)
            diff = plus-minus
            print("B Delta", field, gap, "h Y+ Y- ratio Dstrip Dtorus Dwall", flush=True)
            for j, h in enumerate([3, 5]):
                print(h, *(f"{x:.10g}" for x in [plus[0,j], minus[0,j], plus[0,j]/minus[0,j],
                                                   *diff[:,j], diff[0,j]-diff[1,j]]), flush=True)
