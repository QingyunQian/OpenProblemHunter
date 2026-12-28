# SPDX-License-Identifier: Apache-2.0
"""Second strong-focusing working point with matched injection."""
import lattice
lattice.focal=23.1
print('beta alpha tune',lattice.twiss(1),lattice.twiss(-1))
for error in [0.,.01]:
    for size in [.01,.05,.25,1.]:
        print(size,error,*lattice.sample(size,1.e-4,error,4096),flush=True)
