# SPDX-License-Identifier: Apache-2.0
"""Apply the same projective detection protocol to the two finer grids."""
import sys
import waves
if __name__=='__main__':
    K=int(sys.argv[1])
    waves.batch(sys.argv[2],[(n,K/1000,32768,.9,(0.,0.),1,(0.,)*4) for n in [882,1250]])
