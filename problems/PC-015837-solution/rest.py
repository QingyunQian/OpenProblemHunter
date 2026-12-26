# SPDX-License-Identifier: Apache-2.0
# Auxiliary momentum data on the other grid sizes, preserving t=1,...,32768.
import sys
import profiles
import waves
def rest(_):
    for n in waves.sizes:
        if n not in profiles.control:yield n,.9,(0.,0.),0,32768
if __name__=='__main__':
    profiles.jobs=rest
    profiles.record(int(sys.argv[1]),'rest',sys.argv[2])
