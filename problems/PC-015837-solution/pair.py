# SPDX-License-Identifier: Apache-2.0
# Longer times and inversion-paired offsets on the two grids used to
# test the survival-cut mechanism. These cases were selected post hoc.
import sys
import profiles
def extended(_):
    for n in (98,198):
        yield n,.9,(0.,0.),0,262144
        for t in profiles.twists:
            yield n,.9,t,0,32768
if __name__=="__main__":
    profiles.jobs=extended
    profiles.record(290,'extended',sys.argv[1])
