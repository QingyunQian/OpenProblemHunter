# SPDX-License-Identifier: Apache-2.0
import verify
for count in (270,1000,3000,10000,100000):
    verify.electrons=float(count)
    print("electrons per position, per square Angstrom (1 Angstrom pixels)",count,count/9,flush=True)
    verify.run()
    verify.choose()
