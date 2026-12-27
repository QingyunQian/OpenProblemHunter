# Independent checks and limitations

Run `python3 verify.py`. The remote standard-library test checks the scale inequality, the separation of the cube, face and edge pieces, and the single-qubit T obstruction. It does not simulate the memory. The growing-size proof is analytic.

This limits one gate route. It leaves open longer switches, operations with large thermal disturbance, other architectures and dynamics lacking a short local dilation. The proxy is a proof device, with no active recovery during the gate.
