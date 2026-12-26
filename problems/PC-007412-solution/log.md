# PC-7412 · Method and checks

The equilibrium overlap is monotone, so it can be inverted without fitting a structural observable. Compute the mixed time derivative of the resulting clock increments. Two swaps on disjoint edges cancel from that derivative. Testing the remaining terms led to two different checks.

* At fixed size I used the distinct edge sets of the energy levels and compared coefficients in an exponential polynomial. This test does not give a uniform thermodynamic discrepancy.
* At large size I used Gaussian tilting and a subexponential partition-function second moment to get the law of every finite neighborhood. I enumerated the bonds changed by two swaps. A direct exponential times a normal tail produced overflow in the first quadrature trial. The saved version evaluates the tail in log space and checks finiteness. I independently generated complete trajectories on two tori, with 600 trajectories per temperature and size, and resampled whole curves.

Commands for the trajectory tables (Linux, GCC 13.3, C++17) and checks are

```sh
g++ -O3 -std=c++17 randium.cpp -o randium
./randium 12 0 600 > C12.txt
./randium 24 0 600 > C24.txt
OPENBLAS_NUM_THREADS=1 python3 -IB check.py
```

The first three integers in a row give side, initial inverse temperature times 100 and trial. The remainder are integer counts, ordered as described in the proof. The C++ library's Gaussian and Poisson generators may differ across platforms. The saved counts reproduce the analysis without depending on that choice. The hypotheses and numerical outcomes appear in the [proof](proof.md).

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/26dc5bb839fed06143ad3f3d34900aaf1905bc3a/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
