# Verification notes

* At $T=1$ the cut gives $u=N-s$. At $T\ge L$ the bound for any fixed $q$ and even one logical qudit is surface order.
* A permutation on a line costs at most $L$ neighbor layers. In dimension two the recurrence gives $3L$, and in three $7L$.
* An idle tick still exposes parked wires. Counting every tick in each half-route is required. No factor depending on the number of stabilizer checks is omitted.
* The idle lower bound has a single terminal decoder and consumes distance proportional to $sT$. It makes no claim of periodic refresh.
* The quantum input is retained in the upper bound by testing against a reference. Measuring the data and computing a classical output instead would evade that test.
