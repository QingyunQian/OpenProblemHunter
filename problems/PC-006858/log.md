# Work log for PC-6858

27 December 2026, UTC+8. Times are approximate.

I considered the degeneracy left by a mixed input and separated the clock and input checks from a logical tomography test. Localizing the last controlled xor makes even the logical Pauli tests local. I then bounded illegal strings with a directed repair potential and controlled the clock disturbance from initialization by the integrated loss of wrong input bits. The example tests stationarity independently by dense matrices.

See the [research record](trace/README.md) and [checks](trace/check.txt).
