# Work log for PC-90978

27 December 2026, UTC+8. Times are approximate.

I isolated the fifth-first probe and rewrote the odd shutter factor by a translation derivative. Numerical integration of the camera polynomial suggested a fixed sign, insufficient for a complex spectrum. I then tested radial monotonicity after factoring out the cubic zero and obtained six exact degree-seven certificates. A prefix estimate handles the entire complex spectral sector.

See the [research record](trace/README.md) and [checks](trace/check.txt).
