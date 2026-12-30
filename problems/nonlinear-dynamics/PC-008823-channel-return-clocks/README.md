# PC-8823 · Separating slow action return from transverse trapping

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008823/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

**Partial result.** Projection and gap counts distinguish the practical obstruction to a specified finite-time return. At coupling 0.01 the 579 expanding survivors at 25,000 steps in the localized experiment all had transverse access and an axial gap of at least half the horizon. Geometric entrance flux to the transverse target per unit axial action is constant. This does not determine transport across an intrinsic barrier or the escape tail of a near-regular neighborhood.

## Reproduction

Use `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py` with NumPy, a C++17 g++ compiler and approximately one CPU minute. The verifier builds [the map](map.cpp) in a temporary directory and runs all eight ensembles. The bundled [output](check.txt) comes from the same eight commands with the reduction run separately. For an audit with retained raw records run in a clean folder containing the two scripts

```sh
set -eu
export LC_ALL=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -std=c++17 -ffp-contract=off map.cpp -o map
for e in .00 .01 .02 .04
do
    for w in .20 1.0
    do
        ./map "$e" "$w" -.25 3000000 3525 > "b$e-$w"
    done
done
python3 -B verify.py .
```

The five arguments are coupling, target width in the second action, its center, the number of initial conditions and the seed. Each record identifies a surviving initial condition and horizon followed by first X and Y visits (zero if absent), X and Y visit counts, maximum absolute action displacement from its start, action span, finite-time logarithmic stretch rate, central-block count, longest central run in blocks, initial second and first actions, longest absence from Y in iterates, central blocks fully outside Y, all blocks fully outside Y and half-frequency blocks. The verifier reports the SHA-256 of each record file. Small floating-point variations can change chaotic histories. Use the aggregate counts for cross-platform comparisons.

## Sources and scope

- [Firmbach, Lange, Ketzmerick and Bäcker, 3D billiards](https://arxiv.org/abs/1805.06823), long traps near regular structures, extended channels and partial barriers.
- [Firmbach, Bäcker and Ketzmerick, Partial barriers to chaotic transport in 4D symplectic maps](https://arxiv.org/abs/2210.09863) and [full text](https://arxiv.org/pdf/2210.09863), Eqs. 11–12 for the map and Sections IV–V on the two main resonances and global versus local flux.

Text and data CC BY 4.0. Code Apache-2.0.
