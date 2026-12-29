# PC-5993 · The CRC onset tangent and the residual virial response

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005993/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

At the three published LJ crossover points, direct equilibrium-targeted molecular dynamics gives virial regression slopes of about 5.15, 4.84 and 4.53. The solution gives the additional microscopic response needed to convert that thermodynamic tangent to a CRC onset tangent.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy to analyze [nine production series](samples.txt.gz) and [three extended controls](extra.txt.gz). The two optional file arguments replace the primary and control archives, in order. Their SHA-256 digests are printed in [the output](check.txt). The compressed text rows are density, temperature, seed, time-step refinement, nominal step scaled by duration, U, W, repulsive and attractive energy terms, shift, kinetic temperature divided by target, center-of-mass-subtracted MSD and AA, AB, BB counts within 1.30 pair diameters. Total energies and unordered pair counts are used.

To regenerate all twelve series from [the single-thread source](sample.cpp), run in a fresh output directory with the source and verifier. Arguments are density, temperature, integer seed, step refinement and optional duration multiplier (default 1). The multiplier changes the preparation time after melting, the production duration and sample spacing together. The same 4000 sample indices are reported in all cases.

```sh
set -eu
export LC_ALL=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -msse4.1 -std=c++17 sample.cpp -o sample
for state in '1.2 .68' '1.4 1.43' '1.6 2.68'
do
    set -- $state
    ./sample "$1" "$2" 6051 1 > "s-$1-6051"
    ./sample "$1" "$2" 6052 1 > "s-$1-6052"
    ./sample "$1" "$2" 6053 2 > "s-$1-6053"
    ./sample "$1" "$2" 6054 1 4 > "s-$1-6054"
done
cat s-*-605[123] | gzip -n > short.gz
cat s-*-6054 | gzip -n > long.gz
python3 -B verify.py short.gz long.gz
```

Allow approximately nine CPU minutes for all trajectories, depending on the processor. Floating-point trajectories, normal random sequences and compression can differ across platforms. Compare the statistical summaries.

## Sources and scope

- [Singh, Vaibhav et al., Glassy dynamics, crossover temperature and density scaling in fragile glass-formers](https://arxiv.org/pdf/2609.05159), discussion of the KALJ discrepancy. The power-law model studied there differs from KALJ.
- [Singh and Singh, How attractive and repulsive interactions affect structure ordering and dynamics of glass-forming liquids?](https://arxiv.org/pdf/2102.11647), equations 4–7, Table I (LJ columns) and Fig. 9 for the CRC convention, crossover temperatures, K values and power fit.
- [Gnan et al., Pressure-energy correlations in liquids IV](https://arxiv.org/pdf/0905.3497), isomorphs, excess entropy and virial fluctuations.
- [Parmar et al., Stable glassy configurations of the Kob-Andersen model using swap Monte Carlo](https://arxiv.org/pdf/2006.10377), section II for the standard binary model.

Text and data CC BY 4.0. Code Apache-2.0.
