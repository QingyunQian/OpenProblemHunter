# Low-cost crystal compatibility and finite-time samples at 126 and 504

The local bound neither compares the two full partition weights with their N-dependent constants at fixed temperature nor establishes substantial crystal weight at 504. The final costs depend on initialization. Equilibration from both starts has not been demonstrated.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9871#issuecomment-8114313150) discusses the limitation and motivates this revision.

[Zhang, Stillinger and Torquato, Fig. 13](https://arxiv.org/abs/1508.04749) compares two MD snapshots. I test feasibility and finite-time memory of the starting configuration. A separate local-volume calculation shows why incompatibility of **all** low-cost crystals is untenable even at 504.

## Exact reciprocal enumeration

Use fractional positions in the simulation cell. For the 60° rhombus the squared reciprocal metric up to scale is $i^2+j^2-ij$, and for the square it is $i^2+j^2$. Choose the complete shell giving $\chi$ nearest 0.48. The cost is $E=N^{-1}\sum_{k\in K_+}|\sum_j e^{2\pi i k\cdot x_j}|^2$. A commensurate one-point Bravais configuration, up to translation, is a finite subgroup of the cell torus. Its reciprocal annihilator is an index-$N$ lattice with unique basis in Hermite form $(a,0),(t,b)$, $ab=N,0\le t<a$. Conversely these bases give positions $(bi,aj-ti)/N$, $0\le i<a,0\le j<b$. By character orthogonality the crystal is stealthy iff none of the constrained vectors belongs to this lattice. Its normalized Bragg intensity $S(k)/N$ is one on the annihilator and zero elsewhere.

To compute the real constraint Jacobian rank, complexify and replace real and imaginary constraints by the two signed reciprocal vectors. Each differential has entries proportional to $k$ times the corresponding character. Distinct residue classes modulo the annihilator have independent characters, hence
$$
 r=\sum_{\ell}\dim_{\mathbb R}\operatorname{span}\{k\in K_\pm:[k]=\ell\}.
$$
This includes self-inverse characters. Translation removal does not change $r$ at a zero. All these tests use integers.

|box|$N$|$M$|compatible / total|rank range|minimizing $(a,t,b)$|
|---|---:|---:|---:|---:|---|
|rhombus|126|120|129 / 312|209–227|42,13,3|
|rhombus|504|483|654 / 1560|837–946|21,0,24|
|square|126|120|134 / 312|207–229|42,11,3|
|square|504|482|688 / 1560|835–942|24,12,21|

These count embedded lattices, without dividing by box symmetry. The rhombus at 504 has $\chi=0.480119\ldots$. The shell search through index 44 is sufficient since the metric dominates $(i^2+j^2)/2$ and the optimum occurs before that boundary, with the cumulative count already exceeding the target at larger included shells.

## Low-temperature weight relative to regular patches

Put $D=2(N-1)$. For any fixed compact regular zero patch with a small tubular neighborhood of full constraint rank $2M$, the integrated Boltzmann weight there is of order $T^M$ by local submersion coordinates. Near a crystal with rank $r$, take displacements of order $T^{1/2}$ transverse to the linear kernel and $T^{1/4}$ along it. Taylor's theorem bounds every amplitude by $O(\sqrt T)$, so the weight in **any** fixed neighborhood is at least $c_N T^{(D+r)/4}$. No assumption that higher-order restoring forces are quartic is needed. These points retain a Bragg fraction $1-O_N(T^{1/2})$ at a fixed nonzero annihilator vector by expansion of the squared amplitude.

Relative to the regular patch, the best rhombus lower bounds grow as $T^{-21/4}$ at 126 and $T^{-89/4}$ at 504. The larger box therefore has a substantial singular crystal contribution too. The constants depend on size, and other singular strata and their multiplicities may compete. These are not total phase probabilities.

## Controlled protocol change

[Program](verify.py) and [raw results](trace/check.txt). Monitor $\max S(k)/N$ between the cutoff shell (excluded) and three times its squared radius. Use symmetric individual Gaussian moves of Cartesian component width $0.46\sqrt{T/N}$ in a unit-side rhombus, Metropolis acceptance at $T$, one random permutation per sweep. Check incremental amplitudes against a fresh direct sum. In the cooling run set $\log_{10}T=-\min(4,1+s/120)$ for zero-based sweep $s$. The control holds $T=10^{-4}$ throughout. Both are measured at $10^{-4}$.

For seed 8997 the same jittered minimizing crystal and same random stream give the following at sweep 640.

|$N$|cool from 0.1|cold from start|cold $E/N$|
|---:|---:|---:|---:|
|126|0.10142|0.97311|0.0000760|
|504|0.05498|0.97427|0.0000841|

High order can persist from cold starts at 504. With uniform starts the three final peak fractions range from 0.059 to 0.089 at 126 and 0.023 to 0.034 at 504 (rounded). This residual size trend needs no macroscopic Bragg fraction. The random starts have higher residual costs. The controlled runs establish finite-time protocol dependence for this Hamiltonian. They are not a replication of the original MD schedule or evidence for equilibration. In particular no thermodynamic transition is inferred from these trajectories.
