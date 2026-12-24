# A counterexample with a fixed thermal generator

It suffices to take $`N=2`. Use adjacent jumps $`\sigma_+=|1\rangle\langle0|` and $`\sigma_-=\sigma_+^\dagger` at rates $`r,d` with $`0<r<d`, tensored with the identity on the auxiliary. This is an allowed fixed thermal bath with equilibrium excited population $`p=r/(r+d)`. Hold the ratio fixed and put $`\epsilon=(r+d)/g`. Work in the resonant interaction frame (the jump dissipators are phase invariant). Write $`ij` for the target and auxiliary labels.

## The cost of the final pulse as a function of its input

Let $`T=\pi/(2g)`. The proposed pulse swaps $`10\leftrightarrow01` and $`11\leftrightarrow02` in time $`T`, with real positive off-diagonal couplings $`\hbar g`. Start with auxiliary zero and excited weight $`u`, diagonal on the qubit. At zero bath strength the final target is ground for both inputs. Hence in the first Duhamel correction only gain terms of jumps contribute. In each loss term one side of the density matrix follows the undisturbed path into the kernel of the final excitation projector. The remainder is $`O(\epsilon^2)` uniformly in the input by the norm-convergent interaction-picture series over this fixed dimensionless time.

At angle $`s=gt` the input $`00` is stationary. A raising jump produces $`10`, with final excited norm squared $`\sin^2 s` after the remaining rotation. The other input evolves to $`\cos s\,|10\rangle-i\sin s\,|01\rangle`. A lowering jump gives only $`00`, while a raising jump gives $`-i\sin s\,|11\rangle`, with final excited norm squared $`\sin^4 s`. Thus


```math
P_{\rm out}(u)=\frac r g\int_0^{\pi/2}[(1-u)\sin^2 s+u\sin^4 s]\,ds+O(\epsilon^2)
=\frac{\pi r}{16g}(4-u)+O(\epsilon^2).
```


The proposed value is obtained at $`u=p`. In particular $`r=\gamma p/(1-2p)` gives the qubit expression of the source.

## Two admissible pulses

First run $`00\leftrightarrow11` alone for time $`T`. It leaves $`10` fixed. Each of the two Hamiltonians has zero partial traces and spectrum contained in $`\{0,\pm\hbar g\}`. At zero noise the target is now excited with certainty. At nonzero noise the joint state changes from this ideal output by $`O(\epsilon)` in trace norm. Apply the allowed deterministic auxiliary channel that discards the auxiliary and prepares zero. Its joint action is $`\rho\mapsto{\rm Tr}_A(\rho)\otimes |0\rangle\langle0|`. Run the proposed final pulse and stop at total time $`2T`.

In fact the final excitation functional of that pulse with fresh auxiliary is identically zero at zero noise on **all** input matrices. Its norm is therefore $`O(\epsilon)`, so the preparation error costs only $`O(\epsilon^2)` even allowing coherences. Substituting $`u=1` gives $`3\pi r/(16g)+O(\epsilon^2)`. The leading improvement is $`\pi r(1-p)/(16g)>0`.

Even the reset can be avoided if six levels are available. Use $`00\leftrightarrow13` in the first interval. In the final interval run the proposed pulse simultaneously in two disjoint triples with auxiliary labels $`(0,1,2)` and $`(3,4,5)`. The ideal inputs to that interval are $`10` and $`13`. All first-interval errors stay within auxiliary labels $`\{0,3\}`, on which the noiseless final evolution again kills the entire excitation functional. The same first-order answer follows.

Temporary heating and a later stopping time are permitted in the question. This refutes the universal optimality claim. It does not determine the global optimum or address a separate optimization restricted to a single pulse or a fixed deadline.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
