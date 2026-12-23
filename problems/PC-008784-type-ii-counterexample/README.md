# PC-8784 | A non-heterotic point with a finite leading trajectory

**Counterexample at $N=4$ (gauge group $`SO(4)`$).** In first-mass-squared units, use the trace and Mandelstam conventions of [Chiang, Huang and Weng, (2.9)–(2.11)](https://arxiv.org/pdf/2610.12318). Put

$$
W=\prod_{v=s,t,u}\frac{\Gamma(1-v)}{\Gamma(1+v)},\qquad
F^{ST}(s,t)=-\frac{2\kappa^2}{st} W,\qquad
F^{DT}(s,t)=-\frac{\kappa^2}{s}W.
$$

Thus $g^2=2\kappa^2$ in these units, with $\kappa\ne0$. The parameter $c$ is **zero** with nonzero string slope. The first pole has finite spin and in fact the reduced partial waves at every level $n$ satisfy $J\le2n$. This refutes isolation over the stated range. It does not classify solutions at the other ranks.

The mechanism is a world-sheet supersymmetric gauge current. The numerator from the two picture-changed insertions cancels the shifted denominator of a bosonic current correlator. We derive the amplitude, including its relative coupling, since changing that denominator by inspection would leave a substantial positivity question.

## A parent theory and a closed sector for massless sewing

Use the asymmetric type-II free-fermion model with basis $F,S$ described in [Anastasopoulos, Bianchi, Morales and Pradisi, discussion of (12)](https://www.esi.ac.at/preprints/esi2106.pdf). We use the parent before further projections. It has four-dimensional $\mathcal N=4$ supergravity and 18 vector multiplets with current algebra based on $`\mathfrak{su}(2)^6`$. Retain two triplets. Their Lie algebra is $`\mathfrak{so}(4)`$, with equal couplings. The four-vector trace can be computed on $`(\mathbf2,\mathbf2)`$ using generators $\sigma^a/2$ on either tensor factor. Thus $`\mathrm{tr}(T^aT^b)=\delta^{ab}`$ and the real structure constants are $\epsilon^{abc}$ on each triplet. The diagonal center acts trivially. Only the adjoint scattering sector is needed.

Each unused factor is an exact symmetry under which all retained external particles and the gravity multiplet are singlets. A subamplitude with just one omitted massless vector multiplet state vanishes. Thus every **massless** tree factorization of retained states closes on precisely the required multiplets, including at six points. Equivalently take the invariant sector under the four unused groups. Massive intermediate states compatible with the external states are retained. No assertion about a loop-level truncation is needed.

## Four-point calculation

Use $`s=s_{12},t=s_{23}=s_{14},u=s_{13}`$ and $s+t+u=0$. Write $`D_s=\delta^{a_1a_2}\delta^{a_3a_4}`$ and similarly $`D_t,D_u`$. On the gauge side the free fermions $\chi^a$ have OPE $\delta^{ab}/z$. Their superpartners are

$$
J^a=-\tfrac i2 f^{abc}:\chi^b\chi^c: .
$$

For each triplet the unit-normalized cubic supercurrent is proportional to $\chi^1\chi^2\chi^3$. Wick contraction gives a unit double pole for $J^aJ^b$ and the simple action $`J^a(z)\chi^b(0)\sim i f^{abc}\chi^c(0)/z`$. There are six triplets of central charge $3/2$ each, giving the required internal charge nine.

To apply the four-point [Kawai–Lewellen–Tye relation, §6.4.3](https://www.uu.se/download/18.6bc4da6b190a20a519b1ef5f/1721035965616/String%20Theory%20I%20and%20II.pdf), take the chiral ordering $1234$ at $0,z,1,\infty$. Use pictures $-1$ at 1 and 4, zero at 2 and 3. Suppressing exponentials and ghosts, the two kinds of insertions are $\chi^a$ and $`J^a+(K\cdot\psi)\chi^a`$, with $`K_i\cdot K_j=-s_{ij}`$ in world-sheet conventions. The measure is $`w\,dz=z^{-s}(1-z)^{-t}dz`$. Up to one overall sign fixed by the massless gravity pole, the correlator is

$$
\frac{(1+t)D_t}{(z-1)^2}
+\frac{t}{z-1}\left(-\frac{D_s}{z}+D_u\right)
-\frac{f^{a_1a_2e}f^{a_3a_4e}}{z}
-\frac{f^{a_2a_3e}f^{a_1a_4e}}{z-1}.
$$

For example the four-$`\chi`$ contraction, normalizing the 1–4 pair to one, is $`-D_s/z+D_u+D_t/(z-1)`$. The spacetime-fermion contraction multiplies it by $`t/(z-1)`$ including the fermion interchange. The current pair contributes $`D_t/(z-1)^2`$ and the two simple poles fixed by its Ward identity. Mixed terms have an unpaired spacetime fermion.

Put $`V(s,t)=\Gamma(1-s)\Gamma(1-t)/\Gamma(1-s-t)`$. The integrals against $w\,dz$ on $`(0,1)`$ of $`1/z,1/(z-1),1/(z-1)^2`$ are respectively

$$
-V/s,\qquad V/t,\qquad uV/[t(1+t)].
$$

These are beta integrals continued from convergence. The factor $1+t$ cancels exactly. The resulting ordered block divided by $V$ is

$$
u\sum_v D_v/v
+\frac{f^{a_1a_2e}f^{a_3a_4e}}s
-\frac{f^{a_2a_3e}f^{a_1a_4e}}t .
$$

For $`T_1,T_2,T_3`$ the traces $1234,1342,1423$, expansion of $`-\mathrm{tr}([T^a,T^b][T^c,T^d])`$ gives the two color products as $`-2(T_1-T_2)`$ and $`2(T_1-T_3)`$. Thus this block is

$$
uV(s,t)\left[\sum_v D_v/v+2\left(\frac{T_1}{st}+\frac{T_2}{su}+\frac{T_3}{tu}\right)\right].
$$

The spacetime-supersymmetric side in ordering $1243$ gives $`V(s,u)/(su)`$ after removing the universal superkinematic factor, the ordinary open superstring four-vector block. The sine kernel combines them by

$$
\frac{\sin\pi s}{\pi s}V(s,t)V(s,u)=W.
$$

Fixing the common normalization by the gravity residue gives the displayed pair.

## Checks on the hypotheses

1. **Six points.** Use the same sphere prescription at six points with the same two chiral theories. Degeneration of the punctured sphere inserts the on-shell state projector. The massless part closes as above, so the single-, mixed- and triple-trace channels have their required lower-point products. Supersymmetry comes from the untouched spacetime-supersymmetric side. For external vector-multiplet scalars its polarizations are in the six internal free directions at zero internal momentum. All NS contractions use metrics, including after picture change. There is no spacetime or internal orientation tensor. Thus spacetime reflection and the internal reflection conjugating the scalar labels hold **separately**, also for the pole-subtracted scalar terms using reflection-covariant subtractions. The gauge side carries no scalar polarization. This argument applies before reducing color tensors, since its only color operations are deltas and current commutators. As a further check the pair belongs to the common-exponential family of [Hernandez, PC-4385, #521](https://github.com/OpenRSI-Foundation/physics-commons/issues/521) with $`\hat b_{0,0}=0`$ and the ordinary odd-zeta coefficients. The sphere construction supplies existence of higher-point data.
2. **Positive partial waves.** The two chiral systems have critical matter central charge 15 and positive transverse Hilbert spaces. In light-cone quantization the spacetime longitudinal pair and its fermions drop out, leaving the two transverse directions and unitary internal free fields on each side. Level matching and the fermion projections restrict these positive spaces. At a massive pole insert an orthonormal transverse basis in the sphere sewing. In the elastic helicity-difference-zero channel the kinematic factor is $s^2$ up to external phases. After dividing by it each spin coefficient is a positive multiple of a Gram matrix of the two-particle couplings, with the absorptive sign convention of §5.1 of the question's paper. Restriction to retained colors and orthogonal projection onto any $`SO(4)`$ component preserve positivity, including components that split at small rank.
3. **Dispersion.** The only massive poles are at positive integer levels in the three channels. At fixed small negative $t$, reflection and the gamma-ratio asymptotic give $`W=O(|s|^{2t})`$ on large contours away from poles. Indeed the $s,u$ factors combine to $`\sin(\pi(s+t))/\sin(\pi s)`$ times $`\Gamma(1+s+t)\Gamma(s+t)/[\Gamma(1+s)\Gamma(s)]`$ in the right half-plane, with crossing for the other half. Thus the fixed-$`t`$ contours close, including the once-subtracted forward prescription for the $`D_t`$ sector. There is no extra contact polynomial.
4. **Spin.** At $s=n$ the gamma recurrence gives

$$
\operatorname{Res}_{s=n}W=\frac{t(t+n)}{n!(n-1)!}\prod_{j=1}^{n-1}(t+j)^2 .
$$

The endpoint factors remove every angular denominator. The degree of every reduced residue is at most $2n$, unchanged by color projection or the elastic helicity factor. This proves the stronger trajectory choice with cutoff one.
5. **Inequivalence.** The $`D_s`$ contact coefficient at degree zero is zero. It would be $\kappa^2\alpha'$ for the heterotic pair at nonzero slope. This can be observed with the same generator on legs 1,2 and another on 3,4 from a commuting different triplet. The single traces then coincide and cancel, leaving just $`D_s`$. No trace degeneracy or rescaling of the gauge coupling conceals the difference. Zero slope would remove the massive tower itself.

The known type-II vacuum and the common-exponential identities are inputs. The counterexample uses their intersection at a nonabelian rank in the permitted interval and the explicit four-gluon evaluation above.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
