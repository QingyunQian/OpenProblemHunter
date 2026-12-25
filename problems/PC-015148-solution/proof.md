# Moving a graphene Landau level without splitting it

## Prediction and observable

Take the chiral photon in the spatially uniform electric dipole approximation, and use clean monolayer Dirac electrons with the usual spin-independent current. Keep the static field in **both** Hamiltonians. My answer for this model is a change in spacings, a helicity-odd chemical potential shift of the half-filled shell, and **zero induced splitting inside that shell**. This last statement includes virtual-photon-mediated electron interactions. There is also a large difference between a tunnelling energy and a bright optical line. I give the shifts for both conventions below. The comparison is between zero and nonzero coupling to the selected excess mode. A reference cavity with additional modes of its own requires subtracting their shifts.

The distinction matters in the regime posed by Tay et al. [1]. Their estimate for a gap with the orbital static field neglected cannot simply be added to a graphene Landau spectrum. Spin and valley symmetry breaking in quantum Hall ferromagnets [2], transport degeneracy [3], and the chiral polaritons of parabolic electrons [4] are separate effects.

## Hamiltonian and selection rule

Let $`B>0`$, electron charge $`-e`$, photon energy $`w=\hbar\omega>0`$, $`l=\sqrt{\hbar/eB}`$ and $`E=\sqrt 2\hbar v_F/l`$. Write $`\pi=p+eA_B`$ and $`b=l(\pi_x-i\pi_y)/(\sqrt 2\hbar)`$. The two valleys have Dirac operators $`v_F(\xi\sigma_x\pi_x+\sigma_y\pi_y)`$, $`\xi=\pm1`$. The current comes from the same replacement $`\pi\to\pi+eA_{\rm cav}`$. Conjugating the minus valley by $`\sigma_y`$ identifies **both** its Hamiltonian and its two current vertices with the plus valley. This also transforms its zero orbital. In the common basis,


```math
h=E\begin{pmatrix}0&b\\ b^\dagger&0\end{pmatrix},\qquad
|0\rangle_D=\binom{0}{|0\rangle},\qquad
|n\rangle_D=\frac1{\sqrt2}\binom{|r-1\rangle}{\operatorname{sgn}(n)|r\rangle}
\quad(n\ne0).
```


Here $`r=|n|`$ in the spinor and the kets inside a column are oscillator states. The electronic energies are $`\epsilon_n=\operatorname{sgn}(n)\sqrt{|n|}\,E`$. Let $`M=4N_\phi`$ count guiding centres including spin and valley in a finite area with $`N_\phi`$ flux quanta, and take a common symmetric cutoff $`|n|\le R`$, $`R\ge2`$. Use


```math
H=\sum_{nj}\epsilon_n c^\dagger_{nj}c_{nj}+w a^\dagger a+
g(a^\dagger T_s+aT_s^\dagger),\qquad
T_s=\sum_{rmj} t^s_{rm}c^\dagger_{rj}c_{mj}.
```


The helicity convention is defined by **emission**. For $`s=+`$ its matrix is $`\sqrt2\,\sigma_+`$ with $`\sigma_+=(\sigma_x+i\sigma_y)/2`$, and $`T_-=T_+^\dagger`$. Thus $`t^+_{rm}`$ is zero unless $`|r|=|m|+1`$, in which case it is $`1`$ for $`m=0`$ and $`\operatorname{sgn}(m)/\sqrt2`$ otherwise. This fixes $`g`$ as the magnitude of a **single** allowed zero-to-first emission matrix element in energy units. Equivalently $`g=e v_F A_{\rm vac}`$ for a coefficient $`A_{\rm vac}(\hat x+i\hat y)/\sqrt2`$ of $`a^\dagger`$ at positive helicity. A collective coupling is different. No rotating-wave approximation is made.

First, for one test electron with all other orbitals empty the vacuum shift of any isolated electronic shell is


```math
\Delta_n^{\rm empty}(s)=g^2\sum_r\frac{|t^s_{rn}|^2}{\epsilon_n-\epsilon_r-w}+O(g^4).
```


This follows by inserting one photon in the intermediate state. In particular the zero shift is $`g^2[(E-w)^{-1}-(E+w)^{-1}]`$ at $`+`$ and vanishes at $`-`$ to this order. **Do not use these two answers at neutrality.** Occupied final states block emission, and changing occupations also blocks processes *out of the sea*.

## Exact degeneracy and second-order chemical potential

Fill all negative levels and put $`K`$ electrons in zero, $`K=M/2`$ at neutrality. Denote the zero-photon unperturbed ground space at that charge by $`\mathcal G_K`$. All copies $`j`$ enter each vertex through an identity matrix. Even with the common photon, the same $`U(M)`$ can act on the copies at every $`n`$. On $`\mathcal G_K`$ it acts as a determinant power from the sea times $`\bigwedge^K\mathbb C^M`$. A commuting operator on this space is scalar. Indeed independent phase rotations distinguish every occupation subset, and permutations connect any two subsets. The exact resolvent compressed to this space is therefore scalar too. The isolated spectral cluster continued from it at small $`g`$ has the same representation (the nearby spectral projection gives an intertwining isomorphism), so it cannot split at **any** order. At fixed finite cutoff and area this continuation is well defined since $`\mathcal G_K`$ has gap $`\min(w,E)`$ and the finite electronic vertex times $`a`$ or $`a^\dagger`$ has relative bound zero with respect to photon number. This symmetry argument also applies as long as the branch stays isolated. It does not constrain energies at distinct total charges to have zero curvature.

For any occupation determinant $`F`$ in the sea plus zero space, summing one-photon intermediate states gives the second-order energy change


```math
-g^2\sum_{rmj}\frac{|t^s_{rm}|^2 f_{mj}(1-f_{rj})}{w+\epsilon_r-\epsilon_m}.
```


All high interband terms are independent of $`K`$. The only $`K`$-dependent transition at $`+`$ is $`0\to +1`$ and at $`-`$ is $`-1\to0`$. Their counts are $`K`$ and $`M-K`$. Hence with $`C_s`$ independent of $`K`$,


```math
\Delta\mathcal E_K=C_s-\frac{g^2}{w+E}
\begin{cases}K & s=+,\\ M-K & s=-.\end{cases}
\quad\text{through order }g^2.
```


Thus the cavity change of either adjacent zero-shell chemical potential, in the same external energy reference, is $`-s\,g^2/(E+w)+O(g^4)`$ with $`s=\pm1`$. The induced **charge** gap (second difference) vanishes to order $`g^2`$ as well. [The fourth-order calculation](charge.md) gives its first generically nonzero term. The expansion has even powers by photon parity. For several independent excess circular modes these quadratic shifts add, so a matched pair cancels this chemical potential effect.

## Neutral spacings with the full Fermi sea

Consider the electronic excitation energy $`E`$ at fixed charge and zero photons. Its entire space consists of

* A, one $`+1`$ electron with $`K-1`$ zero electrons,
* B, one $`-1`$ hole with $`K+1`$ zero electrons.

The electronic ground energy has been subtracted. Assume the shell is isolated at $`g=0`$, in particular $`E/w`$ is not a positive integer. Define


```math
X=\sum_j c^\dagger_{1j}c_{0j},\qquad Y=\sum_j c^\dagger_{0j}c_{-1,j}.
```


The bright subspaces are $`X\mathcal G_K`$ and $`Y\mathcal G_K`$, reached with spatially uniform probes of the two polarizations. The orthogonal complements are dark in this sense. Set $`d=(\sqrt2-1)E`$ and $`u=(\sqrt2+1)E`$. For emission helicity $`+`$ the shifts of the **transition energies** divided by $`g^2`$ are as follows, up to $`O(g^2)`$ in the coefficients.

| Branch | Dark coefficient | Bright coefficient |
|---|---|---|
| A | $`a_0=2/(w+E)-1/[2(w+d)]`$ | $`a_0-K/(w+E)`$ |
| B | $`b_0=-1/(w+E)+1/[2(w+u)]`$ | $`b_0+(M-K)/(E-w)`$ |

Only use a coefficient when that subspace is present. For $`-`$ exchange A with B and $`K`$ with $`M-K`$. Equivalently, electron-hole conjugation $`c_{nj}\to c^\dagger_{-n,j}`$ exchanges the two excitations and maps $`T_+`$ to $`T_-`$ up to signs removable by level phases. At neutrality changing helicity thus interchanges the two line shifts.

### Derivation

At $`+`$ emission the two low vertices are $`X`$ and $`Y^\dagger`$. Project $`T_+^\dagger(E-w-H_{\rm el})^{-1}T_+`$ onto A and B, taking the unperturbed sea energy as zero, and subtract the ground shift divided by $`g^2`$. Different final occupation numbers of the Landau shells give orthogonal intermediate sectors. There is no A–B off-diagonal element. Equivalently the two-hop process conserves the sum of absolute Landau indices, whose changes from the ground are $`+1`$ and $`-1`$ in A and B respectively.

* On A, $`Y^\dagger`$ cannot act. The contribution of $`X`$ after ground subtraction is $`(K-X^\dagger X)/(w+E)`$. Since $`[X^\dagger,X]=N_0-N_1=K-2`$ on A, this is $`(2-XX^\dagger)/(w+E)`$. Also the $`+1`$ electron can go up to $`+2`$, yielding $`-1/[2(w+d)]`$. All negative-to-positive high transitions cancel with the sea.
* On B, $`X^\dagger X=K+1`$ and the subtracted term is $`-1/(w+E)`$. The hole can be filled by $`Y^\dagger`$, producing the one-photon ground sector and $`YY^\dagger/(E-w)`$. The missing $`-1`$ electron removes a sea transition $`-1\to+2`$, giving $`+1/[2(w+u)]`$. The more distant sea terms again cancel.

On $`\mathcal G_K`$, $`X^\dagger X=K`$ and $`Y^\dagger Y=M-K`$. Consequently $`XX^\dagger`$ on A and $`YY^\dagger`$ on B are the corresponding constants times the bright projectors. This proves the table including the contributions not enhanced by the number of electrons. No sea cutoff remains in these differences once $`R\ge2`$.

### Charged levels and extension

For **addition** to $`+1`$ versus addition to zero from charge $`K`$, use the A row at $`K+1`$. For **hole creation** in $`-1`$ versus hole creation in zero, use B at $`K-1`$. This follows because the two final states being compared are in those fixed-charge sectors. A local creation operator can overlap both the dark and bright branches. To obtain signed electron energies add the first spacing to the zero addition energy, or subtract the second spacing from the zero removal energy. For other levels a finite prescription including accidental degeneracies is to form the determinants $`F`$ in the desired final charge sector of equal bare energy $`\mathcal E`$ and diagonalize


```math
g^2\sum_Z\frac{\langle F'|T_s^\dagger|Z\rangle\langle Z|T_s|F\rangle}
{\mathcal E-w-\mathcal E_Z}.
```


Here $`Z`$ runs over single allowed fermion hops from the determinants, with Pauli blocking and fermion signs. Subtract the appropriate initial shift, and select branches by their overlaps with the prepared transition. This is the degenerate perturbation formula for any isolated zero-photon shell. At photon resonance include the resonant photon states in the degenerate block instead. For instance the B bright one-photon matrix element at $`+`$ is $`g\sqrt{M-K}`$, producing a leading resonant avoided crossing of $`2g\sqrt{M-K}`$ if this is the only resonance.

## Magnitudes and scope

At $`0.2`$ T with $`v_F=10^6`$ m/s and the approximately $`0.42`$ THz design frequency of [1], $`l=57.37`$ nm, $`E=16.226`$ meV and $`w=1.737`$ meV. As an explicit **input example**, take $`M=20000`$ (area $`103.39`$ square micrometres), $`K=10000`$, $`g=0.001`$ meV, hence collective coupling $`0.1`$ meV. There is no assumed fit to a particular mode volume. For $`+`$, in meV,

* the common chemical potential moves by $`-5.57\times10^{-8}`$,
* the two bright lines move by $`-5.5665\times10^{-4}`$ and $`+6.9013\times10^{-4}`$,
* the two dark coefficients times $`g^2`$ give $`+5.22\times10^{-8}`$ and $`-4.34\times10^{-8}`$.

These are leading shifts. At fixed area rescale by the square of the single-transition coupling in units of $`0.001`$ meV within perturbation theory. A helicity reversal at fixed static field tests the line interchange. Neither the line difference nor a movement of the charge-neutrality voltage demonstrates spin or valley splitting.

The induced zero-shell splitting is zero even compared to the bare spin scale $`2\mu_B B\simeq0.0232`$ meV. A uniform Zeeman term commutes with the orbital Hamiltonian and its vertices, so the bare spin separation simply adds for corresponding spin flips. The disorder scale quoted in [1] is about $`1`$ meV. The Coulomb scale $`e^2/(4\pi\epsilon_0\epsilon_r l)\simeq25.1/\epsilon_r`$ meV (about $`6.3`$ meV for $`\epsilon_r=4`$) is an interaction benchmark, not a universal measured $`\nu=0`$ gap. Actual ordered phases and their splittings depend on screening and anisotropies [2]. In this example even the larger collective shifts fall below the quoted broadening.

The prediction is for an off-resonant, weakly coupled **excess** mode with all relevant collective matrix elements small compared with their detunings. The linear Dirac vertex has no bare quadratic term. A state-independent quadratic photon counterterm at order $`g^2`$ cancels between the zero-photon states compared here. A microscopic lattice correction depending on the electronic state need not cancel. We held the background band parameters fixed and subtracted the sea before removing the cutoff at second order. Strong collective dressing, orbital variation of the field, explicit sublattice asymmetry, spin coupling to the mode, lattice-scale intervalley scattering and changes of Coulomb order require additional input. In particular $`U(M)`$ mixes guiding centres and generally fails for interacting electrons. The result concerns the specified electric vacuum mechanism and does not rule out changes in a pre-existing interaction gap.

## Checks and sources

`check.py` constructs the one-photon intermediate determinants for four copies at cutoff two, using explicit fermion signs, and compares the entire projected matrices, including off-diagonals, for both helicities and on both sides of resonance. It also evaluates the scale example and runs [the charge and mode-profile checks](charge.md).

1. [Tay et al., design parameters and open question, pp. 3 and 15](https://arxiv.org/abs/2410.21171), [journal record](https://pubmed.ncbi.nlm.nih.gov/40481009/).
2. [Spin and valley quantum Hall ferromagnetism in graphene](https://arxiv.org/abs/1201.4167).
3. [Graphene Landau-fan experiment](https://arxiv.org/abs/2506.21409).
4. [Chiral vacuum engineering in a parabolic two-dimensional electron gas](https://arxiv.org/abs/2610.02400).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
