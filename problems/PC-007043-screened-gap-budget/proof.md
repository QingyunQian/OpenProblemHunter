# A signed screening budget for HSE06 fundamental gaps

**Partial result.** This submission provides the projector-based leading range-loss estimate $cu$ with finite-range response bound $[D-U, D+U]$ and a table-level diagnostic of a common scalar range loss $c_*$. The Ge/GaAs sign obstruction holds **only conditionally on the uncorrected tabulated experimental references of Marques et al. Table I** and does **not** survive standard zero-point renormalization (ZPR) corrections: applying the experimental ZPR values in Table 1 of Miglio et al., *npj Comput. Mater.* 6, 167 (2020) (`arXiv:2011.12765`: $-52\text{ meV}$ for Ge, $-60\text{ meV}$ for GaAs) shifts the static-lattice HSE06 errors from $+0.03/-0.05\text{ eV}$ to $-0.022/-0.110\text{ eV}$ (both negative, so any common loss $c_* > 1.05\text{ eV}$ yields correct signs for all nine rows). By contrast, the in-sample minimax magnitude obstruction for any material-independent $c_*$ persists (`0.72 eV` worst error uncorrected at $c_* = 0.38\text{ eV}$; `0.75 eV` worst error at $c_* = 0.41\text{ eV}$ after the Ge/GaAs ZPR shifts, driven by LiF vs. GaAs).

Use electronic gaps at fixed nuclei. For a continuous generalized Kohn–Sham (GKS) operator and delocalized addition and removal the band gap is the **functional's own** fundamental gap in the thermodynamic limit. This identification, discussed by Perdew et al., leaves a difference between two total-energy second differences. The following criterion estimates that difference and gives conditions under which its sign can be trusted. It also explains why equating 25 percent to a scalar inverse dielectric constant misses an important contribution.

## Two knobs and one residual

Use atomic units. Write $G(a,u)$ for the gap with fraction $a$ of short-range PBE exchange replaced by Fock exchange using $\mathrm{erfc}(ur)/r$ and the corresponding complementary semilocal exchange. Then $G(a,0)$ is the full-range hybrid. Use $a=1/4$ and $u=0.11$ inverse bohr for the nominal HSE06 estimate. The Fock fraction relative to the bare Coulomb kernel at transfer $q$ is
$$a[1-\exp(-q^2/(4u^2))].$$
This follows by Fourier transforming the potential of a Gaussian charge for the removed long-range part. Its small-$q$ limit is zero. It cannot equal $1/\epsilon_\infty$ at every momentum.

Take a separately determined electronic dielectric constant and put $d=1/\epsilon_\infty$. A common static screened-exchange estimate uses $G(d,0)$ as a reference. It replaces the screened interaction in exchange by a macroscopic scalar multiple of the Coulomb interaction and approximates the rest locally. This is a baseline, not an identity. The observable error relative to target $E$ decomposes exactly as
$$G(a,u)-E=S-L+B,\qquad
S=G(a,0)-G(d,0),\quad L=G(a,0)-G(a,u),\quad B=G(d,0)-E.$$
Here $S=\int_d^a \partial_\alpha G(\alpha,0)\,d\alpha$ on an absolutely continuous branch. Use computed endpoint differences even if the slope changes. On a branch with positive slope $S$ is positive for strong screening ($\epsilon_\infty>4$) and negative for weak screening. For $L>0$ the former allows compensation, the latter makes both terms lower the gap. Local-field effects, frequency dependence, correlation, residual self-interaction and errors in the dielectric baseline enter $B$. A scalar screening rule alone supplies no small bound on it.

## A range loss calculable before the HSE gap

Here is a small-$u$ result with a finite-range error criterion. It uses the exchange projector, rather than a fitted representative wave number. Consider an insulating, differentiable self-consistent branch parameterized by $v$ from zero to $u$. Assume the thermodynamic limit before this expansion or treat the Coulomb singularity consistently. Let $P_v$ be the occupied projector per spin, and $H_v$ the GKS matrix. At fixed orbitals the nonlocal term has derivative with kernel
$$\frac{2a}{\sqrt\pi}\exp(-v^2|\mathbf x-\mathbf y|^2) P_v(\mathbf x,\mathbf y).$$
The sign is positive because Fock exchange is negative. At zero it shifts occupied eigenvalues up but leaves empty ones fixed. In particular the leading perturbation commutes with $P_v$ and induces no first-order occupied-empty rotation.

Explicit sufficient regularity estimates are as follows. Put $c=2a/\sqrt\pi$.

* Suppose the projector kernel has uniformly bounded second absolute row and column moments, each at most $M$. Then the displayed derivative minus $cP_v$ has norm at most $cMv^2$ by $1-e^{-x}\le x$ and the Schur test.
* Let the explicit derivative of the complementary semilocal potential differ from a scalar by at most $s(v)$. The scalar drops out of a gap. For a normalized exchange-hole description the constant kernel at zero integrates to a constant energy per electron, giving just such a scalar potential there. A uniform integrable second moment for the differentiated hole contribution gives $s(v)\le C_s v^2$ by the same exponential estimate. Alternatively obtain $s$ directly by varying range at fixed density. Do not assume finite moments just from hole normalization.
* Assume the self-consistency response to a residual explicit perturbation is bounded by a factor $K$ in operator norm including the perturbation itself. For example in a regular finite basis write $H'_v=D_v+\mathcal L_v H'_v$ with $D_v$ the fixed-orbital derivative and $\mathcal L_v$ the potential response through the occupied projector. The projector derivative in directions $I,P_v$ vanishes. Thus $\mathcal L_v$ kills both and a bound on $\|(I-\mathcal L_v)^{-1}\|$ suffices. For a bulk bound require the estimates uniformly in the discretization.

Consequently $H'_v=cP_v+\mathrm{scalar}+R_v$ with $\|R_v\|\le K(cMv^2+s(v))$. Edge differentiation gives
$$|L-cu|\le R=2K\left(cMu^3/3+\int_0^u s(v)\,dv\right).$$
Indeed the difference of conduction and valence expectations of $cP_v$ is $-c$, and each residual expectation costs at most its norm. The same bounds hold on a degenerate edge by compression and at almost every point of a Lipschitz envelope of competing extrema. Uniform bounds pass through the integral. A metal, discontinuous change of solution or divergent response can invalidate this approximation. If the moment bound is poor, compute $L$ by a range scan or the full endpoint difference and use a numerical uncertainty instead.

## Decision rule

Before using a target gap set $D=S-cu$. Given independent $|B|\le b$ and combined numerical and input uncertainty $e$ (including uncertainty in $d$ propagated through its slope), the actual error lies in
$$[D-U,D+U],\qquad U=R+b+e.$$
Thus $|D|+U\le\tau$ suffices for tolerance $\tau$, and $|D|>U$ certifies the sign. A calibrated nonzero estimate of $B$ can instead shift the center. A bound on $b$ could come from an independently validated quasiparticle calculation with errors on both edges, or from an explicit transfer assumption on a held-out material class. Without it the interval is a sensitivity test. This separates a falsifiable leading prediction from a conditional certificate. The first-order compensation range for fixed $a$ is $u_*=S/c$ when positive. Increasing $u$ beyond it lowers the gap relative to this baseline on the regular small-range-parameter branch.

## Test on published gaps

Use the PBE0 and inverse-PBE-electronic-dielectric PBE0 columns of [Marques et al., Table I](https://arxiv.org/pdf/1009.4303) for $S$. Their HSE06 and experimental columns are used **only for evaluation**. This keeps calculations in one published protocol at experimental lattice constants. The dielectric strategy and material trend are from that work. The comparison below tests the additional projector estimate $cu=0.84438$ eV with no fit to any experimental gap. Values are eV rounded from the published inputs. $r=cu-L$ is the measured deviation from the leading loss and the last column uses that paper's experimental reference.

| Solid | $S$ | $L$ | $r$ | $B$ | $D$ predicted | HSE06 minus reference |
|---|---:|---:|---:|---:|---:|---:|
| Si | .80 | .62 | .224 | −.19 | −.044 | −.01 |
| Diamond | .58 | .73 | .114 | .00 | −.264 | −.15 |
| SiC | .67 | .71 | .134 | −.12 | −.174 | −.16 |
| AlP | .69 | .66 | .184 | −.21 | −.154 | −.18 |
| Ge | .99 | .54 | .304 | −.42 | .146 | .03 |
| GaAs | 1.05 | .62 | .224 | −.48 | .206 | −.05 |
| MgO | −.79 | .74 | .104 | .23 | −1.634 | −1.30 |
| LiCl | −.78 | .70 | .144 | −.12 | −1.624 | −1.60 |
| LiF | −3.01 | .73 | .114 | 1.07 | −3.854 | −2.67 |

For Si the full-range excess .80 nearly matches the leading .844 loss. At actual range the remaining .18 excess is canceled by a −.19 dielectric-reference error. SiC and AlP have similar compensation. For MgO and the lithium salts weak screening already makes the quarter hybrid undershoot the dielectric reference. Range removal worsens this. The sign for GaAs is **wrong** in the leading model. Its combined residual is −.256 eV. Ge also has a large baseline error, and LiF shows why even a correct sign need not imply an accurate magnitude. Radii estimated retrospectively on these rows are not independent certificates.

The definition of the experimental target matters. Use a bulk addition/removal gap, correcting optical onsets for exciton binding and matching spin-orbit treatment, structure, temperature and nuclear motion. To gauge the last effect use the experimental gaps and magnitudes of zero-point reductions in [Table II here](https://arxiv.org/pdf/1901.00824). Comparing the same HSE values to those alternative references **plus** the reported zero-point magnitudes gives approximately −.07, −.52, −.26, −.26 and −1.83 eV for Si, diamond, SiC, AlP and MgO. This sensitivity calculation illustrates a substantial change for diamond. It is not a full experimental reanalysis. For a static-lattice prediction the corresponding shift belongs in the reference residual budget if the original benchmark is uncorrected.

The reproduction script uses the cited tables, checks the signed accounting, reports the target sensitivity and tests the range-integral inequality on a two-site projector. It performs no new electronic-structure simulation.

## A table-level obstruction even after optimizing a common range loss

The leading term $cu=0.844381$ eV misses the tabulated range loss by about 0.10–0.30 eV. Its predicted error $D=S-cu$ misses the observed HSE06 gap error by about 0.26 eV for GaAs (opposite sign), 0.33 for MgO and 1.18 for LiF. The apparent precision for Si, SiC and AlP relies on cancellation with the uncontrolled reference residual. The calculation supplies no independent bound on that residual or the finite-range remainder for these solids.

There is a magnitude obstruction and a strictly reference-conditional sign diagnostic for the *common-loss* ansatz on the original table. Write $e_i$ for the observed HSE06 error and replace $cu$ by an arbitrary common scalar $c_*$. **Conditionally on the uncorrected tabulated experimental references of Marques et al. Table I alone**, obtaining the nonzero signs for Ge ($+0.03\text{ eV}$) and GaAs ($-0.05\text{ eV}$) would require $c_* < 0.99\text{ eV}$ and $c_* > 1.05\text{ eV}$, respectively. However, both errors are smaller than standard reference corrections (zero-point renormalization, spin-orbit coupling, and temperature), so we withdraw any claim of an unconditional static-lattice sign obstruction: applying the experimental zero-point renormalizations in Table 1 of Miglio et al., *npj Comput. Mater.* 6, 167 (2020), [arXiv:2011.12765](https://arxiv.org/abs/2011.12765) ($-52\text{ meV}$ for Ge, $-60\text{ meV}$ for GaAs, i.e. $E_{\rm static} = E_{\rm exp} - \mathrm{ZPR}$), shifts the static-lattice errors to $-0.022\text{ eV}$ (Ge) and $-0.110\text{ eV}$ (GaAs). All nine rows are then negative, and any common loss $c_* > 1.05\text{ eV}$ yields correct signs across all nine rows.

For accuracy rather than sign, set $a_i=S_i-e_i=L_i-B_i$. Then
$$
 \inf_{c_*}\max_i|S_i-c_*-e_i|=(\max_i a_i-\min_i a_i)/2.
$$
The midpoint attains the lower bound from the extremes. For the uncorrected nine table entries, LiF ($-0.34\text{ eV}$) and GaAs ($1.10\text{ eV}$) give optimal common correction $0.38\text{ eV}$ with worst error $0.72\text{ eV}$. After applying Miglio et al.'s Ge/GaAs ZPR shifts (`check.py`), LiF ($-0.34\text{ eV}$) and GaAs ($1.16\text{ eV}$) give optimal common correction $0.41\text{ eV}$ with worst error $0.75\text{ eV}$. This is an in-sample diagnostic of the restricted common-loss form, not a fitted predictive rule, and does not exclude a material-dependent correction.
