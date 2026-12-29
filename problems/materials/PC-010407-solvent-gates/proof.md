# A site-resolved redox process for (001)

The question allows a theory. The following is a specified effective-site model, with a buffer intervention, two independent comparison calculations and testable numerical predictions. It predicts **first electron transfer while adsorbed** per unit of site residence. An initially outer-sphere ion can adsorb further before donating. The inverse lifetime of that ion would not measure an outer-sphere elementary rate.

## States, preparation and calibration

Take a dilute adsorbate on hydroxylated (001) at 298 K in contact with water, a proton buffer and a fixed reservoir of inert monovalent electrolyte. Use one exchangeable adjacent surface OH and a mobile compensating cation in addition to the surface ligands. No new Fe ions arrive. Restrict to the adsorbed manifold. We model the first local redox pair and exclude polaron diffusion. Use electron state D for aqueous-origin Fe(II) and a neighboring lattice Fe(III), and A for adsorbate Fe(III) and that lattice site reduced to a localized Fe(II) polaron. The other coordinates are

* $l=0,1,2$ for outer (O), monodentate (M), and tripodal (T) complexes with 6, 5, 3 water ligands, respectively. The last substitution step lumps a short-lived double contact. The inner class I combines M and T.
* $h=0,1$ for the auxiliary OH intact or its proton released to the buffer. The coordinating hydroxyls themselves need not release protons. Adsorption changes the acidity of this neighbor.
* $w=\pm1$ for two polarizations of the interfacial H-bond network and $z=0,1$ for absence or presence of a nearby electrolyte cation. All ligand, water, ion and proton exchanges have the opposite stoichiometric change in the specified reservoir. The electron stays in the pair.

The [reactive simulations, Fig. 3](https://doi.org/10.1021/acs.jpclett.4c03252) motivate these coordination states, their approximate heights $(4,2.4,1.5)$ Å above the surface oxygen plane, successive downhill steps $(1.1,7.1)$ kcal/mol, and forward barrier scales $(3.7,1.5)$ kcal/mol. Use these as model inputs at the stated temperature. The [earlier two-stage study](https://doi.org/10.1021/jp512422h) places the broad ET scale between $10^{-4}$ and $10^2$ per second, depending on complex and parametrization. It does not determine the parameters of this coarse graining. In particular the water-exchange frequency is not an ET frequency.

Write $t=k_BT$ in eV and $r=23.06055t$ in kcal/mol. Let $b=0.1$ or $1$, a tenfold decrease of proton activity at fixed background salt, i.e. one pH unit higher relative to a reference titration scale. No absolute surface pKa is needed. For $x=(l,h,w,z)$ put
$$
 C_x=w(0.15l-0.50h)+z(-\log9+1.1h-0.30w),\quad
 D_x=\frac{\exp[B_l/r+h(\log b+0.45l)+C_x]}
 {\sum_{w',z'}\exp C_{l,0,w',z'}},\qquad B=(0,1.1,8.2).
$$
Thus summing over solvent at fixed protonated D restores the cited profile. In particular no free energy is gained artificially by counting extra solvent configurations. The dimensionless terms specify a local acid shift, water polarization and ion association, with nine-to-one empty-site odds in the zero-field ion reference. Deprotonation promotes local counterion binding.

Set $A_x=D_x\exp(-g_x/t)$, with
$$
 g_x/t=0.6z-(0.8+0.35l)h+0.8w,\qquad
 H_x=10^{-4}\exp[-0.7d_l+a w-0.3z]\ {\rm eV},\quad
 d=(2.5,0.9,0)\ {\rm \AA}.
$$
A positive cation penalizes the more positive adsorbate and a deprotonated oxygen stabilizes it, increasingly at shorter range. The height excess over T is a proxy for tunneling distance (decay in inverse Å). Set $a=0.35$, residual reorganization $\lambda=1.9$ eV. These numbers are hypotheses: weak hopping, near-resonant reference sites, local fields of order $k_BT$ and an activated background bath. They give a separated T rate near one per second within the broad prior scale. Neither the redox gap nor its correlations were fitted to transfer data. Only unresolved fast modes enter $\lambda$, avoiding a second average over the explicit gates.

## One coupled generator

For a move changing exactly one of $l,h,w,z$ (adjacent $l$ only), use
$$
 Q_{ix,iy}=\nu_{xy}\min(1,i_y/i_x),\quad i=D,A.
$$
The symmetric attempt rates in inverse seconds are $10^{12}\exp(-E/r)$ with $E=3.7$ for O–M or $1.5$ for M–T, and $10^8,10^{11},10^9$ for proton, water and ion motion, respectively. The hierarchy is a fast-solvent scenario, with the barrier scales used for effective attempts. They are not claimed reactive-flux measurements. Water, protonation and ion occupancy bias ligand exchange through the weight ratios, and that bias changes after transfer.

Use [nonadiabatic Marcus kinetics](https://www.votca.org/xtp/transfer_theory.html) for the electron edge,
$$
 Q_{Dx,Ax}=K(H_x,g_x)=
 \frac{2\pi H_x^2}{\hbar\sqrt{4\pi\lambda t}}
 \exp[-(\lambda+g_x)^2/(4\lambda t)],\qquad
 Q_{Ax,Dx}=K(H_x,-g_x).
$$
Close each row to zero with its diagonal. The ratio on this edge is $e^{-g_x/t}=A_x/D_x$, and every other edge is reversible by construction. The chain is irreducible. Both forward and reverse redox see the instantaneous solvent. The valence changes its future relaxation through $A_x/D_x$. No adiabatic elimination of a listed coordinate enters the calculation.

## First-event assay

Start with the normalized donor weights $p=D/\sum D$ as a row and enable transfer. For the donor block $Q_D$ including loss, define $u=p(-Q_D)^{-1}$. Transience follows from a positive minimum killing rate on a finite set. Integration of the survivor equation gives $u_x$ as the expected exposure before transfer in $x$, so the probability of donation from a class $J$ is $P_J=\sum_{x\in J}u_x K_x$. In repeated independent preparations the events divided by cumulative residence converge to
$$
 k_J=P_J/\sum_{x\in J}u_x.
$$
This corrects for exchange even when transfer competes with a gate. A separate instantaneous rate $\sum_J p_x K_x/\sum_J p_x$ agrees to the displayed precision for these fast gates. The global waiting time is $\sum u_x$, about 0.730 and 0.570 s respectively. Almost all events come from T. The O branch probabilities are only $2.10\times10^{-8}$ and $1.20\times10^{-8}$. Detecting them by direct counting would require very large samples.

The controls first compute the donor site occupations without redox. For each $l$ separately use (S) a static cluster with $H=10^{-4}e^{-0.7d_l}$ eV, $g=0$, or (M) the donor conditional means of $H,g$ in $K$. For I average the resulting site rates with the donor conditional site weights. Thus S drops the solvent fields in the cluster, while M retains the shifts of both means but drops fluctuations and covariance. Both controls use the same adsorption landscape and residual bath. They are explicit separated models, not reconstructions of a particular published cluster calculation.

|$b$|class|D deprotonated fraction|coupled $\rm s^{-1}$|S|coupled/S|M|coupled/M|
|---|---|---:|---:|---:|---:|---:|---:|
|0.1|O|0.124|0.03380|0.03410|0.991|0.03573|0.946|
|0.1|I|0.229|1.37054|1.12936|1.214|1.41285|0.970|
|1|O|0.585|0.03587|0.03410|1.052|0.03738|0.960|
|1|I|0.748|1.75463|1.12936|1.554|1.79258|0.979|

The more deprotonating setting accelerates O by roughly 6% and I by 28%. The detailed M-only (monodentate) and T-only rates are in [checks](checks.txt). The sizeable inner enhancement over S includes the mean shift. Attributing it all to solvent dynamics would be misleading. The explicit fast-gate dynamics make very little difference from averaging the *instantaneous rates* in this regime, while averaging their *inputs* incurs a several-percent error.

## Falsifiability and sensitivity

The same computation at $\lambda=1.8,1.9,2.0$ eV and $a=0,0.35,0.70$ preserves an inner acceleration for all nine pairs. At $a=0.70$ the outer rate instead falls (0.04779 to 0.04412 per second at 1.9 eV). The buffer favors $w=-1$ via proton loss, suppressing hopping more strongly at that setting. Thus a solvent-polarization measurement of the coupling or independently sampled electronic matrix elements would be especially informative. These are model predictions conditional on the chosen regime, not an identification of microscopic parameters from coordination kinetics. Changes of surface termination, desorption, deeper sites and different buffer chemistry require new parameters.

The [verifier](verify.py) constructs all 48 rows, checks detailed balance, inverts the killed block with 55-digit arithmetic, checks its inverse residual and branch normalization, and repeats the sensitivity grid. Printed digits describe numerical reproducibility only.
