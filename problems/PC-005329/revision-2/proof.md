# A uniform-source equivalence on the physical Hilbert space of lattice QCD

## Answer and meaning of a carrier

Fix a finite periodic connected spatial lattice with at least two sites and a Hamiltonian SU(3) regulator with fundamental up, down and strange matter. Work on the Gauss-law Hilbert space. No fit to the equation of state, weak-coupling expansion, truncation to a gas or equality of the three masses is required. Here a carrier description specifies the local commuting charge labels of a configuration, internal multiplicities, the Hamiltonian matrix, and how charge probes couple. This is the level at which one can test a proposed extraction of fractional carrier content from uniform pressure. A species of stable asymptotic particle is a much stronger requirement.

The same physical, interacting Hamiltonian admits the following two descriptions for uniform-source purposes.

1. Use the ordinary site flavor occupations with fractional quark charges.
2. Use integer $B,Q,S$ vertex labels with local flux-dependent constraints and internal states. Every vertex has integer charge in this description. Transitions among labels can be correlated and off diagonal.

They give identical partition functions including their absolute normalizations for every temperature and all uniform sources at finite cutoff, but disagree on an explicit family of equal-time local charge measurements. This is an ambiguity in assigning the response to carriers. It does not convert the second assignment into the microscopic flavor current measured by an independently specified local experiment.

## The exact change of labels

Let $u_x,d_x,s_x$ denote net local quark numbers and $t_x=u_x+d_x+s_x$. Normal-ordering offsets, if present, are fixed in color triplets. The physical charges are
$$
 q_x=(t_x/3,\ u_x-t_x/3,\ -s_x).
$$
For an oriented spatial link take its electric center charge in $\mathbb Z_3$. More explicitly, decompose the link into irreducible representation sectors. The center acts by a scalar cube root of unity on each sector. Use the self-adjoint lift $e_{xy}$ of its exponent with values $0,1,-1$, using opposite signs at opposite endpoints. The spectral projectors commute with vertex gauge transformations because the center commutes with the group. The link labels on distinct links and all site number operators commute. Fix the overall flux sign so that the center Gauss law reads
$$
 t_x=D_x\pmod 3,\qquad D_x=\sum_{y\sim x}e_{xy}.
$$
This is the **known** triality Gauss law, see Kijowski and Rudolph Eq. (4.18) and Ghanbarpour and von Smekal around Eq. (50). The choice of lift and charge assignment below uses this identity on the physical Hilbert space. It does not assume that every set of center-compatible labels is a color singlet.

Replace the local labels by
$$
 b_x=(t_x-D_x)/3,\qquad q'_x=(b_x,u_x-b_x,-s_x).
$$
All three are integers. Keeping the incident representations, the inverse is local and explicit. Given $(b,Q',S')$, recover $u=Q'+b$, $s=-S'$, $d=3b+D-u-s$. Retain all occupation multiplicities, color intertwiners and any other basis indices. One can therefore index a physical orthonormal basis by the new labels, rejecting exactly the same forbidden states. Matrix elements are copied bijectively, including off-diagonal ones. A local matrix element can only change new charge labels on its original support and the endpoints of links it changes. Locality is preserved up to one step. This constructs an integer-carrier description with internal states even when the original dynamics mixes flux sectors.

Opposite link ends cancel as integers. Thus $\sum_x q'_x=\sum_xq_x$ as operators. For every uniform dimensionless vector $h$, both give precisely
$$
 Z(T,h)=\operatorname{Tr}_{\rm phys}\exp[-H/T+h\cdot\sum_x q_x].
$$
The equality needs no commutation of $H$ with individual site labels. It also holds if one matches a sequence of bare Hamiltonians to physical quark masses. Any existing thermodynamic and continuum limits of the uniform observables coincide, since the functions agree regulator by regulator. No continuum limit of a one-site twist is needed or presumed.

The integer assignment is compatible with a continuity equation. Write $v=(1,-1,0)/3$. If $\dot q+\operatorname{div}j=0$, then $q'=q-v\operatorname{div}e$ has current $j'=j+v\dot e$. The two local responses differ by a polarization term. Indeed a nonuniform source changes the exponent by
$$
 -\sum_{\langle xy\rangle}(h_x-h_y)\cdot v\,e_{xy}
$$
with one chosen orientation per link. A specified coupling to external local fields fixes which dictionary is physically intended.

## A quantitative ambiguity on the same lattice

For a region $V$, $B_V-B'_V$ equals one third the oriented lifted center flux through its boundary. In particular its norm is at most $|\partial V|/3$ in boundary links. Define $p_V$ as the thermal probability that the original net quark number in $V$ is nonzero modulo three. The spectral theorem gives
$$
 \operatorname{Re}\langle e^{2\pi i B_V}\rangle=1-\tfrac32 p_V,\qquad
 \operatorname{Re}\langle e^{2\pi i B'_V}\rangle=1.
$$
For a nontrivial region with a crossing link the first probability is strictly positive at finite positive temperature. In the ordinary quark and antiquark Fock realization, joining a quark and antiquark by a fundamental transporter across that link gives a nonzero gauge singlet in the indicated sector. A finite-temperature trace-class Gibbs state is faithful because each finite-energy eigenstate has positive weight. This argument concerns equal-time insertions. In general $\operatorname{Tr}(\rho e^{2\pi iB_V})$ differs from a static local imaginary chemical potential inside the Gibbs exponential.

The ambiguity is extensive in the following precise sense. Choose any subset of links and apply the divergence subtraction only on them. Global charges still agree. On a periodic box of side $L$ take all links internal to a slab occupying fraction $\lambda$ of the volume. Away from its two interfaces the slab has integer labels and its complement retains the original labels. In a translation-invariant state the site-averaged probability of a fractional baryon label is
$$
 (1-\lambda)p_{\{x\}}+O(1/L).
$$
Rounding the slab width and counting the two boundary layers gives absolute error at most $3/L$. Equivalently one may average over translations of the probe convention. The two endpoint conventions already preserve translation symmetry. This interpolates a local carrier statistic at fixed uniform pressure, with no replicas or extra pressure. The statement is finite-cutoff and does not assert a regulator-independent value of $p_{\{x\}}$.

## What can actually be extracted

At finite volume the total-charge sector weights can be recovered from sufficiently complete imaginary-source data by Fourier inversion, since total charges are conserved and integral. Uniform susceptibilities measure joint cumulants of these totals. Neither sector data nor the full uniform pressure fixes the local fractional-carrier statistic above. They cannot by themselves determine a unique split of interacting pressure into partonic and hadronic portions. A split requires a rule assigning interaction and polarization contributions. In particular, an integer vertex description need not be an ideal gas of observed hadrons.

A separate quantitative diagnostic is available **under** a positive independent Boltzmann gas assumption at zero sources with baryon magnitudes restricted to $0,1/3,1$. Let $f$ be the fraction of baryon variance from the $1/3$ species. Then
$$
 R_4=\chi_4^B/\chi_2^B=1-8f/9,\qquad
 R_6=\chi_6^B/\chi_2^B=1-80f/81.
$$
This follows by taking the variance-weighted mean of $B^2$ and $B^4$ for nonzero variance. Thus $f=9(1-R_4)/8$, $1/9\le R_4\le1$ and $9R_6=10R_4-1$. All higher even ratios must equal $1-f+f\,9^{1-j}$ at order $2j$. Any violation falsifies that extraction. Agreement is only a consistency test. In fact a literal unprojected positive gas with fractional charges also fails global $2\pi$ imaginary-baryon periodicity at finite volume. A singlet projection or correlations can change its cumulants.

The two recent crossover models below motivate asking about model dependence. The operator identities give exact equality for **all** uniform sources in the stated class, independently of how well particular phenomenological fits work. The original three-cell example remains a separate positive-weight illustration. The new code checks the relabeling and a noncommuting matrix example, without treating a center-only enumeration as a simulation of SU(3).

## References

- [Kijowski and Rudolph, On the Gauss Law and Global Charge for QCD](https://arxiv.org/abs/hep-th/0104052)
- [Ghanbarpour and von Smekal, Quarks and Triality in a Finite Volume](https://arxiv.org/abs/2206.11697)
- [Lysenko et al., Hadronic and partonic composition of QCD matter across the crossover](https://arxiv.org/abs/2607.07140)
- [Fujimoto and Vovchenko, QCD thermodynamics through the crossover as a gas of confining strings with repulsive interactions](https://arxiv.org/abs/2609.23292)
