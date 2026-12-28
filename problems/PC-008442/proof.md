# Finite-pulse spectra of wires with locally topological islands at all probed windows

The quantitative addition is an optical estimate including strong local driving, simultaneously for a finite set of windows and all Fourier frequencies. The required Rashba buffers grow beyond both the dynamical propagation and thermal approximation lengths at the requested precision. The construction needs a locally matching region around each illuminated or read-out spot.

[Moore, Stanescu and Tewari, Phys. Rev. B 97, 165302](https://arxiv.org/pdf/1711.06256) already identify the local indistinguishability of partially separated Andreev states, including Majoranas on locally topological segments. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9695#issuecomment-8112133782).

I use the optical observable of the question, an end or interior current or polarization time trace under a finite local pulse, followed by a windowed Fourier transform. A comparison alone has **no uniform spectral separation** within the class with matched islands at every tested location. I show an exact degeneracy in the projected single-band description and a finite-precision obstruction in connected spinful Rashba wires, with a conditional way to resolve an ordinary split level. The distinction between these two strengths of conclusion matters.

## Exact local spectra in a superconducting dimer limit

Write $a_j,b_j$ for Majoranas with square one. The topological wire is
$$
H_A=(i\Delta/2)\sum_{j=1}^{N-1} b_j a_{j+1}.
$$
Its positive bond energies are $\Delta$. For a second wire take a long but finite end island of this same dimerization. Past that island pair $a_j,b_j$ on site, making a trivial bulk. In the interior observation window also put a finite matching island, extending beyond the pulse and readout supports by at least two sites. A fixed finite number of such windows is allowed with arbitrarily long intervening trivial regions. This is a trivial bulk with local defects, not a uniform trivial control. Label the bulk by the extended background on removing the finite islands. The two unpaired Majoranas of the end island form one local Andreev fermion, with its partner at the *inner* edge of the island. Its splitting can be changed by a perturbation over this finite region. In a uniform topological wire the partner is at the far end of the sample.

Take the parity-unresolved thermal Gaussian state, including the equal mixture in the zero subspace. Include both the pulse and measured operators in a set $S$ of sites. Under the unperturbed dynamics every Majorana in $S$ moves only within its own dimer or is stationary. Thus the interaction-picture algebra for **any** time-dependent even perturbation on $S$ lies in the algebra of those dimers and unpaired generators. The two unperturbed restrictions and the initial covariances on this algebra coincide. The time-ordered series proves equality of all measured traces, at every pulse amplitude, including for Peierls phases on bonds inside $S$. Taking a Fourier transform cannot restore the missing distinction.

The comparison is not empty. A local electric potential couples to $n_j=(1+i a_j b_j)/2$ in one convention. At the end its off-diagonal part flips a zero fermion and one bond fermion with matrix-element modulus $1/2$, allowing energy $\Delta$. In the interior it flips two bond fermions and the ground-state absorption costs $2\Delta$. The same threshold contrast occurs in the trivial sample. This calculation checks an allowed channel. The all-order equality above, rather than a linear-response line, is the statement about harmonics.

## A bound without exact dimers or severed bonds

Now use a nearest-neighbor spinful lattice BdG wire. One convention for a uniform segment is
$$
h(k)=(2t(1-\cos k)-\mu)\tau_z+2\alpha\sin k\,\sigma_y\tau_z+B\sigma_x+\Delta_s\tau_x ,
$$
with spin $\sigma$, particle-hole $\tau$, and $t,\alpha,\Delta_s>0$. For example at $\mu=0$, choose $\Delta_{\rm low}<B<\Delta_{\rm high}$ with $B<4t$. The two uniform gap signs at $0,\pi$ are the signs of $B^2-\Delta_s^2-\xi_k^2$, with $\xi_k=2t(1-\cos k)-\mu$. This follows by diagonalizing spin there, or evaluating the real class-D Pfaffians up to a common sign. Away from those momenta the zero-energy determinant is
$$
(\xi_k^2+\Delta_s^2-B^2-4\alpha^2\sin^2 k)^2+
16\alpha^2\Delta_s^2\sin^2 k>0 .
$$
Hence the low-gap uniform segment has opposite Pfaffian signs and the high-gap segment equal signs. Keep every hopping and spin-orbit bond present. Match the low-gap profile within distance $d$ of all measured and driven sites, including the sample end. Use the high-gap material outside the matching islands in the trivial control. Gap variation alone suffices. A finite low-gap island binds the two interface partners (one interface can be the vacuum), the familiar partially separated Andreev level of an inhomogeneous wire. In the long-island regime its exponentially small energy also follows by cutting off the two half-interface zero solutions. Within the common gaps their constant-coefficient recurrences have no unit-circle roots and the truncation residuals are exponentially small. The bound below does not require any particular splitting law.

For the two driven single-particle Hamiltonians assume norm at most $J$ throughout $[0,T]$ and finite temperature $\beta^{-1}>0$. This includes arbitrarily strong specified bounded pulses. Let $P$ project onto $S$. Write $U_i$ for the driven propagators, $C_i=f_\beta(h_i)$ for the undriven Fermi covariances. For integer $l$ with $2l<d$ define
$$
E_l=\sum_{k>l}(JT)^k/k!,\qquad
\delta_l=\inf_{\deg p\le l}\sup_{[-J,J]}|p-f_\beta|.
$$
Then uniformly on this interval
$$
\|P(U_A C_A U_A^*-U_B C_B U_B^*)P\|
\le 4E_l+2\delta_l .
$$
Indeed $U_i^*P$ truncated at Dyson order $l$ is identical in both wires and supported within $l$ steps. The tails are at most $E_l$ in norm. Thus the two vectors of amplitudes differ in operator norm by at most $2E_l$, and each has leakage outside this neighborhood at most $E_l$. More directly use the **same projected** amplitudes as follows. Replace each amplitude by the common truncated polynomial, obtaining the bound $4E_l+2E_l^2+2(1+E_l)^2\delta_l$ before normalization. For the displayed sharper version, for each unit input vector project the two evolved vectors onto the common closed unit ball of vectors supported within $l$ steps by taking the nearest point to their common truncation in that ball. Metric projection decreases its distance to each *unit* vector as well: the truncation is supported there, and normalization of a vector of norm above one cannot increase its distance to any unit vector. Thus a common comparison vector of norm at most one costs at most $E_l$ per wire. Matrix elements of $p(h_i)$ on that neighborhood are identical by locality. Each quadratic form costs at most $2E_l$ for the vector replacement and $\delta_l$ for the polynomial. Taking the supremum proves the estimate.

Both errors tend to zero with buffer length, by the factorial tail and uniform polynomial approximation. A local quadratic observable contributes at most its single-particle trace norm times this bound, up to the chosen Nambu factor. The same holds for windowed Fourier amplitudes after multiplying by the window's $L^1$ norm. It holds simultaneously at every frequency. Intensities follow by the difference of squares on bounded signals. A noncompact focus with a small operator-norm tail adds the usual Duhamel error bounded by its time-integrated tail times two for a covariance. This result concerns fixed finite pulse durations and finitely many localized observations. It does not assume exact equality at infinite precision for connected microscopic wires. At zero temperature a discontinuous Fermi projection needs additional care and is not used in this estimate.

## What a spectrum can distinguish

With independently calibrated extended threshold $E_c$, an isolated bound level $E_A>0$ and nonvanishing matrix elements, even bilinear optical couplings have pair-creation energy $E_c+E_A$ and a transfer channel $E_c-E_A$ if the bound quasiparticle is occupied. A resolved pair under controlled occupations measures the splitting $2E_A$. If all competing levels have a known lower splitting and the end pair has a known upper splitting below it, this is a conditional discriminator in transition spectroscopy. Harmonic intensities alone need not resolve those edges. There is no such lower bound under general inhomogeneity, and opposite-end Majoranas in a finite wire also split. This explains why subgap excess relative to a selected interior spot can reveal a localized channel without certifying its protection. Mapping intervening interfaces, changing island lengths or testing nonlocal parity probes supplies additional information outside this comparison.

See the [original strong-field proposal](https://arxiv.org/abs/2202.03547), [inhomogeneous-wire crossover](https://arxiv.org/abs/2112.00757), [modulated Kitaev chain study](https://arxiv.org/abs/2506.05003) and [coherent transition analysis](https://arxiv.org/abs/2507.06215).
