# PC-7428 · Strong interference and exact rate regions in Kerr wavelength multiplexing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We give an exact capacity region for a specified two-user WDM link with **separate full coherent observations of the two signal wavelengths**. We prove a strict tradeoff by bounding the sum rate below the sum of the two separate maxima. A second, wavelength-conversion link gives an explicit simplex for $K$ independent transmitters with arbitrary complex symbols subject only to average power. The two results have different hardware and observation assumptions.

## 1. Direct coherent outputs, intensity modulators

Use the synchronous discrete coupled-envelope model at 10 GBd with 10 GHz per channel and carriers 193.1 and 193.2 THz. Each use has one complex propagation mode per carrier. The idealized nonlinear section has length 1 km, zero net loss, group-velocity matching, no intrachannel dispersion, no four-wave mixing, and scalar Kerr coefficient $\gamma=100\ \mathrm{W}^{-1}\mathrm{km}^{-1}$. The retained self- and cross-phase modulation law within each use is exactly

$$\partial_z E_i=i\gamma (|E_i|^2+2|E_j|^2)E_i,\quad j\ne i.$$

A subsequent linear dispersive section has integrated second-order dispersion $-200\,\mathrm{ps}^2$. On periodic frames it multiplies each baseband DFT coefficient by $\exp(-i\,200\,\mathrm{ps}^2\,\omega^2/2)$ in its own retarded frame. Both quadratures at all sample times of the assigned wavelength are available at each receiver with independent white Gaussian receiver noise. Each receiver can invert its own dispersion exactly with no noise enhancement. No receiver observes the other wavelength. The nonlinear section is a fixed discrete propagation law. Effects of intersymbol walk-off or spectral broadening outside this mode model are excluded.

The launch devices are fixed, biased, chirp-free intensity modulators. A drive $x_i\in[0,1]$ produces real envelope $\sqrt{p_*(1+\epsilon x_i)}$, $p_*=1$ W, $\epsilon=10^{-4}$. There is no separate transmitter phase control. The mean launch bound per transmitter is $P_i=p_*(1+\epsilon/2)$ including the bias. This is a continuous input with both a hardware limit and an average cost. Messages are independent, with no feedback. Arbitrarily long codes are allowed.

Normalize fields by $\sqrt{p_*}$. Each real noise component has standard deviation $\sigma=2\cdot10^{-4}$ after normalization. Powers are constant along the nonlinear evolution. After removing the known bias phase and the linear dispersion the exact observations are

$$Y_i=\sqrt{1+\epsilon X_i}\ e^{i\alpha(X_i+2X_j)}+Z_i,\qquad
\alpha=\gamma Lp_*\epsilon=0.01.\tag{1}$$

The carrier spacing corresponds to about 0.804 nm in vacuum. The large bias and narrow drive excursion are deliberate model choices. They exhibit a regime of strong interference without relying on a perturbative Gaussian replacement for Kerr distortion.

### Exact boundary

Take the union over a common time-sharing variable $Q$ with at most seven values and distributions $p(q)p(x_1|q)p(x_2|q)$ on $[0,1]^2$ satisfying $\mathbb E X_i\le1/2$. Define in bits per use

$$a_i=I(X_i;Y_i\mid X_j,Q),\qquad b_i=I(X_1,X_2;Y_i\mid Q).$$

The capacity region is precisely the closed union of the polygons

$$0\le R_1\le a_1,\quad 0\le R_2\le a_2,\qquad R_1+R_2\le \min(b_1,b_2).\tag{2}$$

In particular the upper boundary at $R_1=r$ is obtained by maximizing $\min(a_2,b_1-r,b_2-r)$ subject to $a_1\ge r$ and $b_1,b_2\ge r$. The mutual informations are ordinary two-real-dimensional Gaussian mixture integrals with the means in (1). This is a single-use characterization with no optimization over coding length. Compactness follows from weak compactness of input laws, bounded means of the Gaussian mixtures and continuity of their entropies by Gaussian domination. Six real quantities (four informations and two costs) suffice before time sharing, hence seven values by Carathéodory. Rounding the drives down to a grid preserves cost and converges to the same closed region.

### Proof

Here is a geometric Gaussian information comparison. If two bounded vector signals $g(x),f(x)$ obey $\|g(x)-g(x')\|\ge\|f(x)-f(x')\|$ for every pair, then at equal white Gaussian noise variance $\sigma^2$ the $g$ channel gives at least as much mutual information for **every** input law. To prove this, observe the pair

$$(\sqrt t\,g(X)+Z,\ \sqrt{1-t}\,f(X)+Z'),\quad 0<t<1,$$

with independent noises. The information derivative in nats is the difference of the two posterior mean square errors divided by $2\sigma^2$, by the Gaussian I-MMSE identity applied to each component with the other held fixed as side information. Equivalently, differentiation of the output convolution for a component $\sqrt s\,g(X)+Z$ gives density derivative $-\operatorname{div}(p\,\mathbb E[g|Y])/(2\sqrt s)$. Integration by parts against $-\ln p$ with score $(\sqrt s\,\mathbb E[g|Y]-Y_g)/\sigma^2$ gives the stated partial derivative. Bounded signals justify these operations. Each posterior variance equals half the mean squared distance between two independent draws from the same posterior. Thus the derivative is nonnegative. Continuity gives the endpoint comparison. Squared distances add, so it holds for entire vectors of symbols with arbitrary dependencies.

Fix the other user's drive. For a change $x\to x'$ of user 1, the direct noiseless output at receiver 1 has distance at most

$$D|x-x'|,\quad D=\sqrt{(\epsilon/2)^2+\alpha^2(1+\epsilon)},$$

by the derivative norm. At receiver 2 the distance is at least $2|\sin(\alpha(x-x'))|\ge 2\sin(\alpha)|x-x'|$ by concavity. Since $2\sin(\alpha)>D$, the cross observation is stronger, conditional on the other input. The same holds with indices interchanged. In fact (2) holds for any such parameters with $0<\alpha\le\pi/2$ and $2\sin(\alpha)\ge D$.

Independent random coding with the stated time-sharing schedule and multiple-access decoding at both receivers achieves the intersection of their two multiple-access regions. The two extra individual bounds at the unintended receivers are redundant by the comparison. Simultaneous reliability follows by bounding the sum of the two average error probabilities. The ordinary memoryless MAC coding argument applies first on finite input grids and then by closure. Costs can be enforced by using types within schedule blocks.

For the converse use deterministic codes and let $M_i$ be the messages. Fano gives the individual bounds after revealing the other message. For the sum, in $n$ uses

$$n(R_1+R_2-o(1))\le I(M_1;Y_1^n)+ I(M_2;Y_2^n|M_1)
\le I(M_1,M_2;Y_1^n).$$

The second step applies the vector comparison for every fixed first codeword, and the same argument gives the sum bound at receiver 2. Output entropy subadditivity and the memoryless conditional densities give the single-use inequalities with $Q$ a uniform time index. Independence of messages gives the required conditional product form. This proves (2).

### A certified strict tradeoff

Set the other drive to zero and use a uniform drive on $[0,1]$. The imaginary part of the signal has derivative at least $\alpha\cos\alpha$. Its differential entropy is at least $\ln(\alpha\cos\alpha)$. Adding independent noise cannot decrease entropy. Thus each single-user axis reaches at least

$$L_*=\log_2\frac{\alpha\cos\alpha}{\sigma\sqrt{2\pi e}}.$$

On the other hand each receiver's signal has real and imaginary ranges of lengths at most

$$u=\sqrt{1+\epsilon}-\cos(3\alpha),\qquad
v=\sqrt{1+\epsilon}\sin(3\alpha).$$

The variance of a bounded real variable is at most one quarter the squared range. Applying Gaussian maximum entropy separately to both components gives

$$R_1+R_2\le U_*=\tfrac12\log_2[(1+u^2/(4\sigma^2))(1+v^2/(4\sigma^2))]<2L_*.\tag{3}$$

The last inequality already follows from $u\le0.0005$, $v\le0.030002$, $\cos\alpha\ge0.99995$ and $2\pi e<17.1$ by squaring positive quantities. Hence the Pareto boundary has a genuine tradeoff. With cross-phase modulation removed each channel is independent and both lower bounds are simultaneously achievable. The sum loss here is caused by nonlinear coupling in (1), even with optimal individual receivers.

## 2. A closed-form region with unrestricted complex drives and wavelength conversion

Change the observation hardware. Use $K\ge2$ data wavelengths and $K$ fixed continuous-wave probe wavelengths, spaced at 100 GHz on a grid starting at 193.1 THz, with the same mode rate, bandwidth, propagation parameters and downstream dispersion compensation. Use the same coupled phase law with the cross term summed over all other modes. Each transmitter owns one data carrier and a fixed unmodulated probe at a separate carrier of power $p_b=10^{-3}$ W. Each receiver is assigned just its own converted probe band, with its own coherent noise as above in units of $\sqrt{p_*}$. The original data bands are filtered out at the observation ports. The probes are fixed parts of the converter. They carry no transmitter-controlled modulation at launch. Each data drive $X_i$ is arbitrary complex with mean power at most $\pi/\kappa$ watts, $\kappa=2\gamma L$, or total power $P_i=p_b+\pi/\kappa$ including its probe.

Remove the deterministic phase from the probes. In physical field units the marginals at the separate receivers are

$$Y_i=\sqrt{p_b}\exp(i\kappa\sum_j|X_j|^2)+Z_i.$$

The region is exactly

$$R_i\ge0,\qquad \sum_i R_i\le C_b=I(\Theta;\sqrt{p_b}e^{i\Theta}+Z_1),\qquad
\Theta\sim\mathrm{Unif}[0,2\pi).\tag{4}$$

Indeed, all receivers have the same conditional marginal law. Running every individual decoder on one local observation gives joint error at most the sum of the intended errors, with no sharing. The aggregate phase is the only channel input visible there. Its uniform law maximizes information by averaging over rotations and using concavity, which proves the sum converse. For achievability choose independent powers uniform on $[0,2\pi/\kappa]$. Every nonempty subset sum modulo $2\pi$ after multiplication by $\kappa$ is uniform even conditional on the other drives. Every nonempty MAC subset bound at every receiver therefore equals $C_b$, giving (4) by simultaneous MAC coding. Time sharing the individual vertices also suffices. These vertices are finite and positive at the specified noise level. Extra average power does not enlarge this region.

The first model permits full coherent access to the assigned data wavelength but specifies intensity modulators. The second permits arbitrary complex drives but uses probe-only receivers. Neither characterizes unrestricted coherent transmitters and receivers on general dispersive noisy fiber.
