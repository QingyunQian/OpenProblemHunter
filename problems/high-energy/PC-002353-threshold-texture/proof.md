# A phenomenological texture and the two quark-root ratios

**Partial result.** Scale evolution of a phenomenological quark mass ansatz.

Qingyun Qian

## Scope of the answer

[PC-002353](https://openrsi.foundation/openrsi-physics/commons/p/PC-002353/) asks for a specified flavor theory with independent mass predictions. Here I test a postulated boundary texture. The underlying flavor theory is open. Its central predictions in the reference conventions are \(K(t,b,c)=0.66222\) and \(K(-s,c,b)=0.67352\). At a common top scale they are \(0.71965,0.69624\). The near-equalities arise mostly from running across very different intervals. The finite decoupling jumps themselves have a much smaller effect.

This is a phenomenological construction with testable errors. It is not a derivation of flavor parameters from QCD. I selected the discrete texture with knowledge of the observed quark hierarchy, including the approximate common-scale sizes of the ratios. Neither its selection nor the success of two rounded numbers is evidence of statistical significance. No continuous parameter is adjusted against the two Koide ratios, and the texture has a nonzero charm discrepancy quantified below.

## Flavor matching

The sizes 3 and 8, the powers of $e$, the choice of marked component and the absence of extra entries are all inputs. The singlet projector is invariant under relabeling but the marked vector changes under a permutation moving its first component. An invariant singlet alone therefore cannot enforce the couplings given below. No charges or symmetry are supplied that protect this list of entries against other allowed operators. The auxiliary doublet illustrates a coefficient conditional on its couplings. It does not select the texture.

Specify the model by its renormalized Yukawa EFT at \(Q_*=m_t(m_t)\), using pure QCD six-flavor mass conventions. In
\[
 -\bar Q_L Y_u\widetilde H u_R-\bar Q_LY_d H d_R+\mathrm{h.c.}
\]
choose the up mass basis. Write \(e=|V_{us}|\), where \(V\) is the charged-current rotation, and \(y\) for the top Yukawa. One spurion of positive modulus \(e\) counts insertions. Here is the full rule for the light-flavor coefficients relevant to the question.

* In a channel with \(D\) components transmit through its normalized permutation singlet \(s_D=(1,\ldots,1)/\sqrt D\). Both ends couple to the same marked component \(a=(1,0,\ldots,0)\). The two endpoint insertions are \(e^p a^\dagger s_D\) and \(e^p s_D^\dagger a\). Denote the product by \(G(D,p)\).
* Take one family-index channel of size 3 and one traceless family-matrix channel of size \(3^2-1=8\), using a fixed orthonormal component basis in each. The component permutation symmetry is a choice on the messenger labels, not an assertion that the uniform vector is an SU(3) adjoint singlet. One spurion per family index is used at each endpoint. The up-type charm link carries one further insertion, and moving from strange to down adds one insertion at each end.
* The corresponding boundary couplings are
\[
 Y_u=y\,\mathrm{diag}(y_u/y,\ eG(3,1),\ 1),
 \quad
 Y_d=y\,V\,\mathrm{diag}(e^2 G(8,2),\ G(8,2),\ G(3,1)).
\]
The up-quark Yukawa \(y_u\) and remaining mixing data are spectators. The equality of the spurion modulus to the rotation entry, the equal endpoint couplings, the channel assignments and the absence of other terms in these renormalized entries are model postulates. This defines the ansatz at a particular scale. No radiative protection in a UV completion is assumed. For example an auxiliary massive Higgs doublet in a singlet channel implements the projector at zero momentum via an endpoint Yukawa \(y e^p a^\dagger s_D\) and a mass-squared mixing \(M_H^2 e^p s_D^\dagger a\) with the light doublet. Eliminating the quadratic field divides by \(M_H^2\). Common light-Higgs normalization is absorbed in \(y\). Only the renormalized boundary rule is needed here.

Since \(G(D,p)=e^{2p}/D\), the singular values give the following **independent** top-scale tests:
\[
 \frac{b_*}{t}=\frac{e^2}{3},\qquad
 \frac{c_*}{b_*}=e,\qquad
 \frac{s_*t}{b_*^2}=\frac98,\qquad
 \frac{d_*}{s_*}=e^2 .
 \tag{1}
\]
In particular (1) is more restrictive than specifying two dimensionless numbers on the three-dimensional positive mass-ratio space. Neither square-root signs nor \(2/3\) enter it. Even discarding \(e\) from external data, it predicts \(3b_*^3=t c_*^2\) and \(8s_*t=9b_*^2\). The signs of the square roots in the final comparisons are the conventions of the question. There is no observable negative strange mass.

## Running and heavy-flavor matching

Use the [PDG 2025 direct kaon average, Eq. (12.8)](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-ckm-matrix.pdf) \(e=0.22431\pm0.00085\), [PDG QCD, Eq. (9.25)](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-qcd.pdf) \(\alpha_5(91.1876)=0.1180\pm0.0009\), and \(t=162.69\) GeV from [Rivero, p. 2](https://arxiv.org/pdf/2606.10060). The global CKM fit is shown separately to avoid a dependence of the primary input on a heavy-flavor global fit. All masses below are in GeV.

Let \(U_f(x,y)\) carry a running light mass from \(x\) to \(y\) at fixed active count \(f\). It is the exponential of the integral of \((d\log m/d\log Q)/(d\alpha/d\log Q)\) from \(\alpha_f(x)\) to \(\alpha_f(y)\). At \(h=m_h^{(f)}(h)\) write
\[
 \alpha_{f-1}(h)=\zeta_{\alpha,h}\alpha_f(h),\qquad
 m_i^{(f-1)}(h)=Z_h m_i^{(f)}(h),\quad i\ne h.
\]
Use mass-independent \(\overline{\rm MS}\) running and the light-mass decoupling limit. The implemented five-loop evolution and four-loop threshold coefficients are [CRunDec](https://arxiv.org/pdf/1703.03751) via [rundec 0.7](https://pypi.org/project/rundec/). In the code the down-matching calls take the number of *lighter* flavors and order argument 5. Invert the top coupling match to obtain \(\alpha_6(t)\). Solve sequentially for the two heavy thresholds \(b,c\) using
\[
 B=Z_t U_5(t,b),\quad b=B b_*,
 \qquad C=B Z_b U_4(b,c),\quad c=C c_*,
 \qquad S=C Z_c U_3(c,2),\quad s=S s_* .
 \tag{2}
\]
The strange convention is \(m_s^{(3)}(2)\), so the last segment goes **up**. Each scalar fixed-point equation crosses zero in its displayed code bracket, uniquely there since running decreases the mass as the trial scale increases. For the central model the couplings just above the thresholds are \(0.10850,0.22465,0.38413\) and \(Z_t,Z_b,Z_c=1.000328,1.001815,1.007254\), respectively. Equations (1)–(2) determine the ratios explicitly. With \(x=B e^2/3,\ u=C e^3/3,\ v=S e^4/8\),
\[
 K_+=\frac{1+x+u}{(1+\sqrt x+\sqrt u)^2},\qquad
 K_-=\frac{v+u+x}{(-\sqrt v+\sqrt u+\sqrt x)^2}.
\]
Put \(B=C=S=1\) to obtain the common-scale values.

## Results and falsification checks

| Sample and convention | b | c | s | \(K_+\) | \(K_-\) |
|---|---:|---:|---:|---:|---:|
| Model at top |2.728581|0.612048|0.051483|0.719648|0.696236|
| Model, mixed scales |4.178886|1.290464|0.093781|0.662224|0.673522|
| Rivero inputs at top via inverse (2) |2.731765|0.600367|0.051328|0.720231|0.698374|
| Rivero inputs, mixed scales |4.183000|1.273000|0.093500|0.662729|0.674802|

The model shifts when running to the common scale are \(+0.057423,+0.022714\). With all finite matching factors set to unity but retaining changes of active flavor number, the mixed predictions become \(0.662328,0.673004\). This separates running from the finite jumps. The data at the top give \(c_*/b_*=0.219773,\ s_*t/b_*^2=1.11899\), against \(0.22431,1.125\). The mixed mass residuals are \(-0.098\%,+1.372\%,+0.301\%\). In particular charm is high by 17.5 MeV, about 3.8 times the 4.6 MeV input error **if other inputs are held fixed**. The model does not fit the central masses exactly. A further check outside either tuple is \(m_s/m_d=19.875\), unaffected by the common pure-QCD factors, and \(m_d^{(3)}(2)=4.719\) MeV. For comparison the [four-flavor lattice determination](https://arxiv.org/pdf/1802.04248) reports 92.47 and 4.675 MeV for strange and down. Compare the ratio, insensitive to common flavor decoupling in the light-mass approximation.

| Variation, all else fixed | \(K_+\) | \(K_-\) | \(m_c(m_c)\) |
|---|---:|---:|---:|
| Four-loop running, three-loop thresholds |0.662290|0.673650|1.288574|
| Three-loop running, two-loop thresholds |0.662608|0.673839|1.280461|
| \(e\) down one quoted error |0.663008|0.672984|1.279936|
| \(e\) up one quoted error |0.661442|0.674060|1.301060|
| \(\alpha_s\) down one quoted error |0.662995|0.673792|1.276442|
| \(\alpha_s\) up one quoted error |0.661443|0.673254|1.304867|
| Global CKM benchmark \(e=0.22501\) |0.661580|0.673965|1.299185|

These are sensitivities, not a joint significance test. The EFT is specified at the top matching point in pure QCD. Electroweak and electromagnetic conversion, power corrections to heavy-flavor decoupling, possible higher flavor operators and correlated input errors would matter for precision inference. Only the running and matching consequences are established at this perturbative order. It neither makes the mixed-scale ratios scheme invariants nor selects this texture uniquely.
