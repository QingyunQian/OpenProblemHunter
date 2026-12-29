# PC-4384 · Soft-veto slopes of on-peak angular ratios with initial–final interference

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4384) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12301#issuecomment-8178553579) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2106f41a3539b96c7fe17d271ea1b30a512a12fa/problems/PC-004384-bhabha-ratio-ew-alpha-mz)

## A limited radiative question

Take a veto on the total photon energy above $\Delta$ in the center-of-mass frame, using bare lepton tracks. For each positive bin in $c=\cos\theta$ compare the negative electron to the positive electron or to the negative muon in that bin. At Born kinematics the positron denominator samples the reflected electron bin. The quantity calculated is the order-$\alpha$ coefficient in $d\log R/d\log\Delta$ as $\Delta\to0$, keeping lepton masses nonzero in the soft function. This derivative removes the unknown hard virtual constant. It is a coefficient of the fixed-order expansion, without exponentiation or a finite-cut prediction. Bin migration contributes only beyond this leading soft limit for smooth Born distributions at these bin boundaries.

## Pole normalization

Writing $g=\Gamma/M$ and $(\bar M,\bar\Gamma)=(M,\Gamma)/\sqrt{1+g^2}$, the timelike exchange obeys
$$
 \frac{1}{q^2-M^2+i g q^2}
 =\frac{1}{1+i g}\frac1{q^2-\bar M^2+i\bar M\bar\Gamma}.
$$
Multiplying out proves the identity, including the complex exchange residue. The spacelike exchange uses the same real Born denominator in both comparisons. The width convention produces no shift or fit bias. All previous fixed-width loop, real-emission Monte Carlo, ISR and pair results and their dependent fits are withdrawn. None enters the calculation below.

## All four external legs

With incoming electron and positron first, then outgoing negative and positive lepton, use signed charges $a_i=(+1,-1,-1,+1)$ and timelike momenta $p_i$ with signature $+---$. The leading soft current is $\sum_i a_i p_i/(p_i\cdot k)$. Its contraction with $k$ vanishes. Combining its squared transverse radiation with $d^3k/[(2\pi)^3 2k^0]$ gives the coefficient
$$
 B(c)=-\alpha(0)\sum_{ij}a_i a_j I_{ij}/\pi,\qquad
 I_{ij}=\frac1{4\pi}\int\frac{p_i\cdot p_j}{(p_i\cdot n)(p_j\cdot n)}d\Omega,\quad n=(1,\hat k).
$$
The coefficient of the radial logarithm is invariant since a boost changes radial limits by finite direction-dependent factors. Equivalently use a Feynman parameter to combine denominators and the angular identity $\langle(P\cdot n)^{-2}\rangle=1/P^2$. In the rest frame of $i$, integrating $1/(1-v\cos\theta)$ gives $I(x)=\operatorname{arcosh}(x)/\sqrt{1-x^{-2}}$ for $x=p_i\cdot p_j/(m_i m_j)$, with $I(1)=1$. Thus
$$
 B_f(c)=\frac{2\alpha(0)}{\pi}[I_{12}+I_{34}-2+2(I_{13}-I_{14})].
$$
The last term is initial–final interference. It changes sign under $c\mapsto-c$ and cannot be recovered from a single angle-independent incoming radiator. Since $I=\eta\coth\eta$ at $x=\cosh\eta$ is strictly increasing and $x_{13}<x_{14}$ for $c>0$, the forward/backward Bhabha slope is strictly negative for every positive bin with nonzero Born rates, irrespective of the detailed angular weights. The two same-pair terms cancel exactly there. At fixed positive $c<1$ and small masses this slope tends to $8\alpha(0)\log[(1-c)/(1+c)]/\pi$. For the electron/muon comparison at the same angle the interference difference vanishes in this limit but the final-state mass logarithm $2\alpha(0)\log(m_\mu^2/m_e^2)/\pi$ remains. Finite bins must average the two angular shapes separately.

## Bin average

Each ratio slope is the numerator Born-weighted average of $B$ minus the denominator average. The code uses the massless tree-level angular weights with fixed illustrative coupling $1/128.95$ in both photon exchanges. With $L=-1/2+s_W^2$, $R=s_W^2$, put $D_{ij}(q)=4\pi\alpha/q+4\sqrt2G_F M^2 g_i g_j P_Z(q)$, where $q$ denotes the invariant, and $e=1$ for electrons or zero for muons. Up to common normalization the weight is
$$
 u^2\sum_{i=L,R}|D_{ii}(s)+eD_{ii}(t)|^2+
 2t^2|D_{LR}(s)|^2+2e s^2|D_{LR}(t)|^2.
$$
All illustrative inputs in GeV units are in the first lines of the script. It evaluates 20 bins by quadrature using both timelike pole forms. These numbers represent cut derivatives for a bare-track definition. Recombination, hard real radiation, weak virtual terms, pair radiation and the matched higher orders required for a precision extraction remain outside this calculation. No S1–S3 budgets, optimal acceptance or projected reach are retained.


## Scope of the conclusion

A cut-dependent soft coefficient and a pole-convention check. Full finite-cut NLO and higher-order shifts, uncertainty projections and extraction precision remain open.

[Sources and reproduction](README.md)
