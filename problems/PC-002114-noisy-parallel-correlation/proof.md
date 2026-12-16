# A parallel lower bound for noisy controllable correlation

**PC-2114, noisy-channel subquestion.** A single pair of probes gives a lower bound per copy even when the protocol jointly processes all copies. For a noisy version of a unitary, the loss in the bound depends on the single-use error and the reference dimension. It is independent of the number of copies. The same argument applies to channels with correlated errors under a marginal accuracy condition.

All spaces below are finite dimensional. Logarithms are to base two. Write $S$ for von Neumann entropy and $I$ for quantum mutual information.

## A bound for one exchange

Let $\mathcal N:AB\to CD$ be a bipartite channel, with $A,C$ at Alice and $B,D$ at Bob. The parties share $\omega_{LR}$ independent of the input. They encode locally, exchange one pair of simultaneous quantum messages and decode locally, with arbitrary local ancillary systems. Denote the entanglement of formation of their resource by $E_F(L:R)_\omega$.

Use the following two tests of this very same protocol.

1. The input is $\rho_{QA}\otimes\beta^1_{BV}$ with $\beta^1$ any extension of $\phi^1_B$. Keep $Q,V$ external and write $a=I(Q:CV)_1$ on the output.
2. The input is $\alpha_{QAE}\otimes\beta^2_{BF}$ with $\alpha$ a purification of $\rho_{QA}$ and $\beta^2$ a purification of $\phi^2_B$. Keep $Q,E,F$ external and write $b=I(Q:DEF)_2$ on the output.

The references need no gates and are never provided to the encoders. In particular $E$ may purify a mixed state on Alice's input and reference. For **every** such pair of tests,

$$
2 E_F(L:R)_\omega \ \ge\ a+b-2S(Q). \tag{1}
$$

**Proof.** First suppose $\omega$ is pure, with marginal entropy $s=S(L)_\omega$. Write $X$ for Alice's retained system, $M$ for her outgoing message, $Y$ for Bob's retained system and $T$ for his outgoing message. The two decoders receive $XT$ and $YM$. The same marginal $QX$ occurs at the end of the encoding in both tests, by locality of Alice's encoder and the common $QA$ marginal.

In the first test, data processing and the chain rule give

$$
\begin{aligned}
a &\le I(Q:XTV)_1\\
 &= I(Q:X)+I(Q:TV\mid X)_1\\
 &\le I(Q:X)+I(QX:TV)_1\\
 &\le I(Q:X)+I(QAL:BRV)_1\\
 &= I(Q:X)+2s .
\end{aligned}
$$

The last two lines use local encoding across the initial cut and the product form of the test input, with $V$ left untouched alongside Bob’s local map. In the second test data processing gives $b\le I(Q:YMEF)_2$. The disjoint systems $X$ and $YMEF$ in this test satisfy

$$
 I(Q:X)+I(Q:YMEF)_2\le 2 S(Q).
$$

Indeed, purify this joint state by $W$. The identity $S(Q\mid X)=-S(Q\mid YMEFW)$ and strong subadditivity give $S(Q\mid X)+S(Q\mid YMEF)\ge0$. Adding the bounds proves (1) for pure resources.

For any pure-state decomposition $\omega=\sum_j p_j\omega^j$, run the fixed circuits on the components. These component protocols need not implement $\mathcal N$. Both tests have common reference marginal $\rho_Q$ across all components. Thus for either measured system $Z$, the mixture satisfies $I(Q:Z)\le I(Q:ZJ)=\sum_j p_j I(Q:Z)_j$ upon adjoining the component label $J$. Apply the pure-state bound to each component and take the infimum of the average entanglement. This proves (1). $\square$

## Tensor powers and correlated errors

For any exact implementation of $\mathcal N^{\otimes n}$ use the products of the two test inputs. Additivity of mutual information for product states gives

$$
 E_F(L:R)_\omega\ \ge\ \frac{n}{2}\,[a+b-2S(Q)]_+ . \tag{2}
$$

Here $[x]_+=\max(0,x)$. This calculation assumes neither independent resources nor independent encoders or decoders.

More generally, apply (1) to an arbitrary joint channel on $n$ pairs with the same product probes. Let $a_i=I(Q_i:C_iV_i)_1$ and $b_i=I(Q_i:D_iE_iF_i)_2$ on the actual output marginals. For either choice of measured registers $Z_i$, the reference registers are independent, so

$$
 I(Q^n:Z^n)\ge\sum_i I(Q_i:Z_i)
$$

by the entropy chain rule and $S(Q_i\mid Q_{<i} Z^n)\le S(Q_i\mid Z_i)$. Hence the bound is at least $\tfrac12[\sum_i(a_i+b_i-2S(Q_i))]_+$. This version uses only the marginals of the two tests.

## Consequence for a noisy unitary

Fix a unitary channel $\mathcal G$ and any controllable-correlation witnesses as in [Cleve and May, Definition 14](https://arxiv.org/pdf/2602.00255#page=10). Let $\lambda_j=I(Q:C)_{\mathcal G,j}$ with $\lambda_1\ge\lambda_2$. Choose $V$ trivial. The ideal first test gives $a=\lambda_1$. The ideal second output $QCDEF$ is pure, so $b=2S(Q)-\lambda_2$. This is why keeping the external purifications in the second test matters. It allows the original witness states to be mixed.

Let $\delta=\tfrac12\|\mathcal N-\mathcal G\|_\diamond$ and $d_Q=\dim Q$. Define

$$
 f_d(t)=2t\log_2 d+(1+t)h_2(t/(1+t)),\quad 0\le t\le1
$$

with $h_2$ the binary entropy. The two actual test marginals have half trace distance at most $\delta$ from their ideal counterparts. The entropy $S(Q)$ stays fixed. [Winter's conditional-entropy bound, Lemma 2](https://arxiv.org/pdf/1507.07775#page=2) applied to $S(Q\mid C)$ and $S(Q\mid DEF)$ bounds each mutual-information loss by $f_{d_Q}(\delta)$. Thus an exact implementation of independent uses of an arbitrary noisy channel satisfies

$$
\boxed{\displaystyle
 \frac{E_F(L:R)_\omega}{n}\ \ge\
 \left[\frac{\lambda_1-\lambda_2}{2}-f_{d_Q}(\delta)\right]_+.}
 \tag{3}
$$

The same estimate holds under correlated errors if the indicated single-site test marginals each have half trace distance at most $\delta$ from the corresponding ideal test marginal. Applying a continuity estimate directly to the full repeated channel would generally lose this uniformity.

## Relation to the Choi-state bound

Take $\rho_{QA}$ maximally entangled. Then $E$ is trivial. Take both Bob probes maximally entangled with their respective references, identifying $V$ and $F$ with a copy of the same register $K$. Both experiments now give the normalized Choi state $\chi$ of $\mathcal N$. In these tests,

$$
\begin{aligned}
 a+b-2S(Q)
 &= I(Q:CK)_\chi + I(Q:DK)_\chi - 2 S(Q)_\chi \\
 &= S(CK)_\chi+S(DK)_\chi-S(QCK)_\chi-S(QDK)_\chi\\
 &= J(\mathcal N)
\end{aligned}
$$

in the notation of [Hasegawa and May, Definition 8, Eq. (33)](https://arxiv.org/pdf/2611.23378#page=8). Thus (1) recovers their Theorem 11. Optimizing over the two probes can give a strictly stronger bound, as the following example shows.

## An exact family

Take a $d$-dimensional quantum input at Alice and a bit at Bob measured in the computational basis. If the bit is 0, transmit Alice's input to her output with probability $1-e_0$. If it is 1, transmit it to Bob's output with probability $1-e_1$. The other output is a fixed orthogonal erasure symbol, and on failure both outputs are that symbol. Both $e_j$ belong to $[0,1]$.

The minimum resource entanglement of formation for $n$ parallel copies is exactly

$$
 n[1-e_0-e_1]_+\log_2 d .
$$

For the lower bound take a maximally entangled input $QA$ and bit values 0 and 1. Orthogonal erasures independent of the reference yield $a=2(1-e_0)\log_2 d$ and $b=2(1-e_1)\log_2 d$. Equation (2) gives the result.

For the upper bound write $p_i=1-e_i$ and $r=[p_0+p_1-1]_+$. Share identical classical flags specifying success for both inputs, only 0, only 1 or neither, with respective probabilities $r,p_0-r,p_1-r,1-p_0-p_1+r$. For only 0, Alice retains the input and learns Bob's bit in the exchange. For only 1, Alice sends the input and Bob keeps it only for bit 1. For neither, both erase. For both, use one preshared maximally entangled pair of dimension $d$. Alice Bell-measures her input with her half and sends the teleportation outcome. Simultaneously Bob returns his half to Alice if his bit is 0, or keeps it for bit 1. He also sends the bit. The selected receiver applies the correction, using the locally known or received outcome. The unused output is erased. Fixed message dimensions can be obtained by padding. Using independent copies of this flagged ensemble has average pure-state entanglement $nr\log_2 d$, matching the lower bound.

For comparison, in the Choi test $K$ is a uniform bit recording the measured switch value. It is independent of $Q$ but correlated with the output locations. The chain rule gives $I(Q:CK)=(1-e_0)\log_2 d$ since only switch value 0 contributes, with weight $1/2$. Likewise $I(Q:DK)=(1-e_1)\log_2 d$. Consequently $J(\mathcal N)=-(e_0+e_1)\log_2 d$. The Choi expression alone gives no positive lower bound here. The two separate inputs attain the exact positive cost whenever $d>1$ and $e_0+e_1<1$.

## Relation to earlier work and scope

[Cleve and May, Section 3.1, after Eq. (72)](https://arxiv.org/pdf/2602.00255#page=14) and [May, Section 9.2, after Corollary 46](https://arxiv.org/pdf/2605.02840#page=97) ask for a noisy parallel guarantee for general quantum channels. Equation (3) provides this guarantee. [Hasegawa and May, Theorem 11 and Section 5](https://arxiv.org/pdf/2611.23378) derive the Choi-state bound above and compare its unitary specialization with optimized controllable correlation. Here two different inputs and the complementary output in the second test recover the particular supplied controllable-correlation witness in the zero-error limit.

The bounds prove parallel repetition for each witness of (1) and solve the noisy controllable-correlation subquestion. They do not establish whether the optimal one-shot cost of every bipartite channel is additive, which is the broader checker question of PC-2114.
