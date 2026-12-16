# A short counterexample to exact parallel repetition

This proof needs only a single-use lower bound of $3/4$ and a two-use upper bound of one. The [full proof](PC2114.pdf) sharpens both costs and treats arbitrary parallel lengths.

## A measured switch

All four local systems $A,B,C,D$ are qubits. Alice holds $A,C$ and Bob holds $B,D$. Use the following Kraus operators for $AB\to CD$.

$$
K_0=\sum_{i=0}^1 |i,0\rangle\langle i,0|,\qquad
K_{1,i}=|0,i\rangle\langle i,1| \quad(i=0,1).
$$

The adjoint products sum to the identity. Measuring $B$ gives a switch $y$. At $y=0$ Alice retains her input. At $y=1$ Bob gets its measurement in the computational basis. The unused output is reset to $|0\rangle$.

## Why one copy needs more than three quarters of an ebit

Take an exact implementation and any positive-weight pure component in any finite decomposition of its resource $LR$. Alice's and Bob's encoders commute because they act locally. Just after Alice encodes a basis input $|i\rangle$ and before Bob acts, let $\sigma_i$ be the state of Alice's outgoing message $M$ and Bob's resource $R$.

The two states have the same $R$ marginal by locality. They also have a common $M$ marginal $\mu$. Indeed, set $y=0$ and take $A$ maximally entangled with an external qubit $Q$. The output $QC$ is pure and maximally entangled. Each component must yield this same state by positivity. Decode Alice's side first. Now $QC$ is pure, hence $QM$ factors. Bob's encoding and Alice's decoding both leave the reduced state of $QM$ unchanged, so it already factors immediately after Alice's encoding. The two diagonal $Q$ blocks give the claimed common marginal.

For $y=1$ the output on a basis input is deterministic, again on every positive-weight component. Bob's local channel from $MR$ to his output, including the fixed switch input and tracing his outgoing message, distinguishes $\sigma_0,\sigma_1$ perfectly. Thus their support projections $P_0,P_1$ are orthogonal.

Take a unit eigenvector $v$ for the largest eigenvalue $p$ of the $R$ marginal. Set $P=I_M\otimes |v\rangle\langle v|$ and $\tau=\mu\otimes |v\rangle\langle v|$. Since compression to $v$ gives one positive summand in the partial trace, $P\sigma_iP\le\tau$. Hilbert–Schmidt Cauchy–Schwarz yields

$$
\operatorname{Tr}(P_i\tau)\ge
\|P_iP\sqrt{\sigma_i}\|_2^2\ge
|\operatorname{Tr}(\sqrt{\sigma_i}P_iP\sqrt{\sigma_i})|^2=p^2.
$$

Here $\|\sqrt{\sigma_i}\|_2=1$ and $P_i\sqrt{\sigma_i}=\sqrt{\sigma_i}$. Summing gives $2p^2\le1$, hence $p\le1/\sqrt 2<3/4$. The vector $(3/4,1/4,0,\ldots)$ majorizes the Schmidt probability vector. By Schur concavity, its entropy lower bounds the component entropy. In bits this gives $h_2(3/4)=2-(3/4)\log_2 3>3/4$, since $3^3<2^5$. This uniform bound survives averaging and taking the infimum over decompositions.

## Why two copies need at most one ebit

Share $|\Phi\rangle_{LR}=2^{-1/2}\sum_{j=0}^1|j,j\rangle$. Retaining her two input labels $a,b$ coherently, Alice controls $U_{ab}=X^a Z^b$ on $L$ and sends $L$ to Bob. The encoded pair on this branch is

$$
|\Phi_{ab}\rangle=2^{-1/2}\sum_j(-1)^{bj}|j\oplus a,j\rangle .
$$

Bob simultaneously sends his two measured switches. The outgoing part of his operation depends only on these switches and $R$. He uses fixed-size padded messages. Alice resets all unused outputs, as does Bob.

- **00.** Bob returns $R$. Alice applies $U_{ab}$ to $R$ controlled by her inputs. Because $U_{ab}$ is real orthogonal, $(U_{ab}\otimes U_{ab})|\Phi\rangle=|\Phi\rangle$. Both inputs survive coherently.
- **11.** Bob retains $R$ and after receipt of $L$ Bell-measures $LR$ to read $(a,b)$. Alice discards both inputs.
- **10.** Bob measures $R$ in the computational basis and sends the result $s$, retaining a copy. His later measurement of $L$ gives $s\oplus a$. Alice corrects by $(-1)^{bs}$ and discards $a$, preserving $b$.
- **01.** Put $|\widetilde s\rangle=2^{-1/2}\sum_j(-1)^{js}|j\rangle$. Then

$$
|\Phi_{ab}\rangle=2^{-1/2}\sum_s(-1)^{a(s\oplus b)}|\widetilde{s\oplus b}\rangle_L|\widetilde{s}\rangle_R.
$$

In this last branch Bob measures $R$ in the tilde basis and sends $s$, retaining a copy. His later measurement of $L$ gives $s\oplus b$. Alice applies $(-1)^{a(s\oplus b)}$ **before** discarding $b$, preserving $a$.

Measuring the switches kills cross terms between switch strings. Within each string, discarding the measured inputs kills exactly the off-diagonal terms whose measured labels differ. For fixed measured labels the residual state after correction is independent of the retained labels, including all phases. This proves the equality on every matrix unit and therefore on inputs entangled with arbitrary references. The [exact test](channel_audit.py) verifies all 256 units.

With $\lambda=3/4$ and $n=2$, the universal statement would force $E_F\ge3/2$ on this implementation, which uses a single Bell pair of entanglement one. This is a contradiction.
