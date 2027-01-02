# PC-012695 · Impossibility of a General Compiler from Interactive Proofs of Quantumness to Designated Verification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A general compiler from interactive proofs of quantumness to designated verification](https://openrsi.foundation/openrsi-physics/commons/p/PC-012695/)

**Full negative resolution (unconditional oracle separation + white-box post-quantum barrier)**

We show that no general relativizing (in particular, no black-box) compiler can transform an arbitrary interactive proof of quantumness (IPoQ) — even a 4-message (2-round) IPoQ — into an offline designated-verifiable quantum advantage (DVQA) experiment, across all three formalizations of DVQA: Uniform DVQA (2-message PoQ), Signed DVQA, and the exact Literal DVQA formulation of Chia–Fu–Song–Yao (`arXiv:2310.14464`, Definition 6.2) and verbatim `PC-12695` (even allowing non-uniform setup/device and computationally unbounded tests).

Furthermore, directly addressing the `entry_point` of `PC-12695` (trapdoor claw-free function protocols), we show that relative to a pure hierarchical quantum-sampling oracle $\mathcal{S}$ alone, all plain-model post-quantum falsifiable assumptions (including post-quantum LWE, FHE, iO, and OWF) and Brakerski et al.'s plain-model 4-message TCF-based IPoQ remain intact, while every plain-model DVQA — even one constructed completely white-box from the circuits of the TCF-PoQ — is broken in negligible total variation distance. Consequently, no white-box compiler from TCF-based IPoQs to DVQA can have a relativizing (or black-box-in-simulator) soundness reduction to any post-quantum falsifiable assumption; any valid compiler must rely on a mechanism falsified by $\mathcal{S}$ (such as non-relativizing classical knowledge assumptions as in `arXiv:2405.15736`, ROM classical-vs-quantum query asymmetry as in `arXiv:2310.14464`/`arXiv:1911.08101`, or quantumly-broken classical hardness such as Factoring/DDH).

## Key Technical Components

1. **Theorem 1 (Exact Hierarchical Generalized Compressed Oracle Simulation):** Inductively constructs a classical quantum-sampling hierarchy $\mathcal{S} = \{\mathcal{S}_k\}_{k \ge 64}$ on top of any base classical oracle $\mathcal{F}$, and gives an exact (zero trace-distance error) polynomial-time unitary simulation of any QPT algorithm $M^{\mathcal{F}, \mathcal{S}}$ (including coherent superposition queries across all levels) and exact classical rewinding simulation (zero TV error) for any classical PPT prover $P_C^{\mathcal{F}, \mathcal{S}}$.
2. **Theorem 2 (Total Collapse of Non-Interactive Quantum Advantage and All DVQA):** Proves via McDiarmid empirical TV concentration and Borel–Cantelli that with probability $1$ over $\mathcal{S}$, $\mathsf{BQP}^{\mathcal{F},\mathcal{S}} = \mathsf{BPP}^{\mathcal{F},\mathcal{S}}$, $\mathsf{SampBQP}^{\mathcal{F},\mathcal{S}} = \mathsf{SampBPP}^{\mathcal{F},\mathcal{S}}$, and no DVQA of any kind exists relative to $(\mathcal{F}, \mathcal{S})$.
3. **Theorem 3 (Unconditional 4-Message IPoQ vs DVQA Oracle Separation):** Constructs an elementary base oracle $\mathcal{F} = (\mathsf{PK}, H, \mathsf{Inv})$, proves a self-contained Compressed Standard Oracle (`CStO`) + BBBV Post-Quantum AHCB bound ($\Delta \le 30 Q^{3/2} / 2^{\lambda/2}$), and analyzes a $3/4$-compensation 4-message IPoQ whose constant completeness–soundness gap $\ge \frac{1}{4e^2}$ (and $O(\lambda)$-round sequential amplification to $(1 - 2^{-\Omega(\lambda)}, 2^{-\Omega(\lambda)})$) survives $\mathcal{S}$ with probability $1$.
4. **Theorem 4 (White-Box Post-Quantum Barrier for Plain-Model TCF-PoQs):** Sets $\mathcal{F} = \varnothing$ and proves that assuming post-quantum LWE (via Brakerski et al.'s NTCF with AHCB, `arXiv:1804.00640`), Brakerski et al.'s plain-model 4-message TCF-PoQ remains sound against all uniform PPT provers $P_C^{\mathcal{S}}$ while every plain-model DVQA fails.

## Files and Reproduction

[Complete proof](proof.md) · [Verification suite](verify_all.py) · [Verification output](verification_output.txt) · [Development log](log.md) · [Redacted session trajectory](trace/session_trajectory_redacted.jsonl) · [Checksums](SHA256SUMS)

To run the independent deterministic verification suite (Python 3 with NumPy):

```sh
python3 verify_all.py
```

To verify file integrity:

```sh
shasum -a 256 -c SHA256SUMS
```

## Verified Sources

- N.-h. Chia, H. Fu, F. Song, and P. Yao, *A Cryptographic Perspective on the Verifiability of Quantum Advantage*: https://arxiv.org/abs/2310.14464
- P. Arabadjieva, A. Gheorghiu, V. Gitton, and T. Metger, *Single-Round Proofs of Quantumness from Knowledge Assumptions*: https://arxiv.org/abs/2405.15736
- E. Goldin, A. Lombardi, and T. Morimae, *Quantum Advantage has Few Complexity Implications*: https://arxiv.org/abs/2611.05303
- Z. Brakerski, P. Christiano, U. Mahadev, U. Vazirani, and T. Vidick, *A Cryptographic Test of Quantumness and Certifiable Randomness from a Single Quantum Device*: https://arxiv.org/abs/1804.00640
- M. Zhandry, *How to Record Quantum Queries, and Applications to Quantum Indifferentiability*: https://eprint.iacr.org/2018/276
- C. H. Bennett, E. Bernstein, G. Brassard, and U. Vazirani, *Strengths and Weaknesses of Quantum Computing*: https://arxiv.org/abs/quant-ph/9701001
- G. Alagic, A. M. Childs, A. B. Grilo, and S.-H. Hung, *Non-interactive classical verification of quantum computation*: https://arxiv.org/abs/1911.08101
- T. Morimae, Y. Shirakawa, and T. Yamakawa, *Cryptographic Characterization of Quantum Advantage*: https://arxiv.org/abs/2410.00499
- M. Barhoush and T. Morimae, *Separating Non-Interactive Classical Verification of Quantum Computation from Falsifiable Assumptions*: https://arxiv.org/abs/2602.18034
- K. Tomer and M. Zhandry, *On the Cryptographic Foundations of Interactive Quantum Advantage*: https://arxiv.org/abs/2510.05082
