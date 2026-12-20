# PC-90481 · Two improved joint Toffoli bounds

[Problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/3692) · [Verification output](output.txt) · [Timestamped computational excerpts](trace/events.jsonl)

Each JSON contains one injective 11-bit codebook and both circuits. The objective is $12M+6I$. We reduce it by 198 and 252 respectively. Both exact minima remain open.

| Group | Prior M, I | Prior cost | New M, I | New cost | Reduction |
|---|---|---|---|---|---|
| [Σ(216×3), order 648](order648.json) | 57, 28 | 852 | 43, 23 | **654** | 23.24% |
| [Σ(360×3), order 1080](order1080.json) | 168, 107 | 2658 | 153, 95 | **2406** | 9.48% |

| Order | Primitive | Instructions | Ancillas | MX records |
|---|---|---|---|---|
| 648 | Left multiply | 474 | 16 | 21 |
| 648 | Invert | 195 | 7 | 7 |
| 1080 | Left multiply | 1767 | 34 | 36 |
| 1080 | Invert | 1151 | 33 | 47 |

## Removing a dependent product

Consider the Boolean function of each wire on the valid basis inputs only. In this model measurement records control diagonal phases, so they never change those bit functions. Let $p_i=x_i y_i$ be the control product at CCX number $i$. Start an elimination basis with the constant one and the input functions. Scan the CCXs in order, retaining $p_i$ precisely when it enlarges the span. For every dependent product, elimination supplies

$$p_i=c_i+\sum_j b_{ij}\,\mathrm{input}_j+\sum_{h<i,\ h\ {\rm retained}} d_{ih}p_h\pmod2.$$

Reserve one clean wire per dependent product. Initialize it with the affine input terms using X and CX. Whenever it needs $p_h$ from a retained CCX, XOR the CCX target into that wire both immediately before and immediately after the retained gate. Those two CXs contribute exactly the target difference $p_h$. They leave all original wires untouched.

At a dependent gate the reserved wire now holds exactly $p_i$. XOR it into the original target, measure the reserved wire by MX, apply PCZ on the two original controls conditioned on the new outcome being one, and reset the reserved wire. The measurement sign on outcome $m$ is $(-1)^{mp_i}$ and the PCZ supplies precisely the same sign, cancelling it. The target differs from both controls, so the controls are still available. We monotonically renumber the old measurement records and all their uses. Induction preserves the original wires on every valid input, and each new record has uniform probability with zero residual phase. Linearity gives the required action on coherent superpositions. This construction trades additional clean wires, Clifford operations and readouts for fewer CCXs.

For example, the small multiplication circuit's zero-based instructions 1 and 40 have identical products, despite intervening operations. The substitution also exploits dependencies with more than two terms, such as the product at instruction 25 equalling the XOR of input bit 12 with the products at instructions 5 and 18.

## Reproduction

Run the following with Bash, curl, GNU core utilities and standard Python 3.12 with assertions enabled.

~~~sh
bash replay.sh
~~~

The script loads four public inputs by URL, checks their SHA-256 digests and works in a fresh temporary directory. [build.py](build.py) constructs both circuits and the script compares them byte for byte with the certificates. [verify.py](verify.py) uses only those certificates and the [QArena group tables](https://qarena.ai/b/crystalsu3/files). It enumerates all 419,904 and 1,166,400 ordered pairs and all 648 and 1,080 inversions, including the retained first register, workspace, wire discipline and classical controls.

For each valid input the branch sign exponent is affine in the MX records. The verifier stores one bit vector for the constant coefficient and one for each record. Measuring a wire adds its bit vector to its record coefficient. A parity-conditioned Z or CZ adds the phase predicate to the listed coefficients and, for a zero condition, to the constant term. Each final coefficient must be constant across all valid inputs. This checks all branches exactly. The negative controls remove a phase correction and must be rejected. No QArena submission or official verifier verdict is claimed.

## Attribution and licenses

The starting circuits and encodings are by **grayarealabs**, copyright 2026, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Our JSON files adapt those circuits by the substitution above, adding measurements and resetting new workspace. The encodings are unchanged. The original submissions are [QArena #21](https://qarena.ai/b/crystalsu3/s/21) for 648 ([license](https://qarena.ai/a/4796.json.license)) and [QArena #20](https://qarena.ai/b/crystalsu3/s/20) for 1080 ([license](https://qarena.ai/a/4795.json.license)). The modified files remain under CC BY 4.0. Source digests and the public table locations are specified in [replay.sh](replay.sh).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and data CC BY 4.0. Code Apache-2.0.
