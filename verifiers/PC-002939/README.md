# PC-2939 · Certified finite passive CSS lifetimes with optimal recovery and locally thermal Pauli jumps

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2939) · Optimal lifetime exponent for a bounded-local-dimension three-dimensional quantum memory

## Scope

For a supplied three-dimensional finite CSS memory encoding one qubit, the checker proves a strict lifetime bracket at a stated entanglement fidelity. It uses a specified local Metropolis semigroup and optimal unrestricted final recovery. A 15-site example at inverse temperature ln(16) crosses fidelity 9/10 strictly between times 66174841 and 66174842 in units of one proposal per site and Pauli type. This is a finite control with highly redundant checks. No lifetime exponent or asymptotic improvement is claimed.

## Verification argument

Quotient each pure sector by stabilizers and lump states using verified Hamiltonian symmetries. Pair orbits by logical translation to compute the optimal Bell recovery probability. An exact integer lower enclosure of a Poisson mixture followed by downward-rounded repeated squaring bounds the transition matrix. Missing probability mass yields the upper enclosure, and monotonicity under time composition gives the lifetime bracket.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

The punctured four-bit-vector example reduces 2048 and 32 quotient states to 14 and 4 orbits. Changing the temperature produces a separate positive bracket. A cube control agrees with the full uncompressed chain at higher precision, and an independent free-spin formula gives a further check. Fifteen rejections include both incorrect sides of the narrow crossing, a changed temperature, a false symmetry and invalid geometry.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

No submission directly addressing PC-2939 was found in the repository search. The paper of Balasubramanian, Davydova and Lin gives the motivating asymptotic setting. This verifier treats finite blocks under the specified bath, without assuming their construction or theorem.

- https://arxiv.org/abs/2605.10943

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
