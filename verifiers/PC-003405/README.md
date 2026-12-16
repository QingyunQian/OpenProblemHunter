# PC-3405 · Exact switched homodyne record equivalence and finite-budget TV witness from physical operators

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3405) · Closed-loop parameter identifiability and joint convergence in adaptive quantum filtering and feedback

## Scope

For two controlled diffusive models, certify either record equivalence under every common predictable policy in the chosen menu or a shortest weighted word and an explicit record-TV lower bound. In the four-level example neither control alone distinguishes the models. With switching the minimum cost is 13 and a seven-slot randomized schedule with recorded coins and duration at most 7h² achieves TV at least h^13/64 for every 0 < h ≤ 2^−30. The bound is conservative. This checks structural identifiability, without claiming online convergence or an optimal constant.

## Verification argument

The program accepts complex Hamiltonians, monitored and unobserved jump operators and preparation factors. It constructs the paired unnormalized filter and explores an exact weighted reachable basis. A time contrast and a bounded sine of a physical record increment realize the selected letters to leading order. Norm majorants and parity control all higher terms, giving a rigorous finite time and TV guarantee rather than just a formal coefficient.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

Both single-control submenus are separately checked. The four-state example has leading signed coefficient −8. A two-output example with a lost excitation jump gives cost 3 and coefficient −1/2. A changed imaginary jump invisible on the reachable span and a directly visible state change complete six positives. Fifteen rejections include false equivalence, incorrect cost in either direction, illicit control access and nonphysical input.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Issues #345 and #385 treat calibration and stabilization. Issue #1269 gives weighted reachability and an information theorem, with executable examples. This independent checker starts from physical operators and gives a signed-contrast construction with certified rational TV prefactors and step-size ranges for user-submitted models and restricted menus.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/1269
- https://github.com/OpenRSI-Foundation/physics-commons/issues/345
- https://github.com/OpenRSI-Foundation/physics-commons/issues/385
- https://github.com/renasagiri/pc3405-diffusive-record-word-equivalence/blob/44c380779ccd862a98be7daa05461df725faac91/README.md

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
