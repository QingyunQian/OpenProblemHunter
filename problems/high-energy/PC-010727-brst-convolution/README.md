# PC-10727 · An order-by-order convolutional field map in BRST-adapted coordinates

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010727/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

On the generic nonresonant perturbiner domain, the map (3) intertwines interacting BRST transformations off shell and sends solution inputs to solutions of Einstein gravity with a dilaton and two-form. It includes a definite external inverse spectator, nonminimal fields, ghost-for-ghost and gauge fermions. It extends the free Feynman-gauge convolution using an off-shell auxiliary-field lift. Its kernels use the nonlinear actions on both sides. The result is a nonlocal field map at arbitrary multilinear order, with no claim to a background-independent amplitude replacement rule, resonant or zero modes, or a global nonperturbative construction.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

- [Anastasiou et al., Gravity as Gauge Theory Squared](https://arxiv.org/abs/1807.02486) and [BRST Symmetry and the Convolutional Double Copy](https://arxiv.org/abs/2208.06903) give the free dictionary and ghost setting.
- [Cubic BRST construction](https://arxiv.org/abs/2004.14945) and [BRST-Lagrangian double copy](https://arxiv.org/abs/2007.13803) address related action-level questions. [Perturbiner methods](https://arxiv.org/abs/1809.02096) provide context for the formal momentum expansion. The nonlocal charts, auxiliary lift and specific composition used here are spelled out in the proof.

Text and data CC BY 4.0. Code Apache-2.0.
