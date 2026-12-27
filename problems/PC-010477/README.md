# PC-10477 · Ternary obstructions and bounds of 25 or 13 real mutually unbiased bases in dimension 144

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10477) · partial result

A complete family of 73 real mutually unbiased bases would generate a ternary self-dual code of minimum distance at least 15 for every reference basis. A subcode of dimension at least 14 supported on 36 coordinates gives at most 71 bases. For dimension 18 the bound drops to 25, and to 13 when that subcode has no weight-six word. In particular the last two bounds apply to a single transition equivalent to $(A_4\otimes B_{36})/12$ with ternary rank 18 for the second factor, testing the weight condition on its column or row code. All order-36 skew Hadamard factors have this rank.

This rules out saturation from a class of starting pairs in the first unresolved dimension, allowing all remaining bases to be arbitrary. The proof also supplies a necessary condition for unrestricted saturation when the dimension is divisible by nine but not by 27.

I do not exclude all configurations in dimension 144 or answer the existence question in arbitrary dimensions. The bound of 13 is conditional on the stated minimum-distance test.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivations and checks. Exploratory linear programming used SciPy. Only the Python standard library is needed for verification. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no previous Commons submission under either identifier. Harada and Kharaghani previously connected unbiased Hadamards of orders 36 and 144 with ternary codes. I could access their public resources but not the entire publisher text. I make no priority claim for the code correspondence. The present bounds use the joint span, the fourth moment and a five-column obstruction.

[Harada and Kharaghani on ternary codes](https://doi.org/10.1007/s00373-025-02912-x), [Harada on length 36](https://arxiv.org/pdf/2412.04795), [Araya et al. on skew Hadamards](https://arxiv.org/abs/2402.11074), [Boykin et al.](https://arxiv.org/abs/quant-ph/0502024), [McNulty and Weigert, Section 9.1](https://arxiv.org/pdf/2410.23997).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
