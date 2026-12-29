# PC-13190 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29, 05:51–05:54 UTC. Checked the properness and ellipticity clauses against the noncompact product quantization in Definitions 3.2 and 3.6, Appendix A.2 and Proposition 7.8 of Le Floch and Vũ Ngọc.
- Constructed the polynomial family on the Bargmann factor, inverted the radial moment formula and derived its compact-window mesh analytically. Used the same sphere operator on both sides.
- The verifier checks the exact symbol, mesh identity and three finite meshes. The proof controls all compact windows and all sufficiently large quantization indices.
- Tue Dec 29 05:54:50 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).
