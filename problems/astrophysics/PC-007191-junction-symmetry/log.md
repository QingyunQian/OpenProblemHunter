# PC-7191 · Research Log

## Initial version & Revision 1 (29 December 2026)

[Revision-1 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12055#issuecomment-8175258232). Separated the entrainment-induced neutron junction source from the direct proton-pair flux-tube channel in Eqs. (16)–(17) and (24) of arXiv:2407.13686, and added parameter-sensitivity scaling in $(g, \epsilon, \lambda_L)$. (Initial and Revision-1 drafts assisted by OpenAI Codex, GPT-6 / GPT-6.3 Astra.)

## Revision 2 (30 December 2026)

[Revision-2 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12055#issuecomment-8193603833). Addressed the frequency-channel mismatch thoroughly by resolving both branches requested by the reviewer:

1. **Redid the headline and full sensitivity table with the neutron intervortex spacing $d_n$** (Channel 1, matching arXiv:2407.13686 Eq. 12 across triangular $m_n^*=0.9m_n$, triangular bare $m_n$, and square bare $m_n$ lattices, and across $\omega = v/d_n$, $2\pi v/d_n$, and second-harmonic $4\pi v/d_n$). Explicitly withdrew the erroneous $g \approx 0.09$ crossing (which rises to $g_{\mathrm{crit}} \approx 433$ at $2\pi v/d_n$ for $\epsilon=0.15, \lambda_L=228\,\mathrm{fm}$). Stated explicitly what this adds beyond Eq. (20) of arXiv:2407.13686: Eq. (20) computes only far-field vacuum electric-dipole radiation ($9.49 \times 10^{-4}\,\mathrm{W}$ at these scales) and does not bound local near-field Joule absorption in the conducting London medium (which can be $10^{12}$–$10^{15}\times$ larger), whereas our conductivity- and width-uniform bound closes that near-field loophole across the entire parameter range.
2. **Derived from first principles how moving proton flux tubes do modulate $\Delta\theta_n$ via Andreev–Bashkin entrainment backflow** across a neutron-depleted $S$–$P$ barrier (Channel 2). Solved the exact 2D Neumann/Robin Laplace boundary-value problem (verified by 2D finite differences), proved the uniform $L^\infty$ phase bound $|\Delta\theta_n^{(\mathrm{ft})}| \le \pi(m_n/m_p)|\alpha_n| \ll 1$, derived the UV-convergent closed-form all-harmonics Parseval ceiling ($\iint = \pi/8$), verified square and triangular lattices plus exact nonlinear $\sin(2\phi_0 + 2\Delta\theta_n)$ remainder on a $256\times 256$ grid, and demonstrated that this induced $\omega_\Phi$ backflow channel also remains orders of magnitude below stellar heating benchmarks.

Revision 2 conducted with Gemini 4 Neon (xhigh) in Antigravity; full redacted session trajectory attached in `trace/revision_2_trajectory_redacted.jsonl`.
