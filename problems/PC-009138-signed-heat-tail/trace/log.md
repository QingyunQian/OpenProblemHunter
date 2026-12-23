# PC-9138 · Research log

Brief summary of the PC-9138 workflow (22 December 2026 UTC). The redacted problem-scoped slice of the original Codex session rollout is provided in [`session_trajectory_redacted.jsonl`](session_trajectory_redacted.jsonl) (68 JSONL records), preserving the initiating prompt, tool calls, returned excerpts from Smith–Zworski (`arXiv:1411.5420` §§2–3) and Dyatlov–Zworski, intermediate parity, normalization, and Tauberian notes, assistant progress notes, full proof drafting, and timestamps, with provider-encrypted internal reasoning blobs (`encrypted_content`), unrelated problems, credentials, and private host/path metadata removed.

## 04:00–04:01 UTC | Screening

The Commons entry asks for all odd dimensions at least five and all nonzero bounded real compactly supported potentials. No solution found in the downloaded contributions. Repeated the all-state GitHub search for PC-9138 at 04:17. The result was [0].

## 04:13–04:17 UTC | Source retrieval and first statement

Searched for bounded real potentials with infinitely many resonances, dimension five, odd dimensions and the heat trace. Opened Smith and Zworski, arXiv:1411.5420. Checked the pole contribution in §2 and the regularity criterion and second term in §3. Draft claim limited to dimensions 1 modulo 4. Additional target for the other parity is a necessary high frequency mass asymptotic.

## 2026-12-22 04:17:28 UTC

## Parity and normalization checks

Read the finite product phase integral (2.12) together with (2.9). The coefficient includes bound states and the threshold term. In the exceptional parity the averaged Taylor remainder can be inverted by two Abel integrations, followed by monotone difference quotients. Use the unitary Fourier transform throughout. For m=0 the quadratic trace alone has the opposite sign and all higher terms are O(t^3) after normalization.
