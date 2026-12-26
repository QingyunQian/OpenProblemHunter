# Physics Commons Red-Team Challenge Verification Scripts & Trajectories (2026-12-26)

Contributor: `Qingyun Qian` (`https://github.com/QingyunQian`, `red-team`).

This directory archives the standalone reproducibility scripts (`verify.py`) and redacted AI session trajectories supporting the 18 Physics Commons `[Challenge]` reports submitted on 2026-12-26:

- **Founding & Card Audit Scripts:** `PC-10877`, `PC-12475`, `PC-13941`, `PC-14341`, `PC-14454`, `PC-15610`, `PC-5980`, `PC-6253`.
- **Redacted Trajectories:**
  - `trace/hunter1_session_trajectory_redacted.jsonl` (covers `PC-12946`, `PC-12475`, `PC-10877`, `PC-7036`, `PC-9720`, `PC-13941`, `PC-15610`, `PC-14341`, `PC-14454`, `PC-13977`).
  - `trace/hunter2_session_trajectory_redacted.jsonl` (covers `PC-282`, `PC-6253`, `PC-5980`, `PC-985`, `PC-4353`, `PC-6444`, `PC-90768`, `PC-90953`).

All scripts run deterministically with Python 3 (standard library, `numpy`/`scipy`, or `mpmath` as documented in each script header) and pass with exit code `0`.
