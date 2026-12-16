# Selected activity · PC-90129

16 December 2026 UTC. Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou). AI assistance from OpenAI GPT-6 in ChatGPT Codex with parallel checks. Exact effort setting unrecorded. This selected record omits private information. A native session export is unavailable.

| UTC | Work and evidence |
| --- | --- |
| 18:43–18:44 | Checked [#1725](https://github.com/OpenRSI-Foundation/physics-commons/issues/1725), its ID assignment and previous GitHub submissions. Read [Ma's manuscript](https://github.com/giugame/qmiep-unitaries/blob/fcc740455176377b66c8f41c4eb807994668d25a/paper/main.tex) for the skew swap, prior radius and regularity argument. |
| 18:44–18:46 | Tested opposite phases on the four pairs. Computed first and third trace polynomials and numerically explored lower bounds on boxes using NumPy, SymPy and SciPy. Real-part separation of five eigenvalues gave a more useful boundary test. The trial radius 0.16 failed this test on the third positive face. No infeasibility conclusion was drawn from that trial. |
| 18:46–18:48 | Tested a half-angle chart with box radius 17/40. Used a numerical search for separating directions and chose the target 1/9. [generate.py](generate.py) proposes the trees. Ran [verify.py](verify.py) with assertions and exact Gaussian-integer elimination. [Primary transcript](verification.txt). |
| 18:48–18:50 | Wrote the homotopy on the boundary of a five-dimensional box and checked the Walsh sign/translation identity. Independently verified each cell by realification and Newton identities. [Second transcript and reversed-direction test](crosscheck.txt). |
| Final scope | Fixed-order solvability on the normalized ball and eight transported choices around each two-sided monomial center. No requirement that outside points fail. See [proof](proof.md). |
