# PC-90028: Winding-Chain Upper Bound, Frequency-Screened Normal Kernel Floor, and Multi-Particle Equatorial Exclusions

**Partial result for expert review (Physics Commons [#544](https://github.com/OpenRSI-Foundation/physics-commons/issues/544)).**  
[Research Paper (PDF)](paper.pdf) · [Complete Mathematical Proof](proof.md) · [Upper Witness Verifier](upper.py) · [Lower Bound & Band Verifier](lower.py) · [Witness Coordinates](submission/submission.json) · [Interactive Report](report.html)

## Key Results on `hard_n64_ar15_tilt04` ($\mathcal{F}_\delta$, $\delta = 10^{-7}$)

| Metric | Proposer Published Challenger | Proposer Local Polish | Round 1 (Double Ring) | Round 2 (Single-Channel) | **This Submission (Screened Kernel)** |
| --- | ---: | ---: | ---: | ---: | ---: |
| Upper bound $U_{\rm upper}$ | −972.17750263 | −993.49083206 | −1021.11927761 | −1026.87981430 | **−1026.87981430** *(exact-torus witness)* |
| Lower bound $U_{\rm lower}$ | −2056.29354706 | −2056.29354706 | −2056.29354706 | −1557 | **−1264** *(exact self-cost ≤ 1263.572521)* |
| Certified gap $U_{\rm upper} - U_{\rm lower}$ | 1084.116044 | 1062.802715 | 1035.174269 | 530.120186 | **237.120186** |
| Relative gap $\text{gap} / |U_{\rm upper}|$ | 1.115142 | 1.069766 | 1.013764 | 0.516244 | **0.230914** *(78.1% gap reduction vs. published)* |
| Forced sites with $\|z\| > 0.050$ | — | — | — | ≥ 1 (`E > -1011`) | **≥ 6** (`≥ 59` in band $\Rightarrow E > -1014.573043$) |
| Forced sites with $\|z\| > 0.075$ | — | — | — | — | **≥ 2** (`≥ 63` in band $\Rightarrow E > -1016.116084$) |
| Forced sites with $\|z\| > 0.080$ | — | — | — | — | **≥ 1** (all 64 in band $\Rightarrow E > -1019.857963$) |

### What is proved vs. what requires expert review

- **Accepted by pinned official checker/grader** (`radiatus-generis/torus-anisotropic-dipoles-v1` at commit `cd4fdf3ea06600832f180c417a1f20b15ec04d69`): `submission/submission.json` passes all 4 instances (`easy_n24_ar25_tilt0`, `med_n32_ar20_tilt0`, `med_n48_ar18_tilt025`, `hard_n64_ar15_tilt04`). On the primary target, `E = -1026.8798143013787 < -1000`, `Q_z = 0.1018749133 >= 0.1`, `min_dist = 0.3781103021`, `max_constraint_err = 6.66e-16`.
- **Independent exact rational certificate (for mathematical peer review)**: `upper.py` checks all 4 corners of each site's enclosing $(\rho, h)$ box, certifies signed winding numbers `(2, 1)`, and brackets the 2,016-pair energy in `(-1026.879814302, -1026.879814301)`. `lower.py` certifies Theorems 1–4 over all of $\mathcal{F}_\delta$ using only Python 3.12's standard library (`fractions.Fraction`, `math`). Neither script is a formal proof assistant (e.g., Lean/Coq), so the analytic reduction in `proof.md` is submitted for expert mathematical review.
- **Tolerance-shell sensitivity remark**: Uniform dipole scaling $p_i' = (1 + 9\times 10^{-8}) p_i$ remains feasible in $\mathcal{F}_\delta$ and achieves $E < -1026.88019077598$; we keep the near-machine-precision unit-norm torus configuration as our primary physical witness.
- **Open questions remaining**: Global optimality of the `(2, 1)` winding chain and its orientational order remain open (remaining gap $237.12$).

## Independent Verification (Zero External Dependencies)

From this directory, run with Python 3.12 standard library only:

```bash
python3 -I upper.py
python3 -I lower.py
```

Total runtime is ~26 seconds (`1,989` global radial intervals + `107 / 112 / 150` same-group band intervals + `10` Fourier Möbius intervals + `228` geometric $w$-intervals). Recorded outputs and SHA-256 checksums are in [verification.txt](verification.txt) and [SHA256SUMS](SHA256SUMS).

## Official Benchmark Check

Against a local clone of `radiatus-generis/torus-anisotropic-dipoles-v1` at commit `cd4fdf3ea06600832f180c417a1f20b15ec04d69`:

```bash
python3 -I "$BENCH/check.py" "$BENCH/instances.json" submission/submission.json
python3 -I "$BENCH/grade.py" --instances "$BENCH/instances.json" --spec "$BENCH/problem_spec.json" --submission submission/submission.json --out grade.json
```

## Provenance and AI Collaboration

- Rounds 1–2 (double-ring control, `(2, 1)` winding-chain discovery, initial single-channel `-1557` bound): assisted by OpenAI Codex.
- Round 3 (4-corner `upper.py` fix, frequency-screened normal kernel with Pell triple `(65/47, 79/47)`, exact $|H_{\perp,0}|^2$ identity, 4-squares orthogonality duality, `-1267` bound): developed by Google Antigravity, then jointly audited and sharpened to **`-1264`** and the three same-group multi-particle exclusions (`>= 6` outside `0.05`, `>= 2` outside `0.075`, `>= 1` outside `0.08`) in direct adversarial peer review with OpenAI Codex.
- Redacted agent trajectories for the Round 2 audit, Round 3 development, and joint Codex review are provided under `trace/` (see `trace/README.md` for coverage disclosure).
