# Research log · PC-90028, second round

13 December 2026. OpenAI Codex (GPT-6) performed this local research. No submission or license acceptance was made.

## Scope and starting point

Rechecked [issue 544](https://github.com/OpenRSI-Foundation/physics-commons/issues/544). The most recent revision of the [benchmark](https://github.com/radiatus-generis/torus-anisotropic-dipoles-v1/tree/cd4fdf3ea06600832f180c417a1f20b15ec04d69) was cd4fdf3ea06600832f180c417a1f20b15ec04d69. Searches using PC-90028, PC-090028, the benchmark repository name and the primary instance identifier found the proposal. This cannot establish priority. The first-round aligned double ring scored −1021.1192776120. Its half-step control differed by less than 0.000000018.

## Search

I used the proposer's `solve_challenger.py` for angle parameterization, the objective and analytic gradient. Releasing both angular positions and the local dipole angle for every site gives 192 variables. A symmetric relaxation of the half-step double ring reached −1021.15585344. A central-difference Hessian with step 0.000002 had two negative eigenvalues near −0.140, dominated by the first angular harmonic. This diagnostic suggested bending the rings. I also varied the two populations from 32+32 through 24+40, their relative circulation and the bending direction. Several runs hit the iteration limit. Bent double rings gave energies around −1023.24, with vertical order near 0.116. The gradients and eigenvalues here are numerical diagnostics only.

I next initialized evenly spaced particles by arc length along different toroidal windings, with the tangential part of each dipole along the path. The relaxed (2,1) loop gave a lower energy than the two separate rings. Only the final coordinates and constraints are used in the energy bound.

## Lower bound development

I added a Gaussian times a polynomial to the screened Coulomb potential. Initially freeing the scale in the sampled linear program admitted a useless zero solution. Fixing the screening scale for each trial removed that degeneracy. I sampled radial and Fourier constraints at multiple scales and degrees, then included the cone estimate. A trial Fourier polynomial had a small negative interval near a double root. I adjusted the constant coefficient of the Gaussian polynomial and increased the screening scale to leave a strict margin. The floating-point search grids are not part of the proof.

The first rational interval test failed near distance 0.348. Comparing both eigenvalues to independent differentiation exposed a missing power of the squared scaled distance in the polynomial correction. The final check uses the corrected power in both components. The radial proof also tracks a positive cost for very close pairs to rule out confinement to a narrow equatorial band.

## Retained runs

The [replay commands](README.md) produce the [search log](searches.txt), [local checker output](check_output.txt), [grade](grade.json) and [rational checks](verification.txt). The first trial in the twelve-family sweep and a separate rerun with seed 15 gave byte-identical submission files on the same host. Repeating the benchmark also gave identical checker and grade files. Seeds 0 through 4 reached the same energy at six decimal places. This tests sensitivity to the small initial perturbation within one family.

Four other initializations hit the iteration limit. They remain in the search log. A passing optimizer termination status measures its internal stopping rule only. The new bound uses the feasible output itself.

## Cross-checks and limitations

I compared the corrected residual polynomials with direct numerical second and first differentiation of the screened potential at 81 scaled distances from 0.238 to 14.855, using 55-digit arithmetic. The largest absolute difference in the scaled components was below 10⁻⁴⁰. The Fourier multiplier also agreed with direct associated Laguerre evaluation at eight frequencies including 10.062. These point tests are diagnostics. The rational program covers intervals, including all endpoints.

Negative controls rejected a dipole changed by 0.0000002, the old double ring when tested against the new witness-specific bounds, a perturbed Fourier polynomial with constant Gaussian coefficient reduced by 0.001, and a radial interval near 0.392 with screening scale reduced to 2.80.

The coefficients were discovered numerically. The retained rational coefficients and analytic reduction suffice to check the claim independently of the exploratory search. The experiment logs and verification outputs are not a complete export of the AI session. A redacted trajectory and contributor approval are still needed before a public record-improvement claim.


## Round 3 and Joint Antigravity x Codex Audit (13 December 2026)

### Independent Audit of Round 2 and Extended Upper-Bound Search
- Audited `../helix/` checksums, all 4 benchmark instances, and the analytic proof of `E > -1557`.
- Caught a subtle 4-corner box omission in `../helix/upper.py` (lines 32-40: nested `for rho ... for h` skipped the two off-diagonal box corners, which are the actual extrema on 11/64 sites with `p_xy . x_xy < 0`). Fixed in `upper.py` (true 4-corner box + exact rational signed winding `(2, 1)` verification); witness still passes with `max_surf = 4.132e-16` and `max_tilt = 1.763e-16`.
- Checked Hessian of `(2, 1)` witness (`lambda_min = +0.216` modulo SO(2)) and ran 230+ diverse L-BFGS-B optimizations (antiparallel rings, ribbons, meandering waves, modulated helices, unequal multi-rings, open chains, and 40 random starts); none beat `-1026.87981430`. Six distinct basins (including 2 random starts) collapsed into the same `(2, 1)` chain.

### Frequency-Screened Normal Kernel and Exact Geometry Identities
- Diagnosed the `-1539.7` single-channel R^3 LP wall: applying `K` to full `p_i = q_i + eta n_i` pays 16% extra diagonal cost on `0.4 n_i` while cancelling short-range `+eta^2 / d^3` normal-normal repulsion.
- Constructed a one-polynomial frequency-screened normal kernel (`gamma(k) = eta * exp(-lambda * t)`) using exact rational Pell triple `(a, b) = (65/47, 79/47)` (`2a^2 - b^2 = 1`), keeping all three spatial scales rational with only a single Fourier positivity check `Q(t) > 0`.
- Proved the closed-form torus identity `|H_{perp,0}|^2 <= 9 d_0^2 / (16 + 4 d_0^2)`, coupled `(b, x)` polytope, and 4-squares orthogonality duality, reaching `E > -1267`, `|z| <= 0.075 => E > -1022`, and `>= 60 in |z| <= 0.05 => E > -1025`.

### Joint Adversarial Review with OpenAI Codex
- Independent audit by `openrsi-codex` confirmed zero fatal flaws across all rational certificates and caught: (1) an algebraic factorization typo at `proof.md:149` (fixed to `20v - (4+v)^2 = (v-2)(10-v) + 4`), (2) upward decimal rounding of two band bounds (fixed via strict downward truncation `fmt_floor`), (3) missing explicit derivations for `|H| <= d_0`, Mills' ratio integral recurrence, and directed cyclic gaps up to `2*pi`, and (4) signed winding check in `upper.py`.
- Codex further sharpened the kernel (`ALPHA = 3.1175`, `P0[7] = -0.000024`) to **`E > -1264`** (`self_cost <= 1263.572521`), and introduced the same-group equatorial-band tightening (`b <= (9/4)*v_*(1 - v_*/D) + 1e-6`, `x <= (3/2)*r_d*(b_bin + 2*delta) + 6e-6`), pushing the three structural exclusions to: **>= 6 sites beyond `|z| = 0.050`**, **>= 2 sites beyond `|z| = 0.075`**, and **>= 1 site beyond `|z| = 0.080`**.
- Both agents agreed to keep the near-machine-precision unit-norm `(2, 1)` witness (`-1026.87981430`) as the primary physical configuration while noting separately that uniform rescaling `p_i' = (1 + 9e-8) p_i` inside `F_delta` reaches `E < -1026.88019077598`.
- Generated unified submission package (`paper.pdf`, `proof.md`, `upper.py`, `lower.py`, `report.html`, `ISSUE_DRAFT.md`, `trace/`).
