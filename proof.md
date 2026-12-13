# PC-90028: Winding-Chain Upper Bound, Frequency-Screened Normal Kernel Floor, and Multi-Particle Equatorial Exclusions

This document provides the complete, self-contained mathematical proof verified in exact rational arithmetic by `lower.py` and `upper.py` (Python 3.12 standard library only) for the primary benchmark instance `hard_n64_ar15_tilt04` of Physics Commons problem **PC-90028** (`OpenRSI-Foundation/physics-commons#544`).

## Problem Setting and Tolerance Shell

Fix $N = 64$, major radius $R = 3/2$, minor radius $r = 1$, normal tilt $\eta = 2/5$, hard minimum separation $d_{\min} = 0.08$, soft-core repulsion strength $\lambda_{\rm rep} = 1/20$, and uniform feasibility tolerance $\delta = 10^{-7}$. A configuration $(x, p) = \{(x_i, p_i)\}_{i=1}^{64}$ lies in the tolerance-based feasible set $\mathcal{F}_\delta$ if:

1. **Tubular shell**: $|h_i - 1| \le \delta$, where $\rho_i = \sqrt{x_{i,x}^2 + x_{i,y}^2} > 0$ and $h_i = \sqrt{(\rho_i - R)^2 + x_{i,z}^2}$.
2. **Unit norm**: $||p_i| - 1| \le \delta$, so $|p_i| \le M := 1 + \delta$.
3. **Conical normal projection**: $|p_i \cdot n_i - \eta| \le \delta$, where $n_i = \frac{1}{h_i}\bigl(\frac{\rho_i - R}{\rho_i} x_{i,x},\, \frac{\rho_i - R}{\rho_i} x_{i,y},\, x_{i,z}\bigr)$ is the exact unit outward tubular normal.
4. **Hard separation**: $d_{ij} = |x_i - x_j| \ge d_{\min} - \delta = 0.0799999$ for all $i \ne j$.

Every site satisfies $\rho_i \ge R - h_i \ge 0.5 - \delta > 0$ and $|x_i|^2 = \rho_i^2 + x_{i,z}^2 = R^2 + 2R(\rho_i - R) + h_i^2 \le (R + h_i)^2 \le (2.5 + \delta)^2$, whence $d_{ij} \le 2(R + 1 + \delta) = 5.0000002$. Projecting any $x_i \in \mathcal{F}_\delta$ along $n_i$ onto the exact unit tube ($h = 1$) moves each point by $|1 - h_i| \le \delta$, so projected chords satisfy $d_0 \ge d - 2\delta \ge 0.0799997 > 0$.

The total energy is
$$
E(x, p) = \sum_{1 \le i < j \le 64} \left(p_i^T D(x_i - x_j) p_j + \frac{1}{20 d_{ij}^6}\right), \qquad D(r) = \frac{I - 3 e e^T}{|r|^3},\quad e = \frac{r}{|r|}.
$$

## Summary of Certified Results

All decimal lower bounds below are rounded strictly **downward** (toward $-\infty$); exact rational values are printed by `lower.py`.

1. **Upper witness (`upper.py`, rigorous rational 4-corner box + signed winding check)**:
   The stored 64-site `(2, 1)` winding chain in `submission/submission.json` satisfies all constraints with `max_surf = 4.132e-16 < 1e-13`, `max_tilt = 1.763e-16 < 1e-13`, `0.1018749 < Q_z < 0.1018750`, signed winding numbers $(2, 1)$, and rigorous rational energy enclosure
   $$
   -1026.879814302 < E_{\rm witness} < -1026.879814301.
   $$
   *Remark on tolerance sensitivity:* Within the official tolerance shell $\mathcal{F}_\delta$, uniform rescaling $p_i' = (1 + 9\times 10^{-8}) p_i$ remains feasible (since $|p_i' \cdot n_i - 0.4| < 4\times 10^{-8} < \delta$) and lowers the energy to $E < -1026.88019077598$. We retain the near-machine-precision unit-norm torus configuration as our primary physical witness and report the rescaling bound separately.
2. **Theorem 1 (Global energy floor on $\mathcal{F}_\delta$)**:
   $$
   E(x, p) > -1264 \qquad (\text{exact self-cost} \le 1263.572521 < 1264).
   $$
   Together with $E_{\min} < -1026.879814301$, this narrows the certified optimality interval to width **$237.120186$** (relative gap $(U_{\rm upper} - U_{\rm lower})/|U_{\rm upper}| < 0.230914$), compared to width **$1084.116044$** for the proposer's published challenger (`-972.177503` vs `-2056.293547`, a **78.1%** reduction), width **$1062.802715$** for the proposer's locally polished challenger (`-993.490832` vs `-2056.293547`, a **77.7%** reduction), and width **$530.120186$** for our earlier single-channel bound (`-1557`, a **55.3%** further reduction).
3. **Theorem 2 (Six-particle escape from $|z| \le 0.050$)**:
   If $59$ or more dipoles lie in $|z| \le 0.050$, then
   $$
   E(x, p) > -\frac{25364326053543}{25000000000} > -1014.573043 > -1026.879814301.
   $$
   Hence every global minimizer on $\mathcal{F}_\delta$ has **at least 6 sites** with $|z| > 0.050$. For all $64$ sites in $|z| \le 0.050$, the same certified envelope yields $E > -710.573043$ (vs. $-1011$ for the single-channel bound).
4. **Theorem 3 (Two-particle escape from $|z| \le 0.075$)**:
   If $63$ or more dipoles lie in $|z| \le 0.075$, then
   $$
   E(x, p) > -\frac{25402902081919}{25000000000} > -1016.116084 > -1026.879814301.
   $$
   Hence every global minimizer on $\mathcal{F}_\delta$ has **at least 2 sites** with $|z| > 0.075$.
5. **Theorem 4 (60% wider equatorial-band exclusion, $|z| \le 0.080$)**:
   If all $64$ dipoles lie in $|z| \le 0.080$, then
   $$
   E(x, p) > -\frac{25496449054181}{25000000000} > -1019.857963 > -1026.879814301.
   $$
   Hence every global minimizer on $\mathcal{F}_\delta$ has **at least 1 site** with $|z| > 0.080$.

---

## 1. Tangent-Normal Decomposition and Tolerance-Shell Mismatch

For each site $i$, set $\eta_i = p_i \cdot n_i$ and split $p_i$ orthogonally into tangent and normal parts:
$$
q_i = p_i - \eta_i n_i, \qquad q_i \cdot n_i = 0 \text{ identically}.
$$
On $\mathcal{F}_\delta$, $\eta_i \ge \eta - \delta > 0$, so
$$
|q_i|^2 = |p_i|^2 - \eta_i^2 \le M^2 - (\eta - \delta)^2 =: Q^2, \qquad |q_i| \le Q < Q_{\rm HI} = 0.9165153.
$$
Set $\tilde{p}_i = q_i + \eta n_i$ and $\Delta p_i = p_i - \tilde{p}_i = (\eta_i - \eta) n_i$, with $|\Delta p_i| \le \delta$. Writing $\tilde{p}_i = p_i - \Delta p_i$ gives
$$
p_i^T D(r) p_j - \tilde{p}_i^T D(r) \tilde{p}_j = \Delta p_i^T D(r) p_j + p_i^T D(r) \Delta p_j - \Delta p_i^T D(r) \Delta p_j.
$$
Since $\|D(r)\|_{\rm op} = 2/d^3$ and $|p_i|, |p_j| \le M$,
$$
p_i^T D(x_i - x_j) p_j \ge \tilde{p}_i^T D(x_i - x_j) \tilde{p}_j - \frac{2(2\delta M + \delta^2)}{d_{ij}^3} > \tilde{p}_i^T D(x_i - x_j) \tilde{p}_j - \frac{\varepsilon_3}{d_{ij}^3},
$$
with $\varepsilon_3 = 4.000001 \times 10^{-7}$.

---

## 2. One-Polynomial Frequency-Screened Normal Kernel

Set $\alpha_0 = 3.1175$, $t = |k|^2 / (4\alpha_0^2)$, and define the radial scalar potential
$$
f_0(r) = \frac{\operatorname{erf}(\alpha_0 r)}{r} + \frac{\alpha_0}{\sqrt{\pi}} e^{-\alpha_0^2 r^2} P_0(\alpha_0^2 r^2), \qquad P_0(y) = \sum_{j=0}^{8} c_j y^j,
$$
with exact decimal coefficients
$$
\begin{aligned}
(c_0,\dots,c_8) = (&0.589020296,\,-0.0851245803,\,-0.0220418197,\,-0.00193131481,\,0.00333587536,\\
                   &-0.000877044451,\,0.000188251249,\,-0.000024,\,0.00000113161303).
\end{aligned}
$$
Its 3D Fourier transform (with phase $e^{-i k \cdot x}$) is
$$
\widehat{f_0}(k) = \frac{\pi e^{-t}}{\alpha_0^2 t}\, Q(t), \qquad Q(t) = 1 + t \sum_{j=0}^{8} c_j\, j!\, L_j^{1/2}(t).
$$
Introducing Gaussian high-frequency screening $\gamma(k) = \eta\, e^{-\lambda t}$ on the normal channel yields, whenever $Q(t) > 0$ for all $t \ge 0$, the positive semidefinite quadratic form
$$
\sum_{i,j=1}^{64} \mathcal{K}_{ij} := \frac{1}{(2\pi)^3} \int_{\mathbb{R}^3} \widehat{f_0}(k)\,\left|\sum_{j=1}^{64} k \cdot \bigl(q_j + \gamma(k) n_j\bigr)\, e^{i k \cdot x_j}\right|^2 dk \ge 0.
$$
Expanding the square gives three tensor channels $K_s(r) = -\nabla^2 f_s(r)$ ($s \in \{0, 1, 2\}$):
$$
\mathcal{K}_{ij} = q_i^T K_0(r_{ij}) q_j + \eta\, q_i^T K_1(r_{ij}) n_j + \eta\, n_i^T K_1(r_{ij}) q_j + \eta^2\, n_i^T K_2(r_{ij}) n_j,
$$
where $\widehat{f_s}(k) = e^{-s\lambda t} \widehat{f_0}(k)$.

Using the exact rational Pell triple $(a, b) = (65/47,\, 79/47)$ satisfying $2 a^2 - b^2 = 1$,
$$
\lambda = a^2 - 1 = \frac{2016}{2209}, \qquad 1 + \lambda = a^2, \qquad 1 + 2\lambda = b^2, \qquad \alpha_1 = \frac{\alpha_0}{a}, \qquad \alpha_2 = \frac{\alpha_0}{b},
$$
all three spatial scales $\alpha_0, \alpha_1, \alpha_2$ are exact rationals. Setting $t_s = |k|^2 / (4\alpha_s^2) = (1 + s\lambda) t$ gives
$$
\widehat{f_s}(k) = \frac{\pi e^{-t_s}}{\alpha_s^2 t_s}\left(1 + t_s \cdot \frac{1}{1+s\lambda}\sum_{j=0}^{8} c_j j!\, L_j^{1/2}\!\left(\frac{t_s}{1+s\lambda}\right)\right).
$$
Exact rational triangular back-substitution in the $\{m!\, L_m^{1/2}(t_s)\}_{m=0}^8$ basis produces exact rational degree-8 polynomials $P_1, P_2$ such that $f_s(r) = \operatorname{erf}(\alpha_s r)/r + (\alpha_s/\sqrt{\pi}) e^{-\alpha_s^2 r^2} P_s(\alpha_s^2 r^2)$. Thus **one** positivity certificate ($Q(t) > 0$ on $[0, \infty)$) guarantees positive semidefiniteness of the entire three-channel kernel. `lower.py` verifies all positive coefficients of $Q(24 + s)$ and positive Möbius-Bernstein coefficients of $(1+s)^9 Q((a+bs)/(1+s))$ over 10 intervals covering $[0, 24]$.

### Exact diagonal self-cost

At $r = 0$, $K_s(0) = k_0^{(s)} I$ with $k_0^{(s)} = \frac{\alpha_s^3}{\sqrt{\pi}}\bigl(\frac{4}{3} + 2 c_0^{(s)} - 2 c_1^{(s)}\bigr) > 0$. Because $q_i \cdot n_i = 0$ identically, the $qn$ diagonal term vanishes identically. Removing the diagonal and counting unordered pairs once yields
$$
\sum_{1 \le i < j \le 64} \mathcal{K}_{ij} \ge -\frac{1}{2}\sum_{i=1}^{64}\bigl(|q_i|^2 k_0^{(0)} + \eta^2 k_0^{(2)}\bigr) \ge -32\bigl(Q^2 k_0^{(0)} + \eta^2 k_0^{(2)}\bigr) > -1263.572521 > -1264.
$$

---

## 3. Sharp Torus Geometry, Coupled Polytope, and Same-Group Band Lemma

Project $x_i, x_j \in \mathcal{F}_\delta$ along their normals to $x_{i,0}, x_{j,0}$ on the exact unit tube ($h = 1$), preserving both $n_i$ and $n_j$. Let $d_0 = |x_{i,0} - x_{j,0}| \le d + 2\delta$, $e_0 = (x_{i,0} - x_{j,0})/d_0$, $N = \frac{1}{2}(n_i + n_j)$, $H = \frac{1}{2}(n_i - n_j)$, and $H_{\perp,0} = H - (H\cdot e_0) e_0$. Write $\rho_{k,0} = R + \cos\theta_k$, $C = \cos(\phi_1 - \phi_2)$, $l = (\theta_1 - \theta_2)/2$, $m = (\theta_1 + \theta_2)/2$, $v = 4\sin^2 l \in [0, 4]$, $c = |\cos l| = \sqrt{1 - v/4}$, and $w = |\cos m| \in [0, 1]$.

### Lemma 1 (Exact identities, $|H| \le d_0$, and global $|H_{\perp,0}|^2$ bound)

Rotating so $\phi_1 = 0, \phi_2 = \Delta\phi$ gives directly
$$
\begin{aligned}
d_0^2 &= v + 2\rho_{1,0}\rho_{2,0}(1 - C), \\
4|H|^2 &= v + 2\cos\theta_1\cos\theta_2(1 - C), \\
2 d_0 (H\cdot e_0) &= v + \bigl(R(\cos\theta_1 + \cos\theta_2) + 2\cos\theta_1\cos\theta_2\bigr)(1 - C).
\end{aligned}
$$
First, since $|\cos\theta_1\cos\theta_2| \le 1$ and $\rho_{1,0}\rho_{2,0} \ge (R - 1)^2 = \frac{1}{4}$,
$$
4|H|^2 \le v + 2(1 - C) \le 4 v + 8\rho_{1,0}\rho_{2,0}(1 - C) = 4 d_0^2 \implies |H| \le \min(1, d_0).
$$
Second, substituting $\rho_{1,0}\rho_{2,0} = R^2 + R(\cos\theta_1 + \cos\theta_2) + \cos\theta_1\cos\theta_2$ into $4 d_0^2 |H_{\perp,0}|^2 = (4|H|^2) d_0^2 - (2 d_0 H\cdot e_0)^2$ cancels all cross terms identically:
$$
4 d_0^2 |H_{\perp,0}|^2 = 2 R^2 v(1 - C) - R^2(\cos\theta_1 - \cos\theta_2)^2(1 - C)^2 \le 2 R^2 v(1 - C) = \frac{R^2}{\rho_{1,0}\rho_{2,0}}\,v(d_0^2 - v).
$$
Rewriting $\rho_{1,0}\rho_{2,0} = (\cos l + R\cos m)^2 + (R^2 - 1)\sin^2 m = (\cos m + R c)^2 + \frac{5}{4}(1 - c^2)$ (absorbing $\operatorname{sgn}(\cos l)$ into $\cos m \in [-1, 1]$):
- If $c \ge 2/3$, then $R c \ge 1$, so the minimum over $\cos m \in [-1, 1]$ occurs at $\cos m = -1$:
  $$
  \rho_{1,0}\rho_{2,0} \ge (R - c)^2 = \left(\frac{3}{2} - \sqrt{1 - \frac{v}{4}}\right)^2 \ge \left(\frac{1}{2} + \frac{v}{8}\right)^2 = \frac{(4 + v)^2}{64},
  $$
  using $\sqrt{1 - v/4} \le 1 - v/8$ on $[0, 4]$.
- If $c < 2/3$ (so $v = 4(1 - c^2) \in (20/9,\, 4]$), the unconstrained minimum at $\cos m = -R c$ gives
  $$
  \rho_{1,0}\rho_{2,0} \ge \frac{5}{4}(1 - c^2) = \frac{5 v}{16} = \frac{20 v}{64} > \frac{(4 + v)^2}{64},
  $$
  since $20 v - (4 + v)^2 = -v^2 + 12 v - 16 = (v - 2)(10 - v) + 4 > 0$ for all $v \in [20/9,\, 4]$.

Thus $\rho_{1,0}\rho_{2,0} \ge (4 + v)^2 / 64$ everywhere on the torus, so $|H_{\perp,0}|^2 \le \frac{36}{d_0^2}\frac{v(d_0^2 - v)}{(4+v)^2}$. By the exact sum-of-squares identity
$$
4(4 + d_0^2) v(d_0^2 - v) - \frac{d_0^4}{4}(4 + v)^2 = -\frac{1}{4}\bigl((8 + d_0^2) v - 4 d_0^2\bigr)^2 \le 0,
$$
we obtain for all $d_0 > 0$:
$$
|H_{\perp,0}|^2 \le \frac{9 d_0^2}{16 + 4 d_0^2}.
$$

### Lemma 2 (Coupled global polytope)

From $|N\cdot e_0| = \frac{R|\rho_{1,0} - \rho_{2,0}|(1 - C)}{2 d_0} = \frac{R\sqrt{v}|\sin m|}{4\rho_{1,0}\rho_{2,0}}\frac{d_0^2 - v}{d_0}$ and $u = v/d_0^2 \in [0, 1]$:
$$
\frac{|H_{\perp,0}|^2}{d_0^2} \le \frac{9}{64\,\rho_{1,0}\rho_{2,0}}, \qquad
\frac{|N\cdot e_0|}{d_0^2} \le \frac{|\sin m|}{4\sqrt{3}\,\rho_{1,0}\rho_{2,0}}.
$$
- **Case 1 ($w \le 2/3$)**: $\rho_{1,0}\rho_{2,0} \ge \frac{5}{4}(1 - w^2) \ge \frac{25}{36}$ yields $|N\cdot e_0|/d_0^2 \le \frac{3}{5\sqrt{15}} < 0.1801 =: c_{ne}$ and $|H_{\perp,0}|^2 / d_0^2 \le \frac{81}{400}$, giving $|H_{\perp,0}|^2 + \frac{1}{2}|N\cdot e_0| < 0.585 d_0^2$ and $|H_{\perp,0}|^2 + 2|N\cdot e_0| < 0.765 d_0^2$.
- **Case 2 ($w \in [2/3,\, 1]$)**: $R w \ge 1 \ge |\cos l|$ gives
  $$
  \rho_{1,0}\rho_{2,0} \ge (R w - 1)^2 + (R^2 - 1)(1 - w^2) = (R^2 w^2 - 2 R w + 1) + (R^2 - 1 - R^2 w^2 + w^2) = (R - w)^2,
  $$
  reducing all three inequalities to 1D rational checks on $w \in [2/3, 1]$, certified by `check_geometry_lemmas()` over 228 $w$-intervals.

### Lemma 3 (Tolerance-shell shifts)

Returning from $(x_{1,0}, x_{2,0})$ to $(x_1, x_2) \in \mathcal{F}_\delta$: $|r - r_0| \le 2\delta$, $d_0 \le d + 2\delta$, and $|e - e_0| = \bigl|\frac{r - r_0}{d} + r_0\frac{d_0 - d}{d d_0}\bigr| \le \frac{4\delta}{d}$. Using $|H|^2 \le \min(1, d_0^2) \le d_0$ and $|N| \le 1$:
- $|N\cdot e| \le |N\cdot e_0| + \frac{4\delta}{d} < c_{ne} d^2 + 6\times 10^{-6}$ (convex in $d$, checked at $d_{\rm lo}, d_{\rm hi}$).
- $|H_\perp|^2 - |H_{\perp,0}|^2 = (H\cdot(e_0 - e))(H\cdot(e_0 + e)) \le 2|H|^2|e - e_0| \le 2(d + 2\delta)\frac{4\delta}{d} < 10^{-6}$.
- $|H_\perp|^2 + \frac{1}{2}|N\cdot e| < 0.585(d+2\delta)^2 + 4\times 10^{-6}$ and $|H_\perp|^2 + 2|N\cdot e| < 0.765(d+2\delta)^2 + 1.2\times 10^{-5}$.

### Lemma 4 (Same-group equatorial-band tightening)

Suppose $x_1, x_2 \in \mathcal{F}_\delta$ lie in $|z| \le z_0$ and on the **same side** of $\rho = R$ (both outer $\rho > R$ or both inner $\rho < R$). Their normal projections onto the unit tube satisfy $|z_{i,0}| = |z_i| / h_i \le z_0 / (1 - \delta) =: z_0'$ and $\rho_{i,0} = R \pm \sqrt{1 - z_{i,0}^2}$. Choosing exact rational constants $(r_d, c_0)$ certified by `check_geometry_lemmas()` to satisfy $(1 - r_d)^2 < 1 - (z_0')^2$ and $r_d^2 + (2 z_0')^2 < c_0$, we have both $|\rho_{1,0} - \rho_{2,0}| < r_d$ and $v = (\rho_{1,0} - \rho_{2,0})^2 + (z_{1,0} - z_{2,0})^2 < c_0$.

On any radial bin $d \in [a_{\rm bin}, b_{\rm bin}]$, set $d_{\max} = b_{\rm bin} + 2\delta$ and $D = d_{\max}^2$, so $d_0^2 \le D$.
1. From Lemma 1 and $\rho_{1,0}\rho_{2,0} \ge 1/4$: $|H_{\perp,0}|^2 \le \frac{9}{4} v(1 - v/d_0^2) \le \frac{9}{4} v(1 - v/D)$. Since $v \in [0, \min(c_0, D)]$, maximizing $v(1 - v/D)$ over $[0, c_0]$ gives $v_* = \min(c_0, D/2)$ and
   $$
   |H_\perp|^2 \le \frac{9}{4} v_*\left(1 - \frac{v_*}{D}\right) + 10^{-6}.
   $$
2. From $2\rho_{1,0}\rho_{2,0}(1 - C) = d_0^2 - v \le d_0^2$ and $\rho_{1,0}\rho_{2,0} \ge 1/4$, we have $1 - C \le 2 d_0^2$, whence
   $$
   |N\cdot e_0| = \frac{R|\rho_{1,0} - \rho_{2,0}|(1 - C)}{2 d_0} \le R\, r_d\, d_0 \le \frac{3}{2} r_d (b_{\rm bin} + 2\delta).
   $$
   Since $4\delta / d_{\rm lo} < 6\times 10^{-6}$, returning to $\mathcal{F}_\delta$ yields $|N\cdot e| \le \frac{3}{2} r_d (b_{\rm bin} + 2\delta) + 6\times 10^{-6}$.

---

## 4. Residual Remainder, 4-Squares Orthogonality Duality, and Transcendental Bounds

For each channel $s \in \{0, 1, 2\}$, define $D_1 = P_s' - P_s$, $D_2 = D_1' - D_1$, $y = (\alpha_s d)^2$, $W(y) = \sqrt{\pi y}\,e^y\operatorname{erfc}(\sqrt{y})$, $\operatorname{TP}_s(y) = 2y + 2y^2 D_1(y)$, and $\operatorname{LP}_s(y) = -4y - 4y^2 + 2y^2 D_1(y) + 4y^3 D_2(y)$. The scaled residual tensor $\widetilde{R}_s(r) := 20 d^6 \eta^s \bigl(D(r) - K_s(r)\bigr)$ has radial eigenvalue $-\widetilde{L}_s(d)$ along $e$ and transverse eigenvalue $+\widetilde{T}_s(d)$ on $e^\perp$, where
$$
\widetilde{L}_s(d) = \frac{20\eta^s y e^{-y}}{\sqrt{\pi}\,\alpha_s^3}\bigl(2 W(y) - \operatorname{LP}_s(y)\bigr), \qquad
\widetilde{T}_s(d) = \frac{20\eta^s y e^{-y}}{\sqrt{\pi}\,\alpha_s^3}\bigl(\operatorname{TP}_s(y) + W(y)\bigr).
$$
For readability below (matching `lower.py`), we denote the three channel pairs by
$$
(L_{qq}, T_{qq}) := (\widetilde{L}_0, \widetilde{T}_0), \qquad
(L_{qn}, T_{qn}) := (\widetilde{L}_1, \widetilde{T}_1), \qquad
(L_{nn}, T_{nn}) := (\widetilde{L}_2, \widetilde{T}_2).
$$

### Mills' ratio monotonicity and alternating continued-fraction bounds

For $y > 0$ and integers $n \ge 0$, define
$$
I_n(y) := \int_0^\infty t^n e^{-t - t^2/(4y)}\, dt > 0.
$$
Substituting $s = \frac{t}{2\sqrt{y}} + \sqrt{y}$ gives $I_0(y) = \sqrt{\pi y}\, e^y \operatorname{erfc}(\sqrt{y}) = W(y)$. Because $e^{-t^2/(4y)}$ is strictly increasing in $y > 0$, $W(y) = I_0(y)$ is strictly increasing on $(0, \infty)$. Integration by parts gives $I_0 = 1 - \frac{I_1}{2y}$ and $I_n = n I_{n-1} - \frac{I_{n+1}}{2y}$ ($n \ge 1$), which rearranges into the exact positive-term continued-fraction recurrence
$$
W(y) = \frac{1}{1 + \dfrac{I_1}{2y I_0}}, \qquad \frac{I_n}{2y I_{n-1}} = \frac{n/(2y)}{1 + \dfrac{I_{n+1}}{2y I_n}} \qquad (n \ge 1).
$$
Since every partial quotient is strictly positive, truncating at depth $n$ gives strict alternating bounds: odd $n$ strictly below $W(y)$, even $n$ strictly above $W(y)$. Thus `mills(u, odd) < W(y) < mills(v, even)` holds strictly for all $y \in [u, v] \subset (0, \infty)$. Likewise, `exp_bounds(y)` bounds $e^y$ via range halving $x = y / 2^k \in (0, 1/2]$ and degree-16 Taylor remainder $0 < e^x - S_{16}(x) < 2 x^{17}/17!$, while `poly_bounds` intersects naive interval Horner with exact 2nd-order Taylor-Lagrange bounds $p(y) = p(m) + (y-m)p'(m) + \frac{1}{2}(y-m)^2 p''(\xi)$ ($\xi \in [u, v]$).

### 4-Squares orthogonality duality

Set $J_{ij} = p_i^T D(r_{ij}) p_j + \frac{1}{20 d_{ij}^6} - \mathcal{K}_{ij}$, $S = \frac{1}{2}(q_1 + q_2)$, $D_v = \frac{1}{2}(q_1 - q_2)$ ($|S|^2 + |D_v|^2 \le Q^2$), $a = (H\cdot e)^2$, $b = |H_\perp|^2$, $x = |N\cdot e|$. For any $\bar{L} > \max(|L_{qq}|, |T_{qq}|)$, set $a_s = \bar{L} + T_{qq}$, $a_p = \bar{L} + L_{qq}$, $a_t = \bar{L} - T_{qq}$, $a_r = \bar{L} - L_{qq}$ (all strictly positive), add $2(t - T_{qn})(S\cdot N + D_v\cdot H) = 0$ (valid for every scalar $t \in \mathbb{R}$ since $q_1\cdot n_1 = q_2\cdot n_2 = 0$), and complete the square independently on $(S_\perp, D_v\cdot e, D_{v\perp}, S\cdot e)$ using $|N_\perp|^2 = 1 - a - b - x^2 \le 1 - a - b$:
$$
\begin{aligned}
20 d^6 J_{ij} \ge (1 - 20\varepsilon_3 d^3) - \bar{L} Q^2 &+ T_{nn}(1 - a - 2b) + a L_{nn} \\
&- (1 - a - b)\frac{t^2}{a_s} - a\frac{(L_{qn} - T_{qn} + t)^2}{a_p} - b\frac{(t - 2 T_{qn})^2}{a_t} \\
&- \left(\frac{(L_{qn} + T_{qn} - t)^2}{a_r} + \max(0,\, L_{nn} + T_{nn})\right) x^2.
\end{aligned}
$$
Replacing each eigenvalue by its exact rational interval enclosure on $[a_{\rm bin}, b_{\rm bin}]$ (with $\min((1-a-2b)T_{nn}^{\rm lo},\, (1-a-2b)T_{nn}^{\rm hi})$ for the first term) yields a **jointly concave** function $g(a, b, x)$ over the outer-enclosing convex polytope $P(b_{\rm bin})$, whose exact rational vertices are enumerated completely by pairwise intersection of the 6 defining half-planes in $(b, x)$ lifted to $a \in \{0, h_2 - b\}$. For $d > 2.25$, the simpler operator-norm bound $1 - 20\varepsilon_3 b^3 - Q^2 m_{qq} - 2 Q_{\rm HI} m_{qn} - m_{nn}$ suffices.

`lower.py` certifies Theorem 1 ($J \ge 0$ globally on $[0.0799999, 5.0000002]$) in **1,989 radial intervals**.

---

## 5. Equatorial-Band Exclusion Proofs (Theorems 2, 3, and 4)

Suppose $k \le 64$ sites of $(x, p) \in \mathcal{F}_\delta$ lie in $|z| \le z_0$. Because $(1 - \delta)^2 - z_0^2 > 0$, the sign of $\rho_i - R$ partitions those $k$ sites into an outer group ($m_+$ sites, $\rho \in [R + 1 + \delta - r_d,\, R + 1 + \delta]$) and an inner group ($m_-$ sites, $\rho \in [R - 1 - \delta,\, R - 1 - \delta + r_d]$), with $m_+ + m_- = k$ and sum of outer bounding radii $\rho_+^{\max} + \rho_-^{\max} \le (2.5 + \delta) + (0.5 - \delta + r_d) = 3 + r_d$.

Order the $m$ sites of one group in nondecreasing cyclic azimuth $\phi_1 \le \phi_2 \le \dots \le \phi_m < \phi_1 + 2\pi$, and let $\Delta\phi_r \in [0, 2\pi]$ be the $r$-th directed cyclic azimuth gap (so $\sum_{r=1}^m \Delta\phi_r = 2\pi$, allowing coincident azimuths $\Delta\phi_r = 0$). For every $\Delta\phi \in [0, 2\pi]$ (including $\Delta\phi > \pi$, where $\sin(\Delta\phi/2) = \sin((2\pi - \Delta\phi)/2) \le \pi - \Delta\phi/2 < \Delta\phi/2$), we have $\sin(\Delta\phi/2) \le \Delta\phi/2$. Writing $s_r = \rho_{\rm out}\Delta\phi_r \ge 0$, the Euclidean chord between consecutive sites satisfies
$$
d^2 = (\rho_1 - \rho_2)^2 + 4\rho_1\rho_2\sin^2(\Delta\phi_r/2) + (z_1 - z_2)^2 \le r_d^2 + (2 z_0)^2 + s_r^2 < c_0 + s_r^2,
$$
whence $\sqrt{\max(0, d^2 - c_0)} \le s_r$.

For each band specification $(z_0, k, r_d, c_0, A, B, d_{\rm cut} = 0.40)$, `lower.py` certifies:
1. $J(d) \ge A - B\sqrt{\max(0, d^2 - c_0)}$ on $[0.0799999, 0.40]$ using Lemma 4's same-group polytope (in 107, 112, and 150 intervals respectively),
2. $A - B\sqrt{0.40^2 - c_0} < 0$, so Theorem 1 ($J \ge 0$) automatically extends the envelope to all $d \in [0.40, 5.0000002]$,
3. $A < \frac{3}{2} B$.

Evaluating the cyclic sum in each group of size $m$:
- **$m \ge 3$**: the $m$ cyclic steps correspond to $m$ distinct unordered pairs contributing $\sum_{r=1}^m J \ge \sum_{r=1}^m (A - B s_r) = m A - 2\pi\rho_{\rm out} B$.
- **$m = 2$**: there is 1 distinct unordered pair; taking $s_1 \le \pi\rho_{\rm out}$ and $s_2 = 2\pi\rho_{\rm out} - s_1 \ge \pi\rho_{\rm out} > \pi(0.5 - \delta) > 1.57 > 1.5$, we have $A - B s_2 < 0$, hence $J \ge A - B s_1 \ge (A - B s_1) + (A - B s_2) = 2 A - 2\pi\rho_{\rm out} B$.
- **$m \in \{0, 1\}$**: $0 > m A - 2\pi\rho_{\rm out} B$ because $A < 1.5 B < 3 B < 2\pi\rho_{\rm out} B$.

Summing both disjoint groups and keeping $J \ge 0$ on all other pairs yields $E > -1264 + k A - 2\pi_{\rm hi}(3 + r_d) B$, yielding Theorems 2, 3, and 4 directly:

| Theorem | Band $z_0$ | In-band $k$ | $(r_d, c_0)$ | $(A, B)$ | Band bins | Certified Floor $E >$ | Forced Outside ($|z| > z_0$) |
| --- | ---: | ---: | --- | --- | ---: | ---: | ---: |
| **Theorem 2** | $0.050$ | $59$ | $(0.00126, 0.010002)$ | $(60.80, 177.00)$ | $107$ | **$-1014.573043$** | **$\ge 6$ sites** |
| **Theorem 3** | $0.075$ | $63$ | $(0.00282, 0.022510)$ | $(52.75, 163.00)$ | $112$ | **$-1016.116084$** | **$\ge 2$ sites** |
| **Theorem 4** | $0.080$ | $64$ | $(0.00321, 0.025611)$ | $(49.22, 154.00)$ | $150$ | **$-1019.857963$** | **$\ge 1$ site** |
| Corollary | $0.050$ | $64$ | $(0.00126, 0.010002)$ | $(60.80, 177.00)$ | $107$ | **$-710.573043$** | (vs. $-1011$ in Round 2) |
