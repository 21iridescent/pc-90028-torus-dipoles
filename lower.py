"""PC-90028. Exact rational certificate for the frequency-screened normal lower bound
and sharpened multi-particle equatorial-band exclusions (Python 3.12 stdlib only).

Proves over the full tolerance-based feasible set F_delta (delta = 1e-7):
  Theorem 1 (Global energy floor):
    E(x, p) > -1264   (exact self-cost <= 1263.572521; vs -2056.29 baseline, -1557 Round 2).
  Theorem 2 (Six-particle escape from |z| <= 0.050):
    >= 59 sites in |z| <= 0.050  =>  E(x, p) > -1014.573043 > -1015 > -1026.879814301.
    Hence every global minimizer on F_delta has AT LEAST 6 sites with |z| > 0.050.
  Theorem 3 (Two-particle escape from |z| <= 0.075):
    >= 63 sites in |z| <= 0.075  =>  E(x, p) > -1016.116084 > -1017 > -1026.879814301.
    Hence every global minimizer on F_delta has AT LEAST 2 sites with |z| > 0.075.
  Theorem 4 (60% wider equatorial-band exclusion, |z| <= 0.080):
    all 64 sites in |z| <= 0.080  =>  E(x, p) > -1019.857963 > -1020 > -1026.879814301.
    Hence every global minimizer on F_delta has AT LEAST 1 site with |z| > 0.080.
"""

from fractions import Fraction as F
from math import comb, factorial

# Exact rational model & tolerance parameters
R = F(3, 2)
ETA = F(2, 5)
DELTA = F(1, 10**7)
M = 1 + DELTA
Q2 = M**2 - (ETA - DELTA) ** 2  # exact upper bound on |q_i|^2 = |p_i|^2 - (p_i . n_i)^2
Q_HI = F("0.9165153")  # verified > sqrt(Q2) below

# Exact rational Pell triple (a, b) with 2*a^2 - b^2 = 1:
#   1 + lambda = a^2 = (65/47)^2,  1 + 2*lambda = b^2 = (79/47)^2
PELL_A = F(65, 47)
PELL_B = F(79, 47)

# Screening scale alpha and degree-8 Laguerre-Gaussian polynomial P0(y)
ALPHA = F("3.1175")
P0 = list(
    map(
        F,
        (
            "0.589020296 -0.0851245803 -0.0220418197 -0.00193131481 "
            "0.00333587536 -0.000877044451 0.000188251249 "
            "-0.000024 0.00000113161303"
        ).split(),
    )
)

# Exact rational bracket for pi and 1/sqrt(pi)
PI_LO = F("3.14159")
PI_HI = F("3.141593")
B_LO = F("0.564189")
B_HI = F("0.564190")

# Rounding scales for transcendental enclosures
MILLS_SCALE = 10**14
EXP_SCALE = 10**18

# Tolerance-shell dipole projection mismatch penalty:
# |p_i^T D p_j - (q_i + eta n_i)^T D (q_j + eta n_j)| <= (2/d^3)*(2*delta*M + delta^2) < PENALTY_D3 / d^3
PENALTY_D3 = F("0.0000004000001")

# Global geometric lemma constants (certified in exact rational arithmetic below)
NE_COEFF = F("0.1801")
NE_SHIFT = F("0.000006")
HP_SHIFT = F("0.000001")
C_HALF_COEFF = F("0.585")
C_HALF_SHIFT = F("0.000004")
C_TWO_COEFF = F("0.765")
C_TWO_SHIFT = F("0.000012")

# Same-group equatorial-band theorem specifications:
#   (label, z0, k_in_band, r_d, c0, A_env, B_env, d_env_max)
# For d >= d_env_max = 0.40, A_env - B_env * sqrt(d^2 - c0) < 0 <= J(d) holds automatically
# from Theorem 1 (global nonnegativity J >= 0), so same-group geometry is certified on [d_lo, 0.40].
BAND_SPECS = (
    ("Theorem 2 (>=59 in |z| <= 0.050)", F("0.050"), 59, F("0.00126"), F("0.010002"), F("60.80"), F("177.00"), F("0.40")),
    ("Theorem 3 (>=63 in |z| <= 0.075)", F("0.075"), 63, F("0.00282"), F("0.022510"), F("52.75"), F("163.00"), F("0.40")),
    ("Theorem 4 (all 64 in |z| <= 0.080)", F("0.080"), 64, F("0.00321"), F("0.025611"), F("49.22"), F("154.00"), F("0.40")),
)


def fmt_floor(val, digits=6):
    """Format an exact Fraction rounded strictly DOWNWARD (toward -inf) to `digits` decimals."""
    scale = 10**digits
    n = (val * scale).__floor__()
    sign = "-" if n < 0 else ""
    a = abs(n)
    return f"{sign}{a // scale}.{a % scale:0{digits}d}"


def fmt_ceil(val, digits=6):
    """Format an exact Fraction rounded strictly UPWARD (toward +inf) to `digits` decimals."""
    scale = 10**digits
    n = -((-val * scale).__floor__())
    sign = "-" if n < 0 else ""
    a = abs(n)
    return f"{sign}{a // scale}.{a % scale:0{digits}d}"


def laguerre_monomials(deg):
    """Exact rational matrix L where L[j][i] is the coeff of t^i in j! * L_j^(1/2)(t)."""
    mat = [[F(0)] * (deg + 1) for _ in range(deg + 1)]
    for j in range(deg + 1):
        for i in range(j + 1):
            u = F(1)
            for k in range(j - i):
                u *= F(2 * j + 1 - 2 * k, 2 * (k + 1))
            mat[j][i] = (-1) ** i * (factorial(j) // factorial(i)) * u
    return mat


def solve_upper_triangular_t(L, rhs):
    """Solve L^T * c_out = rhs exactly (L is lower triangular, so L^T is upper triangular)."""
    n = len(rhs)
    x = [F(0)] * n
    for i in range(n - 1, -1, -1):
        s = rhs[i] - sum(L[j][i] * x[j] for j in range(i + 1, n))
        x[i] = s / L[i][i]
    return x


def rescale_laguerre(poly, s):
    """Exact rational coefficients P_s such that (1/s) sum_j c_j j! L_j^(1/2)(t/s) = sum_m c_m^(s) m! L_m^(1/2)(t)."""
    deg = len(poly) - 1
    L = laguerre_monomials(deg)
    mono = [F(0)] * (deg + 1)
    for j, c in enumerate(poly):
        for i in range(j + 1):
            mono[i] += c * L[j][i] / (s ** (i + 1))
    out = solve_upper_triangular_t(L, mono)
    for i in range(deg + 1):
        lhs = sum(out[m] * L[m][i] for m in range(i, deg + 1))
        if lhs != mono[i]:
            raise ArithmeticError("Laguerre rescaling identity failed")
    return out


def fourier_poly(poly):
    """Exact rational coefficients of Q(t) = 1 + t * sum_j c_j j! L_j^(1/2)(t)."""
    deg = len(poly) - 1
    L = laguerre_monomials(deg)
    q = [F(1)] + [F(0)] * (deg + 1)
    for j, c in enumerate(poly):
        for i in range(j + 1):
            q[i + 1] += c * L[j][i]
    return q


def positive_mobius(poly, a, b):
    """True if (1+s)^n Q((a+b*s)/(1+s)) has strictly positive coefficients."""
    n = len(poly) - 1
    return all(
        sum(
            c * comb(i, k) * a ** (i - k) * b**k * comb(n - i, j - k)
            for i, c in enumerate(poly)
            for k in range(min(i, j) + 1)
        )
        > 0
        for j in range(n + 1)
    )


def check_fourier(poly):
    q = fourier_poly(poly)
    tail = 24
    for k in range(len(q)):
        if sum(q[i] * comb(i, k) * tail ** (i - k) for i in range(k, len(q))) <= 0:
            raise ArithmeticError("Unproved Fourier tail")
    intervals = [(F(0), F(tail))]
    leaves = 0
    while intervals:
        a, b = intervals.pop()
        if positive_mobius(q, a, b):
            leaves += 1
        elif b - a < F(1, 10**8):
            raise ArithmeticError(f"Fourier positivity failed on [{a}, {b}]")
        else:
            mid = (a + b) / 2
            intervals.extend([(mid, b), (a, mid)])
    print(f"Fourier Q(t) > 0 certified on [0, {tail}] ({leaves} intervals) and [{tail}, inf).")


def check_geometry_lemmas():
    """Certify all global and same-group torus geometry constants in exact rationals."""
    if 2 * PELL_A**2 - PELL_B**2 != 1:
        raise ArithmeticError("Pell identity failed")
    if not (PI_HI * B_LO**2 < 1 < PI_LO * B_HI**2):
        raise ArithmeticError("1/sqrt(pi) bracket failed")
    if not (Q_HI**2 > Q2):
        raise ArithmeticError("Q_HI bracket failed")
    if not (2 * (2 * DELTA * M + DELTA**2) < PENALTY_D3):
        raise ArithmeticError("dipole mismatch penalty too small")

    # Case 1 (w <= 2/3):
    #   |N.e0|/d0^2 <= 3/(5*sqrt(15)) < NE_COEFF   <=>  9/375 < NE_COEFF^2
    #   |H_perp0|^2/d0^2 <= (9/64) / ((5/4)*(5/9)) = 81/400
    if not (F(9, 375) < NE_COEFF**2):
        raise ArithmeticError("NE_COEFF case 1")
    if not (F(81, 400) + F(1, 2) * NE_COEFF < C_HALF_COEFF):
        raise ArithmeticError("C_HALF case 1")
    if not (F(81, 400) + 2 * NE_COEFF < C_TWO_COEFF):
        raise ArithmeticError("C_TWO case 1")

    # Case 2 (w in [2/3, 1]): certify all three 1D inequalities by exact rational bisection
    stack = [(F(2, 3), F(1))]
    w_bins = 0
    while stack:
        w0, w1 = stack.pop()
        u = R - w1
        lhs = 1 - w0**2
        ok1 = lhs < 48 * NE_COEFF**2 * u**4
        r2 = C_HALF_COEFF * u**2 - F(9, 64)
        ok2 = r2 > 0 and lhs < 192 * r2**2
        r3 = C_TWO_COEFF * u**2 - F(9, 64)
        ok3 = r3 > 0 and lhs < 12 * r3**2
        if ok1 and ok2 and ok3:
            w_bins += 1
        elif w1 - w0 < F(1, 10**6):
            raise ArithmeticError(f"Geometry lemma failed on w in [{w0}, {w1}]")
        else:
            mid = (w0 + w1) / 2
            stack.extend([(mid, w1), (w0, mid)])

    # Tolerance-shell shift checks over d in [0.0799999, 5.0000002]
    d_lo, d_hi = F("0.0799999"), F("5.0000002")
    if not (4 * DELTA / d_lo < NE_SHIFT):
        raise ArithmeticError("4*delta/d_lo >= NE_SHIFT")
    for d in (d_lo, d_hi):
        if not (NE_COEFF * ((d + 2 * DELTA) ** 2 - d**2) + 4 * DELTA / d < NE_SHIFT):
            raise ArithmeticError("NE_SHIFT failed")
        hp_err = 2 * (d + 2 * DELTA) * (4 * DELTA / d)
        if not (hp_err < HP_SHIFT):
            raise ArithmeticError("HP_SHIFT failed")
        if not (hp_err + F(1, 2) * (4 * DELTA / d) < C_HALF_SHIFT):
            raise ArithmeticError("C_HALF_SHIFT failed")
        if not (hp_err + 2 * (4 * DELTA / d) < C_TWO_SHIFT):
            raise ArithmeticError("C_TWO_SHIFT failed")

    # Same-group equatorial-band geometric constants & cutoff checks:
    for label, z0, _k, rd, c0, A_env, B_env, d_cut in BAND_SPECS:
        # 1) F_delta radial thickness: (1+delta) - sqrt((1-delta)^2 - z0^2) < rd
        if not ((1 + DELTA - rd) ** 2 < (1 - DELTA) ** 2 - z0**2):
            raise ArithmeticError(f"{label}: F_delta rho_diff failed")
        # 2) Projected unit-tube radial thickness: 1 - sqrt(1 - (z0/(1-delta))^2) < rd
        z0_proj = z0 / (1 - DELTA)
        if not ((1 - rd) ** 2 < 1 - z0_proj**2):
            raise ArithmeticError(f"{label}: projected tube rho_diff failed")
        # 3) Both F_delta non-azimuthal d^2 and projected meridian v satisfy <= rd^2 + (2*z0/(1-delta))^2 < c0
        if not (rd**2 + (2 * z0_proj) ** 2 < c0):
            raise ArithmeticError(f"{label}: c0 bound failed")
        # 4) Envelope cutoff: for d >= d_cut, A_env - B_env * sqrt(d^2 - c0) < 0 <= J(d)
        if not (d_cut**2 > c0 and A_env**2 < B_env**2 * (d_cut**2 - c0)):
            raise ArithmeticError(f"{label}: cutoff d_cut={d_cut} does not make envelope negative")
        # 5) Edge cases m=0,1,2: pi * rho_out > pi*(0.5 - delta) > 1.5, so A_env < 1.5*B_env suffices
        if not (A_env < F(3, 2) * B_env):
            raise ArithmeticError(f"{label}: m=2 edge-case condition A < 1.5*B failed")

    print(f"Geometry lemmas and tolerance-shell shifts certified ({w_bins} w-intervals).")


def deriv_minus(poly):
    return [(j + 1) * b - a for j, (a, b) in enumerate(zip(poly, poly[1:] + [F(0)]))]


def build_channel_polys(poly):
    """Build dimensionless LP and TP polynomials for a channel with erf + exp(-y)*poly(y)."""
    D = deriv_minus(poly)
    DD = deriv_minus(D)
    TP = [F(0), F(0)] + [2 * c for c in D]
    TP[1] += 2
    LP = TP + [F(0)]
    LP[1] -= 6
    LP[2] -= 4
    for j, c in enumerate(DD):
        LP[j + 3] += 4 * c
    return LP, TP


def poly_deriv(poly):
    return [j * c for j, c in enumerate(poly)][1:] if len(poly) > 1 else [F(0)]


def poly_eval(poly, x):
    val = F(0)
    for c in reversed(poly):
        val = val * x + c
    return val


def poly_horner_bounds(poly, u, v):
    """Exact interval Horner enclosure of poly(y) on 0 <= u <= y <= v."""
    low = high = poly[-1]
    for c in reversed(poly[:-1]):
        low = c + low * (u if low >= 0 else v)
        high = c + high * (v if high >= 0 else u)
    return low, high


def poly_bounds(poly, dp, ddp, u, v):
    """Exact 2nd-order Taylor-Lagrange enclosure of poly(y) on [u, v], intersected with Horner."""
    h_lo, h_hi = poly_horner_bounds(poly, u, v)
    m = (u + v) / 2
    h = (v - u) / 2
    pm = poly_eval(poly, m)
    lin = h * abs(poly_eval(dp, m))
    dd_lo, dd_hi = poly_horner_bounds(ddp, u, v)
    h2 = (h * h) / 2
    t_lo = pm - lin + (h2 * dd_lo if dd_lo < 0 else F(0))
    t_hi = pm + lin + (h2 * dd_hi if dd_hi > 0 else F(0))
    return max(h_lo, t_lo), min(h_hi, t_hi)


def mills(y, n):
    """Exact rational bound on W(y) = sqrt(pi*y)*exp(y)*erfc(sqrt(y)).
    Odd n -> strict lower bound; even n -> strict upper bound.
    """
    p, q = y.as_integer_ratio()
    a, b = 0, 1
    for j in range(n, 0, -1):
        a, b = j * q * b, 2 * p * (a + b)
    return F((MILLS_SCALE * b) // (a + b) + (n % 2 == 0), MILLS_SCALE)


def exp_bounds(y):
    """Exact rational enclosure (lo, hi) with 0 < lo < exp(y) < hi via range halving."""
    k = 0
    x = y
    while x > F(1, 2):
        x /= 2
        k += 1
    p, q = x.as_integer_ratio()
    a, b = 1, 1
    for j in range(16, 0, -1):
        a, b = p * a + j * q * b, j * q * b
    lo_n = (EXP_SCALE * a) // b
    rem = F(2, factorial(17)) * (x**17)
    hi_val = F(a, b) + rem
    hi_n = (EXP_SCALE * hi_val.numerator + hi_val.denominator - 1) // hi_val.denominator
    for _ in range(k):
        lo_n = (lo_n * lo_n) // EXP_SCALE
        hi_n = (hi_n * hi_n + EXP_SCALE - 1) // EXP_SCALE
    return F(lo_n, EXP_SCALE), F(hi_n, EXP_SCALE)


def iv_mul_pos_factor(x_lo, x_hi, p_lo, p_hi):
    """Enclose x * p for x in [x_lo, x_hi] and 0 <= p_lo <= p <= p_hi."""
    lo = x_lo * (p_lo if x_lo >= 0 else p_hi)
    hi = x_hi * (p_hi if x_hi >= 0 else p_lo)
    return lo, hi


def f_to_rat(val, denom=10**4):
    """Round a float to a small-denominator exact Fraction."""
    return F(round(val * denom), denom)


def pack_channel(poly):
    LP, TP = build_channel_polys(poly)
    dLP = poly_deriv(LP)
    ddLP = poly_deriv(dLP)
    dTP = poly_deriv(TP)
    ddTP = poly_deriv(dTP)
    return (LP, dLP, ddLP), (TP, dTP, ddTP)


# Precompute exact rational rescaled polynomials and channel data
ALPHA0 = ALPHA
ALPHA1 = ALPHA / PELL_A
ALPHA2 = ALPHA / PELL_B
P1 = rescale_laguerre(P0, PELL_A**2)
P2 = rescale_laguerre(P0, PELL_B**2)

LP0, TP0 = pack_channel(P0)
LP1, TP1 = pack_channel(P1)
LP2, TP2 = pack_channel(P2)


def channel_eigs_scaled(a, b, alp, LP_pack, TP_pack, mult):
    """Enclose (20*d^6 * L, 20*d^6 * T) on d in [a, b] for a residual tensor channel."""
    u, v = (alp * a) ** 2, (alp * b) ** 2
    n_lo = 29 if u < F(1, 5) else 15
    n_hi = 30 if v < F(1, 5) else 16
    w_lo, w_hi = mills(u, n_lo), mills(v, n_hi)
    lp_lo, lp_hi = poly_bounds(*LP_pack, u, v)
    tp_lo, tp_hi = poly_bounds(*TP_pack, u, v)
    k_lo, k_hi = 2 * w_lo - lp_hi, 2 * w_hi - lp_lo
    t_lo, t_hi = tp_lo + w_lo, tp_hi + w_hi

    exp_u_lo, _ = exp_bounds(u)
    _, exp_v_hi = exp_bounds(v)
    c_pref = 20 * mult / (alp**3)
    p_lo = c_pref * B_LO * u / exp_v_hi
    p_hi = c_pref * B_HI * v / exp_u_lo

    L_lo, L_hi = iv_mul_pos_factor(k_lo, k_hi, p_lo, p_hi)
    T_lo, T_hi = iv_mul_pos_factor(t_lo, t_hi, p_lo, p_hi)
    return L_lo, L_hi, T_lo, T_hi


def polytope_vertices_b(b, band_params=None):
    """Exact rational extreme points of the outer-enclosing 3D geometry polytope P(b).

    When band_params = (r_d, c0) is supplied for same-group equatorial-band pairs,
    tightens b = |H_perp|^2 and x = |N.e| using the projected band lemma:
      b <= (9/4) * v_* * (1 - v_* / D) + HP_SHIFT   (v_* = min(c0, D/2), D = (b + 2*delta)^2),
      x <= (3/2) * r_d * (b + 2*delta) + NE_SHIFT.
    """
    d0 = b + 2 * DELTA
    d02 = d0 * d0
    h2 = min(F(1), d02)
    hp2 = min(F(1), h2, 9 * d02 / (16 + 4 * d02) + HP_SHIFT)
    ne = min(F(1), NE_COEFF * b * b + NE_SHIFT)
    if band_params is not None:
        rd, c0 = band_params
        v_star = min(c0, d02 / 2)
        hp2 = min(hp2, F(9, 4) * v_star * (1 - v_star / d02) + HP_SHIFT)
        ne = min(ne, F(3, 2) * rd * d0 + NE_SHIFT)
    c_half = C_HALF_COEFF * d02 + C_HALF_SHIFT
    c_two = C_TWO_COEFF * d02 + C_TWO_SHIFT

    lines = (
        (F(-1), F(0), F(0)),       # bv >= 0
        (F(0), F(-1), F(0)),       # xv >= 0
        (F(1), F(0), hp2),         # bv <= hp2
        (F(0), F(1), ne),          # xv <= ne
        (F(1), F(1, 2), c_half),   # bv + (1/2)*xv <= c_half
        (F(1), F(2), c_two),       # bv + 2*xv <= c_two
    )
    bx_verts = set()
    for i in range(len(lines)):
        a1, b1, c1 = lines[i]
        for j in range(i + 1, len(lines)):
            a2, b2, c2 = lines[j]
            det = a1 * b2 - a2 * b1
            if det == 0:
                continue
            bv = (c1 * b2 - c2 * b1) / det
            xv = (a1 * c2 - a2 * c1) / det
            if all(al * bv + bl * xv <= cl for al, bl, cl in lines):
                bx_verts.add((bv, xv))
    if not bx_verts:
        raise ArithmeticError("Empty geometry polytope")

    verts = []
    for bv, xv in bx_verts:
        verts.append((F(0), bv, xv))
        verts.append((h2 - bv, bv, xv))
    return verts


def pick_witness_float(eigs_f, verts_f):
    """Heuristic float 2D Nelder-Mead proposing (Lb, tv) for the 4-squares dual bound.
    Has zero effect on soundness: the proposed rational pair is independently certified
    in exact Fraction arithmetic by lower_margin_on_bin.
    """
    L0_lo, L0_hi, T0_lo, T0_hi, L1_lo, L1_hi, T1_lo, T1_hi, L2_lo, L2_hi, T2_lo, T2_hi = eigs_f
    m_qq = max(abs(L0_lo), abs(L0_hi), abs(T0_lo), abs(T0_hi))
    mnn_pos = max(0.0, L2_hi + T2_hi)
    q2_f = float(Q2)
    L1_m = 0.5 * (L1_lo + L1_hi)
    T1_m = 0.5 * (T1_lo + T1_hi)

    def eval_f(sh, tv):
        if sh <= 1e-6:
            return -1e30
        Lb = m_qq + sh
        a_s = Lb + T0_lo
        a_p = Lb + L0_lo
        a_t = Lb - T0_hi
        a_r = Lb - L0_hi
        if a_s <= 1e-9 or a_p <= 1e-9 or a_t <= 1e-9 or a_r <= 1e-9:
            return -1e30
        zs = -(tv * tv) / a_s
        p_num = max(abs(L1_lo - T1_hi + tv), abs(L1_hi - T1_lo + tv))
        zp = -(p_num * p_num) / a_p
        t_num = max(abs(tv - 2.0 * T1_lo), abs(tv - 2.0 * T1_hi))
        zt = -(t_num * t_num) / a_t
        r_num = max(abs(L1_lo + T1_lo - tv), abs(L1_hi + T1_hi - tv))
        cx2 = (r_num * r_num) / a_r + mnn_pos
        worst = 1e30
        for av, bv, xv in verts_f:
            c_t = 1.0 - av - 2.0 * bv
            val = (
                c_t * (T2_lo if c_t >= 0.0 else T2_hi)
                + av * L2_lo
                + (1.0 - av - bv) * zs
                + av * zp
                + bv * zt
                - cx2 * xv * xv
            )
            if val < worst:
                worst = val
        return -q2_f * Lb + worst

    best_v = -1e30
    best_sh, best_tv = 0.05, 0.0
    tv_seeds = (0.0, -0.25, 0.1, L1_m + T1_m, -(L1_m - T1_m))
    for sh in (0.0005, 0.005, 0.03, 0.12, 0.35, 0.80):
        for tv in tv_seeds:
            v = eval_f(sh, tv)
            if v > best_v:
                best_v, best_sh, best_tv = v, sh, tv
    p0 = (best_sh, best_tv)
    p1 = (best_sh * 1.35 + 0.01, best_tv)
    p2 = (best_sh, best_tv + 0.12)
    simplex = [(eval_f(*p0), p0), (eval_f(*p1), p1), (eval_f(*p2), p2)]
    for _ in range(55):
        simplex.sort(key=lambda item: item[0], reverse=True)
        (v0, (x0, y0)), (v1, (x1, y1)), (v2, (x2, y2)) = simplex
        if abs(x0 - x2) + abs(y0 - y2) < 1e-5:
            break
        cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        rx, ry = 2.0 * cx - x2, 2.0 * cy - y2
        vr = eval_f(rx, ry)
        if vr > v0:
            ex, ey = 3.0 * cx - 2.0 * x2, 3.0 * cy - 2.0 * y2
            ve = eval_f(ex, ey)
            simplex[2] = (ve, (ex, ey)) if ve > vr else (vr, (rx, ry))
        elif vr > v1:
            simplex[2] = (vr, (rx, ry))
        else:
            bx, by = (rx, ry) if vr > v2 else (x2, y2)
            kx, ky = 0.5 * (cx + bx), 0.5 * (cy + by)
            vk = eval_f(kx, ky)
            if vk > max(v2, vr):
                simplex[2] = (vk, (kx, ky))
            else:
                nx1, ny1 = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
                nx2, ny2 = 0.5 * (x0 + x2), 0.5 * (y0 + y2)
                simplex[1] = (eval_f(nx1, ny1), (nx1, ny1))
                simplex[2] = (eval_f(nx2, ny2), (nx2, ny2))
    simplex.sort(key=lambda item: item[0], reverse=True)
    best_sh, best_tv = simplex[0][1]
    return m_qq + best_sh, best_tv


def lower_margin_on_bin(a, b, band_params=None):
    """Return a rigorous exact rational lower bound on 20*d^6*J(d) over all d in [a, b]."""
    Lqq_lo, Lqq_hi, Tqq_lo, Tqq_hi = channel_eigs_scaled(a, b, ALPHA0, LP0, TP0, F(1))
    Lqn_lo, Lqn_hi, Tqn_lo, Tqn_hi = channel_eigs_scaled(a, b, ALPHA1, LP1, TP1, ETA)
    Lnn_lo, Lnn_hi, Tnn_lo, Tnn_hi = channel_eigs_scaled(a, b, ALPHA2, LP2, TP2, ETA**2)

    rep_lo = 1 - 20 * PENALTY_D3 * (b**3)

    # Bound A: Universal operator-norm bound (exact everywhere, dominates for d > 2.25)
    m_qq = max(abs(Lqq_lo), abs(Lqq_hi), abs(Tqq_lo), abs(Tqq_hi))
    m_qn = max(abs(Lqn_lo), abs(Lqn_hi), abs(Tqn_lo), abs(Tqn_hi))
    m_nn = max(abs(Lnn_lo), abs(Lnn_hi), abs(Tnn_lo), abs(Tnn_hi))
    best = rep_lo - Q2 * m_qq - 2 * Q_HI * m_qn - m_nn

    if b > F("2.25"):
        return best

    # Bound B: Unified L_bar + scalar-t 4-squares orthogonality duality over exact polytope
    verts = polytope_vertices_b(b, band_params=band_params)
    eigs_f = tuple(
        float(v)
        for v in (
            Lqq_lo, Lqq_hi, Tqq_lo, Tqq_hi,
            Lqn_lo, Lqn_hi, Tqn_lo, Tqn_hi,
            Lnn_lo, Lnn_hi, Tnn_lo, Tnn_hi,
        )
    )
    verts_f = [(float(av), float(bv), float(xv)) for av, bv, xv in verts]
    Lb_f, tv_f = pick_witness_float(eigs_f, verts_f)

    Lb = f_to_rat(Lb_f, 10**4)
    if Lb <= m_qq:
        Lb = F((m_qq.numerator * 10**4) // m_qq.denominator + 2, 10**4)
    tv = f_to_rat(tv_f, 10**4)

    a_s = Lb + Tqq_lo
    a_p = Lb + Lqq_lo
    a_t = Lb - Tqq_hi
    a_r = Lb - Lqq_hi
    if a_s > 0 and a_p > 0 and a_t > 0 and a_r > 0:
        zs_lo = -(tv * tv) / a_s
        p_num = max(abs(Lqn_lo - Tqn_hi + tv), abs(Lqn_hi - Tqn_lo + tv))
        zp_lo = -(p_num * p_num) / a_p
        t_num = max(abs(tv - 2 * Tqn_lo), abs(tv - 2 * Tqn_hi))
        zt_lo = -(t_num * t_num) / a_t
        r_num = max(abs(Lqn_lo + Tqn_lo - tv), abs(Lqn_hi + Tqn_hi - tv))
        cx2_hi = (r_num * r_num) / a_r + max(F(0), Lnn_hi + Tnn_hi)

        worst_v = None
        for av, bv, xv in verts:
            c_tnn = 1 - av - 2 * bv
            tnn_term = c_tnn * (Tnn_lo if c_tnn >= 0 else Tnn_hi)
            val = (
                tnn_term
                + av * Lnn_lo
                + (1 - av - bv) * zs_lo
                + av * zp_lo
                + bv * zt_lo
                - cx2_hi * xv * xv
            )
            if worst_v is None or val < worst_v:
                worst_v = val
        cand = rep_lo - Q2 * Lb + worst_v
        if cand > best:
            best = cand
    return best


def check_envelope(margin, a, b, A_env, B_env, C0_env):
    """Verify J(d) >= A_env - B_env * sqrt(max(0, d^2 - C0_env)) on [a, b]."""
    diff = A_env - margin / (20 * b**6)
    return diff <= 0 or diff**2 <= B_env**2 * (a * a - C0_env)


def certify_domain(d_lo, d_hi, pred, label):
    stack = [(d_lo, d_hi)]
    count = 0
    while stack:
        a, b = stack.pop()
        if pred(a, b):
            count += 1
        elif b - a < F(1, 10**9):
            raise ArithmeticError(f"{label}: unproved radial interval [{a}, {b}]")
        else:
            mid = (a + b) / 2
            stack.extend([(mid, b), (a, mid)])
    return count


if __name__ == "__main__":
    check_geometry_lemmas()
    check_fourier(P0)

    # Diagonal self-cost bound
    k0_qq = ALPHA0**3 * (F(4, 3) + 2 * (P0[0] - P0[1]))
    k0_nn = ETA**2 * ALPHA2**3 * (F(4, 3) + 2 * (P2[0] - P2[1]))
    if k0_qq <= 0 or k0_nn <= 0:
        raise ArithmeticError("Expected positive diagonal costs")
    self_cost = 32 * B_HI * (Q2 * k0_qq + k0_nn)
    if self_cost >= 1264:
        raise ArithmeticError(f"Self cost {float(self_cost)} >= 1264")
    print(f"Self cost <= {fmt_ceil(self_cost, 6)} < 1264 (exact: {self_cost})")

    # Theorem 1: Global J(d) >= 0 on [0.0799999, 5.0000002]
    n_global = certify_domain(
        F("0.0799999"),
        F("5.0000002"),
        lambda a, b: lower_margin_on_bin(a, b) >= 0,
        "Global J >= 0",
    )
    print(f"THEOREM 1 (Global floor): {n_global} radial intervals certified -> E > -1264")

    # Theorems 2-4: Same-group equatorial-band envelopes on [0.0799999, d_cut]
    # (Global J >= 0 covers [d_cut, 5.0000002] because A - B*sqrt(d^2 - c0) < 0 there.)
    witness_upper = F("-1026.879814301")
    for label, z0, k_sites, rd, c0, A_env, B_env, d_cut in BAND_SPECS:
        bp = (rd, c0)
        n_bins = certify_domain(
            F("0.0799999"),
            d_cut,
            lambda a, b, bp=bp, A=A_env, B=B_env, C0=c0: (
                (m := lower_margin_on_bin(a, b, band_params=bp)) >= 0
                and check_envelope(m, a, b, A, B, C0)
            ),
            label,
        )
        e_lb = -1264 + k_sites * A_env - 2 * PI_HI * B_env * (3 + rd)
        if e_lb <= witness_upper:
            raise ArithmeticError(f"{label} did not beat witness upper bound: {float(e_lb)}")
        forced_out = 64 - k_sites + 1
        print(
            f"{label}: {n_bins} band intervals -> E > {fmt_floor(e_lb, 6)} "
            f"(exact: {e_lb}) > -1026.879814301 => >= {forced_out} sites with |z| > {z0}"
        )

    # Corollary: all 64 sites in |z| <= 0.050 using Theorem 2's certified envelope
    _, _z0, _k, rd0, _c0, A0, B0, _dc = BAND_SPECS[0]
    e_all64_005 = -1264 + 64 * A0 - 2 * PI_HI * B0 * (3 + rd0)
    print(
        f"COROLLARY (all 64 in |z| <= 0.050): E > {fmt_floor(e_all64_005, 6)} "
        f"(vs -1011 in Round 2)"
    )
