"""Exact rational verifier for the PC-90028 primary witness (Python 3.12 stdlib only).

Checks over the stored decimal coordinates in submission/submission.json:
  1. All 64 dipoles satisfy ||p_i| - 1| < 1e-13.
  2. All 64 sites satisfy |h_i - 1| < 1e-13 and |p_i . n_i - 0.4| < 1e-13 across
     ALL FOUR corners of the true enclosing box [rho_lo, rho_hi] x [h_lo(rho_hi), h_hi(rho_lo)].
  3. Vertical order 0.1018749 < Q_z < 0.1018750 (above the required 0.1).
  4. All 2,016 pair distances > 0.378; cyclic nearest-neighbor edges < 0.382 and
     non-adjacent pairs > 0.75.
  5. Exact rational oriented-axis crossing counts certify signed winding numbers
     (|phi_turns|, |theta_turns|) = (2, 1) around the z-axis and tube centerline.
  6. Exact outward-rounded energy lies strictly inside (-1026.879814302, -1026.879814301).
"""

from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path
import json
import sys

EPS = F(1, 10**13)
R = F(3, 2)
N = 64
SCALE = 10**26


def sqrt_bounds(value):
    if value <= 0:
        raise ValueError("expected positive radicand")
    n = isqrt((value.numerator * SCALE**2) // value.denominator)
    return F(n, SCALE), F(n + 1, SCALE)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def site(i, x, p):
    if any(len(v) != 3 or any(type(a) is not F for a in v) for v in (x, p)):
        raise ValueError(f"expected two rational 3-vectors at {i}")
    if not (1 - EPS) ** 2 < dot(p, p) < (1 + EPS) ** 2:
        raise ValueError(f"dipole length at {i}")
    rho_lo, rho_hi = sqrt_bounds(dot(x[:2], x[:2]))
    if rho_lo <= 0:
        raise ValueError(f"axis at {i}")
    # h^2(rho) = |x|^2 + R^2 - 2*R*rho is strictly decreasing in rho,
    # so h lies in [h_lo, h_hi] = [sqrt_lo(h^2(rho_hi)), sqrt_hi(h^2(rho_lo))].
    h_lo, _ = sqrt_bounds(dot(x, x) + R**2 - 2 * R * rho_hi)
    _, h_hi = sqrt_bounds(dot(x, x) + R**2 - 2 * R * rho_lo)
    if h_lo <= 0:
        raise ValueError(f"tube centerline at {i}")
    max_surf = max(abs(h_lo - 1), abs(h_hi - 1))
    if max_surf >= EPS:
        raise ValueError(f"surface at {i}")
    # For fixed h > 0, (A - B/rho)/h is monotone in rho > 0; for fixed rho > 0,
    # it is monotone in h > 0. Thus both extrema on [rho_lo, rho_hi] x [h_lo, h_hi]
    # lie among the 4 box corners.
    A = dot(p, x)
    B = R * dot(p[:2], x[:2])
    max_tilt = F(0)
    for rho in (rho_lo, rho_hi):
        for h in (h_lo, h_hi):
            normal = (A - B / rho) / h
            err = abs(normal - F(2, 5))
            if err >= EPS:
                raise ValueError(f"tilt at {i}")
            if err > max_tilt:
                max_tilt = err
    return max_surf, max_tilt, (rho_lo, rho_hi)


def verify_winding(x, rho_boxes):
    """Certify signed toroidal and poloidal winding numbers via exact oriented-axis crossings.

    Every cycle edge has 3D length < 0.382, whereas every site satisfies rho > 0.5 - EPS
    and h > 1 - EPS; hence no straight segment in (x, y) or (rho - R, z) can pass through
    the origin of either winding plane.
    """
    phi_turns = 0
    theta_turns = 0
    for i in range(N):
        j = (i + 1) % N
        # 1. Toroidal winding around the z-axis: exact crossings of the positive x-axis (y = 0, x > 0)
        xi, yi = x[i][0], x[i][1]
        xj, yj = x[j][0], x[j][1]
        if yi == 0:
            raise ValueError(f"degenerate y=0 at site {i} for exact axis-crossing winding")
        if (yi < 0 < yj) or (yi > 0 > yj):
            x_cross = (xi * yj - xj * yi) / (yj - yi)
            if x_cross == 0:
                raise ValueError(f"segment {i}->{j} passes through z-axis")
            if x_cross > 0:
                phi_turns += 1 if yi < 0 < yj else -1

        # 2. Poloidal winding around tube centerline (rho = R, z = 0):
        #    exact interval enclosure of crossings of the positive u-axis (z = 0, u = rho - R > 0)
        zi, zj = x[i][2], x[j][2]
        if zi == 0:
            raise ValueError(f"degenerate z=0 at site {i} for exact axis-crossing winding")
        if (zi < 0 < zj) or (zi > 0 > zj):
            # u_cross = (u_i * z_j - u_j * z_i) / (z_j - z_i) = w_i * u_i + w_j * u_j,
            # with w_i = z_j / (z_j - z_i) > 0 and w_j = -z_i / (z_j - z_i) > 0.
            wi = zj / (zj - zi)
            wj = -zi / (zj - zi)
            if wi <= 0 or wj <= 0:
                raise ValueError("unexpected convex weights in poloidal crossing")
            ui_lo, ui_hi = rho_boxes[i][0] - R, rho_boxes[i][1] - R
            uj_lo, uj_hi = rho_boxes[j][0] - R, rho_boxes[j][1] - R
            u_lo = wi * ui_lo + wj * uj_lo
            u_hi = wi * ui_hi + wj * uj_hi
            if u_lo <= 0 <= u_hi:
                raise ValueError(f"ambiguous poloidal crossing on edge {i}->{j}")
            if u_lo > 0:
                theta_turns += 1 if zi < 0 < zj else -1

    if abs(phi_turns) != 2 or abs(theta_turns) != 1:
        raise ValueError(f"unexpected winding numbers: ({phi_turns}, {theta_turns})")
    return phi_turns, theta_turns


def check(path):
    data = json.loads(path.read_text(), parse_float=F, parse_int=F)
    sol = data["solutions"]["hard_n64_ar15_tilt04"]
    x, p = sol["positions"], sol["dipoles"]
    if len(x) != N or len(p) != N:
        raise ValueError("expected 64 positions and 64 dipoles")
    worst_surf = F(0)
    worst_tilt = F(0)
    rho_boxes = []
    for i in range(N):
        s_err, t_err, rbox = site(i, x[i], p[i])
        rho_boxes.append(rbox)
        if s_err > worst_surf:
            worst_surf = s_err
        if t_err > worst_tilt:
            worst_tilt = t_err
    qz = sum(v[2] ** 2 for v in p) / N
    if not F(".1018749") < qz < F(".1018750"):
        raise ValueError("vertical order outside the claimed interval")
    low = high = 0
    tick = 10**20
    for i, j in combinations(range(N), 2):
        v = [a - b for a, b in zip(x[i], x[j])]
        d2 = dot(v, v)
        if d2 <= F(".378") ** 2:
            raise ValueError(f"separation at {i},{j}")
        adjacent = j - i in (1, N - 1)
        if (adjacent and d2 >= F(".382") ** 2) or (
            not adjacent and d2 <= F(".75") ** 2
        ):
            raise ValueError(f"unexpected chain distance at {i},{j}")
        angular = dot(p[i], p[j]) - 3 * dot(p[i], v) * dot(p[j], v) / d2
        ends = [angular / (d * d2) + 1 / (20 * d2**3) for d in sqrt_bounds(d2)]
        low += (tick * min(ends)) // 1
        high -= (-tick * max(ends)) // 1
    if not F("-1026.879814302") < F(low, tick) <= F(high, tick) < F("-1026.879814301"):
        raise ValueError("energy outside the claimed interval")
    phi_turns, theta_turns = verify_winding(x, rho_boxes)
    print(
        f"64 sites (4-corner box), max_surf={float(worst_surf):.3e} < 1e-13, "
        f"max_tilt={float(worst_tilt):.3e} < 1e-13"
    )
    print("All 2016 distances > 0.378, 0.1018749 < Q_z < 0.1018750")
    print(f"Energy inside [{low}, {high}] / {tick}")
    print(f"Cycle edges < 0.382, other distances > 0.75; certified winding ({phi_turns}, {theta_turns})")


if __name__ == "__main__":
    default = Path(__file__).parent / "submission" / "submission.json"
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else default)
