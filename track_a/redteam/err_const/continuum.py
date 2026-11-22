"""Exact continuum-limit sup of E*2^m: covering radius of the (rotated, anisotropic) lattice.

E^2 ~ 4 tau^2 + 12 Delta^2 (checked symbolically below). In units of 1/Q, a lattice point at displacement
u from the target has E*Q = sqrt(4 u_tau^2 + 12 u_rad^2). Sup over torus offset of min over lattice =
covering radius of the lattice D R_t L (D = diag(2, 2 sqrt3) in (tangent, radial) coordinates).
2D covering radius = circumradius of the acute Delaunay triangle of a Gauss-reduced basis.
Usage: python continuum.py
"""
import numpy as np
import sympy as sp
from scipy.optimize import minimize_scalar

# --- symbolic check of E^2 expansion ---
D, tau, s = sp.symbols('Delta tau s', positive=True)
# z = (1/2 + D) e^{i phi}, tangential displacement tau => tan(phi - t) = tau/(1/2 + D)
r = sp.Rational(1, 2) + D
alpha = 3 * r - 4 * r ** 3
ang = sp.atan(tau / r)
E2 = 2 - 2 * alpha * sp.cos(ang)
ser = sp.series(E2.subs({D: s * D, tau: s * tau}), s, 0, 3).removeO()
print("E^2 series in scale s:", sp.simplify(ser))


def reduce_basis(b1, b2):
    while True:
        if b1 @ b1 > b2 @ b2:
            b1, b2 = b2, b1
        mu = round((b1 @ b2) / (b1 @ b1))
        if mu == 0:
            break
        b2 = b2 - mu * b1
    if b1 @ b2 < 0:
        b2 = -b2
    return b1, b2


def cover_radius(B):
    b1, b2 = reduce_basis(B[:, 0].copy(), B[:, 1].copy())
    a, b, c = np.linalg.norm(b1), np.linalg.norm(b2), np.linalg.norm(b2 - b1)
    area = abs(b1[0] * b2[1] - b1[1] * b2[0]) / 2
    return a * b * c / (4 * area)


W = np.diag([2.0, 2 * np.sqrt(3)])   # (tangent, radial)


def cr(t, lat):
    """lat: 'single' (Z^2) or 'even' (even-sum). Covering radius of E*Q metric at direction t."""
    c, s_ = np.cos(t), np.sin(t)
    # coordinates (x,y) of lattice; tangent = (-sin, cos), radial = (cos, sin)
    R = np.array([[-s_, c], [c, s_]])
    L = np.eye(2) if lat == 'single' else np.array([[1, 1], [1, -1]], float)
    return cover_radius(W @ R @ L)


for lat in ('single', 'even'):
    ts = np.linspace(0, np.pi / 2, 200001)
    v = np.array([cr(t, lat) for t in ts])
    i = v.argmax()
    lo, hi = ts[max(i - 3, 0)], ts[min(i + 3, len(ts) - 1)]
    res = minimize_scalar(lambda t: -cr(t, lat), bounds=(lo, hi), method='bounded', options=dict(xatol=1e-13))
    print(f"{lat:6s}: sup_t covering radius = {-res.fun:.10f} at t = {res.x:.8f} rad ({np.degrees(res.x):.5f} deg);"
          f" min_t = {v.min():.6f}; grid max {v.max():.10f}")

print("single-lattice covering radius vs direction t (deg):")
for d in (0, 0.1, 0.5, 1, 2, 5, 10, 20, 30, 45):
    print(f"  t={d:5.1f} deg  cr={cr(np.radians(d), 'single'):.6f}")
