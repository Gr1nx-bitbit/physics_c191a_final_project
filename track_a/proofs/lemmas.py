"""Symbolic/numeric checks of the lemmas used in the analytic proof of c_single = 2 and c_even = 2 sqrt 2.

L1  exact identity:  with z = e^{it} (1/2 + Y + i X),  E^2 = 2 - 2 alpha(|z|) cos(arg z - t) = 4X^2 + 12Y^2 + 8Y(X^2+Y^2).
L2  covering lemma: for L_t = D R_t Z^2 (D = diag(2, 2 sqrt 3)) every point is within Euclid distance
    R(t) <= 2 of L_t, with equality iff t = 0 mod pi/2.  Proof (in the entry): det L = 4 sqrt3,
    |v|^2 = 4 x^2 + 12 y^2 >= 4 |(p,q)|^2 >= 4 so shortest vector a >= 2; Gauss-reduced basis
    (a,0),(s,h), 0<=s<=a/2, h = 4 sqrt3 / a; circumradius^2 = a^2/4 + ((s^2 - a s + h^2)/(2h))^2 <= (a^2 + 48/a^2)/4 <= 4
    for 2 <= a^2 <= 8.   Here we check the algebra (sympy) and compare against brute-force covering radius.
L3  cubic correction bound: max over x^2 + 3 y^2 <= 1 of 8 y (x^2+y^2) = 8 * (1/sqrt6)(2/3) = 2.1773 ; for
    x^2 + 3 y^2 <= 2: 8 * (1/sqrt3)(4/3)... see below.
Usage: python lemmas.py
"""
import numpy as np
import sympy as sp

X, Y = sp.symbols('X Y', real=True)
w = sp.Rational(1, 2) + Y
r2 = w ** 2 + X ** 2
alpha_over_r = 3 - 4 * r2            # alpha(r)/r
cosang = w / sp.sqrt(r2)             # cos(arg z - t)
E2 = sp.expand(2 - 2 * alpha_over_r * w)   # alpha*cos = (alpha/r)*w
target = 4 * X ** 2 + 12 * Y ** 2 + 8 * Y * (X ** 2 + Y ** 2)
print("L1  E^2 - (4X^2+12Y^2+8Y(X^2+Y^2)) =", sp.simplify(E2 - target))

# L2 algebra: circumradius^2 of triangle (0,0),(a,0),(s,h)
a, s, h = sp.symbols('a s h', positive=True)
yc = (s ** 2 - a * s + h ** 2) / (2 * h)
R2 = a ** 2 / 4 + yc ** 2
# check yc formula: distance to (s,h) equals distance to origin
cx, cy = a / 2, yc
print("L2  circumcenter check:", sp.simplify((cx - s) ** 2 + (cy - h) ** 2 - (cx ** 2 + cy ** 2)))
R2s = sp.simplify(R2.subs(h, 4 * sp.sqrt(3) / a))
print("    R^2 at s=0, h=4sqrt3/a:", sp.simplify(R2s.subs(s, 0)), " (should equal (a^2+48/a^2)/4)")
# yc is decreasing in s on [0, a/2] and yc >= 0 on the reduced region => R^2 maximal at s = 0
A = sp.symbols('A', positive=True)
f = (A + 48 / A) / 4
print("    f(a^2=4) =", f.subs(A, 4), " f(a^2=8) =", f.subs(A, 8), " f decreasing on [4,8]:", sp.simplify(sp.diff(f, A).subs(A, 8)) < 0)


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


def covering_radius_bruteforce(B, n=400, K=6):
    pts = np.array([B @ np.array([p, q]) for p in range(-K, K + 1) for q in range(-K, K + 1)])
    u = np.linspace(0, 1, n)
    best = 0.0
    for uu in u:
        for vv in u:
            x = B @ np.array([uu, vv])
            d = np.min(np.hypot(*(pts - x).T))
            best = max(best, d)
    return best


def cr_formula(B):
    b1, b2 = reduce_basis(B[:, 0].copy(), B[:, 1].copy())
    a_, b_, c_ = np.linalg.norm(b1), np.linalg.norm(b2), np.linalg.norm(b2 - b1)
    return a_ * b_ * c_ / (2 * abs(b1[0] * b2[1] - b1[1] * b2[0]))


W = np.diag([2.0, 2 * np.sqrt(3)])
for tdeg in (0, 3, 10, 22.5, 45):
    t = np.radians(tdeg)
    R = np.array([[-np.sin(t), np.cos(t)], [np.cos(t), np.sin(t)]])
    B = W @ R
    print(f"L2  t={tdeg:5.1f}deg  circumradius formula {cr_formula(B):.6f}  brute-force covering radius (coarse grid) {covering_radius_bruteforce(B, 120):.6f}  <= 2")

ts = np.linspace(0, np.pi / 2, 400001)
vals = []
for t in ts[::50]:
    R = np.array([[-np.sin(t), np.cos(t)], [np.cos(t), np.sin(t)]])
    vals.append(cr_formula(W @ R))
print("L2  max over t (8001 samples) =", max(vals), " (<= 2, attained at t = 0)")
amin = []
for t in ts[::50]:
    R = np.array([[-np.sin(t), np.cos(t)], [np.cos(t), np.sin(t)]])
    b1, b2 = reduce_basis((W @ R)[:, 0].copy(), (W @ R)[:, 1].copy())
    amin.append(np.linalg.norm(b1))
print("L2  shortest vector a ranges over [%.4f, %.4f]  (claim a >= 2, a^2 <= 8)" % (min(amin), max(amin)))

# L3
y = sp.symbols('y', positive=True)
g1 = 8 * y * (1 - 3 * y ** 2 + y ** 2)       # x^2 = 1 - 3y^2
ys = sp.solve(sp.diff(g1, y), y)
print("L3 single: maximiser", ys, " value", [sp.N(g1.subs(y, v)) for v in ys])
g2 = 8 * y * (2 - 3 * y ** 2 + y ** 2)       # x^2 = 2 - 3y^2
ys2 = sp.solve(sp.diff(g2, y), y)
print("L3 even  : maximiser", ys2, " value", [sp.N(g2.subs(y, v)) for v in ys2])
