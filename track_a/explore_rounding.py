"""Exact end-to-end error of one OAA step and error-optimal rounding (new, builds on Lemma 5).

Paper eq. (72): for block B = z I (z = r e^{i phi}) the amplified isometry K satisfies
    (K - V0 U)^dag (K - V0 U) = (2 - 2 alpha(r) cos(phi - t)) I,   alpha(r) = 3r - 4 r^3,
with U = Rz(theta), t = theta/2. So the *exact* operator-norm error is
    E(z) = sqrt(2 - 2 alpha(|z|) cos(arg z - t)).
Near r = 1/2, with z - e^{it}/2 = Delta (radial) + i tau (tangential):
    E^2 ~ 4 tau^2 + 12 Delta^2   (not the isotropic 13 delta^2 used in the proof).
The paper picks the integers (n_j) by Euclidean rounding; here we pick the lattice
point of {(a,b): a = b mod 2} minimizing E and measure the sup over theta of E * 2^m.

Usage: python3 explore_rounding.py
"""
import numpy as np


def exact_err(z, t):
    r = np.abs(z)
    alpha = 3 * r - 4 * r ** 3
    return np.sqrt(np.maximum(2 - 2 * alpha * np.cos(np.angle(z) - t), 0))


def candidates(theta, m, radius=3):
    Q = 2 ** m
    tx, ty = Q * np.cos(theta / 2) / 2, Q * np.sin(theta / 2) / 2
    a0, b0 = int(np.round(tx)), int(np.round(ty))
    pts = [(a0 + da, b0 + db) for da in range(-radius, radius + 1)
           for db in range(-radius, radius + 1) if (a0 + da - b0 - db) % 2 == 0]
    return np.array(pts)


def best(theta, m, mode):
    Q = 2 ** m
    t = theta / 2
    P = candidates(theta, m)
    z = (P[:, 0] + 1j * P[:, 1]) / Q
    if mode == "euclid":
        k = np.argmin(np.abs(z - 0.5 * np.exp(1j * t)))
    else:
        k = np.argmin(exact_err(z, t))
    return exact_err(z[k], t)


if __name__ == "__main__":
    # sanity: exact_err against dense simulation from verify_block
    from verify_block import full_amp_error, tight_ns, paper_ns
    for ns in (paper_ns, tight_ns):
        for th in (0.3, 1.7, 4.4):
            m = 6
            n = ns(th, m)
            z = ((n[0] - n[1]) + 1j * (n[2] - n[3])) / 2 ** m
            print(ns.__name__, th, f"closed form {exact_err(z, th/2):.6f}  dense {full_amp_error(th, m, ns):.6f}")

    m = 20  # near the continuum limit; E * 2^m is the scale-free constant
    ths = np.linspace(0, 2 * np.pi, 40001)[:-1]
    for mode in ("euclid", "exact"):
        e = np.array([best(th, m, mode) for th in ths]) * 2 ** m
        print(f"{mode:6s} rounding: sup_theta E*2^m = {e.max():.4f}   mean = {e.mean():.4f}")
    print("paper: epsilon = 5*delta, delta = 2*sqrt(2)/2^m  ->  E*2^m <= %.3f" % (5 * 2 * np.sqrt(2)))
