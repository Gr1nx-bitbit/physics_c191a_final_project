"""E601: exact worst-angle DIAMOND error floors  f_d = sup_theta min_{E in channels(d)} || E - Rz(theta) ||_diamond
(unnormalised trace-norm convention, values in [0,2]) for exhaustive channel sets (enum_channels.py), by SDP (cvxpy).

Channels are the 4x4 matrices rho = Choi/2 with index (out, ref) from chan.run.  Diamond norm of the Hermitian-preserving
difference Delta = E - U with Choi J = 2 (rho_E - rho_U):
   ||Delta||_diamond = max tr(J (P - Q))  s.t. P,Q >= 0 (4x4), P + Q <= I_out (x) sigma, sigma >= 0 (2x2), tr sigma = 1.
Rigorous sup over theta: f(theta) = min_E ||E - Rz(theta)||_diamond is 1-Lipschitz in theta (||Rz(a)-Rz(b)|| = 2 sin(|a-b|/2)),
so the max over a grid with spacing h lies in [grid max, grid max + h/2].
usage: diamond_floor.py SET DEPTH [ngrid]
"""
import sys, math, time
import numpy as np
import cvxpy as cp

_J = cp.Parameter((4, 4), hermitian=True)
_P = cp.Variable((4, 4), hermitian=True)
_Q = cp.Variable((4, 4), hermitian=True)
_S = cp.Variable((2, 2), hermitian=True)
_prob = cp.Problem(
    cp.Maximize(cp.real(cp.trace(_J @ (_P - _Q)))),
    [_P >> 0, _Q >> 0, _S >> 0, cp.trace(_S) == 1, cp.kron(np.eye(2), _S) - _P - _Q >> 0])


def diamond(J):
    _J.value = (J + J.conj().T) / 2
    _prob.solve(solver=cp.CLARABEL)
    return _prob.value


def rho_rz(theta):
    Rz = np.diag([np.exp(-1j * theta / 2), np.exp(1j * theta / 2)])
    phi = np.zeros(4, complex)
    for r in (0, 1):
        for o in (0, 1):
            phi[2 * o + r] = Rz[o, r] / math.sqrt(2)
    return np.outer(phi, phi.conj())


def trace_norm_herm(M):
    return np.abs(np.linalg.eigvalsh((M + M.conj().T) / 2)).sum()


def f_theta(chs, theta, cache=None):
    """min over channels of the exact diamond distance; Choi trace distance (<= diamond) used to prune."""
    P = rho_rz(theta)
    dc = np.array([trace_norm_herm(c - P) for c in chs])        # Choi trace distance, unnormalised: lower bound on diamond
    order = np.argsort(dc)
    best = float("inf"); arg = None
    for idx in order:
        if dc[idx] >= best - 1e-12:
            break
        v = diamond(2 * (chs[idx] - P))
        if v < best:
            best, arg = v, idx
    return best, arg, dc.min()


if __name__ == "__main__":
    # self test: Rz(a) vs Rz(b) -> 2 sin(|a-b|/2); and identity channel vs Rz
    for dlt in (0.1, 1.0, 2.5, math.pi):
        v = diamond(2 * (rho_rz(0.0) - rho_rz(dlt)))
        print(f"self-test |a-b|={dlt:.3f}: SDP {v:.6f}  2 sin(d/2) = {2*math.sin(dlt/2):.6f}")
    name, d = sys.argv[1], int(sys.argv[2])
    ngrid = int(sys.argv[3]) if len(sys.argv) > 3 else 360
    chs = np.load(f"channels_{name}_d{d}.npy")
    print(f"{name} d={d}: {len(chs)} channels, grid {ngrid}")
    t0 = time.time()
    thetas = np.linspace(0, 2 * math.pi, ngrid, endpoint=False)
    vals = []
    for th in thetas:
        v, a, dc = f_theta(chs, th)
        vals.append((v, dc))
    vals = np.array(vals)
    i = int(np.argmax(vals[:, 0]))
    h = 2 * math.pi / ngrid
    print(f"  sup_theta min_E diamond >= {vals[:,0].max():.5f} at theta={thetas[i]:.4f}; rigorous interval [{vals[:,0].max():.5f}, {vals[:,0].max()+h/2:.5f}] (grid {h:.4f})")
    print(f"  worst-angle Choi trace error (lower bound on diamond) on same grid: {vals[:,1].max():.5f}   time {time.time()-t0:.0f}s")
    # local refinement of the maximiser of f (golden-section on the best grid window is unsafe for a min of many functions; do fine scan)
    lo, hi = thetas[i] - h, thetas[i] + h
    fine = np.linspace(lo, hi, 61)
    fv = [f_theta(chs, t)[0] for t in fine]
    j = int(np.argmax(fv))
    print(f"  fine scan near maximiser: max {max(fv):.5f} at theta={fine[j]:.5f}")
    # approximate also by the mean to show the typical error
    print(f"  mean over grid of f(theta): {vals[:,0].mean():.4f}   (min {vals[:,0].min():.4f})")
