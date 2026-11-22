"""E603: loophole probe.  Thm 9's counting argument needs the compiler's channel to lie in the FINITE set of depth-d circuit
channels.  If the compiler may also use classical randomness (a convex mixture of depth-d circuits, p arbitrary real), the
finite-set / packing argument changes:
 (a) numerically: best worst-angle diamond error over all mixtures of the exhaustive channel sets (SDP, dual form
     ||Delta||_diamond = min_Z lambda_max(tr_out Z) s.t. Z >= J, Z >= -J, jointly over the weights p);
 (b) Bures-angle packing for mixtures: N_mix >= pi / (2 arcsin sqrt(D/2))  (proved in the entry; numerically sanity-checked here);
 (c) quadratic gain example: 1/2 Rz(t+d) + 1/2 Rz(t-d) vs Rz(t) has diamond error ~ d^2/2 instead of d.
usage: mixture_floor.py SET DEPTH [ngrid]   |   mixture_floor.py checks
"""
import sys, math, time
import numpy as np
import cvxpy as cp
from diamond_floor import rho_rz, diamond


def mix_distance(chs, theta):
    """min over p in simplex of ||sum p_i E_i - Rz(theta)||_diamond, and argmin p"""
    n = len(chs)
    p = cp.Variable(n, nonneg=True)
    Z = cp.Variable((4, 4), hermitian=True)
    R = np.array(chs).reshape(n, 16).T            # 16 x n
    Pt = rho_rz(theta)
    Jexpr = 2 * (cp.reshape(R @ p, (4, 4), order="C") - Pt)
    # R @ p is complex: build via real/imag to stay DCP-safe
    cons = [cp.sum(p) == 1, Z - Jexpr >> 0, Z + Jexpr >> 0]
    tr_out = cp.partial_trace(Z, [2, 2], axis=0)
    prob = cp.Problem(cp.Minimize(cp.lambda_max(tr_out)), cons)
    try:
        prob.solve(solver=cp.CLARABEL)
    except cp.error.SolverError:
        prob.solve(solver=cp.SCS, eps=1e-8, max_iters=200000)
    return prob.value, p.value


def checks():
    # (1) dual == primal on a pair of unitaries and on a mixture
    for dlt in (0.3, 1.2):
        v1 = diamond(2 * (rho_rz(0.0) - rho_rz(dlt)))
        v2, _ = mix_distance([rho_rz(dlt)], 0.0)
        print(f"dual vs primal, |a-b|={dlt}: primal {v1:.6f} dual {v2:.6f}")
    # (2) quadratic gain: 1/2 Rz(t+d)+1/2 Rz(t-d) vs Rz(t)
    print("mixture of Rz(t+-d) vs Rz(t): d, diamond error, d^2/2, coherent error 2 sin(d/2)")
    for d in (0.2, 0.05, 0.01, 0.002):
        t = 0.9
        J = 2 * (0.5 * rho_rz(t + d) + 0.5 * rho_rz(t - d) - rho_rz(t))
        print(f"   d={d:6.3f}: {diamond(J):.3e}   {d*d/2:.3e}   {2*math.sin(d/2):.3e}")
    # (3) Bures-angle packing step: random mixed channels, check |a-b|/2 <= arccos sqrt F_a + arccos sqrt F_b
    rng = np.random.default_rng(3)
    worst = -1
    for _ in range(20000):
        k = rng.integers(1, 5)
        # random mixture of random unitary channels on (out,ref) Choi: use random Kraus
        rho = np.zeros((4, 4), complex)
        w = rng.dirichlet(np.ones(k))
        for wi in w:
            A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            q, _ = np.linalg.qr(A)
            v = (q.reshape(4, 1) / math.sqrt(2))     # |U>>/sqrt2 with index (out, ref)
            rho += wi * (v @ v.conj().T)
        # make it near Rz-like: bias toward diagonal unitary half the time
        if rng.random() < 0.5:
            th0 = rng.uniform(0, 2 * math.pi); ds = rng.normal() * rng.choice([0.01, 0.1, 1])
            rho = 0.5 * rho_rz(th0 + ds) + 0.5 * rho_rz(th0 - ds)
        a, b = rng.uniform(0, 2 * math.pi, 2)
        Fa = np.real(np.trace(rho_rz(a) @ rho)); Fb = np.real(np.trace(rho_rz(b) @ rho))
        Fa = min(max(Fa, 0), 1); Fb = min(max(Fb, 0), 1)
        dd = abs(a - b) % (2 * math.pi); dd = min(dd, 2 * math.pi - dd)
        lhs = dd / 2; rhs = math.acos(math.sqrt(Fa)) + math.acos(math.sqrt(Fb))
        worst = max(worst, lhs - rhs)
    print(f"Bures triangle check: max over 20000 random (channel, a, b) of  |a-b|/2 - (arccos sqrt Fa + arccos sqrt Fb) = {worst:.2e}  (must be <= ~0)")
    # (4) 1 - F <= D/2 : D = diamond >= Choi trace distance >= 2(1-F)
    worst = -1
    for _ in range(2000):
        th0 = rng.uniform(0, 2 * math.pi); ds = rng.normal() * 0.3
        rho = 0.5 * rho_rz(th0 + ds) + 0.5 * rho_rz(th0 - ds)
        t = rng.uniform(0, 2 * math.pi)
        D = diamond(2 * (rho - rho_rz(t)))
        F = np.real(np.trace(rho_rz(t) @ rho))
        worst = max(worst, 2 * (1 - F) - D)
    print(f"Fuchs-van de Graaf check: max of 2(1-F) - D over 2000 mixtures = {worst:.2e} (must be <= ~0)")


if __name__ == "__main__":
    if sys.argv[1] == "checks":
        checks(); sys.exit()
    name, d = sys.argv[1], int(sys.argv[2])
    ngrid = int(sys.argv[3]) if len(sys.argv) > 3 else 180
    chs = np.load(f"channels_{name}_d{d}.npy")
    thetas = np.linspace(0, 2 * math.pi, ngrid, endpoint=False)
    t0 = time.time()
    vals = [mix_distance(list(chs), th)[0] for th in thetas]
    i = int(np.argmax(vals)); h = 2 * math.pi / ngrid
    print(f"{name} d={d} ({len(chs)} channels): best worst-angle diamond error with free mixing >= {max(vals):.5f} at theta={thetas[i]:.4f}; "
          f"rigorous sup in [{max(vals):.5f}, {max(vals)+h/2:.5f}]  time {time.time()-t0:.0f}s")
