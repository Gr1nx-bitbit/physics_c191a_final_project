"""(c) Packing / diamond-norm conventions and forced depth with explicit conventions.
1. diamond distance of Rz(a),Rz(b): closed form 2*sqrt(1-min_rho|tr rho U^dag V|^2) vs brute force over input states with reference.
2. operator-norm eps of the construction => unnormalised diamond error of the reduced channel <= 2 eps (random test).
3. forced minimum depth with eps_diamond = 2*eps (the correct translation), several g1 / gate-set variants."""
import math, sys
import numpy as np
sys.path.insert(0, "../../../track_b")
from lower_bound import bits_tight, n_tight

rng = np.random.default_rng(1)

def rz(a): return np.diag([np.exp(-1j*a/2), np.exp(1j*a/2)])

def trace_norm(M): return np.linalg.svd(M, compute_uv=False).sum()

def dia_brute(U, V, trials=4000):
    best = 0
    for _ in range(trials):
        v = rng.normal(size=4) + 1j*rng.normal(size=4); v /= np.linalg.norm(v)   # system (x) reference
        psi = v.reshape(2, 2)
        a = U @ psi; b = V @ psi
        D = np.outer(a.ravel(), a.ravel().conj()) - np.outer(b.ravel(), b.ravel().conj())
        best = max(best, trace_norm(D))
    # also maximally entangled
    psi = np.eye(2)/np.sqrt(2); a = U @ psi; b = V @ psi
    D = np.outer(a.ravel(), a.ravel().conj()) - np.outer(b.ravel(), b.ravel().conj())
    return max(best, trace_norm(D))

print("1. diamond distance Rz(a) vs Rz(b) (unnormalised trace-norm convention): brute force vs 2 sin(|a-b|/2)")
for d in (0.01, 0.3, 1.0, 2.5, math.pi, 4.0, 5.5):
    bf = dia_brute(rz(0), rz(d))
    cf = 2*abs(math.sin(d/2))
    print(f"   |a-b|={d:6.3f}  brute {bf:.5f}  closed form 2|sin(d/2)| {cf:.5f}")

print("\n2. random isometry-closeness test: ||C(|0>x I) + |0>x U|| <= eps  =>  ||Phi - U||_diamond(unnorm) <= 2 eps ?")
worst = 0
for t in range(3000):
    na = 2  # ancilla qubits
    dim = 2*(2**na)
    # random unitary C near the target block structure: C = exp(i H) * target-ish
    th = rng.uniform(0, 2*np.pi); U = rz(th)
    # start from a unitary C0 with C0(|0>x I) = -|0>x U, then perturb
    from scipy.linalg import expm, qr
    Q, _ = qr(rng.normal(size=(dim, dim)) + 1j*rng.normal(size=(dim, dim)))
    # build C0: first two columns (anc=0 block) = -|0>x U, complete with random orthonormal
    e0 = np.zeros((dim, 2), complex)
    e0[0:2, :] = -U
    M = np.hstack([e0, Q])
    Qc, _ = qr(M); 
    Qc[:, :2] = e0                            # keep first two columns exactly
    Z = rng.normal(size=(dim, dim-2)) + 1j*rng.normal(size=(dim, dim-2))
    Z = Z - e0 @ (e0.conj().T @ Z)
    Qo, _ = qr(Z, mode='economic')
    C0 = np.hstack([e0, Qo])
    s = 10**rng.uniform(-4, -0.5)
    Hh = rng.normal(size=(dim, dim)) + 1j*rng.normal(size=(dim, dim)); Hh = (Hh + Hh.conj().T)/2
    C = expm(1j*s*Hh) @ C0
    eps = np.linalg.norm(C[:, :2] - e0, 2)
    # channel on system: input psi (x) ref, anc |0>; C acts on (anc,sys)
    # rho_out(sys,ref) = Tr_anc
    psi = np.eye(2)/np.sqrt(2)               # max entangled
    out = (C[:, :2] @ psi)                   # (anc*2+sys? layout: index = anc*2+sys), ref axis from psi cols
    out = out.reshape(2**na, 2, 2)           # anc, sys, ref
    ref_out = (e0 @ psi).reshape(2**na, 2, 2)
    # unitary reduced states
    rho = np.einsum("asr,atq->srtq", out, out.conj()).reshape(4, 4)
    rho0 = np.einsum("asr,atq->srtq", ref_out, ref_out.conj()).reshape(4, 4)
    d1 = trace_norm(rho - rho0)
    worst = max(worst, d1/eps)
print(f"   max over random trials of  ||rho-rho0||_1 / eps  (max-entangled input, a lower bound on the diamond norm) = {worst:.3f}  (<= 2 predicted)")

def bits_gen(d, g1, n2, k=2):
    return sum(k**l*math.log2(1+g1+n2*(k**l+1)) for l in range(d)) + math.log2(k**d+1)

def min_depth(bf, nbits, dmax=30):
    for d in range(1, dmax):
        if bf(d) >= nbits: return d

print("\n3. forced min depth (d such that B_d >= log2 N).  eps = circuit operator-norm error.")
print("   code convention: sin(D/2) <= eps_code ; correct: sin(D/2) <= 2 eps -> N >= pi/arcsin(2 eps)")
rows = []
print("   eps    | log2N(code) log2N(2eps) | g1=2,CX | g1=4,CX | g1=5,CX | g1=6,CX | g1=8,CX | g1=8,CX+CZ")
for e in [1e-3, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30, 1e-100, 1e-300]:
    n0 = math.log2(math.pi/math.asin(e)); n1 = math.log2(math.pi/math.asin(min(2*e, 1)))
    f = lambda g, n2, nb: min_depth(lambda d: bits_gen(d, g, n2), nb)
    print(f"   {e:6.0e} | {n0:9.2f} {n1:9.2f} | " + " | ".join(f"{f(g,n2,n0)}->{f(g,n2,n1)}".rjust(7) for g, n2 in [(2,2),(4,2),(5,2),(6,2),(8,2),(8,3)]))
