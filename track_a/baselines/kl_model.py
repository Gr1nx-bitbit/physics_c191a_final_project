"""Resource model for the Kim-Laakkonen catalytic phase gate, using the circuits built and verified in kl.py.

eps convention: operator norm up to global phase (same as pygridsynth and as phase_gradient.py).

Bit-count choices
  "tight" : my own derivation, checked numerically in kl.py.  For ANY normalised catalyst psi' =  a psi + Delta_perp,
            lam = <psi'|U^d|psi'> = |a|^2 w^d + <Delta_perp|U^d|Delta_perp>, so the data channel (multiplier lam on the
            coherence) has |lam - w^d| <= 2 |Delta_perp|^2.  Hence the catalyst error enters QUADRATICALLY:
            error <= (rounding) + |Delta|^2 with |Delta| <= 2^(-b/2) (padded |0> label) + b*eta (b factor rotations).
            Choose eta = 2^(-b/2)/b  =>  error <= 2 sin(pi/(4N)) + 4 * 2^-b.   (Paper's Thm 11 uses |Delta| itself.)
  "proof" : constants of Theorem 11 of the paper with r = w = 1: pi/N <= delta/2 and sqrt(1/2^b) <= delta/(8 sqrt 2),
            eta = delta/(8 sqrt2 * b)  (first-order bound because the factory is uncomputed at the end).
"""
import math
import numpy as np
from kl import online_cost, inplace_perm_circuit, perm_table, primitive_poly, check_perm
from gates import cost, classify


def gs_T(eta):
    return 3.024 * math.log2(1 / eta) + 2.74


def gs_depth(eta):
    return 7.543 * math.log2(1 / eta) + 14.67


def b_tight(eps):
    b = 3
    while 2 * math.sin(math.pi / (4 * ((1 << b) - 1))) + 4 * 2.0 ** (-b) > eps:
        b += 1
    return b


def b_proof(delta):
    b = 3
    while not (math.pi / ((1 << b) - 1) <= delta / 2 and math.sqrt(2.0 ** (-b)) <= delta / (8 * math.sqrt(2))):
        b += 1
    return b


def eta_tight(b):
    return 2.0 ** (-b / 2) / b


def eta_proof(delta, b):
    return delta / (8 * math.sqrt(2) * b)


# permutation circuit depth (tree_fo variant): built for b <= 11; quadratic fit beyond
_DEPTH_FIT = None


def perm_depth(b):
    global _DEPTH_FIT
    if b <= 11:
        circ, nq, X, anc = inplace_perm_circuit(perm_table(primitive_poly(b), b), b, "tree_fo")
        c2, _ = classify(circ, nq, X)
        return cost(c2, nq)["depth"], False
    if _DEPTH_FIT is None:
        xs = list(range(6, 12))
        ys = [perm_depth(x)[0] for x in xs]
        _DEPTH_FIT = np.polyfit(xs, ys, 2)
    return float(np.polyval(_DEPTH_FIT, b)), True


def kl_model(eps, variant="tight"):
    if variant == "tight":
        b = b_tight(eps); eta = eta_tight(b)
    else:
        b = b_proof(eps); eta = eta_proof(eps, b)
    on = online_cost(b)
    # preparation (Section 5): b parallel phase-state rotations, then the in-place permutation (tree decoder with
    # fan-out, built in kl.py: T-count 8(2^b - 2), T-depth 4(b-1), qubits 2^(b+1) + b - 1)
    rot_T = b * gs_T(eta)
    pd, extrap = perm_depth(b)
    prep = dict(t_count=rot_T + 8 * ((1 << b) - 2), t_depth=gs_T(eta) + 4 * (b - 1),
                depth=gs_depth(eta) + pd, qubits=(1 << (b + 1)) + b - 1, depth_extrapolated=extrap,
                rot_t_count=rot_T, perm_t_count=8 * ((1 << b) - 2), eta=eta)
    return dict(eps=eps, variant=variant, b=b, online=on, prep=prep,
                total=dict(qubits=max(on["qubits"], prep["qubits"]) + 0,
                           t_count=on["t_count"] + prep["t_count"],
                           t_depth=on["t_depth"] + prep["t_depth"],
                           depth=on["depth"] + prep["depth"]))


if __name__ == "__main__":
    print("variant | eps | b | online qubits | T | T-depth | depth || prep qubits | prep T (rot + perm) | prep T-depth | prep depth")
    for v in ("tight", "proof"):
        for eps in (1e-3, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30):
            m = kl_model(eps, v)
            o, p = m["online"], m["prep"]
            print(f"{v:5s} | {eps:.0e} | {m['b']:3d} | {o['qubits']:4d} | {o['t_count']:4d} | {o['t_depth']} | {o['depth']} || "
                  f"{float(p['qubits']):.2e} | {float(p['t_count']):.2e} ({float(p['rot_t_count']):.0f}+{float(p['perm_t_count']):.1e}) | "
                  f"{p['t_depth']:.0f} | {p['depth']:.0f}{'*' if p['depth_extrapolated'] else ''}")
