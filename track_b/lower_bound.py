"""Track B: explicit-constant versions of the Omega(loglog 1/eps) depth lower bound (paper Thm 9).

Argument: any depth-d family approximating every Rz(theta) to diamond error eps must
realize at least N(eps) distinct output channels; depth-d light cones realize at most
2^{B_d} of them. So  d >= min{d : 2^{B_d} >= N(eps)}.

Three versions of B_d / N:
  paper   : proof's literal counting (layer x gate-type x ordered support per gate occurrence,
            <= (r^d - 1)/(r - 1) gates), with the constants made explicit. N = floor(1/(4 eps)).
  tight   : per-layer counting on the cone (see below) and exact packing N = pi / arcsin(eps).
  exact   : brute-force count of distinct channels (d = 1, 2 only), see exact_channels.py.

'tight' counting (r = 2, single-qubit gate set of size g1, CNOT):
  Going backwards from the output, at distance l from the end the cone holds W_l <= 2^l wires.
  Each cone wire's gate in that layer is one of: none, a single-qubit gate (g1), or CNOT with
  a partner that is another cone wire or a fresh wire, in either role: 2 (W_l + 1).
  This overcounts (matched pairs are counted twice), which is fine for an upper bound.
      B_d = sum_{l=0}^{d-1} 2^l log2(1 + g1 + 2 (2^l + 1))  +  log2(2^d + 1)
  where the last term is the choice of which cone input wire is the data qubit (or none).
  Fresh-wire (|0>) redundancies such as CNOT with |0> control are NOT exploited.

Packing: a channel eps-close (diamond) to both Rz(a) and Rz(b) forces 2 sin(|a-b|/2) <= 2 eps
(diamond distance between Rz(a), Rz(b) is exactly 2 sin(|a-b|/2) for |a-b| <= pi), so one
channel serves an arc of length <= 2 arcsin(eps) of the circle of length 2 pi:
      N >= pi / arcsin(eps).

Usage: python3 lower_bound.py
"""
import math


def bits_paper(d, g, r):
    """log2 of the paper's bound on the number of depth-d light-cone circuits (explicit constants)."""
    n_gates = (r ** d - 1) // (r - 1) if r > 1 else d
    per_gate = d * g * sum((r ** d) ** k for k in range(1, r + 1))
    # sum over n <= n_gates of per_gate^n  <= (n_gates+1) * per_gate^n_gates ; times (r^d + 1) data choices
    return n_gates * math.log2(per_gate) + math.log2(n_gates + 1) + math.log2(r ** d + 1)


def bits_tight(d, g1):
    s = sum(2 ** l * math.log2(1 + g1 + 2 * (2 ** l + 1)) for l in range(d))
    return s + math.log2(2 ** d + 1)


def n_paper(eps):
    return math.floor(1 / (4 * eps))


def n_tight(eps):
    """Packing number for a *diamond* error budget of eps. The circuits' operator-norm error e gives diamond
    error <= 2e (E243), so callers passing an operator-norm eps should pass 2*eps; see lb_depth() in
    crossover.py. Here eps is the diamond error exactly as in the paper's Thm 9."""
    return math.pi / math.asin(eps)


def min_depth(bits_fn, n_needed_bits, dmax=20):
    for d in range(1, dmax):
        if bits_fn(d) >= n_needed_bits:
            return d
    return None


def table():
    print("B_d (log2 of #circuits upper bound) by depth:")
    print("  d | paper(g=3,r=2) | paper(g=8,r=2) | tight(g1=2: H,T) | tight(g1=6: H,S,T,Td,X,Z)")
    for d in range(1, 7):
        print(f"  {d} | {bits_paper(d,3,2):13.1f}  | {bits_paper(d,8,2):13.1f}  | {bits_tight(d,2):15.1f}  | {bits_tight(d,6):15.1f}")
    print("\nMinimum depth forced by each version (diamond error eps):")
    print("   eps    | log2 N paper | log2 N tight | d_paper{H,T,CNOT} | d_paper g=8 | d_tight{H,T} | d_tight g1=6")
    for e in [1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 1e-10, 1e-15, 1e-20, 1e-30, 1e-60, 1e-100, 1e-300]:
        npb = math.log2(max(n_paper(e), 1)) if e > 1e-15 else math.log2(1 / (4 * e))
        ntb = math.log2(n_tight(e))
        dp3 = min_depth(lambda d: bits_paper(d, 3, 2), npb)
        dp8 = min_depth(lambda d: bits_paper(d, 8, 2), npb)
        dt2 = min_depth(lambda d: bits_tight(d, 2), ntb)
        dt6 = min_depth(lambda d: bits_tight(d, 6), ntb)
        print(f"  {e:7.0e} | {npb:11.1f}  | {ntb:11.1f}  | {dp3:9d}         | {dp8:6d}      | {dt2:6d}       | {dt6:6d}")


if __name__ == "__main__":
    table()
