"""Resource model for the Vasconcelos Rz(theta) synthesis (paper Thm 8, Lemmas 2-5).

Counts qubits, Toffoli count/depth and T-count/T-depth of
    C = Amp(W) = W R0 W^dag R0 W,    W = H_A L^dag SELECT L H_A
for the bounded-width ({X, CNOT, Toffoli}) construction. Clifford gates and
Hadamards are free in every metric here, so "depth" means Toffoli layers or
T layers, not total circuit depth.

Everything below is a hand model of the paper's circuit; nothing is simulated.
The numerical checks live in verify_*.py.

Usage: python3 resource_model.py
"""
import math
from dataclasses import dataclass, replace

# Cost of one Toffoli in Clifford+T, split by whether it computes into a fresh
# target (compute) or is the inverse of such a computation (uncompute).
#   std7    : textbook 7-T Toffoli, T-depth 3, no ancilla
#   tdepth1 : 7 T, T-depth 1, 4 extra ancillas per Toffoli running in parallel
#   gidney  : temporary logical-AND, 4 T compute, uncompute by measurement (0 T).
#             Assumes every tree Toffoli targets a fresh qubit. In Lemma 3 the L
#             Toffoli targets a qubit that already holds L_hi, but L = L_hi OR
#             (E_hi AND L_lo), so it can be rearranged into AND-into-fresh + CNOTs.
TOFFOLI_MODELS = {
    "std7": dict(tc=7, td=3, uc=7, ud=3, anc=0, dc=11, du=11),
    "tdepth1": dict(tc=7, td=1, uc=7, ud=1, anc=4, dc=None, du=None),
    "gidney": dict(tc=4, td=2, uc=0, ud=0, anc=0, dc=11, du=3),
}
# dc/du = total depth (every H/S/T/CNOT layer counts) of one compute/uncompute Toffoli layer.
# std7: Nielsen-Chuang circuit, checked and scheduled in toffoli_depth.py (depth 11, 7 T).
# gidney: AND gadget checked in toffoli_depth.py (compute depth 11, 4 T); uncompute is
#   H + measure + classically-controlled CZ, taken as depth 3 (feed-forward latency ignored).
# tdepth1: total depth not modelled (no verified circuit here).
CLIFFORD_OVERHEAD = 36   # per Amp: leaf CNOT/X layers, e-bit CNOTs, SELECT, Hadamards, reflection X/Z layers


@dataclass(frozen=True)
class Config:
    name: str = "as_written"
    parallel: bool = False    # run the 3 threshold comparators in parallel (3 workspaces)
    persist: bool = False     # keep the 3 comparison trees alive across SELECT (needs parallel)
    prune: bool = False       # drop gates on constant padding leaves
    fast_merge: bool = False  # CNOT-copy E_hi so the E and L Toffolis of a merge run in parallel
    tight_m: bool = False     # exact-error optimal rounding (m from sup E*2^m <= 2.85) instead of 5*delta bound
    toffoli: str = "std7"
    # block-encoding variant: "paper" (3 comparators, 4 interval bits), or the new
    # single_comparator.py designs: "two_tree" (2 parallel comparators, sign kickback) and
    # "one_tree" (1 comparator, threshold selected by a branch qubit). New variants need persist.
    variant: str = "paper"


def address_bits(eps, tight, variant="paper"):
    """Number of address qubits m (excluding the branch qubit of the new variants)."""
    if tight and variant != "paper":
        # single_comparator.py: sup_theta E * 2^m <= 1.96 (lattice Z^2, error-optimal rounding);
        # threshold Q handled by a Clifford sign flip. Use 2.05.
        return math.ceil(math.log2(2.05 / eps))
    if tight:
        # Exact end-to-end error (paper eq. 72) with error-optimal rounding on the
        # even-sum lattice: sup_theta E * 2^m <= 2.80 for m = 4..20 (explore_rounding.py, theta grid of
        # 20-40k points). Empirical, not a proof; use 2.85 for margin.
        return math.ceil(math.log2(2.85 / eps))
    delta = min(eps / 5, 1 / 8)
    return math.ceil(math.log2(2 * math.sqrt(2) / delta))


def model(eps, cfg):
    m = address_bits(eps, cfg.tight_m, cfg.variant)
    ell = max(1, math.ceil(math.log2(m)))
    m_pad = 2 ** ell
    f = 1 if cfg.fast_merge else 2          # Toffoli layers per merge level
    leaves = m if cfg.prune else m_pad
    nodes = leaves - 1
    tree_toff = 2 * nodes                   # E and L Toffoli per merge
    tree_q = 2 * (leaves + nodes) + (nodes if cfg.fast_merge else 0)

    # Tree evaluations per W, and the Toffoli layers they occupy (compute phase;
    # the uncompute phase has the same shape).
    leaf_extra_layers = 0
    leaf_toff = 0
    refl_bits = m                               # address bits reflected by R0
    if cfg.variant == "paper":
        n_trees_alive = 3 if cfg.parallel else 1
        if cfg.persist:
            assert cfg.parallel
            trees_per_W, layers_per_W = 3, ell * f
        elif cfg.parallel:
            trees_per_W, layers_per_W = 6, 2 * ell * f
        else:
            trees_per_W, layers_per_W = 6, 6 * ell * f
    else:
        assert cfg.persist and cfg.parallel
        n_trees_alive = trees_per_W = 2 if cfg.variant == "two_tree" else 1
        layers_per_W = ell * f
        refl_bits = m + 1                       # branch qubit joins the reflected register
        if cfg.variant == "one_tree":
            leaf_extra_layers = 1               # leaf Toffoli for L_j = M_j(beta) AND NOT x_j
            leaf_toff = m                       # worst case over angles (where A_j != B_j)
    # Each tree_per_W is one compute + one uncompute.
    refl_tof = refl_bits - 1
    comp_layers = 3 * (layers_per_W + leaf_extra_layers) + 2 * math.ceil(math.log2(refl_bits))
    unc_layers = comp_layers
    comp_toff = 3 * trees_per_W * (tree_toff + leaf_toff) + 2 * refl_tof
    unc_toff = comp_toff

    tm = TOFFOLI_MODELS[cfg.toffoli]
    t_count = comp_toff * tm["tc"] + unc_toff * tm["uc"]
    t_depth = comp_layers * tm["td"] + unc_layers * tm["ud"]

    n_trees = n_trees_alive
    total_depth = (None if tm["dc"] is None else
                   comp_layers * tm["dc"] + unc_layers * tm["du"] + CLIFFORD_OVERHEAD
                   + (2 * 3 * ell if cfg.fast_merge else 0)
                   + (2 * 3 * ell if cfg.variant == 'one_tree' else 0))   # beta fan-out CNOT depth
    if cfg.variant == "paper":
        qubits = m + 1 + 4 + (0 if cfg.persist else 3) + n_trees * tree_q
    else:
        qubits = m + 1 + 1 + n_trees * tree_q       # address + branch qubit + system + trees
    peak_par = n_trees * (m_pad // 2) * (2 if cfg.fast_merge else 1)
    qubits += tm["anc"] * peak_par

    return dict(eps=eps, m=m, ell=ell, qubits=qubits,
                toff_count=comp_toff + unc_toff,
                toff_depth=comp_layers + unc_layers,
                t_count=t_count, t_depth=t_depth, total_depth=total_depth)


def gridsynth(eps):
    """Ancilla-free Rz baseline, fit to pygridsynth on random angles (baseline_gridsynth.py,
    eps = 1e-2..1e-40): T-count = 3.024 log2(1/eps) + 2.74. A single-qubit word has
    T-depth == T-count. pygridsynth's eps is operator-norm up to global phase."""
    t = 3.024 * math.log2(1 / eps) + 2.74
    # word length of gridsynth output = total depth on one wire: 7.543 log2(1/eps) + 14.67
    return dict(qubits=1, t_count=t, t_depth=t, total_depth=7.543 * math.log2(1 / eps) + 14.67)


CONFIGS = [
    Config("as_written"),
    Config("parallel", parallel=True),
    Config("par+persist", parallel=True, persist=True),
    Config("par+persist+prune", parallel=True, persist=True, prune=True),
    Config("all+fast_merge", parallel=True, persist=True, prune=True, fast_merge=True),
    Config("all+tight_m", parallel=True, persist=True, prune=True, fast_merge=True, tight_m=True),
    Config("NEW two_tree", parallel=True, persist=True, prune=True, fast_merge=True, tight_m=True, variant="two_tree"),
    Config("NEW one_tree", parallel=True, persist=True, prune=True, fast_merge=True, tight_m=True, variant="one_tree"),
]


def table(tof, eps_list):
    print(f"\n### Toffoli model: {tof}")
    print("| eps | config | m | qubits | Toffoli cnt | Toffoli depth | T-count | T-depth | gridsynth T |")
    print("|---|---|---|---|---|---|---|---|---|")
    for eps in eps_list:
        g = gridsynth(eps)
        for cfg in CONFIGS:
            r = model(eps, replace(cfg, toffoli=tof))
            print(f"| {eps:.0e} | {cfg.name} | {r['m']} | {r['qubits']} | {r['toff_count']} | "
                  f"{r['toff_depth']} | {r['t_count']} | {r['t_depth']} | {g['t_depth']:.0f} |")


if __name__ == "__main__":
    eps_list = [1e-3, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30]
    for tof in TOFFOLI_MODELS:
        table(tof, eps_list)
