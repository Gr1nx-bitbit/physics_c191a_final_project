"""Hardware / fault-tolerance cost models (all times in code cycles; t_cycle converts to seconds).

EVERY number here is an ASSUMPTION unless marked [Litinski T1], which means it was read off Table 1 of
Litinski, Quantum 3, 205 (2019), arXiv:1905.06903 (p_phys = 1e-3 rows, text extracted from the PDF).

A model maps abstract gate classes to latencies on the critical path (cycles):
  h, s   : single-qubit non-Pauli Clifford (H, S, Sdg)         x, z : Pauli (frame, always 0)
  cx     : CNOT / CZ / classically-controlled CZ (all one two-qubit Clifford)
  T      : T/Tdg gate teleported from a distilled magic state, INCLUDING the wait for the measurement outcome
           (reaction) and the expected adaptive S correction
  meas   : single-qubit X measurement plus the classical reaction before anything that depends on it
  mag    : consuming a magic state that is prepared in place (the T|+> in the Gidney AND): latency 0, one state
The scheduler also needs tokens: every T/Tdg/mag consumes one magic state delivered by factories.
"""
import math
from dataclasses import dataclass, field, replace


@dataclass(frozen=True)
class HW:
    name: str
    d: int                 # data code distance (cycles scale with it for lattice surgery)
    t_cycle: float         # seconds per code cycle
    c_h: float
    c_s: float
    c_cx: float
    c_T: float
    c_meas: float
    c_mag: float = 0.0     # latency of a magic state prepared in place (0 = delivered by a factory)
    p_phys: float = 1e-3
    p_th: float = 1e-2
    note: str = ""

    def costs(self):
        return {"h": self.c_h, "s": self.c_s, "cx": self.c_cx, "T": self.c_T, "meas": self.c_meas}


def sc_lattice_surgery(d=21, tau_r=10.0, name=None):
    """Gate-based surface-code lattice surgery (superconducting-like, 1 us cycle).
    ASSUMED: CNOT = 2 sequential merge/split = 2d cycles; H and S = d cycles each (patch deformation / Y-state merge);
    T = ZZ-merge with the magic state (d) + wait for the outcome (tau_r) + expected adaptive S (0.5 d);
    single-qubit measurement = 1 cycle + tau_r.  tau_r = 10 cycles = decoder/classical reaction (10 us at 1 us),
    the value Gidney-Ekera use as reaction time."""
    return HW(name or f"SC-LS(d={d},tau={tau_r:g})", d, 1e-6, d, d, 2 * d, d + tau_r + 0.5 * d, 1 + tau_r,
              note="gate-based lattice surgery; Cliffords cost real time")


def sc_pbc(d=21, tau_r=10.0, name=None):
    """Pauli-based computation (Litinski 'Game of Surface Codes' style) -- the most Clifford-friendly accounting:
    every Clifford is absorbed into the Pauli frame (cost 0); a non-Clifford rotation or a (conjugated) multi-qubit
    Pauli measurement costs one lattice-surgery step d plus the reaction tau_r before the next basis is known.
    CAVEAT: this treats the circuit's T-depth/measurement chain as the Pauli-measurement chain; commuting-rotation
    packing that could shorten it further is not attempted."""
    return HW(name or f"SC-PBC(d={d},tau={tau_r:g})", d, 1e-6, 0, 0, 0, d + tau_r, d + tau_r,
              note="Cliffords free; each T / measurement link costs d + tau_r")


def na_transversal(d=21, tau_r=5.0, name=None):
    """Neutral-atom, transversal-gate style (ASSUMED; not from a specific paper): Cliffords are O(1) rounds
    independent of d (transversal CNOT incl. atom move = 2 rounds, H = S = 1 round), 1 ms per round (readout-limited),
    T = 2 rounds (transversal CNOT with the magic state) + tau_r + 0.5 expected S, measurement 1 + tau_r."""
    return HW(name or f"NA-transv(tau={tau_r:g})", d, 1e-3, 1, 1, 2, 2 + tau_r + 0.5, 1 + tau_r,
              note="d-independent Clifford cost, 1 ms rounds")


def unit(w_meas=1.0, name=None, c_mag=2.0):
    """The E203/E206 convention: every gate one layer, measurement w_meas layers, T free of reaction (T = 1)."""
    return HW(name or f"unit(meas={w_meas:g})", 1, 1.0, 1, 1, 1, 1, w_meas, c_mag=c_mag, note="E203 calibration")


# ---------------------------------------------------------------------------------------------------------
# Factories [Litinski T1] p_phys = 1e-3 rows, single-output protocols: name, p_out, physical qubits, code cycles
FACTORIES = [
    ("15to1_17,7,7", 4.5e-8, 4620, 42.6),
    ("15to1_11,5,5 x 15to1_25,11,11", 2.7e-12, 30700, 82.5),
    ("15to1_13,5,5 x 15to1_29,11,13", 3.3e-14, 39100, 97.5),
    ("15to1_17,7,7 x 15to1_41,17,17", 4.5e-20, 73400, 128.0),
]


def pick_factory(n_tokens, budget=1e-2, scale_t=1.0):
    """Cheapest (in footprint x time) listed factory with p_out * n_tokens <= budget.  scale_t rescales its duration
    (used for the neutral-atom model sensitivity).  Returns (name, p_out, qubits, cycles)."""
    for nm, p, q, t in FACTORIES:
        if p * n_tokens <= budget:
            return nm, p, q, t * scale_t
    nm, p, q, t = FACTORIES[-1]
    return nm + " (insufficient)", p, q, t * scale_t


def p_logical(d, p=1e-3, p_th=1e-2):
    """Logical error per patch per code cycle: standard heuristic 0.1 (p/p_th)^((d+1)/2)."""
    return 0.1 * (p / p_th) ** ((d + 1) / 2)


def choose_d(n_patches, cycles_of_d, budget=1e-2, p=1e-3, p_th=1e-2, dmax=61):
    """Smallest odd d with n_patches * cycles * p_L(d) <= budget, where cycles_of_d(d) gives the run length."""
    for d in range(3, dmax, 2):
        if n_patches * cycles_of_d(d) * p_logical(d, p, p_th) <= budget:
            return d
    return dmax


def tiles(n_logical):
    """Litinski's intermediate-block layout: 2n + ceil(sqrt(8n)) + 1 tiles for n data logical qubits (routing + ancilla)."""
    return 2 * n_logical + math.ceil(math.sqrt(8 * n_logical)) + 1


def patch_qubits(d):
    return 2 * d * d       # d^2 data + d^2 - 1 measure qubits, rounded up
