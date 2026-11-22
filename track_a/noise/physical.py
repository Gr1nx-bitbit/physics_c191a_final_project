"""E901 / E904: physical (non-fault-tolerant) noise model on the gate lists of gatelists.json.

ASSUMPTIONS (all explicit; every one is varied in sensitivity()):
  A1  Pauli noise, independent per location: gate-output depolarizing events with probability p_1q (H, S, T, in-place magic state MAG),
      p_cx (CX, classically-controlled CZ), p_meas (measurement flip / reset), p_idle per allocated-qubit layer.
      Defaults p_1q = 0.1 p, p_cx = p, p_meas = p, p_idle = 0.1 p  (p = two-qubit error rate).
  A2  First-order, union-bound: Lambda = sum_loc p_loc * w_loc; failure = 1 - exp(-Lambda).  w = 1 for every fault ('pessimistic'),
      or w = measured mean trace-distance damage per fault class from fault injection ('optimistic', E902).
  A3  Total error of a rotation = synthesis error eps (operator norm, coherent; counts one-for-one as worst-case trace distance)
      + failure probability.  Alternative: eps^2 + Lambda (average-infidelity accounting; coherent error adds in quadrature).
  A4  Idle exposure = qubit-layers between a qubit's first and last gate (segments cut at measurement), unit-time ASAP schedule with
      every gate one layer and the measurement + feed-forward latency wmeas layers (E203 convention).  No gate parallelism limits.
  A5  T gate on hardware = a physical single-qubit gate (error p_1q), no distillation (that is the fault-tolerant model, physical.py is not).
  A6  Gridsynth circuit = the as-lowered H/S/T word of the median-T-count angle (no Clifford merging): 253 layers at 1e-10 (E205: ~206 merged).
"""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
GL = json.load(open(os.path.join(HERE, "gatelists.json")))
METHODS = ["gs", "vas_one", "vas_paper", "four", "pg_ripple", "pg_dkrs", "kl"]
LABEL = {"gs": "gridsynth", "vas_one": "Vasconcelos 1-comparator", "vas_paper": "Vasconcelos paper", "four": "four-type",
         "pg_ripple": "phase gradient (ripple)", "pg_dkrs": "phase gradient (log-depth)", "kl": "Kim-Laakkonen step (no catalyst)"}
COLOR = {"gs": "#2a78d6", "vas_one": "#eb6834", "vas_paper": "#e34948", "four": "#4a3aa7", "pg_ripple": "#1baf7a",
         "pg_dkrs": "#eda100", "kl": "#e87ba4"}
WREF = math.pi / 4
KS = np.arange(1, 61)

_tab = {}
for r in GL:
    k = round(-math.log10(r["eps"]))
    _tab[(r["method"], k, r["wmeas"])] = r


def fields(method, wmeas):
    """arrays over k = 2..60 of the numeric fields"""
    rows = [_tab[(method, int(k), wmeas)] for k in KS]
    c = lambda key: np.array([r["counts"][key] for r in rows], float)
    f = dict(n1=c("H") + c("S") + c("T") + c("MAG"), ncx=c("CX") + c("FCZ"), nm=c("MEAS"), nT=c("T") + c("MAG"),
             idle=np.array([r["idle_seg"] for r in rows], float), depth=np.array([r["depth"] for r in rows], float),
             logical=np.array([r["logical"] for r in rows], float), busy=np.array([r["busy"] for r in rows], float))
    for role in ("sys", "persist", "anc"):
        f["loc_" + role] = np.array([r["cls"][role] for r in rows], float)
        f["idle_" + role] = np.array([r["idle_role"][role] for r in rows], float)
    return f


_F = {}


def F(method, wmeas=1):
    if (method, wmeas) not in _F:
        _F[(method, wmeas)] = fields(method, wmeas)
    return _F[(method, wmeas)]


def at(method, k, key, wmeas=1):
    """linear interpolation in k (eps = 10^-k) -- counts are piecewise-smooth in log(1/eps)"""
    return np.interp(k, KS, F(method, wmeas)[key])


class Params:
    def __init__(self, p=1e-3, r1=0.1, rm=1.0, ri=0.1, wmeas=1, kappa=None, quad=False, w_by=1.0, kscale=1.0):
        self.p, self.r1, self.rm, self.ri, self.wmeas, self.kappa, self.quad, self.w_by, self.kscale = p, r1, rm, ri, wmeas, kappa, quad, w_by, kscale

    def replace(self, **kw):
        d = dict(p=self.p, r1=self.r1, rm=self.rm, ri=self.ri, wmeas=self.wmeas, kappa=self.kappa, quad=self.quad, w_by=self.w_by, kscale=self.kscale)
        d.update(kw)
        return Params(**d)


def kappas(method, k, P):
    """(gate, idle, meas) damage weights.  pessimistic: 1.  optimistic: role-weighted measured damage (E902)."""
    if P.kappa is None:
        return 1.0, 1.0, 1.0
    kg, ki, km = dict(P.kappa["gate"]), dict(P.kappa["idle"]), P.kappa["meas"]
    if not (ki["sys"] == ki["sys"]):          # NaN (no idle sys sample): use the gate value
        ki["sys"] = kg["sys"]
    if P.kscale != 1.0:                       # stress test: scale the damage of non-system fault classes
        kg = {r: (v if r == "sys" else v * P.kscale) for r, v in kg.items()}
        ki = {r: (v if r == "sys" else v * P.kscale) for r, v in ki.items()}
        km = km * P.kscale
    fl = F(method, P.wmeas)
    def wavg(prefix, kd):
        tot = [at(method, k, prefix + r, P.wmeas) for r in ("sys", "persist", "anc")]
        s = sum(tot)
        return sum(t * kd[r] for t, r in zip(tot, ("sys", "persist", "anc"))) / s if s > 0 else 1.0
    return wavg("loc_", kg), wavg("idle_", ki), km if method != "gs" else WREF


def Lam(method, k, P):
    """expected weighted number of faults in one rotation (first-order)"""
    wg, wi, wm = kappas(method, k, P)
    p = P.p
    a = lambda key: at(method, k, key, P.wmeas)
    return wg * (P.r1 * p * a("n1") + p * a("ncx")) + wm * P.rm * p * a("nm") + wi * P.ri * p * a("idle")


def depth(method, k, P):
    return at(method, k, "depth", P.wmeas)


def total_error(method, k, P, N=0):
    """synthesis eps + failure probability of the rotation + failure of N idle bystander data qubits for depth layers"""
    L = Lam(method, k, P) + N * depth(method, k, P) * P.ri * P.p * P.w_by
    fail = 1 - math.exp(-L)
    eps = 10.0 ** (-k)
    return (eps * eps if P.quad else eps) + fail


def best(method, P, N=0, kgrid=np.arange(1, 60.01, 0.1)):
    v = np.array([total_error(method, k, P, N) for k in kgrid])
    i = int(np.argmin(v))
    return float(v[i]), float(kgrid[i])


if __name__ == "__main__":
    for pess in (True, False):
        print("pessimistic" if pess else "optimistic")
    P = Params()
    for m in METHODS:
        print(m, best(m, P))
