"""Space-time evaluation: a lowered circuit + hardware model + factory count -> wall-clock, physical qubits, volume.

Space accounting (physical qubits):
   data    : tiles(logical) * 2 d^2       (tiles = Litinski intermediate-block layout 2n + ceil(sqrt(8n)) + 1)
   factory : N_f * F_f                    (Litinski Table 1 footprints, see hw.FACTORIES)
   stock   : peak stored magic states * 2 d^2   (ALAP production, sched.alap_peak_stock)
Time: sched.constrained (tokens delivered N_f per t_f cycles).  `copies` identical independent lockstep copies of the
circuit (n parallel rotations on n qubits) share the factories.
"""
import math

import hw as HW
import sched


def tokens_total(meta, copies):
    return meta["tokens"] * copies


def _point(low, meta, h, nf, fac, copies, cp_cache):
    nm, p_out, F, tf = fac
    r = sched.constrained(low, h, nf, tf, per_copy=copies)
    d = h.d
    logical = meta["logical"] * copies
    data = HW.tiles(logical) * HW.patch_qubits(d)
    stock = r["peak_stock"] * copies * HW.patch_qubits(d)
    qubits = data + nf * F + stock
    return dict(nf=nf, cycles=r["time"], cp=r["cp"], lb=r["lb"], seconds=r["time"] * h.t_cycle, qubits=qubits,
                data_q=data, fac_q=nf * F, stock_q=stock, volume=qubits * r["time"], factory=nm, d=d,
                tokens=r["tokens"] * copies)


NF_F = [0.25, 0.35, 0.5, 0.7, 1, 1.4, 2, 2.8, 4, 5.6, 8, 11, 16, 23, 32, 45, 64, 90, 128, 180, 256, 360, 512, 720,
        1024, 2048, 4096]


def nf_grid(copies, fmax=None):
    s = set()
    for f in NF_F:
        if fmax and f > fmax:
            break
        s.add(max(1, int(math.ceil(f * copies))))
    return sorted(s)


def frontier(low, meta, ctor, copies=1, d=None, budget=1e-2, grid=None, fac_scale_t=1.0, p_budget=1e-2,
             stop_at_cp=True):
    """ctor(d) -> HW.  d=None: choose the distance self-consistently from the volume (hw.choose_d).
    Returns dict(points=[...], hw=HW, factory=...)."""
    fac = HW.pick_factory(tokens_total(meta, copies), p_budget, fac_scale_t)
    dd = d or 21
    for _ in range(4 if d is None else 1):
        h = ctor(dd)
        cp = sched.critical_path(low, h)
        # time near the time-optimal point: use cp * 1.2 as the run length for the error budget
        n_p = HW.tiles(meta["logical"] * copies) + 2 * math.ceil(tokens_total(meta, copies) * fac[3] / max(cp, 1))
        if d is not None:
            break
        nd = HW.choose_d(n_p, lambda dx: 1.2 * sched.critical_path(low, ctor(dx)), budget, h.p_phys, h.p_th)
        if nd == dd:
            break
        dd = nd
    h = ctor(dd)
    pts = []
    for nf in (grid or nf_grid(copies)):
        pts.append(_point(low, meta, h, nf, fac, copies, None))
        if stop_at_cp and pts[-1]["cycles"] <= pts[-1]["cp"] * 1.0001 and pts[-1]["stock_q"] >= 0:
            break
    return dict(points=pts, hw=h, factory=fac, cp=pts[0]["cp"], d=dd)


def summarize(fr, tol=1.05):
    """Key points of a frontier: time-optimal (fewest factories within tol of the critical path), min volume, min qubits."""
    pts = fr["points"]
    cp = fr["cp"]
    opt = next((p for p in pts if p["cycles"] <= cp * tol), pts[-1])
    vmin = min(pts, key=lambda p: p["volume"])
    qmin = min(pts, key=lambda p: p["qubits"])
    return dict(opt=opt, vmin=vmin, qmin=qmin, cp=cp, d=fr["d"], factory=fr["factory"][0])


def pareto(points):
    """Non-dominated (qubits, cycles) points."""
    pts = sorted(points, key=lambda p: (p["qubits"], p["cycles"]))
    out, best = [], float("inf")
    for p in pts:
        if p["cycles"] < best - 1e-9:
            out.append(p)
            best = p["cycles"]
    return out
