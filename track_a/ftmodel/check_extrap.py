"""Check of the log-n extrapolation used for pgshared at n=3000,10000 (E703): fit cp(n)=a+c log2 n on n<=300 and
compare with the explicit n=1000 circuit; compare analytic frontier with the scheduler at n=1000."""
import math, numpy as np, hw, sched, circuits as C, model as M
from run_e703 import fit_log, analytic_fr
eps = 1e-10
for fam, ctor in (("LS", lambda d: hw.sc_lattice_surgery(d, 10)), ("PBC", lambda d: hw.sc_pbc(d, 10)), ("NA", lambda d: hw.na_transversal(d, 10))):
    for kind in ("dkrs", "ripple"):
        h = ctor(15)
        ns = [30, 100, 300]
        cps = []
        for n in ns + [1000]:
            low, meta = C.pg_shared_circuit(n, eps, kind)
            cps.append(sched.critical_path(low, h))
            if n == 1000:
                lowk, metak = low, meta
        a, c = fit_log(ns, cps[:3])
        pred = a + c * math.log2(1000)
        fr = M.frontier(lowk, metak, ctor, d=15)
        s = M.summarize(fr)
        fac = fr["factory"]
        an = M.summarize(analytic_fr(pred, metak["tokens"], metak["logical"], h, fac))
        print(f"{fam} {kind}: cp(1000) explicit {cps[3]:.0f} fit-pred {pred:.0f} ({pred/cps[3]-1:+.1%}) | opt time sched {s['opt']['cycles']:.0f} analytic {an['opt']['cycles']:.0f} | Vmin sched {s['vmin']['volume']:.3g} analytic {an['vmin']['volume']:.3g} ({an['vmin']['volume']/s['vmin']['volume']:.2f})")
