"""E609: explicit d=4 counts of canonical HT circuits under rule sets (R1 / +HH / +Hx,CXCX / +ASAP) using the E601 prefix machinery.
Optionally (arg 'chan') also simulates the fully reduced circuits and counts distinct channels (expect 235)."""
import sys, time
from multiprocessing import Pool
sys.path.insert(0, "../track_a/redteam/lb")
import chan
import enum_channels as E
from verify_dp3 import asap_ok
from verify_dp2 import classify
RULESETS = [("R1",), ("R1", "HH"), ("R1", "HH", "Hx", "CXCX"), ("R1", "ASAP"), ("R1", "HH", "ASAP"), ("R1", "HH", "Hx", "CXCX", "ASAP")]
FULL = RULESETS[-1]
DOCHAN = len(sys.argv) > 1 and sys.argv[1] == "chan"

def work(prefix):
    g1, g2 = chan.SETS["HT"]
    status = {}; wires = {0}
    for gates in prefix:
        status = E.update_status(status, gates)
        for g in gates: wires |= set(g[2:])
    W = len(wires)
    cnt = [0] * len(RULESETS); ch = {}
    for gates, nx, dead in E.last_layer_constrained(W, W, status, g1, g2):
        Wf = nx
        layers = [gates] + list(reversed(prefix))      # time order
        dset, bad_hh = None, None
        for i, r in enumerate(RULESETS):
            if "ASAP" in r and not asap_ok(layers): continue
            dd, bad = classify(layers, r)
            if bad: continue
            if len(dd) == 0: ks = list(range(Wf + 1))
            elif len(dd) == 1: ks = [next(iter(dd))]
            else: continue
            cnt[i] += len(ks)
            if DOCHAN and r == FULL:
                for k in ks:
                    rho = chan.run(layers, Wf + 1, k); ch.setdefault(chan.key(rho), 1)
    return cnt, ch

if __name__ == "__main__":
    g1, g2 = chan.SETS["HT"]
    tasks = list(E.prefixes(4, g1, g2))
    print(len(tasks), "prefixes", flush=True)
    tot = [0] * len(RULESETS); allch = {}
    t0 = time.time()
    with Pool(12) as p:
        for cnt, ch in p.imap_unordered(work, tasks, chunksize=16):
            for i, c in enumerate(cnt): tot[i] += c
            allch.update(ch)
    for r, c in zip(RULESETS, tot): print("HT d=4", r, c)
    if DOCHAN: print("distinct channels from fully reduced circuits:", len(allch))
    print("time", time.time() - t0)
