"""Address bits m implied by different constants c (m = ceil(log2(c/eps))) (red-team E22x).
Usage: python bits.py
"""
import math
from fractions import Fraction

def m_of(c, eps_log10):
    # exact-ish: log2(c) + eps_log10 * log2(10)
    return math.ceil(math.log2(c) + eps_log10 * math.log2(10) - 1e-12)

rows = [("single: claimed 1.95", 1.95), ("single: model 2.05", 2.05), ("single: TRUE continuum sup 2.0", 2.0),
        ("even  : claimed 2.8", 2.8), ("even  : model 2.85", 2.85), ("even  : TRUE continuum sup 2*sqrt2", 2 * math.sqrt(2)),
        ("paper proof 14.14 (=5*2sqrt2)", 10 * math.sqrt(2))]
print(f"{'':36s} " + " ".join(f"1e-{k:<4d}" for k in (3, 6, 10, 15, 20, 100)))
for name, c in rows:
    print(f"{name:36s} " + " ".join(f"{m_of(c, k):6d} " for k in (3, 6, 10, 15, 20, 100)))
# how often do the claimed/model constants give a different m than the true sup, over eps=10^-k, k=1..300
for lat, (cl, mod, tr) in {"single": (1.95, 2.05, 2.0), "even": (2.8, 2.85, 2 * math.sqrt(2))}.items():
    under = [k for k in range(1, 301) if m_of(cl, k) < m_of(tr, k)]
    over = [k for k in range(1, 301) if m_of(mod, k) > m_of(tr, k)]
    print(f"{lat}: eps=10^-k, k=1..300: claimed constant gives m one too small for {len(under)} k's (e.g. {under[:8]});"
          f" model margin gives m one too large for {len(over)} k's")

# Real failures: m chosen from a constant c is insufficient iff 2^m * eps < c_true(m) (c_true(m) = sup_theta E 2^m).
# Use measured lower bounds on c_true(m): m<=30 from finite_m_full.log, m>30 conservative 1.9999 (single) / 2.8225 (even).
import re, os
cm = {"single": {}, "even": {}}
if os.path.exists("finite_m_full.log"):
    lat = None
    for line in open("finite_m_full.log"):
        if "lattice single" in line: lat = "single"
        elif "lattice even" in line: lat = "even"
        mm = re.match(r"m=\s*(\d+)\s+plain-random max \S+\s+best found (\S+)", line)
        if mm and lat: cm[lat][int(mm.group(1))] = float(mm.group(2))
    for lat, cl, mod, fl in (("single", 1.95, 2.05, 1.9999), ("even", 2.8, 2.85, 2.8225)):
        for name, c in (("claimed", cl), ("model", mod)):
            bad = []
            for k in range(1, 301):
                m = m_of(c, k)
                ctrue = cm[lat].get(m, fl if m > 30 else 1.0)
                if math.log2(ctrue) > m - k * math.log2(10) + 1e-12:
                    bad.append((k, m))
            print(f"{lat} {name} constant {c}: m insufficient (true sup E > eps) for {len(bad)} of k=1..300, e.g. {bad[:6]}")
