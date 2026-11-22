"""Summary table: true distinct channels (exhaustive d<=2, sampled lower estimate d=3,4) vs bits of the counting bound."""
import math, subprocess, sys, random
import chan, floor
import packing_bits as pb
for name, (g1n, n2) in {"HT": (2, 2), "HSTdg": (5, 2), "full": (8, 3)}.items():
    row = []
    for d in (1, 2):
        c, _ = chan.count_exhaustive(d, name); row.append(f"d{d}: {c} (2^{math.log2(c):.1f}) exact")
    for d, N in ((3, 600000), (4, 150000)):
        c = len(floor.collect_sampled(d, name, N)); row.append(f"d{d}: >={c} (2^{math.log2(c):.1f}) sampled")
    print(name, " | ".join(row))
    print("   bound bits B_d:", ", ".join(f"d{d}: {pb.bits_gen(d, g1n, n2):.1f}" for d in range(1, 5)))
