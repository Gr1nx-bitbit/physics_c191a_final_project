import sys
from zeta8_cover import refine_sup
for m in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
    (v, t), mean, p99 = refine_sup(m, over=float(sys.argv[3]) if len(sys.argv) > 3 else 1.0)
    print(f"m={m:2d}  sup_t E*Q^2 >= {v:.4f} at t={t:.7f}   mean {mean:.3f}  p99 {p99:.3f}", flush=True)
