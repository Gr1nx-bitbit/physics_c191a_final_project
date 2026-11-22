"""Crossover of the compiled 4-type circuit with gridsynth (same method and baseline as compile/crossover_measured.py, E206).
eps(m) = 19.4 / 4^m (certified bound, E501).  Random threshold patterns (max over NR draws); T-count = structural worst case.
usage: python crossover_zeta8.py"""
import os
import sys, math, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "compile"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import resource_model as RM
from core import Cfg
from gates import stats
from build_zeta8 import build_zeta8

NR = 4
random.seed(7)
cfg = Cfg(toff="gidney", fast_merge=True, prune_spine=True)
print(" m    eps       gs_T  gs_depth |  4-type: T(worst) qubits T-depth  depth(hoist) depth(no hoist)")
for m in (6, 8, 10, 12, 14, 16, 18, 19, 20, 22, 24, 28, 32, 40, 48, 64, 96):
    Q = 2 ** m
    eps = 19.4 / 4 ** m
    gs = RM.gridsynth(eps)
    st = [stats(build_zeta8(m, [random.randrange(Q + 1) for _ in range(4)], cfg)["circ"], "meas") for _ in range(NR)]
    w = stats(build_zeta8(m, [0, Q - 1, Q - 1, Q - 1], cfg)["circ"], "meas")
    print(f"{m:3d}  1e{math.log10(eps):7.1f}  {gs['t_count']:6.0f} {gs['total_depth']:7.0f} |  {w['t_count']:6d} {max(s['qubits'] for s in st):5d}  "
          f"{max(s['t_depth'] for s in st):3d}-{max(s['t_depth_sync'] for s in st):3d}   {max(s['depth'] for s in st):5d}  {max(s['depth_sync'] for s in st):5d}", flush=True)
