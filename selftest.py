#!/usr/bin/env python3
"""Self-test: one command that checks the main components of the project against their recorded results.

Usage (from anywhere, with the project's Python):
    .venv/bin/python selftest.py            run everything (about 1 minute)
    .venv/bin/python selftest.py --list     list the checks
    .venv/bin/python selftest.py --only 4type   run checks whose name contains the text
    .venv/bin/python selftest.py -v         show full output of every check

Exit code 0 = all passed. Read-only: no check writes files (verified when this was written).
Each check runs a script from its own directory and asserts on the numbers it prints. The expected numbers are the ones
recorded in the ledger (research_log/entries/E###); the entry named in each check explains where they come from.
If a check fails, run the same command by hand (shown with --list) and compare with the entry.
"""
import glob
import os
import re
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable


# ---- assertion helpers: each returns None on success or an error message ----
def has(pattern, msg=None):
    def f(out):
        return None if re.search(pattern, out, re.S) else (msg or f"expected pattern not found: {pattern}")
    return f


def absent(pattern, msg=None):
    def f(out):
        m = re.search(pattern, out)
        return None if not m else (msg or f"unexpected text found: {m.group(0)!r}")
    return f


def count_at_least(pattern, n):
    def f(out):
        c = len(re.findall(pattern, out))
        return None if c >= n else f"found {c} matches of {pattern!r}, expected at least {n}"
    return f


def all_floats_below(pattern, bound):
    """Every captured float for `pattern` (group 1) must be < bound, and there must be at least one."""
    def f(out):
        vals = [float(x) for x in re.findall(pattern, out)]
        if not vals:
            return f"no values captured by {pattern!r}"
        bad = [v for v in vals if not v < bound]
        return None if not bad else f"values not below {bound}: {bad[:3]}"
    return f


def value_between(pattern, lo, hi):
    def f(out):
        m = re.search(pattern, out)
        if not m:
            return f"pattern not found: {pattern}"
        v = float(m.group(1))
        return None if lo <= v <= hi else f"value {v} outside [{lo}, {hi}]"
    return f


def pairs_equal(pattern, tol):
    def f(out):
        ps = re.findall(pattern, out)
        if not ps:
            return f"no pairs captured by {pattern!r}"
        bad = [(a, b) for a, b in ps if abs(float(a) - float(b)) > tol]
        return None if not bad else f"pairs differ by more than {tol}: {bad[:2]}"
    return f


# ---- the checks (basic to advanced) ----
# (name, entry, directory, script args, assertions, note)
CHECKS = [
    ("comparator exhaustive, m<=8", "E002", "track_a", ["verify_comparator.py", "8"],
     [count_at_least(r"failures=0", 16), absent(r"failures=[1-9]")], ""),
    ("block encoding vs dense simulation", "E003/E004", "track_a", ["verify_block.py"],
     [count_at_least(r"violations=0", 14), absent(r"violations=[1-9]")], ""),
    ("rounding constants and closed form", "E005", "track_a", ["explore_rounding.py"],
     [pairs_equal(r"closed form ([\d.]+)\s+dense ([\d.]+)", 1e-5),
      value_between(r"euclid\s+rounding: sup_theta E\*2\^m = ([\d.]+)", 3.2, 3.5),
      value_between(r"exact\s+rounding: sup_theta E\*2\^m = ([\d.]+)", 2.6, 2.9),
      has(r"E\*2\^m <= 14\.142")], ""),
    ("one-comparator, beta-controlled threshold", "E006", "track_a", ["verify_single_comparator.py", "5"],
     [count_at_least(r"failures=0", 4), absent(r"failures=[1-9]")], ""),
    ("Toffoli and AND gadgets", "E108", "track_a", ["toffoli_depth.py"],
     [has(r"NC Toffoli correct: True\s+depth 11\s+T-count 7"), has(r"modulus 1.*depth 11\s+T-count 4")], ""),
    ("gate unit tests (compiler)", "E100", "track_a/compile", ["tests_gadgets.py"],
     [all_floats_below(r"(\d\.\d+e-\d+)", 1e-12), absent(r"Traceback")], ""),
    ("four-type circuit, gate level", "E250", "track_a/redteam3", ["gatesim.py", "4"],
     [all_floats_below(r"conj z,z\)\|=([\d.e+-]+)", 1e-12),
      all_floats_below(r"closed form\|=([\d.e+-]+)", 1e-12),
      has(r"leak=0\.0")], ""),
    ("four-type simulation vs closed form", "E502", "track_a/proofs", ["check_zeta8.py", "3", "5", "2"],
     [all_floats_below(r"max \|sim - closed form\| = ([\d.e+-]+)", 1e-10)], ""),
    ("four-type resources, m=19", "E252", "track_a/redteam3", ["res3_phase.py", "19"],
     [has(r"fan=19 .*T=806 Tdepth=36 depth\(FF\)=431 qubits=149")], ""),
    ("one-comparator vs four-type resources", "E502", "track_a/proofs", ["resources_zeta8.py", "19", "35"],
     [has(r"m=35: qubits max 204 \(worst 231\)\s+t_count max 1228 \(worst 1444\)")], ""),
    ("error-constant lemmas", "E500", "track_a/proofs", ["lemmas.py"],
     [has(r"max over t.* = 1\.9999"), has(r"value \[6\.158")], ""),
    ("adders (ripple and lookahead)", "E300/E301", "track_a/baselines", ["adders.py", "9"],
     [count_at_least(r"\|\s*True\s*\|", 5), absent(r"\|\s*False\s*\|")], ""),
    ("wide-gate comparator, exhaustive", "E800", "track_a/widegate", ["check_cmp.py", "6"],
     [has(r"total \(m,k,M\) combinations checked: 1194"), absent(r"ok: False")], ""),
    ("runtime model consistency", "E700", "track_a/ftmodel", ["verify_ftmodel.py"],
     [has(r"all points: time >= max\(cp, token-rate bound\)")], ""),
    ("exact channel counts, depth 1-2", "E240", "track_b", ["exact_channels.py"],
     [has(r"d=1: distinct channels = 6\b"), has(r"d=2: distinct channels = 15\b")], ""),
    ("lower-bound table", "E008/E243", "track_b", ["lower_bound.py"],
     [has(r"1e-10\s*\|\s*31\.2\s*\|\s*34\.9\s*\|\s*3\s*\|\s*3\s*\|\s*4\s*\|\s*4")], ""),
    ("circuit-count DP, forced depth", "E600", "track_b", ["count_dp.py"],
     [has(r"1e-300\s*\|\s*997\.2")], "about 20 s"),
]


def ledger_check():
    """Ledger integrity: required fields, valid status, unique ids, and every script named in an evidence line exists."""
    required = ["id", "title", "status", "track", "author", "date", "evidence", "supersedes"]
    statuses = {"verified", "modelled", "conjectured", "refuted", "inconclusive"}
    known_stale = {("E252", "resources_zeta8.py")}   # E252 cites the prover's script, which lives in track_a/proofs/
    errors, ids, scripts = [], set(), 0
    files = sorted(glob.glob(os.path.join(ROOT, "research_log", "entries", "*.md")))
    for f in files:
        t = open(f).read()
        m = re.match(r"---\n(.*?)\n---", t, re.S)
        if not m:
            errors.append(f"{os.path.basename(f)}: no frontmatter")
            continue
        d = dict(l.split(": ", 1) for l in m.group(1).split("\n") if ": " in l)
        for k in required:
            if k not in d:
                errors.append(f"{d.get('id', f)}: missing field {k}")
        if d.get("status") not in statuses:
            errors.append(f"{d.get('id')}: bad status {d.get('status')!r}")
        if d.get("id") in ids:
            errors.append(f"duplicate id {d.get('id')}")
        ids.add(d.get("id"))
        ev = d.get("evidence", "")
        cd = re.search(r"cd ([\w/\.]+)", ev)
        base = cd.group(1) if cd else "."
        for s in re.findall(r"python3?\s+(?:-u\s+)?([\w\./]+\.py)", ev):
            scripts += 1
            ok = any(os.path.exists(os.path.join(ROOT, b, s)) for b in (base, ".", "track_a", "track_b"))
            if not ok and (d["id"], os.path.basename(s)) not in known_stale:
                errors.append(f"{d['id']}: script not found: {base}/{s}")
    if len(files) < 100:
        errors.append(f"only {len(files)} entries found")
    return errors, f"{len(files)} entries, {scripts} script references"


def run_check(name, entry, directory, args, asserts, verbose):
    t0 = time.time()
    try:
        r = subprocess.run([PY] + args, cwd=os.path.join(ROOT, directory), capture_output=True, text=True, timeout=300)
        out = r.stdout + r.stderr
        errs = [] if r.returncode == 0 else [f"exit code {r.returncode}"]
    except subprocess.TimeoutExpired:
        out, errs = "", ["timed out after 300 s"]
    for a in asserts:
        e = a(out) if not errs or errs[0].startswith("exit") else None
        if e:
            errs.append(e)
    return time.time() - t0, out, errs


def main():
    argv = sys.argv[1:]
    verbose = "-v" in argv
    only = argv[argv.index("--only") + 1] if "--only" in argv else None
    if "--list" in argv:
        for i, (name, entry, d, args, _, note) in enumerate(CHECKS, 1):
            print(f"{i:2d}. {name:42s} [{entry}]  cd {d} && python {' '.join(args)} {('# ' + note) if note else ''}")
        print(f"{len(CHECKS) + 1:2d}. {'ledger integrity':42s} [research_log]  (checked in-process)")
        return 0
    todo = [c for c in CHECKS if not only or only.lower() in c[0].lower() or only.lower() in c[1].lower()]
    results, t_all = [], time.time()
    for i, (name, entry, d, args, asserts, note) in enumerate(todo, 1):
        dt, out, errs = run_check(name, entry, d, args, asserts, verbose)
        status = "PASS" if not errs else "FAIL"
        print(f"[{i:2d}/{len(todo) + (0 if only else 1)}] {status} {dt:5.1f}s  {name}  [{entry}]", flush=True)
        if errs:
            for e in errs:
                print(f"        -> {e}")
            print("        last output lines:")
            for line in out.strip().splitlines()[-6:]:
                print(f"        | {line[:160]}")
        elif verbose:
            print("\n".join("        | " + l[:160] for l in out.strip().splitlines()[-12:]))
        results.append(not errs)
    if not only:
        errs, info = ledger_check()
        print(f"[{len(todo) + 1:2d}/{len(todo) + 1}] {'PASS' if not errs else 'FAIL'}         ledger integrity  ({info})")
        for e in errs[:10]:
            print(f"        -> {e}")
        results.append(not errs)
    ok = sum(results)
    print(f"\n{ok} passed, {len(results) - ok} failed, {time.time() - t_all:.0f} s total")
    return 0 if ok == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
