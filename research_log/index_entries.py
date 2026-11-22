"""Regenerate the entry index section of RUNBOOK.md from research_log/entries/*.md.
Usage (from project-repo/): .venv/bin/python research_log/index_entries.py
Rewrites everything between <!-- ENTRY-INDEX-START --> and <!-- ENTRY-INDEX-END -->."""
import glob
import re

GROUPS = [("E001", "E099", "Lead (first-pass scripts, track_a/ and track_b/)"),
          ("E100", "E199", "circuit-compiler (track_a/compile)"),
          ("E200", "E299", "red-team-verifier (track_a/redteam, redteam3)"),
          ("E300", "E399", "baseline-builder (track_a/baselines)"),
          ("E400", "E499", "literature-checker (track_a/lit)"),
          ("E500", "E599", "prover (track_a/proofs)"),
          ("E600", "E699", "track-b-researcher (track_b)"),
          ("E700", "E799", "ft-modeler (track_a/ftmodel)"),
          ("E800", "E899", "wide-gate-builder (track_a/widegate)"),
          ("E900", "E999", "noise-modeler (track_a/noise)")]


def load():
    rows = []
    for f in sorted(glob.glob("research_log/entries/*.md")):
        t = open(f).read()
        m = re.match(r"---\n(.*?)\n---", t, re.S)
        d = dict(l.split(": ", 1) for l in m.group(1).split("\n") if ": " in l)
        rows.append(d)
    return rows


def main():
    rows = load()
    out = []
    for lo, hi, name in GROUPS:
        sel = [r for r in rows if lo <= r["id"] <= hi]
        if not sel:
            continue
        out.append(f"\n### {name}\n")
        for r in sel:
            ev = r.get("evidence", "none").replace("`", "'")
            sup = r.get("supersedes", "none")
            tail = "" if sup in ("none", "") else f" (supersedes: {sup})"
            out.append(f"- **{r['id']}** [{r['status']}, track {r['track']}] {r['title']}{tail}\n  - run: `{ev}`")
    body = "\n".join(out) + "\n"
    s = open("RUNBOOK.md").read()
    a, b = "<!-- ENTRY-INDEX-START -->", "<!-- ENTRY-INDEX-END -->"
    i, j = s.index(a) + len(a), s.index(b)
    open("RUNBOOK.md", "w").write(s[:i] + "\n" + body + s[j:])
    print(f"indexed {len(rows)} entries")


if __name__ == "__main__":
    main()
