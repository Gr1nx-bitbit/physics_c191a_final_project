"""direct end-of-line labels with vertical de-overlap (log y axes)"""
import math


def label_ends(ax, items, xpad_pts=6, min_gap=0.055, fontsize=8):
    """items: list of (x, y, text, color) at the line ends.  Labels are moved apart (in log10 y, fraction of the axis height) so
    that they do not overlap; a thin leader line joins label and line end if moved."""
    ymin, ymax = ax.get_ylim()
    lo, hi = math.log10(ymin), math.log10(ymax)
    pos = sorted([((math.log10(y) - lo) / (hi - lo), x, y, t, c) for x, y, t, c in items if y and y > 0])
    adj = []
    for fy, x, y, t, c in pos:
        if adj and fy < adj[-1][0] + min_gap:
            fy = adj[-1][0] + min_gap
        adj.append((fy, x, y, t, c))
    # push back down if we ran over the top
    for i in range(len(adj) - 1, -1, -1):
        if adj[i][0] > 0.97:
            adj[i] = (0.97 - (len(adj) - 1 - i) * min_gap,) + adj[i][1:]
    for fy, x, y, t, c in adj:
        yy = 10 ** (lo + fy * (hi - lo))
        ax.annotate(t, (x, yy), xytext=(xpad_pts, 0), textcoords="offset points", color=c, fontsize=fontsize, va="center", annotation_clip=False)
