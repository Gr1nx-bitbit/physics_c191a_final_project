"""E610: number of exact points x1^2+x2^2 = M^2 (x_i in Z[sqrt2], M=2^(h+1)) = angles reachable when D < ~1/(2M^2) forces exactness.
x1=a+b s, x2=c+d s: need ab+cd=0 and a^2+2b^2+c^2+2d^2=M^2."""
import math, sys
for h in range(0, 8):
    M = 2 ** (h + 1); cnt = 0
    R = M
    rng = range(-R, R + 1)
    for b in range(-int(M / 1.414) - 1, int(M / 1.414) + 2):
        for d in range(-int(M / 1.414) - 1, int(M / 1.414) + 2):
            rest = M * M - 2 * b * b - 2 * d * d
            if rest < 0: continue
            # a^2 + c^2 = rest, a b + c d = 0
            for a in range(-int(math.isqrt(rest)), int(math.isqrt(rest)) + 1):
                c2 = rest - a * a
                c = math.isqrt(c2)
                if c * c != c2: continue
                for cc in ({c, -c}):
                    if a * b + cc * d == 0: cnt += 1
    print(f"h={h} M={M}: exact circle points {cnt}  (T-grid alone gives 8)", flush=True)
