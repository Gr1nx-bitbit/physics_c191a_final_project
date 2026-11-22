import math
def bits_gen(d, g1, n2, k=2):
    return sum(k**l*math.log2(1+g1+n2*(k**l+1)) for l in range(d)) + math.log2(k**d+1)
