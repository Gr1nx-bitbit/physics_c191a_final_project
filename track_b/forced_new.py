"""E609: forced depth from the reduced explicit counts (HT; log2 of circuits x data) vs R1 (E600).  d=5 entry is only the HH-DP superset (count_dp2.py)."""
import math
import count_dp as C
R1 = {1: 7, 2: 58, 3: 2383, 4: 2426738}
ALL = {1: 7, 2: 37, 3: 814, 4: 261717}          # R1+HH+Hx+CXCX+ASAP (explicit enumeration, losslessness checked: 6/15/48/235 channels)
R1_5 = 2 ** 40.65; HH5 = 934620800776            # d=5: R1 exact DP, R1+HH exact DP (a valid superset of reduced circuits)
def forced(counts, c5, nb):
    for d in range(1, 5):
        if math.log2(counts[d]) >= nb: return d
    return 5 if math.log2(c5) >= nb else ">5"
print("eps | bits needed | R1 | all rules (d<=4) with d=5 = HH-DP | d=5 needs reduction factor vs HH-DP")
for e in [2e-3, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-12]:
    nb = C.eps_bits(e)
    print(f"{e:6.0e} | {nb:5.2f} | {forced(R1, R1_5, nb)} | {forced(ALL, HH5, nb)} | factor {2**(math.log2(HH5)-nb):.3g}")
print("thresholds: d=3 all-rules bits", math.log2(ALL[3]), "-> forced>=4 for eps <", math.pi / 2 ** math.log2(ALL[3]) / 2,
      "; d=4 bits", math.log2(ALL[4]), "-> forced>=5 for eps <", math.pi / ALL[4] / 2)
