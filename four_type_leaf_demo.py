"""
four_type_leaf_demo.py  --  the four-type comparator leaf, as code you can run and read.

WHAT THE LEAF HAS TO DO
-----------------------
At one bit position k of the comparison, the leaf looks at:
    x      the address bit at position k
    b0,b1  the two "line" (branch) qubits; the line number is j = b0 + 2*b1
    t[0..3] the four "cards": t[j] is bit k of the threshold M_j for line j
and must produce two answers:
    E = 1 if x equals the card of the current line   (x == t[j])
    L = 1 if x is smaller than that card             (x < t[j], i.e. x == 0 and t[j] == 1)
without leaving any junk behind (every helper qubit must end back at 0).

THE GATE MODEL (one rule, used everywhere)
------------------------------------------
Every gate is  (controls, target):  "flip the target bit iff ALL control bits are 1".
    ()            0 controls  -> X       (always flips)
    (c,)          1 control   -> CNOT
    (c1, c2)      2 controls  -> Toffoli (an AND onto the target)
    (c1, c2, c3)  3 controls  -> an expensive multi-controlled gate
Each such gate is its own inverse, so "undo" = replay the gates in reverse order.
Because the leaf only uses these classical reversible gates, simulating it on plain
0/1 bits is a faithful check of the logic (this is how we checked the real circuit).

Run:   python3 four_type_leaf_demo.py        (standard library only)
"""

from itertools import product
from collections import Counter

# ----------------------------------------------------------------------------------------
# 1. A tiny reversible-gate simulator
# ----------------------------------------------------------------------------------------

def X(t):            return ((), t)               # flip bit t unconditionally
def CX(c, t):        return ((c,), t)             # flip t if c is 1
def CCX(c1, c2, t):  return ((c1, c2), t)         # flip t if c1 AND c2 are 1 (Toffoli)
def MCX(cs, t):      return (tuple(cs), t)        # flip t if ALL of cs are 1


def apply(state, gate):
    """Apply one gate to the state (a dict: wire name -> 0/1), in place."""
    controls, target = gate                       # unpack the gate
    if all(state[c] for c in controls):           # are all control bits 1? (true if there are none)
        state[target] ^= 1                        # then flip the target bit (XOR with 1)


def run(gates, state):
    """Run a list of gates on a COPY of the state and return the final state."""
    state = dict(state)                           # copy so the caller's state is untouched
    for gate, _comment in gates:                  # each list entry is (gate, explanation)
        apply(state, gate)                        # apply gates one after another
    return state


def trace(gates, state):
    """Print the explanation of every gate and the bits after it (to watch the leaf work)."""
    state = dict(state)
    wires = list(state)                           # fixed wire order for printing
    print("   start" + " " * 46 + " ".join(f"{w}={state[w]}" for w in wires))
    for gate, comment in gates:
        apply(state, gate)
        shown = f"{comment:<52}"                  # the explanation text, padded so columns line up
        print("   " + shown + " ".join(f"{w}={state[w]}" for w in wires))


def count_by_controls(gates):
    """How many gates have 0, 1, 2, 3 controls (X, CNOT, Toffoli, 3-control)."""
    return Counter(len(g[0]) for g, _ in gates)


# ----------------------------------------------------------------------------------------
# 2. PASS 1 -- the naive lookup: one mini-circuit per line, enumerate the cases
# ----------------------------------------------------------------------------------------

def naive_leaf(t):
    """
    Naive idea: there are only four lines, so write the ordinary leaf for each one and
    fire it only when the line qubits say we are on that line.
    E and L are written onto fresh wires "E" and "L" (both start at 0).
    """
    g = []                                        # the gate list we are building
    for j in range(4):                            # handle each line separately
        b0_bit, b1_bit = j & 1, j >> 1            # which values of (b0,b1) mean "line j"
        # A gate only fires on 1s, so to detect "b0 == 0" we flip b0 first and flip it back after.
        flips = [w for w, bit in (("b0", b0_bit), ("b1", b1_bit)) if bit == 0]
        pre = [(X(w), f"flip {w} so line {j} looks like 11") for w in flips]
        post = [(X(w), f"flip {w} back") for w in flips]

        g += pre                                  # make "line == j" look like b1=1,b0=1
        # E = (x == t[j]).  If t[j] == 1 that is just x; if t[j] == 0 it is NOT x.
        g.append((MCX(["b1", "b0", "x"], "E"),    # "if line is j: copy x into E"  (3 controls!)
                  f"line {j}: if on line, E ^= x"))
        if t[j] == 0:                             # card 0: equality means x == 0, so E = NOT x
            g.append((MCX(["b1", "b0"], "E"),     # "if line is j: flip E"          (2 controls)
                      f"line {j}: card=0, if on line, E ^= 1"))
        # L = (x < t[j]) = (x == 0) AND (t[j] == 1).  Only possible when the card is 1.
        if t[j] == 1:
            g.append((X("x"), "flip x (to test x == 0)"))
            g.append((MCX(["b1", "b0", "x"], "L"),  # "if on line and x was 0: L ^= 1" (3 controls!)
                      f"line {j}: card=1, if on line and x==0, L ^= 1"))
            g.append((X("x"), "flip x back"))
        g += post                                 # undo the line-detection flips
    return g, "E"                                 # also say which wire holds E


# ----------------------------------------------------------------------------------------
# 3. PASS 2 -- the better lookup: build the card's bit ONCE on a scratch qubit
# ----------------------------------------------------------------------------------------

def anf_coefficients(t):
    """
    Write the card as a function of the line:   M = c ^ a0*b0 ^ a1*b1 ^ ag*(b1 AND b0)
    Each coefficient answers a 'same or different?' question:
        c  : line 0's card (the base value)
        a0 : does line 1 differ from line 0?
        a1 : does line 2 differ from line 0?
        ag : is line 3 still wrong after the first three corrections?
    """
    c = t[0]
    a0 = t[0] ^ t[1]
    a1 = t[0] ^ t[2]
    ag = t[0] ^ t[1] ^ t[2] ^ t[3]
    return c, a0, a1, ag


def better_leaf(t, in_place=False):
    """
    Better idea: compute M = t[line] into one scratch wire "mk" with a few CNOTs, then do
    the ORDINARY leaf using mk as if it were a constant, then erase mk.
    The wire "g" must already hold b1 AND b0 (computed once for the whole circuit).
    If in_place is True the equality bit is left on the address wire x itself (as in the
    report's Figure); otherwise it goes onto a fresh wire "E".
    """
    c, a0, a1, ag = anf_coefficients(t)           # the four same/different flags

    if a0 == 0 and a1 == 0 and ag == 0:           # all four cards agree: no lookup needed
        g = []                                    # this is just the ordinary constant leaf
        if c == 1:                                # every card is 1:
            g.append((CX("x", "L"), "L ^= x"))    #   L = (x < 1) = NOT x ... copy x into L,
            g.append((X("L"), "L = NOT x"))       #   ... then flip it
            g.append((CX("x", "E"), "E ^= x"))    #   E = (x == 1) = x
        else:                                     # every card is 0:
            g.append((CX("x", "E"), "E ^= x"))    #   L = (x < 0) is always 0, so no gates for L;
            g.append((X("E"), "E = NOT x"))       #   E = (x == 0) = NOT x
        return g, "E"

    # ---- step A: build the card's bit M on the scratch wire "mk" (starts at 0) ----
    build = []
    if a0: build.append((CX("b0", "mk"), "mk ^= b0   (line 1 differs from line 0)"))
    if a1: build.append((CX("b1", "mk"), "mk ^= b1   (line 2 differs from line 0)"))
    if ag: build.append((CX("g", "mk"),  "mk ^= g    (line 3 fix-up, fires when b1=b0=1)"))
    if c:  build.append((X("mk"),        "mk ^= 1    (base value is 1)"))
    # now mk == t[j] for whichever line j the branch qubits say we are on

    g = list(build)                               # start the leaf with the lookup

    # ---- step B: the ordinary leaf, with mk playing the role of the constant ----
    g.append((X("x"),               "flip x (to test x == 0)"))
    g.append((CCX("mk", "x", "L"),  "L ^= mk AND (NOT x)   (the one Toffoli)"))
    g.append((X("x"),               "flip x back"))
    if in_place:
        g.append((CX("mk", "x"),    "x ^= mk    (equality bit, in place on x)"))
        g.append((X("x"),           "x ^= 1     now x holds E = x XOR M XOR 1"))
        e_wire = "x"
    else:
        g.append((CX("x", "E"),     "E ^= x"))
        g.append((CX("mk", "E"),    "E ^= mk"))
        g.append((X("E"),           "E ^= 1     now E = x XOR M XOR 1"))
        e_wire = "E"

    # ---- step C: erase the scratch by replaying step A backwards ----
    for gate, comment in reversed(build):
        g.append((gate, "erase: " + comment.split("(")[0].strip()))
    return g, e_wire


# ----------------------------------------------------------------------------------------
# 4. Check both leaves on every threshold pattern and every input
# ----------------------------------------------------------------------------------------

def check(name, make_leaf, shared_g, **kw):
    """
    For all 16 card patterns t and all 8 inputs (b0, b1, x): run the leaf and verify
      * E is right (x == t[line]) and L is right (x < t[line]),
      * every helper wire (scratch mk, shared g, and the unused E/L when in place) is back to 0,
      * the line qubits b0, b1 are untouched.
    """
    cases = 0
    stats = Counter()
    for t in product((0, 1), repeat=4):                       # every card pattern (16)
        leaf, e_wire = make_leaf(t, **kw) if kw else make_leaf(t)
        setup = [(CCX("b1", "b0", "g"), "g = b1 AND b0")] if shared_g else []
        teardown = list(reversed(setup))                      # un-compute g afterwards
        circuit = setup + leaf + teardown
        stats.update(count_by_controls(leaf))                 # cost of the leaf itself
        for b0, b1, x in product((0, 1), repeat=3):           # every input (8)
            j = b0 + 2 * b1                                   # the line these qubits select
            M = t[j]                                          # that line's card
            start = dict(b0=b0, b1=b1, x=x, E=0, L=0, mk=0, g=0)
            end = run(circuit, start)
            assert end[e_wire] == int(x == M), (name, t, b0, b1, x, "E wrong")
            assert end["L"] == int(x < M), (name, t, b0, b1, x, "L wrong")
            assert end["mk"] == 0 and end["g"] == 0, (name, t, b0, b1, x, "junk left behind")
            assert end["b0"] == b0 and end["b1"] == b1, (name, t, "line qubits changed")
            if e_wire == "x":
                assert end["E"] == 0, (name, t, "unused E wire not clean")
            cases += 1
    print(f"{name:<34} OK on {cases} cases.  gates per leaf (avg over the 16 patterns):", end=" ")
    labels = {0: "X", 1: "CNOT", 2: "Toffoli", 3: "3-control"}
    print(", ".join(f"{labels[k]} {stats[k] / 16:.1f}" for k in sorted(labels)))


def main():
    example = (0, 1, 0, 0)       # cards 0,1,0,0 : the example from the notes

    # Run 1: we are on line 1 (b0=1, b1=0) with address bit x=0. The card is 1, so x < card:
    # expect E = 0 (x != 1) and L = 1 (0 < 1).
    line1 = dict(b0=1, b1=0, x=0, E=0, L=0)
    print("PASS 1: naive lookup, cards", example, "- on line 1, x = 0   (expect E=0, L=1)")
    gates, _ = naive_leaf(example)
    trace(gates, line1)
    print()
    print("PASS 2: better lookup, cards", example, "- same input")
    print("        coefficients (c, a0, a1, ag) =", anf_coefficients(example))
    gates, _ = better_leaf(example)
    trace(gates, dict(line1, mk=0, g=0))          # g = b1 AND b0 = 0 on line 1

    # Run 2: line 3 (b0=1, b1=1), where the "both on" fix-up matters. Card for line 3 is 0,
    # so with x = 0 we expect E = 1 (x == 0) and L = 0.
    print()
    print("PASS 2 again, but on line 3 (the g fix-up fires)   (expect E=1, L=0)")
    trace(gates, dict(b0=1, b1=1, x=0, E=0, L=0, mk=0, g=1))   # g = b1 AND b0 = 1
    print()

    # Check every pattern and every input, and compare costs.
    check("naive (enumerate the four lines)", naive_leaf, shared_g=False)
    check("better (scratch qubit, E fresh)", better_leaf, shared_g=True)
    check("better (scratch qubit, E in place)", better_leaf, shared_g=True, in_place=True)
    print("\nThe naive leaf needs several 3-control gates and about a dozen X gates per leaf, and")
    print("its cost grows with the number of lines (4 here, 2^k in general). The better leaf needs")
    print("no 3-control gates: a few CNOTs to build the card's bit, then one Toffoli for L.")


if __name__ == "__main__":
    main()
