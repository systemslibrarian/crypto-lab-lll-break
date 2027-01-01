#!/usr/bin/env python3
"""Independent known-answer values for Exhibit 7 (Shamir's attack on basic Merkle-Hellman).

Shamir's 1984 paper has no worked numerical example, so the expected values pinned in
scripts/knapsack-verify.ts come from THIS script, which shares no code and no method with
src/shamir.ts. The lab finds trapdoor pairs through accumulation points, linear
subintervals and the simplest fraction in an interval. This script does none of that: it
walks M = 2, 3, 4, ... and, for each M, tries the multipliers W that could make W*a_1 mod M
small enough, then checks the definition directly:

    (W * a_i mod M) is strictly superincreasing, every term positive, and the sum is < M.

The first M with any such W is the smallest trapdoor modulus; every W that works at that M is
listed, and the smallest is reported. Run:  python3 -I scripts/shamir-kat.py
"""
import json
import math
import sys


def is_trapdoor(weights, w, m):
    total = 0
    for a in weights:
        t = (w * a) % m
        if t <= total:  # strict superincrease, and t > 0 for the first term
            return False
        total += t
    return total < m


def smallest_trapdoor(weights, limit):
    n = len(weights)
    a1 = weights[0]
    for m in range(2, limit + 1):
        # Any trapdoor has W*a_1 mod M = t with 1 <= t and t * 2^(n-1) < M, because the n
        # positive superincreasing terms sum to less than M. So enumerate t, not W.
        g = math.gcd(a1, m)
        mg = m // g
        inv = pow(a1 // g, -1, mg) if mg > 1 else 0
        found = []
        t = g
        while t * (1 << (n - 1)) < m:
            base = ((t // g) * inv) % mg if mg > 1 else 0
            for k in range(g):
                w = base + k * mg
                if 0 < w < m and is_trapdoor(weights, w, m):
                    found.append(w)
            t += g
        if found:
            found.sort()
            return m, found
    return None, []


def accumulation_counts(weights, max_curves=6):
    """How many p in [0, a_1) have, for every curve i = 2..l, an integer q with

        -a_i / 2^(n-1) < p*a_i - q*a_1 < a_1 / 2^(n-i)

    checked by walking q near p*a_i/a_1 with exact integers (no residue trick, no floats).
    counts[l-2] is the count for l curves. Only the WINDOW is shared with the lab: it is the
    rigorous bound every trapdoor satisfies, derived in docs/decisions-shamir.md."""
    n = len(weights)
    a1 = weights[0]
    depth = min(n, max_curves)
    counts = [0] * (depth - 1)
    for p in range(a1):
        reached = 1
        for i in range(2, depth + 1):
            ai = weights[i - 1]
            q0 = (p * ai) // a1
            ok = False
            # j = p*ai - q*a1 decreases by a1 per step of q; the window is narrower than
            # (a_i + a_1) in width, so q within a few steps of q0 covers every candidate.
            span = ai // a1 + 2
            for q in range(q0 - span, q0 + span + 1):
                j = p * ai - q * a1
                if j * (1 << (n - 1)) > -ai and j * (1 << (n - i)) < a1:
                    ok = True
                    break
            if not ok:
                break
            reached += 1
        for d in range(2, reached + 1):
            counts[d - 2] += 1
    return counts


def main():
    fixtures = json.load(open(sys.argv[1])) if len(sys.argv) > 1 else DEFAULT_FIXTURES
    out = []
    for f in fixtures:
        weights = f["publicWeights"]
        limit = f.get("designerModulus", 1 << 24)
        m, ws = smallest_trapdoor(weights, limit)
        w = ws[0]
        trap = [(w * a) % m for a in weights]
        out.append({
            "name": f["name"],
            "smallestModulus": m,
            "smallestMultiplier": w,
            "allMultipliersAtThatModulus": ws,
            "trapdoorWeights": trap,
            "trapdoorSum": sum(trap),
            "accumulationCounts": accumulation_counts(weights) if f.get("counts") else None,
        })
    print(json.dumps(out, indent=2))


DEFAULT_FIXTURES = [
    {
        # Merkle and Hellman 1978, p. 526: the public weights and the designer's modulus as printed.
        "name": "Merkle-Hellman 1978 n=5 example",
        "publicWeights": [5457, 1663, 216, 6013, 7439],
        "designerModulus": 8443,
        "counts": True,
    },
    # The next four are INPUTS copied from scripts/knapsack-verify.ts (PINNED, and the n=16 failure
    # fixture of Exhibit 6). Only the outputs below are computed here.
    {
        "name": "n=8, k=14, seed 1234",
        "publicWeights": [672190, 3094370, 1937532, 5012433, 5607925, 4539592, 6072687, 195388],
        "designerModulus": 6653421,
        "counts": True,
    },
    {
        "name": "n=10, k=9, seed 1234",
        "publicWeights": [510405, 515269, 222428, 219216, 430876, 155128, 420384, 245075, 258843, 788142],
        "designerModulus": 1004612,
        "counts": True,
    },
    {
        "name": "n=12, k=6, seed 1234",
        "publicWeights": [332133, 321978, 336601, 355692, 342084, 211288, 126459, 167346, 56583, 36598, 396325, 100221],
        "designerModulus": 405316,
        "counts": True,
    },
    {
        "name": "n=16, k=1, seed 30",
        "publicWeights": [63494, 126988, 28777, 121048, 16897, 65541, 162829, 2248, 166201, 8992, 17984, 35968,
                          71936, 112125, 94292, 156837],
        "designerModulus": 193452,
        "counts": True,
    },
]

if __name__ == "__main__":
    main()
