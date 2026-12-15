#!/usr/bin/env python3
"""Check M(X) > 1/250 on every real X from 1 to 524288, without RH."""
import json
from pathlib import Path
import sys

PREVIOUS = Path(__file__).resolve().parents[1]/"unique-two-fifths"
sys.path.insert(0, str(PREVIOUS))
from finite import END, L, S, powers, require


def verify():
    require(END == 2**19 and S == 2**128 and L == 43, "sieve parameters")
    require(9*S < 4 * 3**(2*L+1), "Taylor tail")
    inc = powers()
    # Notation as in section 5 of the preceding supplement.
    D, s2 = 250, S*S
    guard = 3 * 24 * D * s2 * END // (1 << 65)
    left = right = px = p2x = 0
    proved = 0
    for k in range(2*END):
        if k % 2 == 0:
            px += inc.get(k//2,0)
        p2x += inc.get(k,0)
        a = k*S-2*px
        b = 2*k*S-2*p2x
        if k >= 2:
            c0 = D*(right-left)-6*s2*k*k
            c1 = D*(6*b*b-3*a*a)-12*s2*k
            c2 = D*(12*b*S-3*a*S)-6*s2
            c3 = 7*D*s2
            require(min(3*c0,3*c0+c1,3*c0+2*c1+c2,3*(c0+c1+c2+c3))
                    > guard, "Bernstein lower sign failed")
            proved += 1
        left += 3*a*a+3*a*S+s2
        right += 6*b*b+12*b*S+8*s2
    return {"range": [1, END], "half_unit_cells": proved,
            "strict_lower_bound": "1/250"}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
