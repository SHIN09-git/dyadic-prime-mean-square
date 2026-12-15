#!/usr/bin/env python3
"""Exact-integer continuum check for the dyadic psi mean square.

No external package, zero list or RH assumption is needed in this file.
A half-unit cell is covered by all four Bernstein coefficients, not samples.
"""
from math import isqrt
import json

END = 1 << 19
S = 1 << 128
L = 43
DEN = 5
NUM = 2
# F(x) = 24 * DEN * S^2 * (integral_x^(2x) (psi(t)-t)^2 dt - (NUM/DEN) x^2)
# At any t <= 2*END, the squared integrands differ by < 2^-65.
# Hence |F - F_tilde| and the derivative error w.r.t. the cell coordinate
# are both <= ERR (see proof).
ERR = 24 * DEN * S * S * END // (1 << 65)


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def logpart(a, b):
    """Lower integer for 2*S*atanh(a/b), with gap < 2^9 for 0<=a/b<=1/3."""
    term = S * a // b
    r = S * a * a // (b * b)
    value = 0
    for j in range(L):
        value += term // (2 * j + 1)
        term = term * r // S
    return 2 * value


def powers():
    limit = 2 * END
    prime = bytearray([1]) * (limit + 1)
    for i in range(2, isqrt(limit) + 1):
        if prime[i]:
            prime[i*i::i] = bytes(1 + (limit - i*i) // i)
    increments = {}
    log2 = logpart(1, 3)
    for p in range(2, limit + 1):
        if not prime[p]:
            continue
        k = p.bit_length() - 1
        val = k * log2 + logpart(p - (1 << k), p + (1 << k))
        v = p
        while v <= limit:
            require(v not in increments, "prime powers overlap")
            increments[v] = val
            v *= p
    return increments


def check_cell(coeffs, sign):
    require(min(sign*b for b in coeffs) > 3*ERR, "cell sign failed")
    return 1


def isolate(k, c0, c1, c2, c3):
    require(max(c1, c1+c2, c1+2*c2+3*c3) < -ERR,
            "true derivative not known negative")
    local_err = (ERR // END) * 11
    D = 10**16

    def value(z):
        # Evaluate at actual x=z/D; u=2x-k.
        t = 2*z - k*D
        return ((c3*t + c2*D)*t + c1*D*D)*t + c0*D**3

    lo, hi = k*D//2, (k+1)*D//2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if value(mid) > 0:
            lo = mid
        else:
            hi = mid
    if value(lo) <= local_err*D**3:
        lo -= 1
    if value(hi) >= -local_err*D**3:
        hi += 1
    require(value(lo) > local_err*D**3 and value(hi) < -local_err*D**3,
            "root bracket not strict")
    return [f"{z//D}.{z%D:016d}" for z in (lo, hi)]


def verify():
    require(END == 1 << 19 and S == 1 << 128 and L == 43, "changed parameters")
    require(9*S < 4 * 3**(2*L+1), "series truncation floor")
    increments = powers()
    # At the beginning of a cell: left=B(k), right=B(2k).
    # B(j)=24*S^2 times the approximate integral from 0 to j/2.
    left = right = px = p2x = 0
    subcells = 0
    crossing = None
    S2 = S*S
    for k in range(2*END):
        if k % 2 == 0:
            px += increments.get(k//2, 0)
        p2x += increments.get(k, 0)
        a = k*S-2*px
        A = 2*k*S-2*p2x
        if k >= 2:
            c0 = DEN*(right-left) - 6*NUM*S2*k*k
            c1 = DEN*(6*A*A - 3*a*a) - 12*NUM*S2*k
            c2 = DEN*(12*A*S - 3*a*S) - 6*NUM*S2
            c3 = DEN*7*S2
            if k == 20:
                crossing = isolate(k, c0, c1, c2, c3)
            else:
                b0 = 3*c0
                subcells += check_cell(
                    (b0, b0+c1, b0+2*c1+c2, 3*(c0+c1+c2+c3)),
                    1 if k < 20 else -1)
        left += 3*a*a + 3*a*S + S2
        right += 6*A*A + 12*A*S + 8*S2
    return {"threshold": "2/5", "range": [1, END], "half_unit_cells": 2*END-2,
            "prime_powers": len(increments), "certified_sign_cells": subcells,
            "strictly_decreasing_crossing_cell": [10, "21/2"],
            "unique_crossing_open_interval": crossing}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
