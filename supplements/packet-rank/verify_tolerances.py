#!/usr/bin/env python3
"""Verify the explicit *tolerance* for missing control labels, not Q-rank.

This is conditional: no finite-precision list certifies the absence of
arbitrary rational relations. See proof.md, especially sections 1 and 4.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
import json
from math import factorial, isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[0]/"short-window-threshold"))
from verify_packets import Q, S, grid, require, up, verify, exp_lower, ceildiv


def check(path):
    previous = verify(path)
    require(previous["nonnegative_output_rows_checked"]==500, "packet inputs")
    # Integer weights, with one entry for each positive zero label.
    counts,low,largest,offset = ([0]*500 for _ in range(4))
    for m in grid(path):
        left,right = m-1,m+2
        n = (left+15*Q)//(30*Q)
        if n>=500:
            continue
        require(n==(right+15*Q)//(30*Q),"packet boundary")
        lo = isqrt((2*S*Q)**2//(4*right*right+Q*Q))
        hi = 1+isqrt((2*S*Q)**2//(4*left*left+Q*Q))
        d = max(abs(left-30*n*Q),abs(right-30*n*Q))
        counts[n] += 1
        low[n] += lo
        largest[n] = max(largest[n],hi)
        offset[n] += ceildiv(hi*d,30*Q)
    require(counts[0]==1,"central control count")
    offset[0] *= 2

    harmonic = F(0)
    for n in range(32):
        harmonic += F(1,n+1)
        require(F(offset[n],S)<F(8,100)*harmonic/(n+1), "small-offset cap")
    # For m>=32, log m>3.4, (m+1)/m<=33/32.
    require(exp_lower(F(34,10))+2*F(34,10)**50/factorial(50)<32,"log 32")
    require(F(33,32)*F(6,100)<F(8,100) and
            F(33,32)*(F(6,100)*F(34,10)+F(13,100)) <
            F(8,100)*F(44,10), "large-offset cap")

    lost = []
    for n in range(1,500):
        cap = low[n]-2*largest[n]
        require(cap > 0,"finite capacity")
        lost.append(F(2*(counts[n]//8)*largest[n],cap))
    peak = max(lost)
    require(peak<F(33,100),"finite loss")
    require(peak+F(55,100)<F(99,100),"finite outward margin")

    # All rows n>=500.
    h = F(14,100)*F(62,10)+F(11,100)
    far = F(48,100)*F(722,100)**2/(500*h)
    near = F(515,1000)*(F(16,10)+F(46,1000))
    require(far<F(52,1000) and near+far<F(9,10),"upper rows")
    two_m_over_c = F(2)/(F(2997,100)*h)
    ratio = F(30032,29970)
    tail_loss = F(2,25)*ratio*(1+two_m_over_c)
    require(tail_loss<F(86,1000) and tail_loss+F(9,10)<F(99,100),
            "infinite outward margin")
    return {"note":"tolerance only; no rational ranks inferred",
            "finite_rows":500, "positive_labels_below_packet_500":sum(counts),
            "total_permitted_uncontrolled_labels_below_packet_500":sum(k//8 for k in counts),
            "finite_twice_lost_mass_over_capacity_up":up(peak),
            "peak_finite_row":lost.index(peak)+1,
            "large_row_packet_error_ratio_up":up(near+far),
            "large_row_twice_lost_mass_ratio_up":up(tail_loss)}


if __name__=="__main__":
    p = ArgumentParser()
    p.add_argument("--zeros",type=Path,default=HERE.parents[1]/"replication"/"zeros-20000.tsv")
    print(json.dumps(check(p.parse_args().zeros),indent=2))
