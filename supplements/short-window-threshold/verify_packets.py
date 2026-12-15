#!/usr/bin/env python3
"""Integer and rational checks for the packet construction; see proof.md.

No numerical optimization, choice of fixed point, or LI test is used.
The upstream zero-bracket audit must be run separately.
"""
import argparse
from fractions import Fraction as F
from math import factorial
import json
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0]/"unique-two-fifths"))
from certificate import (Q, PI_LO, PI_HI, ceildiv, elementary, exp_lower,
                         grid, require, up)

# Upper bounds in thousandths for |chi_hat'| at distance <= 1/2
# from the indicated integer. From 15 onward use 3/(2j^2).
H = [82,175,177,136,36,41,30,10,9,5,5,8,7,6,6]
S = 10**18


def elementary_bounds():
    elementary()

    def exp_upper(x):
        return exp_lower(x) + 2*x**50/factorial(50)

    require(F(30,2)/PI_HI > F(477,100), "count slope")
    require(F(30,8)/PI_LO < F(1194,1000), "moment slope")
    require(exp_upper(F(154,100)) < F(30*999,1000)/(2*PI_HI), "lower shift")
    require(exp_lower(F(158,100)) > F(30*65,64)/(2*PI_LO), "upper shift")
    require(exp_lower(F(342,100)) > F(30*65,64), "upper log")
    require(exp_upper(F(62,10)) < 500 < exp_lower(F(622,100)), "log 500")
    require(exp_lower(F(651,100)) > 667, "log 667")
    lo_den, gap = F(30032,1000), F(2997,100)
    require(F(421,100)/lo_den > F(14,100) and
            F(543,100)/lo_den-2/gap > F(11,100), "capacity")
    den = F(30)-F(15,32)
    require(F(1754,1000)/den < F(6,100) and
            F(3802,1000)/den < F(13,100), "displacement")
    require((F(6,100)*F(651,100)+F(13,100))/667 < F(8,10000), "omitted")
    require(F(13,100)*F(33,32) < F(14,100), "weight")
    ratio = (F(6,100)*F(62,10)+F(13,100))/(F(14,100)*F(62,10)+F(11,100))
    extra = 3*F(722,100)/500+F(3,2*749)
    far = F(84,100)*F(722,100)**2/(500*(F(14,100)*F(62,10)+F(11,100)))
    require(ratio < F(515,1000) and extra < F(46,1000)
            and far < F(9,100) and ratio*(F(8,5)+extra)+far < F(94,100),
            "infinite row bound")


def kernel():
    # Uniform Taylor bounds for pi * chi_hat'(s) on the 1/512 mesh.
    # The sign is irrelevant. All polynomial evaluations use integers.
    mesh = 512
    den = factorial(98)*4**97*mesh**95
    poly = []
    for i in range(48):
        k = 2*i+1
        d = factorial(k)*(k+2)*(k+3)*4**(k+2)*mesh**k
        require(den % d == 0, "polynomial scale")
        poly.append((-1)**i*3**(k+2)*(2**(k+3)-1)*(den//d))

    # M1 < 1. 2 delta times 14.5 is at most 22.
    error = F(22**96,factorial(96))/PI_LO + F(36,100)/(2*mesh)
    require(F(3,2)**3/(3*PI_LO) < F(36,100), "kernel curvature")
    for j,cap in enumerate(H):
        largest = 0
        for i in range(max(0,j*mesh-mesh//2), j*mesh+mesh//2+1):
            v = 0
            r = i*i
            for c in reversed(poly):
                v = r*v+c
            largest = max(largest,abs(i*v))
        require(F(largest,den)/PI_LO + error < F(cap,1000),
                "derivative at band "+str(j))
        require(F(cap*j*j,1000) <= F(3,2), "quadratic decay at small j")
    require(F(30,29)**2*(3+F(4)/(F(3,4)*F(29,2)))/PI_LO < F(3,2),
            "quadratic decay beyond j=14")
    norm = F(2*sum(H)-H[0],1000) + F(3,14)
    require(norm < F(8,5), "kernel l1 bound")
    return norm


def rows(path):
    g = grid(path)
    # A lower mass, M upper single mass, B upper absolute displacement.
    A = [0]*667
    M = [0]*667
    B = [0]*667
    count = 0
    for m in g:
        lo,hi = m-1,m+2
        j = (lo+15*Q)//(30*Q)
        require(j == (hi+15*Q)//(30*Q), "bracket straddles packet boundary")
        if j >= 667:
            continue
        count += 1
        lower = isqrt((2*S*Q)**2//(4*hi*hi+Q*Q))
        upper = 1+isqrt((2*S*Q)**2//(4*lo*lo+Q*Q))
        d = max(abs(lo-30*Q*j),abs(hi-30*Q*j))
        A[j] += lower
        M[j] = max(M[j],upper)
        B[j] += ceildiv(upper*d,30*Q)
    A[0] *= 2
    B[0] *= 2
    M[0] = 0  # zero packet uses a real variable, capacity A[0]

    harmonic = F(0)
    for j in range(32):
        harmonic += F(1,j+1)
        require(F(B[j],S) < F(14,100)*harmonic/(j+1), "small packet weight")

    def scaled_kernel(j):
        if j <= 14:
            return H[j]*(S//1000)
        return ceildiv(3*S,2*j*j)

    h = [scaled_kernel(j) for j in range(1166)]
    omitted = ceildiv(3*8*S*S,167*10000)
    maximum = F(0)
    argmax = None
    for n in range(500):
        cost = omitted + sum(B[abs(j)]*h[abs(n-j)] for j in range(-666,667))
        cap = A[n]-2*M[n]
        require(cap > 0 and 100*cost < 55*S*cap, "finite row "+str(n))
        ratio = F(cost,S*cap)
        if ratio > maximum:
            maximum,argmax = ratio,n
    return count,maximum,argmax


def verify(path):
    elementary_bounds()
    norm = kernel()
    count,maximum,argmax = rows(path)
    return {"packet_spacing":30, "plateau_radius_scaled":"3/4",
            "certified_log_interval_length":"1/20",
            "positive_zeros_in_finite_packets":count, "last_finite_packet":666,
            "nonnegative_output_rows_checked":500, "kernel_l1_bound_rounded_up":up(norm),
            "peak_finite_envelope_ratio_rounded_up":up(maximum), "peak_row":argmax,
            "all_rows_from_500_strict_ratio_bound":"0.94"}


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--zeros",type=Path,default=HERE.parents[1]/"replication"/"zeros-20000.tsv")
    print(json.dumps(verify(parser.parse_args().zeros),indent=2))
