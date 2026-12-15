#!/usr/bin/env python3
"""Certified projections using FLINT balls. Run the upstream bracket audit first."""
import argparse
import json
from pathlib import Path
import sys

import flint
from flint import arb, acb, ctx, fmpq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0]/"unique-two-fifths"))
from certificate import Q, grid, require


def rational(n,d=1):
    return arb(fmpq(int(n),int(d)))


def trial(g, name, L, coefficient_dir):
    c = [int(s) for s in (coefficient_dir/(name+".txt")).read_text(encoding="ascii").split()]
    K = len(c)//2
    require(len(c)==2*K+1 and K>0, "coefficient count")
    require(sum((-1 if k%2 else 1)*v for k,v in enumerate(c)) == 0,
            "window must vanish at both endpoints")
    h = [rational(v,10**9) for v in c]
    omega = 2*arb.pi()/L
    ks = list(range(-K,K+1))
    nodes = [k*omega for k in ks]
    signed = [(-v if k%2 else v) for k,v in zip(ks,h)]

    # Centered transform. Signed input v may be positive or negative.
    def transform(v):
        total = arb(0)
        for d,r in zip(nodes,signed):
            require(not (v-d).contains(0), "Fourier denominator straddles zero")
            total += r/(v-d)
        return 2*(v*L/2).sin()*total

    leak = arb(0)
    for j,v in enumerate(g):
        weight = (v*v+rational(1,4)).rsqrt()
        pos = abs(transform(v))*weight
        neg = abs(transform(-v))*weight
        if j==0:
            lead = pos
        else:
            leak += pos
        leak += neg
    moment = sum((abs(d*r) for d,r in zip(nodes,signed)),arb(0))
    require(K*omega < 20000, "insufficient tail cutoff")
    # J0 < 0.000073 for positive zeros above U=19909, so also above T=20000.
    tail = 4*moment*rational(73,10**6)/(20000-K*omega)
    gap = lead-leak-tail
    require(gap > 0, "no projection gap")

    def integ(k, rate):
        return (1-(-rate*L).exp())/acb(rate,k*omega)

    norm = acb(0)
    pseudo = acb(0)
    half = acb(0)
    for i,x in zip(ks,signed):
        half += x*integ(i,rational(1,2))
        for j,y in zip(ks,signed):
            norm += x*y*integ(i-j,arb(2))
            pseudo += x*y*integ(i+j,arb(2))
    require(norm.imag.contains(0) and norm.real > 0, "weighted norm")
    denom = norm.real+abs(pseudo)
    # Linear interpolation for e^(-3 L u/2) h(Lu), 0 <= u <= 1.
    m = 2048
    second = sum((abs(x)*((3*L/2)**2+(2*k*arb.pi())**2)
                  for k,x in zip(ks,h)),arb(0))
    upper = rational(527,1000) if name=="dyadic" else rational(63,100)
    for j in range(m+1):
        u = rational(j,m)
        q = acb(0,-2*arb.pi()*u).exp()
        z = acb(0)
        for x in reversed(signed):
            z = q*z+x
        at = abs(z)*(-3*L*u/2).exp()
        require(at+second/(8*m*m) < upper, "weighted max norm")
    floor_l1 = gap/upper
    floor_l2 = 2*gap*gap/denom
    # Bound the constant and shrinking logarithmic correction separately.
    X = arb(2**19 if name=="dyadic" else 2**30)
    rem = (rational(1838,1000)*abs(half)
           + L*sum(map(abs,h),arb(0))/(2*(X*X-1)))/X.sqrt()
    require(gap > rem, "finite-scale correction")
    finite = 2*(gap-rem)**2/denom
    t1,t2,t3 = ((rational(3,100),rational(411,100000),rational(1,250))
                if name=="dyadic" else
                (rational(46,100000),rational(118,10**8),rational(1,10**6)))
    require(floor_l1 > t1 and floor_l2 > t2 and finite > t3, "threshold")
    return {key:v.str(13) for key,v in {
        "first_positive":lead, "other_signed_low":leak, "tail_cap":tail,
        "projection_margin":gap, "weighted_norm_squared":norm.real,
        "absolute_pseudonorm":abs(pseudo), "half_weight_integral_modulus":abs(half),
        "absolute_mean_lower_expression":floor_l1,
        "square_mean_lower_expression":floor_l2,
        "square_mean_finite_lower_expression":finite}.items()}


def verify(path,bits,coefficient_dir):
    require(bits >= 128, "use at least 128 bits")
    ctx.prec = bits
    g = [rational(m-1,Q).union(rational(m+2,Q)) for m in grid(path)]
    return {"python_flint":flint.__version__, "flint":flint.__FLINT_VERSION__,
            "precision_bits":bits, "positives":len(g),
            "dyadic":trial(g,"dyadic",arb(2).log(),coefficient_dir),
            "short":trial(g,"short",rational(39,100),coefficient_dir)}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--bits",type=int,default=160)
    p.add_argument("--zeros",type=Path,default=HERE.parents[1]/"replication"/"zeros-20000.tsv")
    p.add_argument("--coefficients",type=Path,default=HERE)
    args = p.parse_args()
    print(json.dumps(verify(args.zeros,args.bits,args.coefficients),indent=2))
