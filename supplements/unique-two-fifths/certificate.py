#!/usr/bin/env python3
"""Replay the global analytic bounds. Only the standard library and schur.cpp.

The zeta input is *not* proved by hashing it; first run the upstream
Hardy-Z sign and counting audit as detailed in README.md.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial, isqrt
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
K, Q, S = 90, 10**10, 10**12
U, R = 19909, 91
N = 22491
D = 10**30
ROUND = 10**12
PI_LO, PI_HI = F(314159, 100000), F(314160, 100000)
ZERO_HASH = "33be171305b7d3237d68eecd3efb0aa34d967a1db78871e0a400549db4fe7a13"
GRID_HASH = "4c34dc77993cf26ca8efd2f53699d9afa85226af193c3566afcca5ec023db67f"


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def ceildiv(a, b):
    return -(-a // b)


def up(x, places=12):
    s = 10**places
    z = ceildiv(x.numerator*s, x.denominator)
    return f"{z//s}.{z%s:0{places}d}"


def exp_lower(x):
    return sum((x**j / factorial(j) for j in range(50)), F(0))


def elementary():
    def atan(q, n):
        return sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n))
    require(PI_LO < 16*atan(5, 12)-4*atan(239, 11)
            and 16*atan(5, 11)-4*atan(239, 12) < PI_HI, "pi interval")
    require(exp_lower(F(693148, 10**6)) > 2, "log 2")
    require(exp_lower(F(1838, 1000)) > 2*PI_HI, "log 2pi")
    require(exp_lower(F(807, 100)) > F(U, 2)/PI_LO, "log U/(2pi)")
    require(exp_lower(F(10)) > U, "log U")
    require(2 * 4**73 * D < factorial(73), "Taylor remainder")
    logs = {2: 694, 3: 1099, 4: 1387, 5: 1610, 6: 1792,
            7: 1946, 8: 2080, 9: 2198, 10: 2303}
    for j, u in logs.items():
        require(exp_lower(F(u, 1000)) > j, "elementary log bound")
    z = sum(F(u, 1000*j**3) for j, u in logs.items()) + F(2303+500, 200000)
    require(z < F(1, 5), "logarithmic derivative")
    shift = (F(R, 2*U) + F(9, 4*(U-R)**2)
             + PI_HI/(2*(U-R)) + F(2, U-R))
    require(shift < F(1, 100), "Poisson shift")


def grid(path):
    data = path.read_text(encoding="ascii")
    require(sha256(data.encode("ascii")).hexdigest() == ZERO_HASH, "zero TSV hash")
    vals = []
    h = sha256()
    for line in data.splitlines():
        if not line or line.startswith("#"):
            continue
        n, seed = line.split("\t")
        require(int(n) == len(vals)+1, "index order")
        m = (F(seed.split()[0].lstrip("["))*Q).__floor__()
        require(m > (vals[-1]+3 if vals else 14*Q), "overlapping brackets")
        vals.append(m)
        h.update(f"{m-1}\n".encode("ascii"))
    require(len(vals) == N+1 and vals[N-1]+2 < 20000*Q < vals[N]-1, "cutoff")
    require(h.hexdigest() == GRID_HASH, "upstream Hardy-Z bracket hash")
    return vals[:N]


def pairs(name):
    rows = [tuple(map(int, row.split())) for row in
            (HERE/name).read_text(encoding="ascii").splitlines()]
    require(all(len(row) == 2 for row in rows), "expected integer pairs")
    return rows


def powers(n, d):
    """Integers approximating D*(n/d)^j / j! for j=0,...,72."""
    require(0 <= n <= 4*d, "power range")
    a = [D]
    for j in range(1, 73):
        a.append(a[-1]*n//(j*d))
    return a


def evaluate(y, x, local):
    # Global argument x=theta; local argument x=t, theta=t-31/50.
    theta = x-F(31, 50) if local else x
    n, d = theta.numerator, theta.denominator
    a = powers(abs(n), d)
    cr = sum(a[0::4])-sum(a[2::4])
    ci = (1 if n >= 0 else -1)*(sum(a[1::4])-sum(a[3::4]))
    u = v = 0
    for re, im in reversed(y[1:]):
        u, v = ((u*cr-v*ci)//D + re*(D//S),
                (u*ci+v*cr)//D - im*(D//S))
    val = y[0][0]*(D//S)+2*((u*cr-v*ci)//D)
    if not local:
        return val
    b = powers(abs(n), 2*d)
    sc = sum((-1)**(j//2)*(b[j]//(j+1)) for j in range(0,73,2))
    return val*sc*sc//(D*D)-sum(powers(2*x.numerator, x.denominator))


def majorant(y, local):
    require(len(y) == K+1 and y[0][1] == 0, "degree or constant")
    require(all(abs(a)+abs(b) <= S for a,b in y), "coefficient size")
    # Simultaneous second derivative bound, rounded up.
    M = 20+ceildiv(2*sum((j+1)**2*(abs(a)+abs(b))
                         for j,(a,b) in enumerate(y)), S)
    a, b = (F(0), F(693148,10**6)) if local else (F(-4), F(4))
    stack = [(a,b,evaluate(y,a,local),evaluate(y,b,local),0)]
    passed = 0
    while stack:
        left,right,vl,vr,depth = stack.pop()
        h = right-left
        require(min(vl,vr) > ROUND, "sample has no positive margin")
        if (min(vl,vr)-ROUND)*8*h.denominator**2 > D*M*h.numerator**2:
            passed += 1
            continue
        require(depth < 30, "subdivision did not close")
        mid = (left+right)/2
        vm = evaluate(y,mid,local)
        stack.append((left,mid,vl,vm,depth+1))
        stack.append((mid,right,vm,vr,depth+1))
    return passed


def poisson(y):
    # Each (m,c) means (c/S) times the average of shifts +/-m/2.
    cs = pairs("poisson.txt")
    require(all(0 <= m <= 2*R and c > 0 for m,c in cs), "Poisson input")
    total = sum(c for _,c in cs)
    require(F(total,S) < F(1695,1000), "Poisson mass")
    radii = [isqrt(a*a+b*b)+1 for a,b in y] + [0]
    h = 64
    penalty = ceildiv(2*total, 125*h*h)
    for j in range(h*R+1):
        k,r = divmod(j,h)
        mag = 0 if k == R else ceildiv((h-r)*radii[k]+r*radii[k+1],h)
        lo = 0
        for m,c in cs:
            for z in (j-h*m//2,j+h*m//2):
                lo += (5*h*h*c)//(4*((5*h//2)**2+z*z))
        require(lo >= mag+penalty, "Poisson chord failed at "+str(j))
    H, L, A = F(807,100), F(10), F(28,100)
    J0 = (H+1)/(2*PI_LO*U)+A*(2*L+F(1,2))/U**2
    J1 = ((H*H+2*H+2)/(2*PI_LO*U)
          + A*(2*L*H+(L+H)/2+F(1,2))/U**2)
    tail = (4*PI_HI*F(total,S)*(J1/2+F(21,100)*J0))/(1-F(R,U))
    require(tail < F(75,10000), "tail")
    return J0, tail


def schur(y, g, executable, diagonal):
    lam = [int(s) for s in diagonal.read_text(encoding="ascii").split()]
    require(len(lam) == N and min(lam) > 0, "diagonal data")
    lines = [str(K)]+[f"{a} {b}" for a,b in y]
    lines += [f"{m} {d*(S//10**7)}" for m,d in zip(g,lam)]
    ans = subprocess.run([str(executable.resolve())], input="\n".join(lines)+"\n",
                         text=True, capture_output=True)
    require(ans.returncode == 0, "Schur check: "+ans.stderr.strip())
    count, width, pivot = map(int, ans.stdout.split())
    require(count == 2*N and 0 < width <= 192 and pivot > 0, "Schur result")
    s = 10**20
    a = b = 0
    for m,d in zip(g,lam):
        divisor = 4*(m-1)**2+Q**2
        a += ceildiv(s*4*Q**2, divisor)
        b += ceildiv(s*4*Q**2*d, divisor*10**7)
    head = 4*PI_HI*F(b,s)
    require(head < F(391,1000), "finite form")
    return head, 2*F(a,s), width, pivot


def verify(zeros, executable, diagonal):
    elementary()
    g = grid(zeros)
    y = pairs("window.txt")
    full = majorant(y, False)
    inside = majorant(y, True)
    J0, tail = poisson(y)
    head, sq, width, pivot = schur(y,g,executable,diagonal)
    require(sq+2*J0 < F(47,1000), "square sum")
    corrected = head+tail
    require(corrected < F(3985,10000), "corrected mean")
    # Cross term of the constant, the shrinking logarithmic correction,
    # and the squared correction. 724 < sqrt(2^19).
    X = 1 << 19
    logbound = F(1838,1000)
    require(724**2 < X and F(2829,1000)**2 > 8, "radicals")
    error = (2*logbound*F(3829,1000)*F(47,1000)/724
             + F(1,724*(X*X-1)) + logbound**2/X)
    require(corrected+error < F(2,5), "true large-X mean")
    return {"upstream_grid_hash_checked": GRID_HASH, "positive_zeros": N,
            "degree": K, "global_window_subintervals": full,
            "local_window_subintervals": inside, "band_width": width,
            "minimum_integer_pivot": pivot, "pivot_scale": S,
            "upper_bounds_rounded_up": {
                "finite": up(head), "tail_including_mixed_pairs": up(tail),
                "corrected_mean": up(corrected), "sum_of_squared_amplitudes": up(sq+2*J0),
                "true_mean_for_X_ge_524288": up(corrected+error)}}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--zeros", type=Path, default=HERE.parents[1]/"replication"/"zeros-20000.tsv")
    p.add_argument("--schur", type=Path, required=True)
    p.add_argument("--diagonal", type=Path, default=HERE/"diagonal.txt")
    args = p.parse_args()
    print(json.dumps(verify(args.zeros, args.schur, args.diagonal), indent=2))
