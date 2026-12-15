#!/usr/bin/env python3
"""Optional, untrusted discovery of a test. Not needed to check the theorem.

Uses the baseline zero centers, not the archived test coefficients.
The smoothed objective and cutoff only guide the search, and do not
produce a proof. Results may differ between numerical stacks.
"""
import argparse
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import null_space
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0]/"unique-two-fifths"))
from certificate import Q, grid


def search(name, path):
    degree, length = ((40, np.log(2.)) if name=="dyadic" else (16,.39))
    freq = 2*np.pi/length
    g = np.array(grid(path), dtype=float)/Q
    g = g[g < 1300.]
    g = np.r_[g,-g]
    k = np.arange(-degree,degree+1)
    a = 1/np.sqrt(g*g+.25)
    B = length*np.sinc(g[:,None]/freq-k[None,:])*a[:,None]
    first, others = B[0], B[1:]
    signed = (-1.)**k
    V = null_space(signed[None,:])

    def kernel(d):
        return (1-np.exp(-2*length))*(-1.)**d/(2+1j*freq*d)

    D = kernel(k[:,None]-k[None,:]).real
    P = kernel(k[:,None]+k[None,:])

    def objective(u, eps):
        c = V@u
        x = others@c
        y = P@c
        z = c@y
        s, t = np.hypot(x,eps), np.hypot(abs(z),eps)
        value = .5*(c@D@c+t)-first@c+sum(s)
        grad = D@c+(z.conjugate()*y).real/t-first+others.T@(x/s)
        return value, V.T@grad

    u = V.T@first
    for eps in (1e-5,1e-7,1e-9,1e-11,1e-13):
        u = minimize(objective, u, args=(eps,), jac=True, method="BFGS",
                     options={"maxiter":600,"gtol":1e-12}).x
    c = V@u
    a = np.rint(c/np.sum(np.abs(c))*10**9).astype(np.int64)
    a[degree] -= int(a@signed)
    for item in a:
        print(int(item))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("name",choices=["dyadic","short"])
    p.add_argument("--zeros",type=Path,default=HERE.parents[1]/"replication"/"zeros-20000.tsv")
    args = p.parse_args()
    search(args.name,args.zeros)
