#!/usr/bin/env python3
"""Optional new diagonal search. NOT part of verification.

Print a candidate to stdout; feed it to certificate.py --diagonal.
This script neither reads nor overwrites the archived diagonal.txt.
Requires NumPy and SciPy. Peak memory can exceed 1 GiB.
"""
from argparse import ArgumentParser
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import diags

from certificate import HERE, K, N, Q, S, Path, grid, pairs


def fit(path):
    x = np.array(grid(path), dtype=np.float64) / Q
    g = np.r_[-x[::-1], x]
    w = 1/np.sqrt(g*g+.25)
    y = np.array([complex(a,b)/S for a,b in pairs("window.txt")]+[0j])
    data = [y[0]*w*w]
    shifts = [0]
    for h in range(1, 2*N):
        gap = g[h:]-g[:-h]
        if gap.min() >= K+1:
            break
        f = np.interp(gap, np.arange(K+2), y, right=0j)*w[:-h]*w[h:]
        data.extend([f,f.conjugate()])
        shifts.extend([-h,h])
    A = diags(data, shifts, shape=(2*N,2*N), format="csr")
    del data
    A.eliminate_zeros()

    # Phase *increments* rather than phases precondition the long band.
    # The opposite matrix convention just conjugates the form.
    scale = w[N:]*np.sqrt(np.log(x/(2*np.pi)))

    def phase(u):
        z = np.exp(1j*(.06*x+np.cumsum(u/scale)))
        return np.r_[z[::-1].conjugate(),z]

    def objective(u):
        z = phase(u)
        v = A @ z
        grad = 4*(z[N:].conjugate()*v[N:]).imag
        return -np.vdot(z,v).real, -np.cumsum(grad[::-1])[::-1]/scale

    result = minimize(objective, np.zeros(N), jac=True, method="L-BFGS-B",
                      options={"maxiter": 450, "ftol": 2e-16, "gtol": 1e-10})
    z = phase(result.x)
    lam = np.abs((A @ z)[N:])/(w[N:]**2)
    print(f"untrusted search, {result.nit} iterations", file=sys.stderr)
    for value in np.ceil((lam+1.2e-5)*10**7).astype(np.int64):
        print(int(value))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--zeros", type=Path,
                        default=HERE.parents[1]/"replication"/"zeros-20000.tsv")
    fit(parser.parse_args().zeros)
