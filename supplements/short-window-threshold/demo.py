#!/usr/bin/env python3
"""Optional finite diagnostic, not a proof or an arithmetic translate.

Drop packets above J. Solve the remaining low Fourier equations by a
damped iteration, then sample the resulting trigonometric sum independently.
Requires NumPy. No exact zero is claimed for a finite trigonometric sum.
"""
from argparse import ArgumentParser
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[0]/"unique-two-fifths"))
from certificate import grid, Q


def chi_hat(x):
    # Difference of cosines rewritten as a product to avoid cancellation.
    d = .75
    return (1.5*d/np.pi)*np.sinc(1.5*d*x/np.pi)*np.sinc(.5*d*x/np.pi)


def propagate(g, J):
    scale = 30
    u = g[g < (J+.5)*scale]/scale
    w = 1/np.sqrt(.25+(scale*u)**2)
    p = np.rint(u).astype(int)
    masses = np.bincount(p, weights=w)
    masses[0] *= 2
    n = np.arange(J+1)[:,None]
    pos = (n==p)+chi_hat(n-u)-chi_hat(n-p)
    neg = (n==-p)+chi_hat(n+u)-chi_hat(n+p)
    xi = np.ones(len(u), complex)
    for j in range(1,J+1):
        sel = p==j
        xi[sel] = np.exp(2j*np.pi*np.arange(sel.sum())/sel.sum())
    z = np.zeros(J+1, complex)
    for step in range(200):
        if abs(z).max() >= 1:
            raise ArithmeticError("iterate left disk")
        q = (xi+z[p])/(1+z[p].conjugate()*xi)
        q[p==0] = z[0].real+1j*np.sqrt(1-z[0].real**2)
        c = w*q
        residual = pos@c+neg@c.conjugate()
        rel = np.max(np.abs(residual)/masses)
        if rel < 1e-12:
            break
        z -= .75*residual/masses
        z[0] = z[0].real
    else:
        raise ArithmeticError("finite iteration did not converge")

    sample = np.linspace(-.75,.75,2001)
    sums = np.concatenate([2*(np.exp(1j*x[:,None]*u)@c).real
                           for x in np.array_split(sample,40)])
    return (len(u),step,rel,np.sqrt(np.mean(sums**2)),np.max(abs(sums)))


if __name__=="__main__":
    parser = ArgumentParser()
    parser.add_argument("--zeros",type=Path,default=HERE.parents[1]/"replication"/"zeros-20000.tsv")
    g = np.array(grid(parser.parse_args().zeros),dtype=float)/Q
    print("last_packet positive_zeros iterations relative_residual sampled_rms sampled_max")
    for j in (8,16,32,64,128):
        n,it,res,rms,mx = propagate(g,j)
        print(f"{j:>11} {n:>14} {it:>10} {res:.2e} {rms:.6g} {mx:.6g}")
