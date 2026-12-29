"""Exact <phi^2> for the same 1D lattice, from the transfer matrix."""
import numpy as np

N, m2, lam = 100, -4.0, 1.0                 # same values as phi4_lattice.c
x, h = np.linspace(-6, 6, 801, retstep=True)
V = 0.5 * m2 * x**2 + 0.25 * lam * x**4
V -= V.min()
T = np.exp(-0.5 * (x[:, None] - x[None, :])**2 - 0.5 * (V[:, None] + V[None, :])) * h
w, v = np.linalg.eigh(T)
p = (np.abs(w) / w.max())**N
print("exact <phi^2>:", (p * (v**2 * x[:, None]**2).sum(0)).sum() / p.sum())
