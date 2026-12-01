#!/usr/bin/env python3
"""Numerical exploration (NOT a proof) of the fixed-variance Renyi minimum for 3/5 < q < 1.

By Theorem 2 of the paper every minimiser is, after an affine change of variable and a
reflection, a density on [0,1] proportional to exp(-V) with
    V(x) = s*x + k*(x - tau)_+ ,   s > 0, k >= 0, 0 < tau < 1
(no initial plateau, at most one kink). k = 0 is the truncated-exponential family f_s.
For each order q the script
  1. minimises F_q over the one-piece family (k = 0) by a grid plus a Newton refinement;
  2. runs a seeded multistart Nelder-Mead search over the full three-parameter family
     (0 < s, k < 400) and reports the smallest excess F_q(s,k,tau) - min_k=0 F_q.
F_q = h_q - (1/2) log Var. Moments use closed forms evaluated with mpmath at 60 digits.
Requires mpmath, numpy and scipy. Output is deterministic for a fixed library version;
compare printed values with a relative tolerance of 1e-8 (optimiser end points may differ
in the last digits across platforms). The conclusion drawn in the paper is only that no
kinked competitor beats the best truncated exponential by more than 1e-10.
"""
import mpmath as mp
import numpy as np
from scipy.optimize import minimize

mp.mp.dps = 60
SMAX = 400


def seg(c, a, b, p):
    """integral_a^b x^p exp(-c x) dx."""
    if abs(c) < mp.mpf('1e-6'):
        return mp.quad(lambda x: x**p * mp.exp(-c * x), [a, b])
    E = lambda x: mp.exp(-c * x)
    I0 = (E(a) - E(b)) / c
    if p == 0:
        return I0
    I1 = (a * E(a) - b * E(b)) / c + I0 / c
    if p == 1:
        return I1
    return (a * a * E(a) - b * b * E(b)) / c + 2 * I1 / c


def F(q, s, k, tau):
    m = [seg(s, 0, tau, p) + mp.exp(k * tau) * seg(s + k, tau, 1, p) for p in range(3)]
    J = seg(q * s, 0, tau, 0) + mp.exp(q * k * tau) * seg(q * (s + k), tau, 1, 0)
    Z = m[0]
    var = m[2] / Z - (m[1] / Z) ** 2
    if var <= 0:
        return mp.inf
    return mp.log(J / Z**q) / (1 - q) - mp.log(var) / 2


def one_piece(q):
    f = lambda s: F(q, s, 0, mp.mpf(1) / 2)
    grid = np.linspace(0.05, SMAX, 8000)
    s0 = grid[int(np.argmin([float(f(mp.mpf(g))) for g in grid]))]
    s = mp.findroot(lambda w: mp.diff(f, w), mp.mpf(s0))
    return f(s), s


def sig(z):
    return 1 / (1 + mp.exp(-mp.mpf(z)))


def two_piece_excess(q, base, seed):
    rng = np.random.default_rng(seed)
    def obj(p):
        val = F(q, SMAX * sig(p[0]), SMAX * sig(p[1]), sig(p[2])) - base
        return float(val) if val != mp.inf else 1e6
    best = (np.inf, None)
    for _ in range(30):
        p0 = [rng.uniform(-8, 3), rng.uniform(-12, 3), rng.uniform(-4, 4)]
        r = minimize(obj, p0, method='Nelder-Mead',
                     options={'xatol': 1e-10, 'fatol': 1e-16, 'maxiter': 6000})
        if r.fun < best[0]:
            best = (r.fun, r.x)
    s, k, tau = (float(SMAX * sig(best[1][0])), float(SMAX * sig(best[1][1])), float(sig(best[1][2])))
    return best[0], s, k, tau


def main():
    print('q      t*(q)          min F_q (one piece)   C_q=exp(2F)    log q/(q-1)-min   best kinked excess   (s,k,tau) at best')
    worst = float('inf')
    for i, qs in enumerate(['0.61', '0.62', '0.65', '0.7', '0.75', '0.8', '0.85', '0.9']):
        q = mp.mpf(qs)
        base, t = one_piece(q)
        exc, s, k, tau = two_piece_excess(q, base, seed=1000 + i)
        worst = min(worst, exc)
        print(f'{qs:5s}  {mp.nstr(t, 10):13s}  {mp.nstr(base, 15):20s}  {mp.nstr(mp.exp(2 * base), 10):13s}  '
              f'{mp.nstr(mp.log(q) / (q - 1) - base, 4):13s}  {exc: .2e}            ({s:.4g}, {k:.3g}, {tau:.3g})')
    print(f'half log 12 = {mp.nstr(mp.log(12) / 2, 15)}')
    verdict = 'no kinked competitor below the best truncated exponential by more than 1e-10' if worst > -1e-10 else 'KINKED COMPETITOR FOUND'
    print(f'smallest excess over all q: {worst:.2e}; {verdict}')


if __name__ == '__main__':
    main()
