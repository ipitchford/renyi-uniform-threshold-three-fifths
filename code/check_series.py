#!/usr/bin/env python3
"""Exact symbolic checks of the expansions and constants in the paper.

Requires SymPy (tested with 1.14.0). Run: python3 check_series.py
Every check is explicit (survives python -O); a failure prints FAIL and exits 1.
Checks: the tilt expansion (13)-(14) and its t^8 term; the near-critical branch (15)-(16);
the large-tilt limit log q/(q-1); the first-order kink derivative at the uniform density
(Proposition 6); the Hoelder constant 27 and the Student extremiser of Section 10.1.
"""
import sys

import sympy as sp


class CheckError(Exception):
    pass


def check(condition, message):
    if not condition:
        raise CheckError(message)


def main():
    t, q, d, s, x, tau = sp.symbols('t q delta s x tau')
    # tilted uniform f_t(x) = t e^{-t x}/(1-e^{-t}) on [0,1]
    var = 1 / t**2 - sp.exp(t) / (sp.exp(t) - 1)**2
    logJ = q * (sp.log(t) - sp.log(1 - sp.exp(-t))) + sp.log((1 - sp.exp(-q * t)) / (q * t))
    F = logJ / (1 - q) - sp.log(var) / 2
    ser = sp.series(F, t, 0, 10).removeO()
    co = {n: sp.factor(sp.simplify(ser.coeff(t, n))) for n in range(10)}
    check(sp.simplify(co[0] - sp.log(12) / 2) == 0, 'constant term')
    check(all(sp.simplify(co[n]) == 0 for n in (1, 3, 5, 7, 9)), 'odd terms')
    stated = {2: (3 - 5 * q) / sp.Integer(120),
              4: (35 * q**3 + 35 * q**2 + 35 * q - 37) / sp.Integer(100800),
              6: sp.Rational(1, 168000) - q * (1 + q + q**2 + q**3 + q**4) / sp.Integer(181440)}
    for n, value in stated.items():
        check(sp.simplify(co[n] - value) == 0, f't^{n} coefficient of (13)')
    print('(13) t^2:', co[2], '| t^4:', co[4], '| t^6:', co[6])
    print('     t^8:', co[8])
    third = sp.Rational(3, 5)
    check(co[4].subs(q, third) == sp.Rational(13, 315000), '(14) t^4')
    check(co[6].subs(q, third) == sp.Rational(-79, 47250000), '(14) t^6')
    print('(14) at q=3/5: t^4 coefficient 13/315000, t^6 coefficient -79/47250000')
    check(co[2].subs(q, 1) == sp.Rational(-1, 60), 'Shannon t^2 coefficient')
    print('     at q=1 (Shannon limit of the formula): t^2 coefficient -1/60')

    a = [sp.expand(co[n].subs(q, third + d)) for n in (2, 4, 6, 8)]
    Fs = sum(a[i] * s**(i + 1) for i in range(4))
    k1, k2, k3 = sp.symbols('k1 k2 k3')
    sstar = k1 * d + k2 * d**2 + k3 * d**3
    eq = sp.expand(sp.diff(Fs, s).subs(s, sstar))
    sol = sp.solve([eq.coeff(d, 1), eq.coeff(d, 2), eq.coeff(d, 3)], [k1, k2, k3], dict=True)[0]
    check((sol[k1], sol[k2]) == (sp.Rational(13125, 26), sp.Rational(54665625, 35152)), '(15)')
    Fmin = sp.expand(sp.series(Fs.subs(s, sstar.subs(sol)), d, 0, 4).removeO())
    check(Fmin == -sp.Rational(4375, 416) * d**2 + sp.Rational(10565625, 140608) * d**3, '(16)')
    print('(15) t*^2 =', sol[k1], 'delta +', sol[k2], 'delta^2 + O(delta^3)')
    print('(16) F_q(t*) - log(12)/2 =', Fmin, '+ O(delta^4)')

    qq = sp.Symbol('q', positive=True)
    Fq = F.subs(q, qq)
    lim = sp.limit(Fq.subs(qq, sp.Rational(4, 5)), t, sp.oo)
    check(sp.simplify(lim - sp.log(sp.Rational(4, 5)) / (sp.Rational(4, 5) - 1)) == 0, 'large-t limit at q=4/5')
    lim35 = sp.limit(Fq.subs(qq, third), t, sp.oo)
    check(sp.simplify(lim35 - sp.log(third) / (third - 1)) == 0, 'large-t limit at q=3/5')
    gap = sp.N(lim35 - sp.log(12) / 2, 20)
    check(gap > 0, 'limit gap at 3/5')
    print('     limit t->oo equals log q/(q-1) (checked at q=3/5 and 4/5); at q=3/5 it exceeds log(12)/2 by', sp.N(gap, 8))

    # first-order kink derivative at the uniform density on [0,1]
    hinge = sp.integrate((x - tau), (x, tau, 1))
    hinge_w = sp.integrate((x - tau) * (x - sp.Rational(1, 2))**2, (x, tau, 1))
    deriv = sp.factor(6 * (hinge_w - hinge / 12))
    check(sp.expand(deriv - tau**2 * (1 - tau)**2 / 2) == 0, 'kink derivative')
    lin = 6 * (sp.integrate(x * (x - sp.Rational(1, 2))**2, (x, 0, 1)) - sp.Rational(1, 2) / 12)
    check(lin == 0, 'tilt derivative')
    print('(Prop 6) derivative of F_q at the uniform density: direction x -> 0; direction (x-tau)_+ ->', deriv)

    sg = sp.Symbol('sigma', positive=True)
    y = sp.Symbol('y', real=True)
    w = 1 + y**2 / (2 * sg**2)
    I = sp.integrate(w**sp.Rational(-3, 2), (y, -sp.oo, sp.oo))
    check(sp.simplify(I - 2 * sp.sqrt(2) * sg) == 0, 'int w^(-3/2)')
    check(sp.simplify(sp.Rational(3, 2)**3 * I**2 - 27 * sg**2) == 0, 'Hoelder constant')
    norm = sp.integrate(w**sp.Rational(-5, 2), (y, -sp.oo, sp.oo))
    check(sp.simplify(1 / norm - 3 / (4 * sp.sqrt(2) * sg)) == 0, 'Student normaliser')
    fs = w**sp.Rational(-5, 2) / norm
    check(sp.simplify(sp.integrate(y**2 * fs, (y, -sp.oo, sp.oo)) - sg**2) == 0, 'Student variance')
    NS = sp.simplify(sp.integrate(fs**sp.Rational(3, 5), (y, -sp.oo, sp.oo))**5)
    check(sp.simplify(NS - 27 * sg**2) == 0, 'Student attains 27')
    print('(10.1) N_{3/5} <= 27 Var, attained by the Student density; 27/12 =', sp.Rational(27, 12))
    print('PASS: all expansions and constants agree with the paper.')


if __name__ == '__main__':
    try:
        main()
    except CheckError as error:
        print(f'FAIL: {error}')
        sys.exit(1)
