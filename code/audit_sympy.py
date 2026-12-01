#!/usr/bin/env python3
"""Second, structurally different exact audit of the order-3/5 certificate.

Requires SymPy (tested with 1.14.0). Run: python3 audit_sympy.py
Every check is explicit (survives python -O); a failure prints FAIL and exits 1.

Route, sharing no code with verify_certificate.py:
 (i)   integrate the two-piece density symbolically to obtain Z, A, M1, M2 (formula (6));
 (ii)  confirm the reduction of the normalised inequality to A^5-12Z^2M2+12ZM1^2;
 (iii) expand 243 e^{15v}(...) in c=a-1, u=x/5, v=y/5 and compare the exact terms with
       exponential_terms.json (the term table printed in the paper's appendix);
 (iv)  recover the certificate data by a Laplace-transform triangular solve rather than
       by derivative chains: if F = sum d_ij B_i(u) D_j(v) with B_i the convolution of
       e^{r_0 t},...,e^{r_i t}, then (Laplace F)(z,w) prod_p (z-r_p) prod_l (w-s_l)
       = sum d_ij prod_{p>i}(z-r_p) prod_{l>j}(w-s_l); compare with certificate.json;
 (v)   confirm C_0(u,v)=G(u+v), C_5(u,v)=e^{15v}G(u) and the one-variable data of G.
"""
import json
import sys
from math import factorial
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent


class AuditError(Exception):
    pass


def check(condition, message):
    if not condition:
        raise AuditError(message)


def main():
    t, c, u, v, X, Y, z, w = sp.symbols('t c u v X Y z w')
    a, x, y = sp.symbols('a x y', positive=True)

    def integ(left, right):
        return sp.integrate(left, (t, -a * x, 0)) + sp.integrate(right, (t, 0, y))

    third = sp.Rational(3, 5)
    derived = {
        'Z': integ(sp.exp(-t / a), sp.exp(-t)),
        'A': integ(sp.exp(-third * t / a), sp.exp(-third * t)),
        'M1': integ(t * sp.exp(-t / a), t * sp.exp(-t)),
        'M2': integ(t**2 * sp.exp(-t / a), t**2 * sp.exp(-t)),
    }
    stated = {
        'Z': a * (sp.exp(x) - 1) + 1 - sp.exp(-y),
        'A': sp.Rational(5, 3) * (a * (sp.exp(3 * x / 5) - 1) + 1 - sp.exp(-3 * y / 5)),
        'M1': a**2 * (sp.exp(x) * (1 - x) - 1) + 1 - sp.exp(-y) * (1 + y),
        'M2': a**3 * (sp.exp(x) * (x**2 - 2 * x + 2) - 2) + 2 - sp.exp(-y) * (y**2 + 2 * y + 2),
    }
    for name in stated:
        residual = sp.simplify(sp.expand(derived[name] - stated[name]))
        check(residual == 0, f'formula (6) for {name} does not match the integral')
    print('(i)   formula (6): Z, A, M1, M2 match symbolic integration exactly')

    Zs, As, m1, m2 = sp.symbols('Zs As m1 m2', positive=True)
    normalised = (As / Zs**third)**5 - 12 * (m2 / Zs - (m1 / Zs)**2)
    residual = sp.simplify(sp.expand(normalised * Zs**3 - (As**5 - 12 * Zs**2 * m2 + 12 * Zs * m1**2)))
    check(residual == 0, 'reduction (7) failed')
    print('(ii)  reduction (7): Z^3[(int f^(3/5))^5 - 12 Var f] = A^5 - 12Z^2M2 + 12ZM1^2 exactly')

    sub = {a: 1 + c, x: 5 * u, y: 5 * v}

    def encode(expr):
        expr = sp.expand(expr.subs(sub))
        expr = expr.replace(sp.exp, lambda arg: X**sp.Poly(arg, u, v).coeff_monomial(u)
                            * Y**sp.Poly(arg, u, v).coeff_monomial(v))
        return sp.expand(expr)

    Ze, Ae, M1e, M2e = (encode(stated[k]) for k in ('Z', 'A', 'M1', 'M2'))
    P = sp.Poly(sp.expand(243 * Y**15 * (Ae**5 - 12 * Ze**2 * M2e + 12 * Ze * M1e**2)), c, X, Y, u, v)
    coefficients = [dict() for _ in range(6)]
    for (k, r, s, i, j), value in P.terms():
        check(value.is_integer, 'non-integer coefficient in (8)')
        check(0 <= k <= 5 and s >= 0, 'unexpected exponent in (8)')
        coefficients[k][(r, s, i, j)] = int(value)
    stored_terms = json.loads((HERE / 'exponential_terms.json').read_text())
    table = [{(r, s, i, j): value for r, s, i, j, value in terms} for terms in stored_terms]
    check(table == coefficients, 'expansion (8) differs from exponential_terms.json')
    print(f'(iii) expansion (8): {sum(map(len, coefficients))} exact terms, equal to exponential_terms.json')

    certificate = json.loads((HERE / 'certificate.json').read_text())['records']

    def nodes(terms, axis):
        exps = {key[axis] for key in terms}
        return sorted(e for e in exps for _ in range(1 + max(k[2 + axis] for k in terms if k[axis] == e)))

    def laplace_data(terms, Ru, Rv):
        Pu = sp.prod([z - r for r in Ru])
        Pv = sp.prod([w - s for s in Rv])
        poly = 0
        for (r, s, i, j), value in terms.items():
            check(Ru.count(r) > i and Rv.count(s) > j, 'node list does not annihilate a term')
            poly += (value * factorial(i) * factorial(j)
                     * sp.cancel(Pu / (z - r)**(i + 1)) * sp.cancel(Pv / (w - s)**(j + 1)))
        poly = sp.Poly(sp.expand(poly), z, w)
        N, M = len(Ru), len(Rv)
        Tz = [sp.Poly(sp.prod([z - r for r in Ru[i + 1:]]), z) for i in range(N)]
        Tw = [sp.Poly(sp.prod([w - s for s in Rv[j + 1:]]), w) for j in range(M)]
        Az = sp.Matrix(N, N, lambda deg, i: Tz[i].coeff_monomial(z**deg))
        Aw = sp.Matrix(M, M, lambda deg, j: Tw[j].coeff_monomial(w**deg))
        Pm = sp.Matrix(N, M, lambda dz, dw: poly.coeff_monomial(z**dz * w**dw))
        D = Az.inv() * Pm * Aw.inv().T
        check(all(entry.is_integer for entry in D), 'non-integer certificate datum')
        return [[int(D[i, j]) for j in range(M)] for i in range(N)]

    total = positive = 0
    for k in range(6):
        Ru, Rv = nodes(coefficients[k], 0), nodes(coefficients[k], 1)
        check(Ru == certificate[k]['u_nodes'] and Rv == certificate[k]['v_nodes'], f'C_{k}: node lists differ')
        data = laplace_data(coefficients[k], Ru, Rv)
        flat = [value for row in data for value in row]
        check(min(flat) >= 0, f'C_{k}: negative datum')
        check(data == certificate[k]['initial_data'], f'C_{k}: data differ from certificate.json')
        total += len(flat)
        positive += sum(value > 0 for value in flat)
        print(f'(iv)  C_{k}: {len(Ru)} x {len(Rv)} data, {sum(v_ > 0 for v_ in flat)} positive, none negative; equal to certificate.json')
    check((total, positive) == (504, 330), 'unexpected certificate totals')
    print(f'(iv)  total {total} data, {positive} positive, {total - positive} zero')

    G = (209 * X**15 - 15625 * X**12 + (72900 * u**2 + 8748) * X**10 + 31250 * X**9 - 31250 * X**6
         - (72900 * u**2 + 8748) * X**5 + 15625 * X**3 - 209)
    C0 = sum(value * X**r * Y**s * u**i * v**j for (r, s, i, j), value in coefficients[0].items())
    C5 = sum(value * X**r * Y**s * u**i * v**j for (r, s, i, j), value in coefficients[5].items())
    check(sp.expand(C0 - G.subs({X: X * Y, u: u + v}, simultaneous=True)) == 0, 'C_0 is not G(u+v)')
    check(sp.expand(C5 - Y**15 * G) == 0, 'C_5 is not exp(15v) G(u)')
    Gterms = {(r, 0, i, 0): int(value) for (r, i), value in sp.Poly(G, X, u).terms()}
    gdata = [row[0] for row in laplace_data(Gterms, certificate[0]['u_nodes'], [0])]
    check(gdata == [0] * 9 + [364500000 * m for m in (39, 468, 2090)], 'one-variable data of G differ')
    print('(v)   C_0 = G(u+v), C_5 = e^{15v} G(u); data of G = 364500000*(0,...,0,39,468,2090)')
    print('PASS: independent symbolic audit agrees with the certificate.')


if __name__ == '__main__':
    try:
        main()
    except AuditError as error:
        print(f'FAIL: {error}')
        sys.exit(1)
