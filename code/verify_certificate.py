#!/usr/bin/env python3
"""Exact, dependency-free proof-certificate verifier.

Run with Python 3.10+: python3 verify_certificate.py
Every check is explicit and survives python -O; any failure prints FAIL and exits 1.
No floating-point arithmetic, symbolic-algebra package, or network is used.
The algebra dictionary represents c^k u^i v^j exp(r*u+s*v).
"""
from collections import defaultdict
from pathlib import Path
import json
import sys


class CertificateError(Exception):
    pass


def check(condition, message):
    """Explicit check that is not removed by python -O."""
    if not condition:
        raise CertificateError(message)


def add(*polys):
    out = defaultdict(int)
    for poly in polys:
        for key, value in poly.items():
            out[key] += value
    return {key: value for key, value in out.items() if value}


def scale(poly, value):
    return {key: value * coefficient for key, coefficient in poly.items()
            if value * coefficient}


def mul(left, right):
    out = defaultdict(int)
    for key1, val1 in left.items():
        for key2, val2 in right.items():
            key = tuple(a + b for a, b in zip(key1, key2))
            out[key] += val1 * val2
    return {key: value for key, value in out.items() if value}


def monomial(value=1, k=0, i=0, j=0, r=0, s=0):
    return {(k, i, j, r, s): value} if value else {}


ONE = monomial()


def power(poly, exponent):
    out = ONE
    for _ in range(exponent):
        out = mul(out, poly)
    return out


def construct():
    """Build 243 exp(15v)(A^5-12Z^2 M2+12Z M1^2) from integrals."""
    a = add(ONE, monomial(k=1))
    ep5 = monomial(r=5)
    em5 = monomial(s=-5)
    # A in the mathematical proof is (5/3)*B.
    B = add(mul(a, add(monomial(r=3), scale(ONE, -1))),
            ONE, monomial(value=-1, s=-3))
    Z = add(mul(a, add(ep5, scale(ONE, -1))), ONE, scale(em5, -1))
    M1 = add(mul(power(a, 2),
                  add(mul(ep5, add(ONE, monomial(-5, i=1))), scale(ONE, -1))),
             scale(mul(em5, add(ONE, monomial(5, j=1))), -1), ONE)
    M2 = add(mul(power(a, 3),
                  add(mul(ep5, add(monomial(25, i=2), monomial(-10, i=1),
                                  scale(ONE, 2))), scale(ONE, -2))),
             scale(mul(em5, add(monomial(25, j=2), monomial(10, j=1),
                               scale(ONE, 2))), -1), scale(ONE, 2))
    P = add(scale(power(B, 5), 3125),
            scale(mul(power(Z, 2), M2), -2916),
            scale(mul(Z, power(M1, 2)), 2916))
    return mul(P, monomial(s=15))


def split(poly):
    out = []
    for k in range(6):
        out.append({(r, s, i, j): value
                    for (kk, i, j, r, s), value in poly.items() if kk == k})
    check(all(0 <= key[0] <= 5 for key in poly), 'power of c outside 0..5')
    return out


def operator(poly, axis, root):
    """Apply (partial_axis-root), exactly."""
    out = defaultdict(int)
    for (r, s, i, j), coefficient in poly.items():
        degree = (i, j)[axis]
        base = (r, s)[axis]
        out[r, s, i, j] += coefficient * (base - root)
        if degree:
            out[r, s, i - (axis == 0), j - (axis == 1)] += coefficient * degree
    return {key: value for key, value in out.items() if value}


def at_zero(poly):
    return sum(value for (r, s, i, j), value in poly.items() if i == j == 0)


def roots(poly, axis):
    multiplicity = {}
    for r, s, i, j in poly:
        base, degree = (r, s)[axis], (i, j)[axis]
        multiplicity[base] = max(multiplicity.get(base, 0), degree + 1)
    return [base for base in sorted(multiplicity)
            for _ in range(multiplicity[base])]


def certificate(poly):
    ru, rv = roots(poly, 0), roots(poly, 1)
    data, row = [], poly
    for r in ru:
        cell = row
        values = []
        for s in rv:
            values.append(at_zero(cell))
            cell = operator(cell, 1, s)
        check(not cell, 'v annihilator did not annihilate')
        data.append(values)
        row = operator(row, 0, r)
    check(not row, 'u annihilator did not annihilate')
    check(all(value >= 0 for row in data for value in row), 'negative certificate entry')
    return {'u_nodes': ru, 'v_nodes': rv, 'initial_data': data}


def main():
    polynomials = split(construct())
    records = [certificate(poly) for poly in polynomials]
    expected_shapes = [(12, 12), (12, 11), (12, 9), (12, 6), (12, 3), (12, 1)]
    expected_positive = [99, 97, 74, 42, 15, 3]
    for k, record in enumerate(records):
        shape = len(record['u_nodes']), len(record['v_nodes'])
        values = [x for row in record['initial_data'] for x in row]
        check(shape == expected_shapes[k], f'P_{k}: unexpected shape {shape}')
        check(sum(x > 0 for x in values) == expected_positive[k], f'P_{k}: unexpected positive count')
        print(f'P_{k}: {shape[0]} x {shape[1]}, '
              f'{sum(x > 0 for x in values)} positive, '
              f'{sum(x == 0 for x in values)} zero; annihilators verified')
    # Strictness: P_0(u,v)=G(u+v); P_5(u,v)=exp(15v)G(u).
    # Verify the first identity by (partial_u-partial_v)P_0=0.
    difference = add(operator(polynomials[0], 0, 0),
                     scale(operator(polynomials[0], 1, 0), -1))
    check(not difference, 'P_0 is not a function of u+v')
    g_data = records[0]['initial_data'][0]
    check(g_data == [0] * 9 + [14215500000, 170586000000, 761805000000], 'strictness data for G differ')
    # Evaluate P_0(u,0) and multiply by exp(15v) to reconstruct P_5.
    p5_expected = defaultdict(int)
    for (r, s, i, j), value in polynomials[0].items():
        if j == 0:
            p5_expected[r, 15, i, 0] += value
    p5_expected = {key: value for key, value in p5_expected.items() if value}
    check(polynomials[5] == p5_expected, 'P_5 is not exp(15v) G(u)')
    # Compare with the stored artefact when present; the proof does not depend on it.
    path = Path(__file__).with_name('certificate.json')
    payload = {'schema': 'exact-exponential-positivity-v1', 'records': records}
    if '--write' in sys.argv[1:]:
        path.write_text(json.dumps(payload, indent=2) + '\n')
        print(f'wrote {path.name}')
    check(path.exists(), 'certificate.json is missing (use --write only to regenerate it)')
    check(json.loads(path.read_text()) == payload, 'stored certificate differs')
    print('PASS: 504 exact initial values, 330 positive and 174 zero.')
    print('PASS: continuum positivity follows from the iterated-integration lemma.')
    print('PASS: P_0(u,v)>0 whenever u+v>0.')


if __name__ == '__main__':
    try:
        main()
    except CertificateError as error:
        print(f'FAIL: {error}')
        sys.exit(1)
