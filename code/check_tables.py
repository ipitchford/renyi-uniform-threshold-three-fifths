#!/usr/bin/env python3
"""Check that the printed appendix tables (certificate_tables.tex) equal certificate.json.

Standard library only. Run: python3 check_tables.py. Explicit checks; FAIL exits 1.
For each printed matrix P_k (k=1..4) the script reads the stated common divisor, every printed
row and column block, and the statement about omitted zero rows, and compares divisor*entry
with the exact data in certificate.json (rows not printed must be all zero)."""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def fail(message):
    print(f'FAIL: {message}')
    sys.exit(1)


def main():
    records = json.loads((HERE / 'certificate.json').read_text())['records']
    tex = (HERE.parent / 'certificate_tables.tex').read_text()
    sections = re.split(r'\\subsection\*\{Certificate for \$P_\{(\d)\}\$\}', tex)[1:]
    if len(sections) != 8:
        fail(f'expected 4 printed matrices, found {len(sections) // 2}')
    checked = 0
    for k_text, body in zip(sections[0::2], sections[1::2]):
        k = int(k_text)
        data = records[k]['initial_data']
        divisor = int(re.search(r'common positive divisor is \$(\d+)\$', body).group(1))
        printed = {}
        for block in re.findall(r'\\begin\{tabular\}.*?\\end\{tabular\}', body, re.S):
            header = re.search(r'i\\backslash j\$ & (.*?)\\\\', block).group(1)
            cols = [int(c) for c in header.split('&')]
            for line in re.findall(r'^(\d+) & (.*?) \\\\$', block, re.M):
                i = int(line[0])
                values = [int(v) for v in line[1].split('&')]
                if len(values) != len(cols):
                    fail(f'P_{k} row {i}: column count')
                for j, value in zip(cols, values):
                    printed[i, j] = value
        for i, row in enumerate(data):
            for j, value in enumerate(row):
                if value % divisor:
                    fail(f'P_{k}: divisor {divisor} does not divide entry ({i},{j})')
                if (i, j) in printed:
                    if printed[i, j] * divisor != value:
                        fail(f'P_{k}: printed entry ({i},{j}) differs')
                    checked += 1
                elif value != 0:
                    fail(f'P_{k}: nonzero entry ({i},{j}) not printed')
        print(f'P_{k}: divisor {divisor}; {sum(1 for key in printed if key[0] < len(data))} printed entries agree; unprinted entries are zero')
    print(f'PASS: {checked} printed entries of P_1..P_4 equal certificate.json; P_0 and P_5 are given through G.')


if __name__ == '__main__':
    main()
