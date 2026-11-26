# SPDX-License-Identifier: MIT
"""Compare a regenerated JSON log with the shipped one.

Usage: python3 compare_json.py SHIPPED.json NEW.json
Policy (README.md, ENVIRONMENT.txt): same structure and keys; strings, booleans and integers equal; floats within
relative 1e-6, or absolute 1e-9 when both are below 1e-6 in magnitude. Exits 1 on any difference; uses no assert.
Declared key alias: the shipped logs/revision.json was written before check_revision.py renamed the joint-limit key
u_vacuum_mean to u_exp_meanZ (same quantity, same values; logs/check_revision.txt is byte-identical on replay), so
the old name is read as the new one. NaN matches NaN (u_jensen_lower is NaN in rows where it is not evaluated).
"""
import json, sys
REL, SMALL, ABS = 1e-6, 1e-6, 1e-9
bad = []
ALIAS = {'u_vacuum_mean': 'u_exp_meanZ'}
norm = lambda d: {ALIAS.get(k, k): v for k, v in d.items()}
def cmp(a, b, path):
    if isinstance(a, dict) and isinstance(b, dict):
        a, b = norm(a), norm(b)
        if sorted(a) != sorted(b): bad.append(path + ': keys differ'); return
        for k in a: cmp(a[k], b[k], path + '.' + k)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b): bad.append(path + ': length differs'); return
        for i, (x, y) in enumerate(zip(a, b)): cmp(x, y, '%s[%d]' % (path, i))
    elif isinstance(a, float) or isinstance(b, float):
        try: x, y = float(a), float(b)
        except (TypeError, ValueError): bad.append(path); return
        if x != x and y != y: return  # NaN in both (entries where the lower bound is not computed)
        m = max(abs(x), abs(y))
        if not (x == y or (m < SMALL and abs(x - y) <= ABS) or abs(x - y) <= REL * m): bad.append('%s: %r vs %r' % (path, a, b))
    elif a != b: bad.append('%s: %r vs %r' % (path, a, b))
cmp(json.load(open(sys.argv[1])), json.load(open(sys.argv[2])), '$')
if bad: print('FAIL', bad[:20]); sys.exit(1)
print('PASS', sys.argv[2], 'matches', sys.argv[1], 'within rel 1e-6 (abs 1e-9 below 1e-6)')
