"""Read the archived rows and test the half-radius inequalities with rationals."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError("Use Python without -O")

rows = defaultdict(set)
output = Path(__file__).with_name('annuli_numerics.out')
for line in output.read_text(encoding='utf8').splitlines():
    fields = line.split()
    if fields and fields[0][0].isdigit():
        assert len(fields) == 13
        a, b, n, level = fields[:4]
        key = (int(n), int(b), F(a))
        assert int(level) not in rows[key]
        rows[key].add(int(level))

assert len(rows) == 9 and all(levels == {0, 1, 2} for levels in rows.values())
# For x=tanh(a_N), a_N > x+x^3/3, a strict lower bound.
for n, b, a in sorted(rows):
    assert n in (3, 4)
    lower = F(54,100) if n == 3 else F(80,100)
    x_squared = F(1,2) if n == 4 else F(1,4)
    assert x_squared * (1 + x_squared / 3)**2 > lower**2

    # T^N=b^2/(4 C_N^2). Prove T/2>1 and the lower barrier dominates.
    C_squared = F(768,25)
    assert b**2 > 4*C_squared*2**n
    eps = F(1,1000)
    assert 16*C_squared / (b**2*(2*eps-eps**2)**2) > F(73,10)

    tail_squared = F((n-2)**2 * 2**n, 4*b*b) * C_squared
    cap = F(87 if n == 4 else 123 if b == 64 else 31,1000)
    assert tail_squared < cap**2
    assert lower-cap > a
    print(f"N={n} b={b} a={a} tail^2={tail_squared} tail<{cap} margin>{lower-cap-a}")
print("9 triples, 27 grid rows, half-radius test passed")
