"""Check two one-sided bounds for the 31-coil examples, using ball arithmetic."""

from copy import deepcopy
import json
from pathlib import Path
import sys
from flint import arb, ctx

ctx.prec = 192
N = 31
SCALE = 10**14
T = [None] + [n * arb(n).bessel_k(1) * (arb(n) / 2).bessel_i(1) for n in range(1, 65)]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def phase(j, alt):
    sign = (j > 0) - (j < 0)
    if alt and j % 2:
        sign = -sign
    return arb(2 * (25 * j + sign)) / (25 * N)


def check(data):
    require(type(data) is dict and set(data) == {"weights", "test"}, "keys")
    for a in data.values():
        require(type(a) is list and len(a) == 16, "length")
        require(all(type(z) is int and abs(z) <= 10 * SCALE for z in a), "integers")
    w = [data["weights"][abs(j)] for j in range(-15, 16)]
    require(sum(w) == N * SCALE, "sum")
    require(all(3 * SCALE <= 4 * u <= 5 * SCALE for u in w), "trim")
    # Symmetry makes the sine moments exactly zero.
    upper2 = 16 * 65**2 * arb(-65).exp()
    for n in range(1, 65):
        a = sum(w[j + 15] * (n * phase(j, False)).cos_pi() for j in range(-15, 16))
        term = T[n] * a / (N * SCALE)
        upper2 += 2 * term * term
    require(upper2 < (arb(281) / 10**8) ** 2, "upper")
    q = [arb(u) / SCALE for u in data["test"]]
    # Every admissible weighted mean of the test polynomial is at least this.
    low = arb(0)
    for j in range(-15, 16):
        v = sum(q[n] * (n * phase(j, True)).cos_pi() for n in range(16))
        low += (v - abs(v) / 4) / N
    gap = low - q[0]
    require(gap > 0, "test orientation")
    norm2 = sum((q[n] / T[n]) ** 2 for n in range(1, 16))
    require(norm2 > 0, "constant")
    lower2 = 2 * gap * gap / norm2
    require(lower2 > (arb(106) / 10**7) ** 2, "lower")
    return upper2.sqrt(), lower2.sqrt()


def reject_mutations(data):
    cases = []
    for name, index, value in [
        ("weights", 0, 0),
        ("test", 1, True),
        ("test", 2, 0),
        ("test", 3, 10**16),
    ]:
        other = deepcopy(data)
        other[name][index] = value
        cases.append(other)
    for sign in (0, -1):
        cases.append({**data, "test": [sign * k for k in data["test"]]})
    cases.append({**data, "weights": [SCALE] * 16})
    cases.append(
        {**data, "weights": [SCALE * 13 // 10, SCALE * 85 // 100] + [SCALE] * 14}
    )
    cases.append({**data, "test": data["test"][:-1]})
    cases.append({**data, "unexpected": 0})
    for i, item in enumerate(cases):
        try:
            check(item)
        except ValueError:
            continue
        raise AssertionError(f"mutation {i} passed")
    print("rejected", len(cases), "mutations")


if __name__ == "__main__":
    data = json.loads(
        Path(sys.argv[1] if len(sys.argv) > 1 else "certificate.json").read_text()
    )
    u, lower = check(data)
    print("outward upper", u.str(15))
    print("alternating lower", lower.str(15))
    if len(sys.argv) == 1:
        reject_mutations(data)
