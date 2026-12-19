"""Exact barrier tests plus a sufficient finite-block certificate. See proof.md."""

from fractions import Fraction as F
from math import factorial
import sys
import sympy as sp

U = F(3, 4)


def barrier_checks():
    t, d = sp.symbols("t d")
    # Cubic comparison and the lost part of a bin.
    h, u = sp.symbols("h u")
    f = u**3 + sp.Rational(3, 2) * h * u**2
    assert sp.expand(((u + h) ** 4 - u**4) / 4 - h * f - h**3 * (u + h / 4)) == 0
    # r^4-2r^2+r+1/8 >= 0: certify on [0,1] by Bernstein coefficients on subintervals.
    p = t**4 - 2 * t**2 + t + sp.Rational(1, 8)
    coeff = []
    for j in range(4):
        pol = sp.Poly(
            sp.cancel((1 + d) ** 4 * p.subs(t, (j + (j + 1) * d) / (4 * (1 + d)))), d
        )
        coeff += pol.all_coeffs()
    assert min(coeff) > 0
    print("quartic: 4 intervals, minimum transformed coefficient", min(coeff))
    h = 2 * (1 - d**3) / (3 * d**2)
    a = sp.Rational(97, 100) * h
    gap = (
        a**2 * d**2 / 2
        - a**3 * d / 4
        - a**4 / 32
        - (1 - d) ** 2 * (d**2 + 2 * d + 3) / 4
    )
    start = sp.Rational(161, 200)
    assert h.subs(d, start) > sp.Rational(12, 25)
    q = sp.Poly(sp.cancel(gap * d**8 / (1 - d) ** 2).subs(d, t + start), t)
    assert q.degree() == 10 and min(q.all_coeffs()) > 0
    print("small sheets: 11 positive coefficients, smallest", min(q.all_coeffs()))
    print("in ascending order", *[round(float(x), 7) for x in q.all_coeffs()[::-1]])
    # The large-sheet endpoint test uses a rational upper tail.
    a = F(23, 50)
    for b in (a, U):
        z = 6 * a * b * b
        upper = sum(z**j / factorial(2 * j) for j in range(7)) + z**7 / factorial(
            14
        ) / (1 - z / (15 * 16))
        slack = a / 2 + b - (U - a / 2) * upper
        print(
            "large sheets: endpoints",
            a,
            b,
            "slack exceeds",
            int(slack * 10**7),
            "/ 10^7",
        )
        assert slack > F(1, 1000)
    b = (sp.sqrt(19) - 1) / 4
    c = b * sp.sqrt(b + sp.Rational(9, 8))
    assert sp.simplify(b - b**4 / (4 * c**2) - sp.Rational(3, 4)) == 0
    assert c < sp.Rational(11771, 10000)
    print(
        "unrestricted slope", c.evalf(16), "offset", (c ** sp.Rational(2, 3)).evalf(16)
    )


def certify(block, substeps=64):
    """Return a rigorous lower bound on post-launch field, or None if inconclusive."""
    if type(substeps) is not int or substeps < 1 or not block:
        raise ValueError("Need a positive subdivision count and a nonempty block")
    scale = substeps**3
    # Each entry: charge, cumulative midpoint, lower position, lower speed.
    live = []
    total = F(0)
    prev = F(0)
    margin = U
    for t, h in block:
        if any(type(z) not in (F, int) for z in (t, h)) or t < prev or h <= 0 or h > U:
            raise ValueError(
                "Need exact ordered nonnegative times and charges in (0,3/4]"
            )
        step = F(t - prev) / substeps
        if step:
            for _ in range(substeps):
                g = U + total - sum(a * (1 - x) for a, _, x, _ in live)
                new = []
                for a, m, x, v in live:
                    acc = 6 * (g - m)
                    if acc < 0:
                        return None
                    y = F((x + step * (v + step * acc / 2)) * scale // 1, scale)
                    w = F((v + step * acc) * scale // 1, scale)
                    if y < 1:
                        new.append((a, m, y, w))
                live = new
                if not live:
                    break
        f = U - h - sum(a * (1 - x) for a, _, x, _ in live)
        if f <= 0:
            return None
        margin = min(margin, f)
        live.append((h, total + F(h) / 2, F(0), F(0)))
        total += h
        prev = t
    return margin


def report(block, m):
    f = certify(block, m)
    excess = sum(h for _, h in block) - block[-1][0]
    if f is None:
        status = "inconclusive"
    elif excess > F(3, 2):
        status = "COUNTEREXAMPLE"
    else:
        status = "strictly feasible only"
    print(
        "sheets",
        len(block),
        "substeps",
        m,
        "launch field lower bound",
        f,
        "excess",
        excess,
        status,
    )
    return status


def tests():
    barrier_checks()
    ok = [(F(0), F(2, 3)), (F(7, 10), F(1, 2)), (F(7, 5), F(1, 3))]
    early = [(F(0), F(2, 3)), (F(1, 10), F(1, 2))]
    train = [(F(i * 51, 500), F(1, 10)) for i in range(15)]
    for b in [ok, train]:
        assert report(b, 128) == "strictly feasible only"
    assert report(early, 128) == "inconclusive"
    assert report([(F(0), U)] * 3, 64) == "inconclusive"
    assert report(ok, 1) == "inconclusive"
    for b in [[], ok[::-1], [(0, F(4, 5))], [(0, F(-1, 8))], [(0, 0.25)]]:
        try:
            certify(b)
        except ValueError:
            continue
        raise AssertionError("invalid block accepted")
    print("PASS: exact barrier inequalities and block acceptance/rejection tests")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv) == 1:
        tests()
    else:
        steps, *pairs = sys.argv[1:]
        report([tuple(map(F, p.split(":"))) for p in pairs], int(steps))
