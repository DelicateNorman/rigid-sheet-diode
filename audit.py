"""Independent floating-point checks and search for short repeating size patterns."""

import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from math import sqrt, cosh, sinh

U = 0.75


def drift(h, x, v, t):
    # Exact smooth evolution between consecutive events, up to roundoff.
    M = h.sum()
    off = M / 2 - h.cumsum() + h / 2
    b = U + h @ x - M / 2
    p = h @ v
    w = sqrt(6 * M)
    c = cosh(w * t)
    s = sinh(w * t)
    return x + t * v + 3 * t * t * off + (
        b * (c - 1) + p * (s / w - t)
    ) / M, v + 6 * t * off + (b * w * s + p * (c - 1)) / M


def train(charges):
    h, x, v = [np.array([]) for _ in range(3)]
    t = 0.0
    times = []
    events = 0
    for a in charges:
        assert 0 < a <= U
        while h.size and U - h @ (1 - x) < a - 1.0e-12:
            # Earliest release threshold or absorption of the front sheet.
            def event(r):
                y, _ = drift(h, x, v, r)
                return max(y[0] - 1, U - h @ (1 - y) - a)

            dt = brentq(event, 0, 2, xtol=1e-15)
            events += 1
            assert dt > 0 and events <= 2 * len(charges)
            x, v = drift(h, x, v, dt)
            t += dt
            if x[0] > 1 - 1e-11:
                h, x, v = h[1:], x[1:], v[1:]
        times.append(t)
        h = np.append(h, a)
        x = np.append(x, 0)
        v = np.append(v, 0)
        assert U - h @ (1 - x) > -2e-10
    return np.asarray(times)


def raw(times, charges):
    # Direct integration of all uncapped coordinates, retaining absorbed labels.
    m = charges.cumsum() - 0.5 * charges
    n = len(times)
    state = np.zeros(2 * n)
    last = 0.0
    margins = []
    for i, t in enumerate(times):
        if t > last:

            def fun(t, y):
                G = U + charges[:i] @ np.minimum(1, y[:i])
                return np.r_[y[n:], 6 * (G - m[:i]), np.zeros(n - i)]

            state = solve_ivp(
                fun, (last, t), state, method="DOP853", rtol=5e-12, atol=5e-14
            ).y[:, -1]
        last = t
        margins.append(U - charges[:i] @ np.maximum(1 - state[:i], 0) - charges[i])
    return np.array(margins)


def ratio(a):
    t = train(a)
    cut = len(a) // 2
    return a[cut:].sum() / (t[-1] - t[cut - 1])


def probes():
    rng = np.random.default_rng(6901)
    h = np.array([2 / 3, 0.5, 1 / 3])
    print("test block launch margins", raw([0, 0.7, 1.4], h))
    print("premature second launch", raw([0, 0.6], h[:2])[-1])
    for r in [1, 2, 5, 11]:
        a = rng.uniform(0.04, U, r * 3 + 1)
        t = train(a)
        diff = np.max(abs(raw(t, a) - np.maximum(U - a.cumsum(), 0)))
        print("event vs direct", len(a), f"{diff:.4g}")
        assert diff < 1e-7
    for x in [0.75, 0.5, 0.25, 0.125, 0.0625, 0.03125]:
        print("equal sheet", x, "late ratio", round(float(ratio(np.full(240, x))), 10))
    best = 0.0
    for j in range(180):
        period = 2 + j % 5
        q = rng.uniform(0.01, U, period)
        k = ratio(np.tile(q, 24))
        if k > best:
            best = k
            arg = q
    print(
        "180 repeated size patterns, highest late ratio and pattern",
        round(float(best), 9),
        arg,
    )


def bins():
    # Evaluate the actual barrier residual, without the quartic lower bound.
    rng = np.random.default_rng(9816)

    def f(old, subsequent, c):
        d = brentq(lambda z: z**3 + 1.5 * old * z * z - c * c, 0, 2)
        u = d - subsequent.cumsum()
        u = np.maximum(u, 0.0)
        return d - U - subsequent @ (u**3 + 1.5 * subsequent * u**2) / (c * c)

    for bound, lo, hi, slope in [(0.48, 0.97, 1.0, 1.0), (0.75, 0.001, 1, 1.177031)]:
        low = 20.0
        for _ in range(4096):
            H = rng.uniform(0.012, bound)
            nxt = H * rng.uniform(lo, hi, int(9 / H) + 20)
            assert nxt.sum() > 2
            y = f(H, nxt, slope)
            low = min(low, y)
        print(
            "4096 direct comparisons, max charge, slope, minimum slack",
            bound,
            slope,
            round(low, 10),
        )
        assert low > 0
    # Large packet followed by small packets: the unit-slope test fails.
    h = 0.75
    nxt = np.full(110, 0.01)
    print("one large then small: unit-slope test residual", f(h, nxt, 1))
    assert f(h, nxt, 1) < 0


def fluid(steps):
    # Trapezoid in source time, then integrate the capped piecewise-linear label profile exactly (up to floating point).
    Q = np.empty(6 * steps + 1)
    Q[0] = U
    for i in range(1, len(Q)):
        w = 6.0 * np.arange(i, 0, -1) / steps**2
        w[0] *= 0.5
        q = np.r_[0.0, Q[:i]]
        y = np.r_[
            np.cumsum((w * Q[:i])[::-1])[::-1] - q[:-1] * np.cumsum(w[::-1])[::-1], 0.0
        ]
        assert np.all(np.diff(y) <= 1e-10)
        k = int(np.count_nonzero(y > 1))
        a = q[k:]
        b = y[k:]
        integral = 0.5 * ((a[1:] - a[:-1]) @ (b[1:] + b[:-1]))
        if k:
            f = (1 - y[k]) / (y[k - 1] - y[k])
            integral += q[k] - 0.5 * f * (q[k] - q[k - 1]) * (1 - y[k])
        Q[i] = U + integral
    phase = Q - np.arange(len(Q)) / steps
    assert np.all(np.diff(Q) > 0) and phase.min() > 0 and phase.max() <= U
    print(
        "fluid time steps per transit, phase at 6, final slope",
        steps,
        round(float(phase[-1]), 10),
        round(float((Q[-1] - Q[-2]) * steps), 10),
    )
    return phase[-1]


if __name__ == "__main__":
    bins()
    probes()
    for n in [64, 128, 256, 512]:
        fluid(n)
