"""Plot the admissible three-sheet example and the line test, in floating point."""

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

U = 0.75
ink = "#162F4C"
teal = "#006B62"
rust = "#B3451C"
muted = "#52687C"
plt.rcParams.update(
    {
        "font.size": 10.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#BBCCCE",
        "text.color": ink,
        "ytick.color": muted,
        "xtick.color": muted,
        "axes.labelcolor": ink,
    }
)
fig, (ax, bx) = plt.subplots(
    1, 2, figsize=(10, 3.5), layout="constrained", gridspec_kw={"wspace": 0.08}
)
a = np.array([2 / 3, 0.5, 1 / 3])
launch = np.array([0, 0.7, 1.4, 2.8])
m = a.cumsum() - a / 2
state = np.zeros(6)
for i in range(1, 4):

    def fun(t, z):
        g = U + a[:i] @ np.minimum(z[:i], 1.0)
        return np.r_[z[3:], 6 * (g - m[:i]), np.zeros(3 - i)]

    t0, t1 = launch[i - 1 : i + 1]
    sol = solve_ivp(
        fun,
        (t0, t1),
        state,
        t_eval=np.linspace(t0, t1, 801),
        rtol=1e-10,
        atol=1e-13,
        method="DOP853",
    )
    state = sol.y[:, -1]
    for j in range(i):
        y = sol.y[j]
        mask = y <= 1.0
        color = (ink, teal, rust)[j]
        if j == i - 1:
            ax.scatter(t0, 0, color=color, zorder=4)
        ax.plot(sol.t[mask], y[mask], lw=2.5, color=color)
        if mask.any() and (~mask).any():
            xe = np.interp(1, y, sol.t)
            ax.scatter(xe, 1, color=color, zorder=4)
            print("sheet", j + 1, "exit near", round(float(xe), 5))
ax.axhline(1, color=muted, lw=0.8, zorder=0)
ax.set(
    xlabel="Time in transit units",
    ylabel="Position across gap",
    xlim=(-0.03, 2.6),
    ylim=(-0.05, 1.12),
    xticks=[0, 0.7, 1.4, 2.1],
)
for j, label in enumerate([r"$h=2/3$", r"$1/2$", r"$1/3$"]):
    ax.text(
        launch[j] + 0.33,
        0.81,
        label,
        ha="center",
        fontsize=11,
        color=(ink, teal, rust)[j],
    )
ax.set_title(
    "A   Three feasible launches", loc="left", fontsize=12, fontweight="bold", pad=12
)


def slack(h, v):
    d = brentq(lambda z: z * z * (z + 1.5 * h) - 1.0, 0, 1)
    u = np.arange(1, int(d / v) + 1) * v
    return (d - U - v * np.sum((d - u) ** 3 + 1.5 * v * (d - u) ** 2)) / (h * h)


xx = np.linspace(0.04, 0.48, 500)
bx.axhline(0, color=muted, lw=0.9)
for ratio, col, label in [
    (1, teal, "Equal charges"),
    (0.1, rust, "Next charges = h / 10"),
]:
    vals = [slack(x, ratio * x) for x in xx]
    bx.plot(xx, vals, color=col, lw=2.4)
    bx.text(0.11, 0.14 if ratio == 1 else -0.19, label, color=col, fontsize=10.5)
bx.set(
    xlabel="First sheet charge h",
    ylabel="First clipping test slack / h²",
    xlim=(0.025, 0.5),
    ylim=(-0.4, 0.21),
)
bx.set_title(
    "B   Where the line test fails", loc="left", fontsize=12, fontweight="bold", pad=12
)
fig.savefig("sheets.png", dpi=190)
