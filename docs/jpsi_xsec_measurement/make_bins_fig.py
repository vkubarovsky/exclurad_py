#!/usr/bin/env python3
"""The (W, Q2) bins of M. Tenorio's analysis note (27.10.2026), drawn in one plane.

    python3 make_bins_fig.py        -> bins_wq2.pdf

FT band, her Eq. (30):  Q2_lo(W) = -0.0524 W + 0.245,  Q2_hi(W) = -0.20 W + 0.944
W bins (Table 6), effective windows of the e'e+e- topology (Table 13),
Q2 bins at W 4.20-4.35 (Table 21, Fig. 38).
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon

lo = lambda W: -0.0524 * W + 0.245
hi = lambda W: -0.20 * W + 0.944
W = np.linspace(4.10, 4.55, 200)

fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True)
for a in ax:
    a.fill_between(W, lo(W), hi(W), color="0.92", zorder=0, label="FT band, Eq. (30)")
    a.plot(W, lo(W), "k-", lw=1); a.plot(W, hi(W), "k-", lw=1)
    a.set_xlim(4.10, 4.55); a.set_ylim(0.0, 0.13)
    a.set_xlabel("W (GeV)"); a.grid(alpha=0.3)
ax[0].set_ylabel(r"$Q^2$ (GeV$^2$)")

cols = ("tab:blue", "tab:orange", "tab:green")
hard = ((4.15, 4.29), (4.29, 4.40), (4.40, 4.48))
eff = (((4.1813, 4.2700), (0.0253, 0.0811)), ((4.3205, 4.3911), (0.0126, 0.0620)),
       ((4.4214, 4.5000), (0.0100, 0.0548)))
for i, ((w0, w1), ((e0, e1), (q0, q1))) in enumerate(zip(hard, eff)):
    ax[0].axvline(w0, color="0.4", ls="--", lw=0.8)
    ax[0].add_patch(Rectangle((e0, q0), e1 - e0, q1 - q0, fill=False, ec=cols[i], lw=2,
                              label=f"bin {i+1}: W {w0:.2f}-{w1:.2f}, eff. window (Tab. 13)"))
ax[0].axvline(4.48, color="0.4", ls="--", lw=0.8)
ax[0].set_title("Figs. 37, 40: three W bins (hard edges dashed)")
ax[0].legend(fontsize=8, loc="upper right")

for i, (q0, q1) in enumerate(((0.02, 0.04), (0.04, 0.06), (0.06, 0.11))):
    w0, w1 = 4.20, 4.35
    ws = np.linspace(w0, w1, 100)
    top = np.minimum(q1, hi(ws)); bot = np.maximum(q0, lo(ws))
    ok = top > bot
    poly = np.vstack([np.column_stack([ws[ok], bot[ok]]), np.column_stack([ws[ok][::-1], top[ok][::-1]])])
    ax[1].add_patch(Polygon(poly, closed=True, fc=cols[i], alpha=0.45, ec=cols[i],
                            label=f"Q2 bin {i+1}: {q0:.2f}-{q1:.2f}"))
ax[1].axvline(4.20, color="0.4", ls="--", lw=0.8); ax[1].axvline(4.35, color="0.4", ls="--", lw=0.8)
ax[1].set_title("Figs. 38, 39: three Q2 bins at W 4.20-4.35, clipped by the band")
ax[1].legend(fontsize=8, loc="upper right")
fig.tight_layout()
fig.savefig("bins_wq2.pdf")
