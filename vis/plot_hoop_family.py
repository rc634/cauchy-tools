#!/usr/bin/env python3
"""Rt = C / (4 pi M_H) of two hoop families on a horizon against one parameter p in [0, 1], from the
inclined_hoops.dat that HoopFinder::inclined_hoops writes:
  - diagonal: the smallest hoop pinned at the equator (phi = 0) and at latitude lam (phi = pi/2),
    p = theta / (pi/2) with theta = lam the top latitude: 0 the equator, 1 the meridian through the pole
  - horizontal: the parallels z = const, p = z / z_pole
Smooth hoops get a circle, hoops with a corner a cross: every parallel is smooth, a diagonal hoop is
smooth where its corner angle |kink| < KINK_TOL (the equator, the meridian, and closed geodesics,
which are also interpolated to where the kink changes sign). The equatorial and polar hoops are the
dotted reference lines.

  python plot_hoop_family.py [RUN_DIR] [OUT.png]     (RUN_DIR defaults to ../data)
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

KINK_TOL = np.radians(1.0)

run = sys.argv[1] if len(sys.argv) > 1 else "../data"
out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(run, "hoop_family.png")
d = np.loadtxt(os.path.join(run, "inclined_hoops.dat"))
lam, z, Rh, kink = d[:, 0], d[:, 1], d[:, 5], d[:, 7]
Rz = d[:, 9] if d.shape[1] > 9 else None          # files from before the parallels were added
RE, RP = Rh[0], Rh[-1]

# the same colours as plot_hoop_shapes.py: each marker shaded by its latitude (top latitude for the
# diagonal hoops), green horizontal, blue diagonal, orange equator, pink meridian
GREENS = LinearSegmentedColormap.from_list("g", ["#9be3b5", "#0a6b3d"])
BLUES = LinearSegmentedColormap.from_list("b", ["#9ec5f4", "#104281"])
BLUE, ORANGE, AQUA, MAGENTA, INK, MUTED = "#2a78d6", "#eb6834", "#1baf7a", "#e87ba4", "#2b2b2b", "#8a8a85"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK})
fig, ax = plt.subplots(figsize=(6.2, 4.2))

ax.axhline(1, color=MUTED, lw=1)
ax.axhline(RE, color=ORANGE, lw=1.5, ls=":", label=r"equator $\widetilde{\mathcal{R}}_{\rm E}=%.4f$" % RE)
ax.axhline(RP, color=MAGENTA, lw=1.5, ls=":", label=r"meridian $\widetilde{\mathcal{R}}_{\rm P}=%.4f$" % RP)


def family(p, R, smooth, color, cmap, shade, label):
    ax.plot(p, R, color=color, lw=1.5, label=label, zorder=2)
    for x, y, sm, c in zip(p, R, smooth, cmap(shade)):
        if sm:
            ax.plot(x, y, "o", ms=6, mfc="white", mec=c, mew=1.6, zorder=3)
        else:
            ax.plot(x, y, "x", ms=6, color=c, mew=1.6, zorder=3)


p = lam / (0.5 * np.pi)
family(p, Rh, np.abs(kink) < KINK_TOL, BLUE, BLUES, p, "diagonal: smallest hoop, $p=2\\theta/\\pi$")
# closed geodesics between samples, where the corner angle changes sign
for j in np.where(np.sign(kink[1:-2]) * np.sign(kink[2:-1]) < 0)[0] + 1:
    w = kink[j] / (kink[j] - kink[j + 1])
    pc = p[j] + w * (p[j + 1] - p[j])
    ax.plot(pc, Rh[j] + w * (Rh[j + 1] - Rh[j]), "o", ms=9, mfc="white", mec=BLUES(pc), mew=2, zorder=5)
if Rz is not None:
    family(z / z[-1], Rz, np.ones(len(Rz), bool), AQUA, GREENS, p, r"horizontal: parallel, $p=z/z_{\rm pole}$")
# the reference hoops themselves, smooth closed geodesics as open coloured circles on the ends: the equator at
# p = 0, the meridian at p = 1
ax.plot(0, RE, "o", ms=9, mfc="white", mec=ORANGE, mew=2, zorder=6)
ax.plot(1, RP, "o", ms=9, mfc="white", mec=MAGENTA, mew=2, zorder=6)

ax.plot([], [], "o", ms=6, mfc="white", mec=INK, label="smooth (large: closed geodesic)")
ax.plot([], [], "x", ms=6, color=INK, label="corner")
lo = min(RE, RP, Rh.min(), *(Rz[Rz > 0.5] if Rz is not None else []))
ax.set_ylim(min(lo, 1) - 0.02, max(Rh.max(), 1) + 0.02)
ax.set_xlim(-0.02, 1.02)
ax.set_xlabel("parameter $p$")
ax.set_ylabel(r"$\widetilde{\mathcal{R}}=\mathcal{C}/4\pi M_{\mathcal{H}}$")
ax.legend(frameon=False, fontsize=8, loc="lower left", ncol=1)
ax.grid(color="#e6e6e3", lw=0.6)
ax.spines[["top", "right"]].set_visible(False)
ax.set_title(os.path.basename(os.path.abspath(run).rstrip("/")), fontsize=10, color=INK)
fig.tight_layout()
fig.savefig(out, dpi=200)
fig.savefig(os.path.splitext(out)[0] + ".pdf")
print("saved", out)
