#!/usr/bin/env python3
"""The two hoop families of HoopFinder::inclined_hoops drawn flat on the horizon's (phi, latitude) chart,
phi = 0 in the middle and phi = +-pi/2 at the edges (the front half; the back half is the antipodal copy):
  - left:  horizontal hoops, the parallels z = const
  - right: diagonal hoops, four copies of the geodesic arc from the equator (phi = 0) to the top at
           latitude lam (phi = pi/2); on this half the arc for phi < 0 is the southern copy
At the joints (phi = 0 and the tops at phi = +-pi/2) a circle marks a smooth hoop and a cross a corner.
The arcs are re-shot here from the chi in inclined_hoops.dat, on the same 2-metric and cosine-series
interpolation of f and psi as the C++; the smooth one (closed geodesic) is found by bisecting the corner
angle between the samples where it changes sign.

  python plot_hoop_shapes.py [RUN_DIR] [OUT.png] [SURF]     (RUN_DIR defaults to ../data,
                                                            SURF to chased_surf.dat)
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

run = sys.argv[1] if len(sys.argv) > 1 else "../data"
out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(run, "hoop_shapes.png")
surf = sys.argv[3] if len(sys.argv) > 3 else "chased_surf.dat"
th, f, psi = np.loadtxt(os.path.join(run, surf), usecols=(0, 1, 2), unpack=True)
d = np.loadtxt(os.path.join(run, "inclined_hoops.dat"))
lam_all, chi_all, kink_all = d[:, 0], d[:, 6], d[:, 7]

# f(sigma), psi(sigma) as sum_k c_k cos(2 k sigma) through the cell-centred samples, as in the C++
K = np.arange(len(th))
cf, cp = (np.linalg.solve(np.cos(np.outer(2 * th, K)), g) for g in (f, psi))


def ser(c, s, n=0):
    w = 2 * K * s
    return np.sum(c * (2. * K) ** n * (np.cos(w), -np.sin(w), -np.cos(w))[n])


def metric(s):
    F, F1, F2, P, P1 = ser(cf, s), ser(cf, s, 1), ser(cf, s, 2), ser(cp, s), ser(cp, s, 1)
    sn, cs = np.sin(s), np.cos(s)
    E, G = P**4 * (F*F + F1*F1), P**4 * F*F * sn*sn
    E1 = 4 * P**3 * P1 * (F*F + F1*F1) + 2 * P**4 * F1 * (F + F2)
    G1 = 4 * P**3 * P1 * F*F * sn*sn + 2 * P**4 * F * sn * (F1 * sn + F * cs)
    return E, G, E1, G1


def arc(chi, h=0.01):
    """geodesic from the equator at inclination chi up to phi = pi/2: (sigma, phi) samples and the
    corner angle there (its angle to phi; 0 means the four copies join smoothly)"""
    E, G, _, _ = metric(np.pi / 2)
    c = np.sqrt(G) * np.cos(chi)
    def rhs(y):
        E, G, E1, G1 = metric(y[0]); ph = c / G
        return np.array([y[2], ph, (G1 * ph * ph - E1 * y[2] ** 2) / (2 * E)])
    y, pts = np.array([np.pi / 2, 0., -np.sin(chi) / np.sqrt(E)]), []
    while True:
        pts.append(y[:2].copy())
        k1 = rhs(y); k2 = rhs(y + h/2 * k1); k3 = rhs(y + h/2 * k2); k4 = rhs(y + h * k3)
        yn = y + h / 6 * (k1 + 2*k2 + 2*k3 + k4)
        if yn[1] >= np.pi / 2:
            w = (np.pi / 2 - y[1]) / (yn[1] - y[1]); y = y + w * (yn - y)
            pts.append(y[:2].copy())
            return np.array(pts), np.arcsin(np.clip(-np.sqrt(metric(y[0])[0]) * y[2], -1, 1))
        y = yn


from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
WARM = LinearSegmentedColormap.from_list("yt", ["#e8c547", "#1fb5a8"])            # parallels
COOL = LinearSegmentedColormap.from_list("rpb", ["#d7432f", "#8a3fa0", "#2166c4"])  # diagonal hoops
INK = "#2b2b2b"
deg = np.degrees
norm = Normalize(0, 90)
fig, axs = plt.subplots(1, 2, figsize=(10, 5.6), sharey=True)
plt.rcParams.update({"font.size": 10})


def joint(ax, x, y, color, smooth, ms=6):
    if smooth:
        ax.plot(x, y, "o", ms=ms, mfc="white", mec=color, mew=1.6, zorder=5)
    else:
        ax.plot(x, y, "x", ms=ms + 1, color=color, mew=1.8, zorder=5)


# horizontal: the equator, parallels every 20 degrees and the widest one, each with its mirror below
ax = axs[0]
ls = np.radians(np.linspace(0, 89, 900))
lw = ls[np.argmax([metric(np.pi / 2 - l)[1] for l in ls])]
for l in sorted(np.r_[np.radians(np.arange(0, 81, 20)), lw]):
    wide = l == lw
    c = INK if wide else WARM(norm(deg(l)))
    for sg in ((1, -1) if l > 0 else (1,)):
        ax.plot([-90, 90], [sg * deg(l)] * 2, color=c, lw=1.8 if wide else 0.8, zorder=3 if wide else 2)
        for x in (-90, 0, 90):
            joint(ax, x, sg * deg(l), c, True, ms=5)
ax.annotate("widest, %.0f$^\\circ$" % deg(lw), (-45, deg(lw)), (-45, deg(lw) + 3.6), ha="center", va="center",
            fontsize=8, color=INK, bbox=dict(fc="white", ec="none", pad=1))
ax.set_title("horizontal hoops: parallels $z=$ const", fontsize=10)

# diagonal: every third sampled top latitude, the smooth one (closed geodesic), and the meridian
ax = axs[1]
j = np.where(np.sign(kink_all[1:-2]) != np.sign(kink_all[2:-1]))[0][0] + 1
lo, hi = chi_all[j], chi_all[j + 1]
for _ in range(30):
    mid = 0.5 * (lo + hi)
    (lo, hi) = (mid, hi) if np.sign(arc(mid)[1]) == np.sign(kink_all[j]) else (lo, mid)
for chi in sorted(np.r_[chi_all[2:-1:3], lo]):
    q, kink = arc(chi)
    lat, ph = deg(np.pi / 2 - q[:, 0]), deg(q[:, 1])
    smooth = abs(kink) < np.radians(0.5)
    c = INK if smooth else COOL(norm(lat[-1]))
    # front half: the northern arc for phi > 0, its antipodal southern copy for phi < 0
    ax.plot(np.r_[-ph[::-1], ph], np.r_[-lat[::-1], lat], color=c, lw=1.8 if smooth else 0.9,
            zorder=3 if smooth else 2, label="smooth, $\\theta=%.1f^\\circ$" % lat[-1] if smooth else None)
    joint(ax, 90, lat[-1], c, smooth)
    joint(ax, -90, -lat[-1], c, smooth)
joint(ax, 0, 0, INK, True)
ax.plot([0, 0], [-90, 90], color=COOL(1.), lw=1.2, ls="--", label="meridian, $\\theta=90^\\circ$")
ax.plot([], [], "o", ms=6, mfc="white", mec=INK, mew=1.6, label="smooth joint")
ax.plot([], [], "x", ms=7, color=INK, mew=1.8, label="corner")
ax.legend(frameon=False, fontsize=8, loc="upper left")
ax.set_title("diagonal hoops: geodesic arcs, equator to top", fontsize=10)

for ax, cmap, lab in ((axs[0], WARM, "latitude of the parallel (deg)"), (axs[1], COOL, "$\\theta$, latitude of the top (deg)")):
    ax.set_xlim(-98, 98)
    ax.set_ylim(-95, 95)
    ax.set_xticks([-90, -45, 0, 45, 90])
    ax.set_xticklabels([r"$-\pi/2$", r"$-\pi/4$", "0", r"$\pi/4$", r"$\pi/2$"])
    ax.set_yticks(range(-90, 91, 30))
    ax.set_xlabel(r"$\phi$")
    ax.grid(color="#e6e6e3", lw=0.6)
    ax.spines[["top", "right"]].set_visible(False)
    cb = fig.colorbar(ScalarMappable(norm, cmap), ax=ax, orientation="horizontal", fraction=0.045, pad=0.16,
                      ticks=range(0, 91, 15))
    cb.set_label(lab, fontsize=9)
    cb.outline.set_visible(False)
axs[0].set_ylabel("latitude (deg)")
fig.savefig(out, dpi=160, bbox_inches="tight")
fig.savefig(os.path.splitext(out)[0] + ".pdf", bbox_inches="tight")
print("saved", out)
