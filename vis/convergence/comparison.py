from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

# --- Load the three finders at two resolutions ---
# all written by Surface::save, whitespace separated: theta  f  psi  div_s  Ricci
# colour identifies the finder, linestyle the resolution
finders = [
    ("pollax", "Relaxation",      "#2a78d6"),
    ("chased", "Relaxation-flow", "#eb6834"),
    ("shot",   "Shooting",        "#1baf7a"),
]
resolutions = [
    (64,  "--"),
    (128, "-"),
]

# -- pert thry, matches Spacetime::set_data_BH (M, eps set there)
M = 1.
eps = 0.003

def analytic(theta):
    CS = np.cos(theta)
    PL = 0.5*(3.*CS*CS - 1.)
    return 0.5 * M * (1. + eps * (5./7.) * PL)

# --- Plot setup ---
# the axis labels only; ticks, title and legend keep matplotlib's defaults.
# 15 is 50% up from the default 10
plt.rcParams.update({"axes.labelsize": 15})

# each surface has its own theta grid (cell centred, so the N=64 and N=128 grids
# share no points), and the analytic curve is evaluated on that grid directly
# rather than interpolated onto a common one
plt.figure(figsize=(8,6))

here = Path(__file__).resolve().parent
peak = {}
for stem, label, colour in finders:
    for N, style in resolutions:
        path = here / f"{stem}_surf_{N}.dat"
        try:
            data = np.loadtxt(path, comments="#")
        except OSError:
            print(f"skipping {path}, not found")
            continue
        th, f = data[:,0], data[:,1]
        err = np.abs(f - analytic(th))
        peak[stem, N] = err.max()
        print(f"{label:16s} N={N:4d}  max|df| = {err.max():.3e}  "
              f"mean|df| = {err.mean():.3e}")
        plt.semilogy(th, err, linestyle=style, color=colour, linewidth=2,
                     label=f"{label}, N={N}")
    # a converging finder halves this ratio per order as N doubles, but only
    # while the discretisation error is still above the eps^2 floor below
    if (stem, 64) in peak and (stem, 128) in peak:
        print(f"{'':16s}   max(N=64)/max(N=128) = "
              f"{peak[stem,64]/peak[stem,128]:.2f}\n")

# the perturbative solution is only first order in eps, so eps^2 is the floor
# below which a difference from it says nothing about the finder
plt.axhline(y=eps*eps, color='k', linestyle='-', linewidth=1.2,
            label=r"$\epsilon^2$ (perturbation truncation)")

# Vertical line at pi/2
plt.axvline(x=np.pi/2, color='k', linestyle=':', linewidth=1.5, label=r'$\theta = \pi/2$ (equator)')

plt.xlabel(r"$\theta$")
plt.ylabel(r"$|r_H - r_{\rm analytic}|$")
# title suppressed - the caption carries it. uncomment to put it back
# plt.title(r"Deviation from the perturbative horizon, $N=64$ (dashed) vs $N=128$ (solid)")
plt.legend(ncol=2, fontsize=9)
plt.grid(True, which='both', alpha=0.3)
plt.tight_layout()
plt.xlim([0,np.pi/1.99])

# --- Save alongside this script, then show ---
# saved before show(), since some backends drop the figure on close
out = here / "convergence"
plt.savefig(out.with_suffix(".png"), dpi=400, bbox_inches="tight")
plt.savefig(out.with_suffix(".pdf"), bbox_inches="tight")  # vector, for the paper
print(f"wrote {out.with_suffix('.png')} and {out.with_suffix('.pdf')}")

plt.show()
