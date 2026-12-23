import sys
import numpy as np
import matplotlib.pyplot as plt

# Usage: python plot_deltaE.py [data_file] [output_image]
fname = sys.argv[1] if len(sys.argv) > 1 else "exercice2.txt"
out = sys.argv[2] if len(sys.argv) > 2 else "deltaE.png"

a = 0.5  # lattice spacing

# File format: a line with a single number (Ncf), followed by lines "deltaE error"
blocks = {}
current = None
with open(fname) as f:
    for line in f:
        tok = line.split()
        if len(tok) == 1:
            current = int(tok[0])
            blocks[current] = []
        elif len(tok) == 2 and current is not None:
            blocks[current].append((float(tok[0]), float(tok[1])))

fig, ax = plt.subplots(figsize=(7, 5))

# Small horizontal offsets so that error bars of different Ncf do not overlap
ncf_list = sorted(blocks)
offsets = np.linspace(-0.15, 0.15, len(ncf_list))

for off, ncf in zip(offsets, ncf_list):
    d = np.array(blocks[ncf])
    d = d[np.isfinite(d).all(axis=1)]          # drop NaN / inf (noisy small-Ncf points)
    n = np.arange(len(blocks[ncf]))[np.isfinite(np.array(blocks[ncf])).all(axis=1)]
    ax.errorbar(n + off, d[:, 0], yerr=d[:, 1], fmt="o", capsize=3,
                label=f"$N_{{cf}}$ = {ncf}")

# Reference values for the harmonic oscillator
E_lat = np.arccosh(1 + a**2 / 2) / a
ax.axhline(1.0, color="k", ls="--", lw=1, label=r"continuum: $E_1-E_0=1$")
ax.axhline(E_lat, color="gray", ls=":", lw=1,
           label=rf"lattice value ($a={a}$): {E_lat:.3f}")

ax.set_xlabel(r"$n$   (separation $t = na$)")
ax.set_ylabel(r"$\Delta E_n=\frac{1}{a}\ln\frac{G_n}{G_{n+1}}$")
ax.set_title("Energy gap from the correlator")
ax.set_xticks(range(max(len(v) for v in blocks.values())))
ax.legend()
ax.grid(alpha=0.3)

plt.tight_layout()
plt.savefig(out, dpi=150)
plt.show()