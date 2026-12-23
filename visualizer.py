import sys
import numpy as np
import matplotlib.pyplot as plt

# Usage: python plot_propagator.py [data_file] [output_image]
fname = sys.argv[1] if len(sys.argv) > 1 else "resultats.txt"
out = sys.argv[2] if len(sys.argv) > 2 else "propagator.png"

# Columns: x_end, path_integral, exact_solution [, sigma (optional)]
data = np.loadtxt(fname, ndmin=2)
x, num, exact = data[:, 0], data[:, 1], data[:, 2]
sigma = data[:, 3] if data.shape[1] > 3 else None

fig, (ax1, ax2) = plt.subplots(
    2, 1, figsize=(7, 7), sharex=True,
    gridspec_kw={"height_ratios": [3, 1]}
)

# Top panel: propagator <x|e^{-HT}|x> as a function of x
xx = np.linspace(x.min(), x.max(), 400)
ax1.plot(xx, np.exp(-xx**2) * np.exp(-2) / np.sqrt(np.pi), "-", color="C1",
         label=r"Exact: $|\langle x|E_0\rangle|^2 e^{-E_0 T}$")
if sigma is not None:
    ax1.errorbar(x, num, yerr=sigma, fmt="o", color="C0", capsize=3,
                 label="Path integral (VEGAS)")
else:
    ax1.plot(x, num, "o", color="C0", label="Path integral (VEGAS)")
ax1.set_ylabel(r"$\langle x|e^{-\hat H T}|x\rangle$")
ax1.set_title("Harmonic oscillator propagator, $N=8$, $a=1/2$")
ax1.legend()
ax1.grid(alpha=0.3)

# Bottom panel: ratio numerical / exact (should be constant if only the normalisation is off)
ratio = num / exact
if sigma is not None:
    ax2.errorbar(x, ratio, yerr=sigma / exact, fmt="o", color="C0", capsize=3)
else:
    ax2.plot(x, ratio, "o", color="C0")
ax2.axhline(1, color="C1", ls="--")
ax2.set_xlabel(r"$x$")
ax2.set_ylabel("numerical / exact")
ax2.grid(alpha=0.3)

plt.tight_layout()
plt.savefig(out, dpi=150)
plt.show()