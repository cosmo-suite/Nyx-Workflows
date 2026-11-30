#!/usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt
import glob
import re


# ------------------------------------------------------------
# Find merger-rate files
# ------------------------------------------------------------

files = glob.glob("merger_rate_z*.dat")


# ------------------------------------------------------------
# Extract redshift from filename
# ------------------------------------------------------------

def get_redshift(filename):
    match = re.search(r"merger_rate_z([0-9.]+)\.dat", filename)

    if match:
        return float(match.group(1))

    return None

files = sorted(
    files,
    key=lambda f: get_redshift(f)
)[:10]


# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

plt.figure(figsize=(8, 6))


for filename in files:

    z = get_redshift(filename)

    if z is None:
        continue

    try:
        data = np.loadtxt(filename)
    except Exception as e:
        print(f"Could not read {filename}: {e}")
        continue

    if data.ndim != 2 or data.shape[1] < 2:
        print(f"Skipping malformed file: {filename}")
        continue

    xi = data[:, 0]
    rate = data[:, 1]


    # Remove invalid values
    mask = (
        np.isfinite(xi) &
        np.isfinite(rate) &
        (xi > 0) &
        (rate > 0)
    )

    xi = xi[mask]
    rate = rate[mask]


    if len(xi) == 0:
        continue


    plt.plot(
        xi,
        rate,
        marker="o",
        markersize=3,
        linewidth=1.5,
        label=f"z = {z:.2f}"
    )


# ------------------------------------------------------------
# Fakhouri-style axes
# ------------------------------------------------------------

plt.xscale("log")
plt.yscale("log")

plt.xlabel(
    r"$\xi = M_{\rm secondary}/M_{\rm main}$",
    fontsize=14
)

plt.ylabel(
    r"$dN_m/(d\xi\,dz)$ [Mergers/Halo/dz/d$\xi$]",
    fontsize=14
)

plt.title(
    "Mean Halo Merger Rate",
    fontsize=15
)

plt.xlim(1e-5, 1.0)

plt.ylim(bottom=1e-3)

plt.grid(
    True,
    which="both",
    linestyle="--",
    alpha=0.3
)

# ------------------------------------------------------------
# Reference power-law: slope = -2
# Passing through (xi, rate) = (0.01, 20)
# ------------------------------------------------------------

xi_ref = np.logspace(-5, 0, 200)

rate_ref = 1000.0 * (xi_ref / 0.02)**(-2.0)

plt.plot(
    xi_ref,
    rate_ref,
    linestyle="--",
    linewidth=2,
    label=r"$\propto \xi^{-2}$"
)

plt.legend(
    fontsize=9,
    ncol=2
)

#plt.tight_layout()

plt.xlim([1e-4, 1.0])

plt.savefig(
    "mean_merger_rate_fakhouri_style.png",
    dpi=300
)

plt.show()

