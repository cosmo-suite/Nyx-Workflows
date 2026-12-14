#!/usr/bin/env python3

import argparse
import glob
import os
import re
import sys

import numpy as np
import matplotlib.pyplot as plt


# =============================================================
# Read Rockstar ASCII halo file
# =============================================================

def read_halo_file(filename):

    halos = []

    with open(filename, "r", encoding="ascii") as f:

        x_idx = None
        y_idx = None
        z_idx = None
        mvir_idx = None

        for line in f:

            # Rockstar column header
            if line.startswith("#id "):

                columns = line[1:].split()

                x_idx = columns.index("x")
                y_idx = columns.index("y")
                z_idx = columns.index("z")
                mvir_idx = columns.index("mvir")

                continue

            # Skip comments and blank lines
            if line.startswith("#") or not line.strip():
                continue

            values = line.split()

            x = float(values[x_idx])
            y = float(values[y_idx])
            z = float(values[z_idx])
            mvir = float(values[mvir_idx])

            halos.append((x, y, z, mvir))

    return halos


# =============================================================
# Check whether file is a Rockstar ASCII halo file
# =============================================================

def is_rockstar_ascii_file(filename):

    try:

        with open(filename, "r", encoding="ascii") as f:

            for line in f:

                if line.startswith("#id "):
                    return True

                if f.tell() > 10000:
                    break

    except (UnicodeDecodeError, OSError):

        return False

    return False


# =============================================================
# Read all Rockstar files for one snapshot
# =============================================================

def read_halo_snapshot(halos_dir, snapshot_id, redshift):

    pattern = os.path.join(
        halos_dir,
        f"halos_{snapshot_id}.*.ascii"
    )

    files = sorted(glob.glob(pattern))

    if not files:
        raise RuntimeError(
            f"No Rockstar ASCII files found for snapshot {snapshot_id}.\n"
            f"Directory: {halos_dir}\n"
            f"Expected files matching: {pattern}"
        )

    print()
    print("=" * 70)
    print(f"Reading halos for snapshot = {snapshot_id}, z = {redshift}")
    print(f"Directory: {halos_dir}")
    print(f"Pattern: {pattern}")
    print("=" * 70)

    all_halos = []

    for filename in files:

        basename = os.path.basename(filename)

        if not is_rockstar_ascii_file(filename):

            print(f"Skipping: {basename}")
            continue

        try:

            halos = read_halo_file(filename)

        except (ValueError, IndexError) as e:

            print(f"Skipping malformed file: {basename}")
            print(f"  Error: {e}")
            continue

        print(
            f"Reading: {basename} "
            f"({len(halos)} halos)"
        )

        all_halos.extend(halos)

    if not all_halos:

        raise RuntimeError(
            f"No Rockstar halos found for snapshot {snapshot_id} "
            f"in {halos_dir}"
        )

    masses = np.array(
        [halo[3] for halo in all_halos],
        dtype=np.float64
    )

    print()
    print(
        f"snapshot = {snapshot_id}, z = {redshift}: "
        f"{len(all_halos)} halos"
    )

    print(
        f"Minimum mass = "
        f"{masses.min():.6e} Msun/h"
    )

    print(
        f"Maximum mass = "
        f"{masses.max():.6e} Msun/h"
    )

    return all_halos, masses


# =============================================================
# Compute halo mass function
# =============================================================

def compute_hmf(masses, volume, bins):

    log_mass = np.log10(masses)

    counts, edges = np.histogram(
        log_mass,
        bins=bins
    )

    dlogM = edges[1] - edges[0]

    centers = 0.5 * (
        edges[:-1] + edges[1:]
    )

    hmf = counts / (
        volume * dlogM
    )

    mask = counts > 0

    return (
        centers[mask],
        hmf[mask],
        counts[mask]
    )


# =============================================================
# Cosmology used for the Sheth-Tormen curve
#
# Must match the simulation (CosmicIC inputs):
# flat LCDM, Omega_m = Omega_b + Omega_cdm.
# =============================================================

HUBBLE_h = 0.675
OMEGA_B = 0.0487
OMEGA_CDM = 0.2613
OMEGA_M = OMEGA_B + OMEGA_CDM
N_S = 0.96
SIGMA_8 = 0.83      # Sigma_8 in the CosmicIC .par file
T_CMB = 2.7255      # K

DELTA_C = 1.686     # spherical-collapse threshold

# Critical density today: (Msun/h) / (Mpc/h)^3
RHO_CRIT = 2.775e11

# np.trapz was renamed np.trapezoid in NumPy 2
_trapz = getattr(np, "trapezoid", None) or np.trapz


# =============================================================
# Linear growth factor, normalised to D(z=0) = 1
#
# Flat LCDM (matter + Lambda):
#   D(a) ~ E(a) * int_0^a da' / (a' E(a'))^3
# =============================================================

def _growth_unnormalised(z):

    a_max = 1.0 / (1.0 + z)

    a = np.linspace(1.0e-6, a_max, 20000)

    E = np.sqrt(OMEGA_M / a**3 + 1.0 - OMEGA_M)

    return E[-1] * _trapz(1.0 / (a * E) ** 3, a)


def growth_factor(z):

    return _growth_unnormalised(z) / _growth_unnormalised(0.0)


# =============================================================
# Eisenstein & Hu (1998) no-wiggle transfer function
#
# k in h/Mpc
# =============================================================

def transfer_function_EH(k):

    om = OMEGA_M * HUBBLE_h**2
    ob = OMEGA_B * HUBBLE_h**2
    fb = OMEGA_B / OMEGA_M

    theta = T_CMB / 2.7

    # Sound horizon [Mpc]
    s = (
        44.5 * np.log(9.83 / om)
        / np.sqrt(1.0 + 10.0 * ob**0.75)
    )

    alpha = (
        1.0
        - 0.328 * np.log(431.0 * om) * fb
        + 0.38 * np.log(22.3 * om) * fb**2
    )

    k_mpc = k * HUBBLE_h    # 1/Mpc

    gamma_eff = OMEGA_M * HUBBLE_h * (
        alpha
        + (1.0 - alpha) / (1.0 + (0.43 * k_mpc * s) ** 4)
    )

    q = k * theta**2 / gamma_eff

    L0 = np.log(2.0 * np.e + 1.8 * q)
    C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)

    return L0 / (L0 + C0 * q**2)


# =============================================================
# Top-hat window W(x) and dW/dx, x = k R
# =============================================================

def _tophat(x):

    small = x < 1.0e-2
    xs = np.where(small, 1.0, x)

    W = np.where(
        small,
        1.0 - x**2 / 10.0,
        3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3
    )

    dW = np.where(
        small,
        -x / 5.0,
        3.0 * (
            (xs**2 - 3.0) * np.sin(xs)
            + 3.0 * xs * np.cos(xs)
        ) / xs**4
    )

    return W, dW


# =============================================================
# sigma(M) and dln(sigma)/dln(M) from the linear P(k)
#
# sigma^2(R) = int dlnk  k^3 P(k) / (2 pi^2)  W^2(kR)
# R = (3 M / (4 pi rho_m))^(1/3)
#
# mass in Msun/h. Normalised so that sigma(8 Mpc/h, z=0)
# equals SIGMA_8, then scaled by the growth factor.
# =============================================================

def sigma_M(mass, z):

    mass = np.atleast_1d(np.asarray(mass, dtype=np.float64))

    rho_m = OMEGA_M * RHO_CRIT

    lnk = np.linspace(np.log(1.0e-5), np.log(1.0e4), 20000)
    k = np.exp(lnk)

    # Dimensionless power (unnormalised)
    delta2 = k ** (3.0 + N_S) * transfer_function_EH(k) ** 2

    W8, _ = _tophat(k * 8.0)
    norm = SIGMA_8**2 / _trapz(delta2 * W8**2, lnk)

    delta2 = delta2 * norm

    sigma = np.empty_like(mass)
    dlns_dlnm = np.empty_like(mass)

    R = (3.0 * mass / (4.0 * np.pi * rho_m)) ** (1.0 / 3.0)

    for i, r in enumerate(R):

        x = k * r
        W, dW = _tophat(x)

        sig2 = _trapz(delta2 * W**2, lnk)

        # dsigma^2/dlnR = int dlnk Delta^2 2 W W' x
        dsig2_dlnR = _trapz(delta2 * 2.0 * W * dW * x, lnk)

        sigma[i] = np.sqrt(sig2)

        # dlnsigma/dlnM = (1/3) dlnsigma/dlnR
        dlns_dlnm[i] = dsig2_dlnR / (6.0 * sig2)

    return sigma * growth_factor(z), dlns_dlnm


# =============================================================
# Sheth-Tormen halo mass function
#
# f(nu) = A sqrt(2a/pi) nu exp(-a nu^2 / 2) [1 + (a nu^2)^-p]
# nu = delta_c / sigma(M, z)
#
# dn/dlnM = f(nu) (rho_m / M) |dln(sigma)/dln(M)|
#
# Returns dn/dlog10(M) in (Mpc/h)^-3, mass in Msun/h.
# =============================================================

def sheth_tormen_hmf(mass, z):

    A = 0.3222
    a = 0.707
    p = 0.3

    sig, dlns_dlnm = sigma_M(mass, z)

    nu = DELTA_C / sig

    f_nu = (
        A
        * np.sqrt(2.0 * a / np.pi)
        * nu
        * np.exp(-0.5 * a * nu**2)
        * (
            1.0
            + (a * nu**2) ** (-p)
        )
    )

    # rho_m:
    #
    # (Msun/h) / (Mpc/h)^3
    #
    # (comoving, so independent of redshift)

    rho_m = OMEGA_M * RHO_CRIT

    dn_dlnM = (
        rho_m / mass
        * f_nu
        * np.abs(dlns_dlnm)
    )

    # Convert dn/dlnM to dn/dlog10(M)

    dn_dlogM = (
        dn_dlnM
        * np.log(10.0)
    )

    return dn_dlogM


# =============================================================
# Find numbered input sets
#
# We allow:
#
#   --halos-dir-1
#   --halos-dir-2
#   ...
#
#   --snapshot-id-1
#   --snapshot-id-2
#   ...
#
#   --redshift-1
#   --redshift-2
#   ...
#
#   --legend-1
#   --legend-2
#   ...
#
# The arguments are dynamically registered based on what
# appears on the command line, so there is no arbitrary
# snapshot limit.
# =============================================================

def add_numbered_arguments(parser, argv):

    patterns = {
        "halos-dir": r"^--halos-dir-(\d+)(?:=.*)?$",
        "snapshot-id": r"^--snapshot-id-(\d+)(?:=.*)?$",
        "redshift": r"^--redshift-(\d+)(?:=.*)?$",
        "legend": r"^--legend-(\d+)(?:=.*)?$",
    }

    numbers = {
        "halos-dir": set(),
        "snapshot-id": set(),
        "redshift": set(),
        "legend": set(),
    }

    for arg in argv:

        for prefix, pattern in patterns.items():

            match = re.match(pattern, arg)

            if match:
                numbers[prefix].add(
                    int(match.group(1))
                )

    # Register every numbered argument that appeared.
    for number in sorted(
        set().union(*numbers.values())
    ):

        parser.add_argument(
            f"--halos-dir-{number}",
            dest=f"halos_dir_{number}",
            default=None,
            help=f"Rockstar halo directory #{number}"
        )

        parser.add_argument(
            f"--snapshot-id-{number}",
            dest=f"snapshot_id_{number}",
            default=None,
            help=f"Snapshot ID #{number}"
        )

        parser.add_argument(
            f"--redshift-{number}",
            dest=f"redshift_{number}",
            type=float,
            default=None,
            help=f"Redshift #{number}"
        )

        parser.add_argument(
            f"--legend-{number}",
            dest=f"legend_{number}",
            default=None,
            help=f"Legend for HMF #{number}"
        )


# =============================================================
# Get numbered halo-dir / snapshot-id / redshift / legend sets
# =============================================================

def get_snapshots(args):

    halos_dirs = {}
    snapshot_ids = {}
    redshifts = {}
    legends = {}

    # ---------------------------------------------------------
    # Collect all numbered arguments
    # ---------------------------------------------------------

    for key, value in vars(args).items():

        if value is None:
            continue

        match = re.match(
            r"halos_dir_(\d+)$",
            key
        )

        if match:
            halos_dirs[int(match.group(1))] = value
            continue

        match = re.match(
            r"snapshot_id_(\d+)$",
            key
        )

        if match:
            snapshot_ids[int(match.group(1))] = value
            continue

        match = re.match(
            r"redshift_(\d+)$",
            key
        )

        if match:
            redshifts[int(match.group(1))] = value
            continue

        match = re.match(
            r"legend_(\d+)$",
            key
        )

        if match:
            legends[int(match.group(1))] = value
            continue

    # ---------------------------------------------------------
    # Make sure at least one set was supplied
    # ---------------------------------------------------------

    if (
        not halos_dirs
        and not snapshot_ids
        and not redshifts
        and not legends
    ):

        raise RuntimeError(
            "No --halos-dir-N / --snapshot-id-N / "
            "--redshift-N / --legend-N inputs were supplied."
        )

    # ---------------------------------------------------------
    # Check that all four have the same number of values
    # ---------------------------------------------------------

    n_dirs = len(halos_dirs)
    n_snapshots = len(snapshot_ids)
    n_redshifts = len(redshifts)
    n_legends = len(legends)

    if not (
        n_dirs
        == n_snapshots
        == n_redshifts
        == n_legends
    ):

        raise RuntimeError(
            "\nMismatch between input counts:\n"
            f"  Number of halo directories = {n_dirs}\n"
            f"  Number of snapshot IDs     = {n_snapshots}\n"
            f"  Number of redshifts        = {n_redshifts}\n"
            f"  Number of legends         = {n_legends}\n"
            "\n"
            "Every halo directory must have a corresponding "
            "snapshot ID, redshift, and legend."
        )

    # ---------------------------------------------------------
    # Check that the indices match
    # ---------------------------------------------------------

    dir_numbers = set(halos_dirs.keys())
    snapshot_numbers = set(snapshot_ids.keys())
    redshift_numbers = set(redshifts.keys())
    legend_numbers = set(legends.keys())

    all_numbers = (
        dir_numbers
        | snapshot_numbers
        | redshift_numbers
        | legend_numbers
    )

    for number in sorted(all_numbers):

        missing = []

        if number not in dir_numbers:
            missing.append(
                f"--halos-dir-{number}"
            )

        if number not in snapshot_numbers:
            missing.append(
                f"--snapshot-id-{number}"
            )

        if number not in redshift_numbers:
            missing.append(
                f"--redshift-{number}"
            )

        if number not in legend_numbers:
            missing.append(
                f"--legend-{number}"
            )

        if missing:

            raise RuntimeError(
                f"\nIncomplete input set #{number}.\n"
                f"Missing: {', '.join(missing)}"
            )

    # ---------------------------------------------------------
    # Require numbering to start at 1 and be contiguous
    # ---------------------------------------------------------

    numbers = sorted(all_numbers)

    expected_numbers = list(
        range(1, len(numbers) + 1)
    )

    if numbers != expected_numbers:

        raise RuntimeError(
            "\nInput numbering must be contiguous "
            "starting from 1.\n"
            f"Specified: {numbers}\n"
            f"Expected:  {expected_numbers}"
        )

    # ---------------------------------------------------------
    # Construct snapshot list
    # ---------------------------------------------------------

    snapshots = []

    for number in numbers:

        snapshots.append(
            (
                number,
                halos_dirs[number],
                snapshot_ids[number],
                float(redshifts[number]),
                legends[number]
            )
        )

    return snapshots


# =============================================================
# Format redshift for filenames
# =============================================================

def redshift_string(redshift):

    if redshift.is_integer():
        return str(int(redshift))

    return str(redshift)


# =============================================================
# Plot all HMFs on one figure
# =============================================================

def plot_hmf(
    hmf_data,
    bins,
    redshift_for_sheth_tormen,
    output_filename
):

    # Ratio panel (each catalogue / first catalogue) is drawn
    # only when there are at least two catalogues
    with_ratio = len(hmf_data) > 1

    if with_ratio:
        fig, (ax, ax_ratio) = plt.subplots(
            2, 1,
            sharex=True,
            figsize=(9, 9.5),
            gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05}
        )
    else:
        fig, ax = plt.subplots(figsize=(9, 7))

    plt.sca(ax)

    # ---------------------------------------------------------
    # Evaluate Sheth-Tormen over common mass range
    # at the requested redshift
    # ---------------------------------------------------------

    m_eval = np.logspace(
        bins[0],
        bins[-1],
        400
    )

    st = sheth_tormen_hmf(
        m_eval,
        redshift_for_sheth_tormen
    )

    # ---------------------------------------------------------
    # Plot each Rockstar HMF
    # ---------------------------------------------------------

    for (
        number,
        snapshot_id,
        redshift,
        legend,
        logM,
        hmf,
        counts
    ) in hmf_data:

        plt.loglog(
            10.0 ** logM,
            hmf,
            marker="o",
            markersize=4,
            linewidth=1.5,
            label=legend
        )

    # ---------------------------------------------------------
    # Plot Sheth-Tormen only once
    # ---------------------------------------------------------

    plt.loglog(
        m_eval,
        st,
        linestyle="--",
        linewidth=2,
        label=f"Sheth-Tormen, z = {redshift_for_sheth_tormen:g}"
    )

    # ---------------------------------------------------------
    # Formatting
    # ---------------------------------------------------------

    if not with_ratio:
        plt.xlabel(
            r"Halo mass [$M_\odot/h$]",
            fontsize=20
        )

    plt.ylabel(
        r"$dn/d\log_{10}M$ "
        r"[$(h^{-1}{\rm Mpc})^{-3}$]",
        fontsize=20
    )

    plt.xlim(
        10.0 ** bins[0],
        10.0 ** bins[-1]
    )

    plt.ylim(
        1e-4,
        None
    )

    plt.grid(
        True,
        which="both",
        linestyle="--",
        alpha=0.5
    )

    plt.legend(fontsize=20)

    # ---------------------------------------------------------
    # Ratio panel: each catalogue divided by the first one,
    # with Poisson errors from the halo counts in each bin
    # ---------------------------------------------------------

    if with_ratio:

        ref_legend = hmf_data[0][3]
        ref_logM = hmf_data[0][4]
        ref_hmf = hmf_data[0][5]
        ref_counts = hmf_data[0][6]

        for i, (
            number,
            snapshot_id,
            redshift,
            legend,
            logM,
            hmf,
            counts
        ) in enumerate(hmf_data[1:], start=1):

            # Mass bins populated in both catalogues
            common, i_ref, i_cur = np.intersect1d(
                np.round(ref_logM, 6),
                np.round(logM, 6),
                return_indices=True
            )

            ratio = hmf[i_cur] / ref_hmf[i_ref]

            ratio_err = ratio * np.sqrt(
                1.0 / counts[i_cur] + 1.0 / ref_counts[i_ref]
            )

            ax_ratio.errorbar(
                10.0 ** common,
                ratio,
                yerr=ratio_err,
                marker="o",
                markersize=4,
                linewidth=1.5,
                capsize=2,
                color=f"C{i}",
                label=f"{legend} / {ref_legend}"
            )

        ax_ratio.axhline(
            1.0,
            color="k",
            linestyle=":",
            linewidth=1
        )

        ax_ratio.set_xscale("log")

        ax_ratio.set_ylim(0.4, 1.6)

        ax_ratio.set_xlabel(
            r"Halo mass [$M_\odot/h$]",
            fontsize=20
        )

        ax_ratio.set_ylabel(
            "Ratio",
            fontsize=20
        )

        ax_ratio.grid(
            True,
            which="both",
            linestyle="--",
            alpha=0.5
        )

        ax_ratio.legend(fontsize=11)

    plt.tight_layout()

    # ---------------------------------------------------------
    # One output image
    # ---------------------------------------------------------

    plt.savefig(
        output_filename,
        dpi=200
    )

    plt.close()

    print()
    print("=" * 70)
    print(f"Saved HMF plot: {output_filename}")
    print("=" * 70)


# =============================================================
# Main
# =============================================================

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Read Rockstar halo catalogs for an arbitrary "
            "number of snapshots and plot all halo mass "
            "functions on a single figure."
        )
    )

    # ---------------------------------------------------------
    # General arguments
    # ---------------------------------------------------------

    parser.add_argument(
        "--box-size",
        type=float,
        required=True,
        help="Box size in Mpc/h"
    )

    parser.add_argument(
        "--redshift-for-sheth-tormen",
        type=float,
        required=True,
        help="Redshift at which to evaluate the Sheth-Tormen HMF"
    )

    parser.add_argument(
        "--output-filename",
        type=str,
        default="halo_mass_functions.png",
        help="Output plot filename (default: halo_mass_functions.png)"
    )

    # ---------------------------------------------------------
    # Dynamically add numbered arguments based on argv
    # ---------------------------------------------------------

    add_numbered_arguments(
        parser,
        sys.argv[1:]
    )

    args = parser.parse_args()

    # ---------------------------------------------------------
    # Get snapshots
    # ---------------------------------------------------------

    snapshots = get_snapshots(args)

    print()
    print(
        f"Found {len(snapshots)} snapshot(s)."
    )

    # ---------------------------------------------------------
    # Volume
    # ---------------------------------------------------------

    volume = args.box_size ** 3

    # ---------------------------------------------------------
    # Same mass bins for every redshift
    # ---------------------------------------------------------

    bins = np.linspace(
        7.0,
        13.5,
        35
    )

    # ---------------------------------------------------------
    # Read all snapshots
    # ---------------------------------------------------------

    hmf_data = []

    for (
        number,
        halos_dir,
        snapshot_id,
        redshift,
        legend
    ) in snapshots:

        halos, masses = read_halo_snapshot(
            halos_dir,
            snapshot_id,
            redshift
        )

        # -----------------------------------------------------
        # Compute HMF
        # -----------------------------------------------------

        logM, hmf, counts = compute_hmf(
            masses,
            volume,
            bins
        )

        hmf_data.append(
            (
                number,
                snapshot_id,
                redshift,
                legend,
                logM,
                hmf,
                counts
            )
        )

    # ---------------------------------------------------------
    # Plot everything in one figure
    # ---------------------------------------------------------

    plot_hmf(
        hmf_data,
        bins,
        args.redshift_for_sheth_tormen,
        args.output_filename
    )


if __name__ == "__main__":
    main()

