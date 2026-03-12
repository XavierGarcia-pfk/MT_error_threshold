#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
threshold.py — MT error propagation demo
=========================================
Illustrates how a fractional impedance error threshold propagates into
apparent resistivity and phase errors for a 1D layered Earth model.

The script computes a synthetic MT impedance curve for a user-defined
layered model, applies a constant fractional error to the impedance
amplitude, and then converts those errors into apparent resistivity (rho)
and phase uncertainties. It prints the analytical equivalences and
produces two figures:
  Figure 1 — Impedance real and imaginary parts with error bars
  Figure 2 — Apparent resistivity and phase with error bars

Usage
-----
    python threshold.py [--threshold T]

    -t / --threshold  Fractional impedance error (default: 0.05, i.e. 5 %)
                      If omitted the script will prompt interactively.

Reference
---------
    Keller & Frischknecht (1966) — Electrical Methods in Geophysical Prospecting.
    Original Fortran routines ZCONV.F and ZECONV.F by Alan Jones.
"""

import argparse

import matplotlib.pyplot as plt
import numpy as np

# ---------------------------------------------------------------------------
# Physical constant
# ---------------------------------------------------------------------------
MU0 = 4e-7 * np.pi   # Magnetic permeability of free space (H/m)


# ---------------------------------------------------------------------------
# Conversion routines
# ---------------------------------------------------------------------------

def zconv(itype, z, rho, phase, period):
    """Convert between impedance and apparent resistivity / phase.

    Parameters
    ----------
    itype : int
        1 → impedance *z* to (rho, phase).
        2 → (rho, phase) to impedance components (zr, zi).
    z : complex
        MT impedance (SI units, V/m/nT → Ohm, if mu given in H/m).
    rho : float
        Apparent resistivity (Ohm·m).  Used only when itype == 2.
    phase : float
        Impedance phase (degrees).  Used only when itype == 2.
    period : float
        Period (s).

    Returns
    -------
    itype == 1 : (rho, phase)  — float, float
    itype == 2 : (zr, zi)      — float, float

    Notes
    -----
    Converted to Python from Alan Jones' Fortran routine ZCONV.F.
    All quantities must be in SI units.
    """
    omega = 2.0 * np.pi / period
    if itype == 1:
        rho   = np.abs(z) ** 2 / (omega * MU0)
        phase = np.rad2deg(np.arctan2(z.imag, z.real))
        return rho, phase
    elif itype == 2:
        zm = np.sqrt(omega * MU0 * rho)
        zr = zm * np.cos(np.deg2rad(phase))
        zi = zm * np.sin(np.deg2rad(phase))
        return zr, zi
    else:
        raise ValueError(f"zconv: itype must be 1 or 2, got {itype}")


def zeconv(itype, z, ez, rho, erho, phase, ephase, period):
    """Convert impedance errors to rho/phase errors, or vice-versa.

    Parameters
    ----------
    itype : int
        1 → impedance error *ez* to (erho, ephase).
        2 → (erho, ephase) to impedance error *ez*.
    z : complex
        MT impedance.  Used only when itype == 1.
    ez : float
        Impedance amplitude error.  Used only when itype == 1.
    rho : float
        Apparent resistivity (Ohm·m).
    erho : float
        Apparent resistivity error.  Used only when itype == 2.
    phase : float
        Impedance phase (degrees).
    ephase : float
        Phase error (degrees).  Used only when itype == 2.
    period : float
        Period (s).

    Returns
    -------
    itype == 1 : (rho, erho, phase, ephase)
    itype == 2 : (zr, ez, zi, ez)

    Notes
    -----
    Converted to Python from Alan Jones' Fortran routine ZECONV.F.
    """
    if itype == 1:
        rho, phase = zconv(1, z, 0.0, 0.0, period)
        erho   = period * np.abs(z) * ez / (np.pi * MU0)
        ephase = np.rad2deg(np.arctan(ez / np.abs(z)))
        return rho, erho, phase, ephase
    elif itype == 2:
        zr,  zi  = zconv(2, 0j, rho,        phase,         period)
        zr1, zi1 = zconv(2, 0j, rho + erho, phase + ephase, period)
        zr2, zi2 = zconv(2, 0j, rho - erho, phase - ephase, period)
        ez = abs(complex(zr1, zi1) - complex(zr2, zi2)) / 2.0
        return zr, ez, zi, ez
    else:
        raise ValueError(f"zeconv: itype must be 1 or 2, got {itype}")


# ---------------------------------------------------------------------------
# 1-D forward modelling
# ---------------------------------------------------------------------------

def mtcurve(rho_model, thick, periods):
    """Compute the 1-D MT impedance for a layered Earth.

    Uses the recursive propagator matrix formulation described in
    Keller & Frischknecht (1966).

    Parameters
    ----------
    rho_model : array_like, shape (nlay,)
        Layer resistivities from top to bottom, in Ohm·m.
        The last entry is the half-space resistivity.
    thick : array_like, shape (nlay - 1,)
        Layer thicknesses from top to bottom, in metres.
        The half-space has no thickness entry.
    periods : array_like, shape (nper,)
        Periods at which to evaluate the impedance, in seconds.

    Returns
    -------
    z : ndarray, complex, shape (nper,)
        MT impedance ZXY (= −ZYX) at each period, in Ohm.

    Notes
    -----
    For a single-layer (half-space) model, ``thick`` should be an empty
    array and ``rho_model`` a one-element array.
    """
    rho_model = np.asarray(rho_model)
    thick     = np.asarray(thick)
    periods   = np.asarray(periods)

    nper = len(periods)
    nlay = len(rho_model)
    z    = np.zeros(nper, dtype=complex)

    for i in range(nper):
        f  = 1.0 / periods[i]
        gl = np.sqrt((f * np.pi * MU0) / rho_model[nlay - 1])
        total = 1.0 + 0j

        # For a half-space (nlay == 1) the layer loop below does not execute;
        # g must still be defined for the final impedance formula.
        g = np.sqrt((f * np.pi * MU0) / rho_model[0])

        # Propagate from the bottom layer upward
        for lay in range(nlay - 2, -1, -1):
            g      = np.sqrt((f * np.pi * MU0) / rho_model[lay])
            arg    = total * g / gl
            arg    = complex(g, g) * thick[lay] + np.log((arg + 1.0) / (arg - 1.0)) / 2.0

            # Guard against overflow before evaluating coth
            if np.abs(arg) > 1e2:
                total = 1.0 + 0j          # coth(very large) → 1
            else:
                cplus  = np.exp(arg)
                cminus = np.exp(-arg)
                total  = (cplus + cminus) / (cplus - cminus)
            gl = g

        z[i] = (1j * f * 2.0 * np.pi * MU0 * total) / complex(g, g)

    return z


# ---------------------------------------------------------------------------
# Helper
# ---------------------------------------------------------------------------

def _get_threshold(args_threshold):
    """Return the error threshold, either from CLI argument or interactively."""
    if args_threshold is not None:
        return args_threshold
    default = 0.05
    raw = input(f"> Enter the fractional impedance error threshold [{default}]: ").strip()
    return float(raw) if raw else default


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="MT error propagation: impedance threshold → rho and phase errors."
    )
    parser.add_argument(
        "-t", "--threshold",
        type=float,
        default=None,
        metavar="T",
        help="Fractional impedance error threshold (e.g. 0.05 for 5 %%). "
             "Prompted interactively if omitted.",
    )
    args = parser.parse_args()

    # ------------------------------------------------------------------
    # Model definition — edit here to experiment with different models
    # ------------------------------------------------------------------
    rho_model = np.array([100.0, 10.0, 1000.0])   # Ohm·m, top to bottom
    thick     = np.array([200.0, 500.0])           # m (all layers except halfspace)
    # ------------------------------------------------------------------

    # Period axis: 1 s … 10 000 s, 5 values per decade
    ns, nf, nfd = 0, 4, 5
    periods = np.logspace(ns, nf, (nf - ns) * nfd + 1)
    nper    = len(periods)

    # Synthetic impedance
    imped = mtcurve(rho_model, thick, periods)

    # Fractional error on impedance amplitude
    thresh = _get_threshold(args.threshold)
    zerr   = thresh * np.abs(imped)        # |Z| * fractional threshold

    # ------------------------------------------------------------------
    # Figure 1 — Impedance
    # ------------------------------------------------------------------
    fig1, ax1 = plt.subplots(figsize=(8, 4))
    ax1.errorbar(periods, imped.real, yerr=zerr,
                 color='tab:red',  marker='s', markersize=4,
                 fillstyle='none', linestyle='none', label='Real part')
    ax1.errorbar(periods, imped.imag, yerr=zerr,
                 color='tab:blue', marker='o', markersize=4,
                 fillstyle='none', linestyle='none', label='Imag part')
    ax1.set_xscale('log')
    ax1.set_xlabel('Period (s)')
    ax1.set_ylabel('Impedance (Ohm)')
    ax1.set_title('MT Impedance')
    ax1.legend()
    fig1.tight_layout()

    # ------------------------------------------------------------------
    # Convert to apparent resistivity and phase
    # ------------------------------------------------------------------
    app_rho  = np.zeros(nper)
    erho     = np.zeros(nper)
    rhopct   = np.zeros(nper)
    pha      = np.zeros(nper)
    epha     = np.zeros(nper)

    print(f"\n{'Period':>12}  {'Z_err':>12}  {'Rho':>12}  {'E_rho':>12}  "
          f"{'rho_%':>12}  {'pha':>12}  {'epha':>12}")
    print("-" * 92)

    for i in range(nper):
        app_rho[i], erho[i], pha[i], epha[i] = zeconv(
            1, imped[i], zerr[i], 0.0, 0.0, 0.0, 0.0, periods[i]
        )
        rhopct[i] = erho[i] / app_rho[i] * 100.0
        print(f"{periods[i]:12.6e}  {zerr[i]:12.6e}  {app_rho[i]:12.6e}  {erho[i]:12.6e}  "
              f"{rhopct[i]:12.6e}  {pha[i]:12.6e}  {epha[i]:12.6e}")

    # Summary
    eqrfl = np.mean(rhopct);  rstd = np.std(rhopct)
    eqpfl = np.mean(epha);    pstd = np.std(epha)
    print(f"\nImpedance threshold       : {thresh:.4f}  ({thresh*100:.2f} %)")
    print(f"Equiv. rho error floor    : {eqrfl:.4f} % (±{rstd:.4f}) "
          f"— analytical: {thresh * 200:.4f} %")
    print(f"Equiv. phase error floor  : {eqpfl:.4f}° (±{pstd:.4f}) "
          f"— analytical: {np.rad2deg(np.arctan(thresh)):.4f}°")

    # ------------------------------------------------------------------
    # Figure 2 — Apparent resistivity and phase
    # ------------------------------------------------------------------
    fig2, (ax_rho, ax_pha) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)

    ax_rho.errorbar(periods, app_rho, yerr=erho,
                    color='tab:red', marker='s', markersize=4,
                    fillstyle='none', linestyle='none')
    ax_rho.set_xscale('log')
    ax_rho.set_yscale('log')
    ax_rho.set_ylabel(r'$\rho_a$ [$\Omega{\cdot}m$]')
    ax_rho.set_title('Apparent Resistivity and Phase')

    ax_pha.errorbar(periods, pha, yerr=epha,
                    color='tab:red', marker='s', markersize=4,
                    fillstyle='none', linestyle='none')
    ax_pha.set_xscale('log')
    ax_pha.set_xlabel('Period (s)')
    ax_pha.set_ylabel(r'$\phi$ [degrees]')

    fig2.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
