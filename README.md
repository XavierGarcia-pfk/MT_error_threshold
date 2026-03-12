# threshold.py — MT Error Propagation Demo

A self-contained educational script that demonstrates how a fractional
error on the MT impedance amplitude propagates into apparent resistivity
(ρ) and phase (φ) uncertainties for a 1-D layered Earth model.

It is aimed at students and researchers who want to build intuition for
the relationship between impedance error floors and the equivalent error
floors in ρ and φ — without having to derive the analytical expressions
from scratch.

---

## History

Alan Jones was the scientist that first taught me the relationship of the
error thresholds between impedances and apparent resistivity and phase.
Later, as an editor of Geophysics (SEG), I had a huge argument with an
author and ended up creating the original routine to back my argument.
Later, I had some students developing inversion codes, who asked about
this, so I worked a bit on this code, pass it to them and decided to make
it public.

Hopefully I'll help more people.

---

## Background

In magnetotellurics, data quality is often described in terms of a
**fractional error threshold** applied to the impedance amplitude |Z|.
This script shows concretely how that threshold maps to errors in the
two quantities that are most commonly plotted and interpreted:

- Apparent resistivity: ρ_a = |Z|² / (ω μ₀)
- Impedance phase: φ = arctan(Im Z / Re Z)

For a fractional impedance error ε, the analytical equivalences are:

| Quantity | Equivalent error floor |
|---|---|
| ρ_a | ≈ 2ε (e.g. 5 % → ~10 %) |
| φ | ≈ arctan(ε) (e.g. 5 % → ~2.86°) |

The script verifies these relationships numerically across a
logarithmically spaced period axis.

---

## Requirements

- Python ≥ 3.8
- NumPy
- Matplotlib

Install dependencies with:

```bash
pip install numpy matplotlib
```

---

## Usage

### Interactive (prompted)

```bash
python threshold.py
```

The script will ask for a fractional impedance error threshold (default: 0.05).

### Command-line

```bash
python threshold.py --threshold 0.05
python threshold.py -t 0.10
```

---

## Output

**Printed table** — period-by-period values of |Z| error, ρ_a, ρ_a error,
ρ_a error percentage, φ, and φ error.

**Summary lines** — mean and standard deviation of the ρ and φ error
floors, alongside the analytical predictions.

**Figure 1** — MT impedance (real and imaginary parts) with error bars.

**Figure 2** — Apparent resistivity and phase with error bars.

---

## Modifying the Earth model

The layered model is defined near the top of `main()` and is easy to
edit:

```python
rho_model = np.array([100.0, 10.0, 1000.0])   # Ohm·m, top to bottom
thick     = np.array([200.0, 500.0])           # m (all layers except halfspace)
```

- `rho_model` has one entry per layer; the last entry is the half-space.
- `thick` has one entry per layer interface (i.e. `len(rho_model) - 1` entries).
- A single-layer (half-space) model uses `thick = np.array([])`.

---

## Functions

| Function | Description |
|---|---|
| `mtcurve(rho_model, thick, periods)` | 1-D MT forward modelling (Keller & Frischknecht propagator) |
| `zconv(itype, z, rho, phase, period)` | Impedance ↔ ρ/φ conversion (no errors) |
| `zeconv(itype, z, ez, rho, erho, phase, ephase, period)` | Impedance ↔ ρ/φ conversion with error propagation |

All functions can be imported independently for use in other scripts.

---

## References

- Keller, G. V. & Frischknecht, F. C. (1966). *Electrical Methods in
  Geophysical Prospecting*. Pergamon Press.
- Original Fortran routines `ZCONV.F` and `ZECONV.F` by Alan Jones.

---

## License

Released under the MIT License. See `LICENSE` for details.
