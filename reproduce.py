"""Compare measured LiPF₆ spectra with a porous-particle transmission line."""

import argparse
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import sqlite3
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parent
DATABASE = ROOT / "data" / "eis.db"
DATABASE_SHA256 = "a91bab24398ff759cfdc12d52e5b671fffa4669613158488f0bfacfd491fc7bf"
CONCENTRATIONS = (0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0)
REFERENCE = ROOT / "reference" / "fig4-octave.csv"


@dataclass(frozen=True)
class Spectrum:
    trace_id: int
    concentration: float
    omega: np.ndarray
    measured: np.ndarray


def load_measurements(database, voltage, band):
    with sqlite3.connect(database.resolve().as_uri() + "?mode=ro&immutable=1", uri=True) as db:
        rows = db.execute("""
            SELECT m.id, m.electrolyte_conc, m.active_mass_mg,
                   r.freq_hz, r.re_z_ohm, r.neg_im_z_ohm
            FROM measurement_summary AS m
            JOIN eis_rawdata AS r ON r.cell_row_id = m.id
            WHERE m.salt_type = 'LiPF6' AND m.voltage = ?
              AND r.freq_hz BETWEEN ? AND ?
            ORDER BY m.id, r.freq_hz, r.id
        """, (voltage, *band)).fetchall()
    grouped = {}
    for trace_id, concentration, mass_mg, frequency, real_z, negative_imaginary_z in rows:
        grouped.setdefault((trace_id, concentration, mass_mg), []).append(
            (frequency, real_z, negative_imaginary_z)
        )
    spectra = []
    for (trace_id, concentration, mass_mg), values in grouped.items():
        data = np.array(values, dtype=float)
        if np.unique(data[:, 0]).size < 4:
            raise ValueError(f"Spectrum {trace_id} has fewer than four frequencies in this band.")
        spectra.append(Spectrum(trace_id, concentration, 2 * np.pi * data[:, 0],
                                (mass_mg / 1000) * data[:, 1:]))
    concentrations = {s.concentration for s in spectra}
    if 1.0 not in concentrations or len(concentrations) < 2:
        raise ValueError("Select a voltage and band with a 1.0 M reference and another concentration.")
    return spectra


def evaluate(julia, grid, shells, scratch):
    path = scratch / "frequencies.tsv"
    np.savetxt(path, grid, delimiter="\t")
    run = subprocess.run(
        [julia, "--startup-file=no", str(ROOT / "src" / "evaluate.jl"), str(path), str(shells)],
        text=True, capture_output=True, check=True,
    )
    return np.loadtxt(run.stdout.splitlines(), delimiter="\t", ndmin=2)


def line_fit(omega, two_channels):
    x = 1 / np.sqrt(omega)
    x -= x.mean()
    y = two_channels - two_channels.mean(axis=0)
    slope = (x @ y) / (x @ x)
    residual = y - x[:, None] * slope
    return slope, np.sqrt(np.mean(residual**2, axis=0))


def analyze(julia, database, voltage, band, output, scratch):
    grid = np.array([(c, w) for c in CONCENTRATIONS for w in np.geomspace(0.0005, 20_000, 100)])
    spectra = load_measurements(database, voltage, band)
    observed_grids = [np.column_stack([np.full(len(s.omega), s.concentration), s.omega])
                      for s in spectra]
    z = evaluate(julia, np.vstack([grid, *observed_grids]), 10_000, scratch)
    reference = np.loadtxt(REFERENCE, delimiter=",", skiprows=1)
    if not np.allclose(reference[:, :2], grid, rtol=1e-12, atol=0):
        raise ValueError("The comparison frequency grid differs from the Octave capture.")
    differences = z[:len(grid)] - reference[:, 2:]
    comparison_error = float(np.max(np.hypot(differences[:, 0], differences[:, 1])))
    if comparison_error > 1e-8:
        raise ValueError(f"The Julia and Octave curves differ by {comparison_error:.3g} Ω cm².")

    fits = []
    start = len(grid)
    for spectrum in spectra:
        stop = start + len(spectrum.omega)
        measured, measured_rms = line_fit(spectrum.omega, spectrum.measured)
        model, model_rms = line_fit(spectrum.omega, z[start:stop])
        fits.append((spectrum, measured, model, measured_rms, model_rms))
        start = stop
    groups = {}
    for concentration in sorted({s.concentration for s in spectra}):
        group = [fit for fit in fits if fit[0].concentration == concentration]
        groups[concentration] = (
            np.mean([fit[1] for fit in group], axis=0),
            np.mean([fit[2] for fit in group], axis=0),
        )
    measured_base, model_base = [channel[0] for channel in groups[1.0]]
    if min(measured_base, model_base) <= 0:
        raise ValueError("The 1.0 M real slope must be positive for normalization.")

    contrasts = []
    for concentration, (measured, model) in groups.items():
        measured, model = measured / measured_base, model / model_base
        contrasts.append({
            "concentration_mol_l": concentration, "measured": measured.tolist(),
            "model": model.tolist(), "model_minus_measured": (model - measured).tolist(),
            "spectra": sum(s.concentration == concentration for s in spectra),
        })
    output.mkdir(parents=True, exist_ok=True)
    np.savetxt(output / "model-curves.csv", np.column_stack([grid, z[:len(grid)]]), delimiter=",",
               header="concentration_mol_l,omega_rad_s,re_ohm_cm2,negative_im_ohm_cm2", comments="")
    with (output / "spectrum-fits.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["trace_id", "concentration_mol_l", "points",
                         "measured_re_slope", "measured_negative_im_slope",
                         "model_re_slope", "model_negative_im_slope",
                         "measured_re_fit_rms", "measured_negative_im_fit_rms",
                         "model_re_fit_rms", "model_negative_im_fit_rms"])
        for spectrum, measured, model, measured_rms, model_rms in fits:
            writer.writerow([spectrum.trace_id, spectrum.concentration, len(spectrum.omega),
                             *measured, *model, *measured_rms, *model_rms])
    report = {
        "voltage_v": voltage, "frequency_band_hz": band, "trace_count": len(spectra),
        "octave_comparison": {"points": len(grid), "max_complex_error_ohm_cm2": comparison_error},
        "normalized_slopes": contrasts,
    }
    (output / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n",
                                        encoding="utf-8")
    plot(output / "impedance.png", grid, z[:len(grid)], contrasts, voltage, band)
    return report


def plot(path, grid, z, contrasts, voltage, band):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, (nyquist, comparison) = plt.subplots(1, 2, figsize=(9.4, 4.4))
    colors = plt.get_cmap("viridis")
    for index, concentration in enumerate(CONCENTRATIONS):
        keep = grid[:, 0] == concentration
        nyquist.plot(z[keep, 0], z[keep, 1], color=colors(index / 7),
                     linewidth=1.5, label=f"{concentration:g} M")
    nyquist.set(title="Published radial model", xlabel="Re(Z) (Ω cm²)",
                ylabel="−Im(Z) (Ω cm²)", xlim=(0, 500), ylim=(0, 500), aspect="equal")
    nyquist.legend(frameon=False, ncol=2, fontsize=8, loc="lower right")
    positions = np.arange(len(contrasts))
    for offset, source, name, color, marker in [
        (-0.19, "measured", "Measured", "#007677", "o"),
        (0.19, "model", "Model", "#be5522", "s"),
    ]:
        for channel, lab, shift in [(0, "Re", -0.075), (1, "−Im", 0.075)]:
            comparison.scatter(positions + offset + shift,
                               [row[source][channel] for row in contrasts], s=38,
                               label=f"{name} {lab}", color=color if channel == 0 else "white",
                               edgecolor=color, linewidth=1.4, marker=marker)
    comparison.axhline(1, linestyle=":", color="#747981", linewidth=1)
    comparison.set(title=f"Finite-band slopes at {voltage:g} V, {band[0]:g}–{band[1]:g} Hz",
                   xlabel="Nominal LiPF₆ concentration (mol/L)", ylabel="Normalized slope",
                   xticks=positions, xticklabels=[f"{row['concentration_mol_l']:g}" for row in contrasts])
    comparison.legend(frameon=False, ncol=2, fontsize=8, loc="best")
    fig.suptitle("Diffusion-like impedance in a porous battery particle",
                 x=0.09, y=0.98, ha="left", fontsize=15, weight="bold")
    fig.tight_layout(rect=(0.025, 0.02, 1, 0.91))
    fig.savefig(path, dpi=165)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--database", type=Path, default=DATABASE,
                        help="Use another local copy of the Dataverse eis.db")
    parser.add_argument("--julia", default="julia", help="Julia executable")
    parser.add_argument("--voltage", type=float, default=3.74, choices=(3.74, 3.93))
    parser.add_argument("--band", nargs=2, type=float, default=(0.005, 0.05),
                        metavar=("MIN_HZ", "MAX_HZ"))
    parser.add_argument("--output", type=Path, default=Path("output"))
    args = parser.parse_args()
    if not (np.isfinite(args.band).all() and 0 < args.band[0] < args.band[1]):
        parser.error("Band must have positive, increasing frequency limits.")
    try:
        with TemporaryDirectory() as temporary:
            scratch = Path(temporary)
            if hashlib.sha256(args.database.read_bytes()).hexdigest() != DATABASE_SHA256:
                raise ValueError("Database SHA-256 does not match Harvard Dataverse v1.")
            report = analyze(args.julia, args.database, args.voltage, args.band, args.output, scratch)
    except subprocess.CalledProcessError as exc:
        parser.exit(1, f"Julia evaluation failed:\n{exc.stderr}")
    except (OSError, ValueError, sqlite3.Error) as exc:
        parser.exit(1, f"{exc}\n")
    print(f"Compared {report['trace_count']} measured spectra and "
          f"{report['octave_comparison']['points']} Julia/Octave model points.")
    print(f"Results written to {args.output}")


if __name__ == "__main__":
    main()
