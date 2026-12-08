# Porous electrode impedance

A Julia reproduction of a porous battery particle model, paired with an analysis of measured LiPF₆ impedance spectra. The question is how much a diffusion-like impedance response can tell us about its physical origin. The radial circuit in the published study generates diffusion-like behavior through pore resistance and distributed chemical capacitance, without solid-state diffusion between shells.

![Reproduced model Nyquist curves and measured versus modeled concentration dependence](docs/impedance.png)

## What the spectra show

At 3.74 V, the 0.05 M trace group has a normalized negative imaginary slope of about **−0.05**, compared with **2.42** in the model. At 3.93 V the same comparison is **2.69 versus 2.52**. The concentrations and fitting window are the same in both comparisons, and each voltage is normalized independently against its 1.0 M reference. The model can generate a diffusion-like curve while still missing the behavior in a particular measurement window.

## What this project does

- Reimplements the published spherical shell circuit in Julia. Current can charge capacitance at different depths in the particle through a distributed resistance. The implementation propagates complex admittance from the center outward, using `Y / (1 + RY)` across each series resistor. It includes the terminal carbon capacitance and preserves the published impedance scaling.
- Checks the Julia implementation point by point against 700 complex values captured in GNU Octave from the deposited MATLAB code. Across the original seven concentrations and angular frequency grid, the maximum absolute complex difference is approximately 4.3 × 10⁻¹² Ω cm².
- Extracts real and negative imaginary slopes from the deposited LiPF₆ spectra. Each spectrum is fit over a finite frequency window. The model is evaluated at the same frequencies and compared on the same dimensionless scale.

## Reproduce the analysis

Use Julia 1.12 and Python 3.10 or newer. Julia uses its standard library. From the repository root:

```sh
python -m pip install -r requirements.txt
python reproduce.py
```

The repository includes the versioned SQLite data and the numerical reference, so the analysis runs offline once Julia and the Python dependencies are installed. To use a different voltage stratum or pass a Julia executable explicitly:

```sh
python reproduce.py --voltage 3.93 --output output/3.93V
python reproduce.py --julia /path/to/julia --band 0.005 0.05
```

Outputs include the full model curves, slopes and fit residuals for each measured spectrum, the normalized summary, and the figure. To use the circuit independently:

```julia
include("src/PorousImpedance.jl")
using .PorousImpedance

frequency_hz = [0.005, 0.01, 0.02, 0.05]
z = impedance(2π .* frequency_hz, 0.05)
```

## How the comparison works

1. Select one reported voltage and the requested frequency interval, 0.005–0.05 Hz by default. Convert the measured frequencies to angular frequency, and multiply each measured impedance by its active mass in grams. The source stores the second channel as `−Im(Z)`.
2. Fit each channel against `1 / sqrt(2π f)` with a free intercept. Keep spectra separate during fitting, then average their slopes with equal weight at each concentration. The model output uses the original area scaling. Divide each set of slopes by its own 1.0 M real slope before comparing them.
3. Keep the two comparisons distinct. Agreement with the original code establishes numerical reproduction. The difference between normalized measured and modeled slopes describes this finite-band diagnostic. The two voltage strata are analyzed separately, and the model uses the same published parameterization for both.

These slopes depend on the chosen frequency window. They are an exploratory diagnostic of diffusion-like behavior and cannot by themselves identify a unique transport mechanism or establish a solid-state diffusion coefficient.

## Data and credit

The circuit and experiments are from Kapate et al., *Nature Energy* **11**, 1480–1489 (2026). This repository contributes the Julia implementation, Octave comparison, and matched-window analysis. [Published article](https://www.nature.com/articles/s41560-026-02118-2)

Both source files are from Stephen Kang's Harvard Dataverse v1 deposit under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). The included `data/eis.db` is unchanged and has SHA-256 `a91bab24398ff759cfdc12d52e5b671fffa4669613158488f0bfacfd491fc7bf`. The figure and the analysis outputs are derived from the deposit. [Versioned dataset](https://doi.org/10.7910/DVN/CIS2J4)

The file `reference/fig4-octave.csv` records the numeric columns from the seven 100-row tables produced by the Fig. 4 MATLAB script in GNU Octave 7.3.0. A compatibility adapter captured the table inputs and exposed the unchanged local `calcZ` function to Octave. The CSV uses the plotting convention `−Im(Z)`. The source script has SHA-256 `73b0f36ebe197a1dad4215b4e635d3748a12b3e71e6fe52c7a26665ffc0f8629`. [Deposited MATLAB script](https://dataverse.harvard.edu/api/access/datafile/14081660)

## Software license

The repository owner's original software and documentation are licensed under the [PolyForm Noncommercial License 1.0.0](LICENSE). Use of that material outside the permitted purposes requires separate permission from the owner.

Kang's deposited impedance database and MATLAB script retain their CC0 1.0 dedication. The values in `reference/fig4-octave.csv` are numerical outputs from that script.
