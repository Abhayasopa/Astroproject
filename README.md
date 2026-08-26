# Pulsar diagnostic plots

Creates diagnostic plots for an ATNF pulsar source list:

- log spin period vs. log period derivative, split into ordinary and recycled/millisecond pulsars, with a death line;
- log spin period vs. log surface magnetic field for recycled/millisecond pulsars;
- orbital period vs. spin period for recycled/millisecond binaries;
- spin period vs. orbital eccentricity for recycled/millisecond binaries;
- log spin period vs. log surface magnetic field for all pulsars, split by class.

## Run

```bash
python -m pip install -r requirements.txt
python pulsar_plots.py path/to/pasted-text.txt --output-dir outputs
```

The input is the ATNF-style source-list table (one pulsar per numbered row). The program retrieves current ATNF parameters (`P0`, `P1`, `PB`, `ECC`, `EPS1`, `EPS2`) for the listed J-names and writes PNG plots, a classification CSV, and a README with counts and method details.

Recycled/millisecond pulsars are selected with `P <= 30 ms`; all others are ordinary pulsars. Magnetic fields are calculated as `B = 3.2e19 sqrt(P Pdot) G`. Sources with a non-positive or unavailable `Pdot` are excluded only where `Pdot` or `B` is needed. For ELL1 timing solutions, the eccentricity is recovered from `sqrt(EPS1^2 + EPS2^2)` when `ECC` is not tabulated.
