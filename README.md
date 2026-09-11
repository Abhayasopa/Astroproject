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

The input is the ATNF-style source-list table (one pulsar per numbered row). The program retrieves ATNF parameters (`P0`, `P1`, `PB`, `ECC`, `EPS1`, `EPS2`) for the listed names and writes PNG plots, a combined classification CSV, separate ordinary/recycled CSVs, and a README with counts and method details. The default query targets ATNF v2.8.1; use `--catalogue-version` when processing a list exported from another snapshot.

The classification is intended to separate recycled objects from fast young pulsars: a source is recycled/MSP when `Bsurf <= 3e10 G` and a positive `Pdot` is available, or when `P <= 30 ms` and `Pdot` is unavailable/non-positive. All remaining listed pulsars are assigned to the ordinary class. Magnetic fields are calculated as `B = 3.2e19 sqrt(P Pdot) G`. Sources with non-positive or unavailable `Pdot` are excluded only from plots requiring `Pdot` or `B`. For ELL1 timing solutions, eccentricity is recovered from `sqrt(EPS1^2 + EPS2^2)` when `ECC` is not tabulated.

For a 4,393-row ATNF v2.8.1 source-list export, the expected result is 3,501 ordinary and 892 recycled/MSP pulsars. The program requires every supplied name to match the selected catalogue snapshot and reports unmatched names instead of silently dropping them.

## Test

```bash
python -m unittest discover -s tests -v
```
