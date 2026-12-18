# Transport Response and Material Information

**DPTR 3.1.0** computes the probability that a particle escapes through the right boundary of a layered, two-group absorbing medium. A particle can revisit the same layer many times before detection. Two media with the same number of substituted layers can therefore have different detection probabilities.

DPTR compares arrangements at fixed substitution count and calculates when a single response estimate meets a given relative tolerance across a whole family of profiles. The distribution includes the model inputs, interval certificates, exact rational solutions and source tables for plotting.

## Start here

Run the commands from the project root. They create a virtual environment next to the project and install the dependency pinned in requirements.txt. The tested environment is CPython 3.13.9 with mpmath 1.3.0 on Windows. All calculations run offline after installation.

**Windows PowerShell**

```powershell
python -B -m venv ../dptr-env
../dptr-env/Scripts/python.exe -B -m pip install --require-hashes -r requirements.txt
../dptr-env/Scripts/python.exe -B check.py --check
../dptr-env/Scripts/python.exe -B -m unittest discover -s tests
```

**Linux and macOS**

```sh
python3 -B -m venv ../dptr-env
../dptr-env/bin/python -B -m pip install --require-hashes -r requirements.txt
../dptr-env/bin/python -B check.py --check
../dptr-env/bin/python -B -m unittest discover -s tests
```

The read-only check verifies file hashes, task inputs, calculation records and numerical identities. It recomputes the exact controls and derived tables. Run the commands below to solve all transport instances and rebuild the full grid.

## Reproduce the calculations

Use the same interpreter throughout. In the commands below, replace `python` with `../dptr-env/Scripts/python.exe` on Windows or `../dptr-env/bin/python` on Linux and macOS unless that environment is already active.

Each command creates a new output directory under `outputs/`, `reruns/` or outside the project. Existing destinations are left untouched and the command exits with an error.

```sh
python -B -m dptr reproduce --task material-box --output-dir outputs/material-box
python -B -m dptr reproduce --task response-arrangements --output-dir outputs/response-arrangements
python -B -m dptr reproduce --task precision-grid --output-dir outputs/precision-grid
python -B -m dptr reproduce --task short-gap-pair --output-dir outputs/short-gap-pair
python -B -m dptr reproduce --task short-gap-family --output-dir outputs/short-gap-family
python -B -m dptr reproduce --task algebra --output-dir outputs/algebra
python -B -m dptr reproduce --task transport-controls --output-dir outputs/transport-controls
python -B -m dptr reproduce --task layout-bounds --output-dir outputs/layout-bounds
python -B -m dptr reproduce --task pair-separation --output-dir outputs/pair-separation
python -B -m dptr reproduce --task paired-layouts --output-dir outputs/paired-layouts
python -B -m dptr export-figures --response-dir outputs/response-arrangements --precision-dir outputs/precision-grid --output-dir outputs/source-tables
python -B -m dptr reproduce --task center-analysis --output-dir outputs/center-analysis
```

The export command above reads the newly computed responses and grid. Omit both input options to use the distributed files. `center-analysis` reads the distributed response intervals and reference error table.

Each task records source, input and output hashes, software versions and elapsed time in `run_metadata.json`. Compare the scientific fields across runs. Timestamps, timings and hashes derived from them can change. Preserve the original line endings when verifying file hashes.

## Explore the data

| Task | Scope | Entry under `data/` |
| --- | --- | --- |
| material-box | 20 interval quantities, 153 comparisons including 18 threshold cells | [Spectral bounds](data/material_box/core_certificate.csv) |
| response-arrangements | All profiles within budget at 96 and 192 layers (42 and 163). 37 selected profiles at 512 layers with 19 candidates | [Response intervals](data/response_arrangements/arrangements.json) |
| precision-grid | 4,818 settings including out-of-range budgets. 1,043 pass the uniform test | [Finite windows](data/precision_windows/precision_grid.csv) |
| center-analysis | Five substitution counts and 163 arrangements at 192 layers | [Center errors](data/center_analysis/center_errors.csv) |
| short-gap-pair | Two exact 64-layer solutions with 256 zero residuals | [Exact comparisons](data/short_gap_pair/exact_comparisons.json) |
| short-gap-family | 1,891 pairs and 1,891 combinations of separation and boundary constraints | [Subfamilies](data/short_gap_family/all_subfamilies.csv) |
| algebra | 16 finite-chain checks of conditional time and scaling identities | [Exact identities](data/algebra/results.json) |
| transport-controls | Six 64-layer contrasts and one 1,060-layer comparison across substitution counts | [Control data](data/transport_controls/comparisons.csv) |
| layout-bounds | Single-site probability ratio, budget-dependent accuracy and limiting response ratios | [Interval bounds](data/layout_bounds/bounds.json) |
| pair-separation | Full material box, two substitutions, finite boundaries and at least 34 baseline layers between blocks | [Interval certificate](data/pair_separation/separation.json) |
| paired-layouts | 512 layers, 13 candidates, five layouts with 78 two-substitution profiles each | [Summary](data/paired_layouts/summary.csv) · [Profiles](data/paired_layouts/profiles.csv) · [Exact fractions](data/paired_layouts/exact.json) |
| export-figures | Response bands, representative errors, precision windows and margins | [Numerical tables](data/figure_sources/) |

## What the calculations show

- **Layer revisits.** At 64 layers, compare substitutions at {28, 37} and {32, 33}. When the second material matrix is half the first at the reference point, particles that move right at every step contribute equally to both responses. Including all successful histories raises the smallest common relative error to 2.13431%.
- **Spacing.** With two substitutions among layers 2 through 63 at the fixed noncommuting material pair, 61 minimum separations and 31 boundary distances define 1,891 subfamilies. At 2% tolerance, 931 of the 961 nonempty subfamilies admit a common estimate and 30 do not. The other 930 are empty.
- **Candidate layout.** At 512 layers with 13 candidates, a single estimate meets the 2% tolerance for all 78 two-substitution profiles in the regular layout. Moving just the first triple to layers 36, 37 and 45 raises the best common error to 2.15251%. For all four compressed layouts the minimum response occurs at a layer difference of 8. The separate comparison of differences 1 and 9 tests the two distance classes used in the interval calculation.

The numerical results describe transport probabilities and error bounds. The package contains no quantum circuits or runtime benchmarks.

## Reading the bounds

`layout-bounds` uses logarithmic spacing for at least 100,000 layers. A budget of at most half the candidate layers gives a 1%–20% accuracy window. The two-substitution limits in this task refer to the proportional reference matrices.

`pair-separation` covers finite boundaries and independent changes of up to 0.001 in each matrix entry. It requires exactly two substitutions, at least four candidates and a regular gap of at least 34 baseline layers before any triples are compressed. At the minimum gap the medium must have at least 176 layers. For relative tolerances of 1%–2%, profiles with substitutions in different blocks admit a common estimate. Within compressed triples, the two distance classes (1 and 9) have disjoint acceptable output intervals.

## Methods and data integrity

- [Numerical methods](docs/numerical_methods.md) describes the model, indexing, error bounds and numerical procedures.
- The [evidence index](evidence_index.csv) links each result to its inputs, command, outputs and verification method. The [code index](code_index.csv), [data index](data_index.csv) and [input manifest](data/input_manifest.json) list the files and dependencies.
- [SHA256SUMS.txt](SHA256SUMS.txt) covers every distributed file except itself. The release ZIP has a separate SHA-256 digest. A failed check returns a nonzero exit status.

## Citation and license

Yu Wang. *Transport Response and Material Information* (DPTR), version 3.1.0. [Software citation](CITATION.cff) · [Repository](https://github.com/dianshanqing/dptr-transport-response)

Copyright (c) 2026 Yu Wang. Original code and accompanying original materials are distributed under the [MIT License](LICENSE). See [NOTICE.txt](NOTICE.txt) for third-party terms.
