# Transport Response and Material Information

**DPTR, version 2.0.0.** This research package contains finite transport response calculations, material-box interval certificates, accuracy-window calculations and exact finite-chain consistency checks. Scientific data IDs and commands are independent of a manuscript title or publication venue.

## Installation and read-only check

Use Python 3.13 (validated with CPython 3.13.9) and mpmath 1.3.0. Create the virtual environment outside the repository. From the extracted `dptr-transport-response` root, these commands create a sibling environment and use its interpreter directly; activation is not required.

Windows PowerShell:

```powershell
python -B -m venv ../dptr-venv
../dptr-venv/Scripts/python.exe -B -m pip install --require-hashes -r requirements.txt
../dptr-venv/Scripts/python.exe -B check.py --check
../dptr-venv/Scripts/python.exe -B -m unittest discover -s tests
```

Linux/macOS:

```sh
python3 -B -m venv ../dptr-venv
../dptr-venv/bin/python -B -m pip install --require-hashes -r requirements.txt
../dptr-venv/bin/python -B check.py --check
../dptr-venv/bin/python -B -m unittest discover -s tests
```

Use a fresh environment path if `../dptr-venv` already exists. Only mpmath and the Python standard library are required. No network access is needed after installation. No manuscripts, parent workspace, external solver, plotting software or author-specific paths are required. In the remaining commands, `python` means this environment's interpreter. The read-only check preserves release files; unit tests may create temporary test outputs, including an empty `outputs/` directory.

The check verifies the exact release file set, SHA-256 checksums, dependency/evidence indexes, source/input provenance and all saved datasets. It checks exact residuals, native interval endpoints, strict comparisons, enumeration and subset coverage, and the family record chain. It repeats finite rational algebra and center/figure postprocessing; it does not rerun all transport profiles or the accuracy grid. Frozen files are unchanged. A failed check returns nonzero, including under Python -O.

SHA256SUMS.txt covers every release file except itself. The ZIP digest is supplied outside the archive. Hashes detect changes; numerical checks establish the additional recorded consistency properties.

## Complete recomputation tasks

Each command performs the complete named task into a new directory. Existing output paths are refused, even when empty. Frozen code/input/data directories cannot be output destinations. Use a new path under outputs/ or reruns/, or an explicit new directory outside this package.

```text
python -B -m dptr reproduce --task material-box --output-dir outputs/material-box
python -B -m dptr reproduce --task response-arrangements --output-dir outputs/response-arrangements
python -B -m dptr reproduce --task precision-grid --output-dir outputs/precision-grid
python -B -m dptr reproduce --task center-analysis --output-dir outputs/center-analysis
python -B -m dptr reproduce --task short-gap-pair --output-dir outputs/short-gap-pair
python -B -m dptr reproduce --task short-gap-family --output-dir outputs/short-gap-family
python -B -m dptr reproduce --task algebra --output-dir outputs/algebra
```

| Task | Scientific scope and output |
|---|---|
| material-box | Eight independently varying material entries; 20 core metrics, 153 endpoint comparisons and 18 conservative threshold cells, at 60-digit precision |
| response-arrangements | One fixed material pair; 242 profiles: L=96 and L=192 exhaustive (42/163), L=512 selected/sampled (37) |
| precision-grid | All 4,818 prescribed configurations with complete interval certificates; 1,043 pass the conservative uniform criterion |
| center-analysis | 100-digit interval postprocessing of saved L=192 inputs; 5 weight summaries and 163 detail rows |
| short-gap-pair | Two exact L=64 solutions, 256 zero original-equation residuals and strict admissible-output separation |
| short-gap-family | Every pair among layers 2–63, all 1,891 profiles, all 61 by 31 subsets, candidates and selected summary |
| algebra | Four simple chains and twelve fixed two-group/reference-gauge cases; exact clock and response identities |

Successful commands write run_metadata.json with version, runtime, calculation type, input/source/output hashes, completion and elapsed time. Failures retain available diagnostics and return nonzero; use a different new directory after correcting a cause. Importing modules starts no calculations or file writes.

## Figure sources

```text
python -B -m dptr export-figures --output-dir outputs/figure-sources
python -B -m dptr export-figures --response-dir outputs/response-arrangements --precision-dir outputs/precision-grid --output-dir outputs/figure-sources-new
```

The optional source arguments select actual separate inputs. Four CSV tables contain 5, 5, 57 and 152 rows. The authors prepared final figures in Origin. This command reproduces numerical sources, not Origin formatting or pixel-identical images.

## Data and evidence

The data directories are material_box, response_arrangements, precision_windows, center_analysis, short_gap_pair, short_gap_family, algebra and figure_sources. data/input_manifest.json covers packaged calculation dependencies. code_index.csv and data_index.csv identify every source/data file and its purpose. evidence_index.csv maps stable scientific IDs to current manuscript/SI locations, inputs, commands, outputs, coverage and verification type. Manuscript locations are navigational metadata and do not control computation or data identity.

All seven tasks have been executed for this release, including all 242 response profiles, 4,818 grid points and 1,891 short-gap profiles. Center and figure tables were regenerated by interval postprocessing. New calculations agree with the preceding scientific values; new metadata and record-chain hashes identify the present computations. Failed sufficient conditions, empty subsets and sample-only labels are retained.

The finite short-gap family has 961 nonempty subsets (931 sufficient, 30 insufficient, zero unresolved at 2%) and 930 empty subsets. These fixed-material results are separate from whole-box certificates. Native endpoints and outward decimal enclosures are retained; display values alone are not certificates. See docs/numerical_methods.md for algorithms, fields, sources and limits.

## Tests and limits

```text
python -B -m unittest discover -s tests
```

Tests cover numerical invariants, invalid inputs, corruption, completeness and output protection. Release acceptance additionally checks independent extraction into a path containing spaces, fresh dependency installation, actual recomputation and unchanged release hashes.

The package does not implement a quantum material-recovery circuit, a complete certified adjoint evaluator or a Monte Carlo/coherent weighted-history engine. Finite computations do not establish end-to-end quantum speed advantage or arbitrary-transport generalizations. 

## License and citation

Original code and accompanying original project materials are licensed under the MIT License. Copyright (c) 2026 Yu Wang. See [LICENSE](LICENSE) for the complete terms. Third-party code and dependencies retain their original licenses and copyright notices; see [NOTICE.txt](NOTICE.txt).

Software citation metadata is provided in [CITATION.cff](CITATION.cff): Yu Wang, *Transport Response and Material Information* (DPTR), version 2.0.0. Repository URL, DOI and release date will be added when confirmed.

The root `.gitattributes` sets `* -text` before the first Git commit to preserve frozen file bytes and line endings. Do not format or normalize frozen sources, inputs, numerical data or original computation records. Any later changes to release metadata require an updated `SHA256SUMS.txt` and a new read-only check before packaging.
