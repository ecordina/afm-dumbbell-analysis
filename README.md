# afm-dumbbell-analysis

Segmentation and B/E topology of ARQ dumbbell objects in JPK QI height images, and the export of pooled tables
(topology class histogram, B height histogram, heights of E-only objects). Method summary: [METHODS.md](METHODS.md).

## Install
```
mamba env create -f environment.yml
mamba activate afm-dumbbell
pip install -e .
```

## Run
```
python scripts/export_csvs.py --data /path/to/data --out results --year 2026 --cache cache
```
`--data` contains one sub-folder per sample whose name matches `--folders` (default `export*`, for example `export P1 short`) with `.jpk-qi-image` files named `...-fit-<year>.MM.DD-hh.mm...`.
The first run filters each image (about a minute per image); `--cache` stores the filtered images so that later runs take seconds.
Sample labels come from `afm_dumbbell/config.py` (`SAMPLE_LABELS`).

Pixel height histogram of all processed images (CSV, log/linear PNG and SVG):
```
python scripts/export_pixel_histogram.py --data /path/to/data --out export --year 2026 --cache cache
```
`matplotlib` is required for this script.

## Output (in `--out`)
| file | content |
|---|---|
| `topology_class_histogram_<year>_{clean,all}.csv` | class, n_objects, share_percent, n_images |
| `topology_class_counts_per_image_<year>_{clean,all}.csv` | counts per class and image, pooled column |
| `B_height_histogram_<year>_{clean,all}.csv` | 0.5 nm bins: bin_left_nm, bin_right_nm, n_B, share_percent |
| `B_heights_raw_values_<year>_{clean,all}.csv` | one row per B: image, object, class, height (nm), diameter (nm) |
| `E_objects_heights_<year>.csv` | one row per E-only object: heights (max, p95, median, mean), length, width, area, quality, flags |

`clean` = standard thresholds, objects without flags. `all` = relaxed thresholds (small and low spots), flagged objects included, defects always excluded.
Heights are JPK calibrated heights in nm.

## Layout
- `afm_dumbbell/preprocess.py` flatten, FFT filter, background correction, bad-row repair, baseline.
- `afm_dumbbell/segmentation.py` objects, B regions, centreline, topology tables (`Params` holds all thresholds).
- `afm_dumbbell/config.py` the two parameter sets, defect rule, sample labels.
- `afm_dumbbell/tables.py` per-image analysis and the pooled tables.
- `tests/` smoke test on a synthetic image (no data needed): `pytest`.

## Data
No data are included. Raw `.jpk-qi-image` files are not tracked (see `.gitignore`).

## Licence
MIT, see [LICENSE](LICENSE).
