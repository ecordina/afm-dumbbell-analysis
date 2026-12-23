#!/usr/bin/env python
"""Histogram of all pixel heights of all processed images (no median filter, no normalisation).

    python scripts/export_pixel_histogram.py --data /path/to/data --out export --year 2026 [--folders 'export P1log 50uM*'] [--tag 50uM] [--cache cache]

Writes pixel_height_histogram_<tag>.csv (0.1 nm bins, one count column per image plus the pooled counts),
pixel_height_histogram_<tag>_log.png and .svg (linear and logarithmic panels, bars coloured with the Spectral map).
Heights are those of the fully preprocessed images (afm_dumbbell.preprocess), calibrated JPK heights in nm.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from export_csvs import find_images  # noqa: E402
from afm_dumbbell import PARAMS_STANDARD, preprocess  # noqa: E402

BIN_WIDTH = 0.1
COLORMAP, VMIN, VMAX = "Spectral", -2, 8
B_REFERENCE_NM = 5.0   # reference line for B height on the figure only; not a pipeline parameter


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True, type=Path); ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--year", default="2026"); ap.add_argument("--folders", default="export*")
    ap.add_argument("--cache", type=Path, default=None); ap.add_argument("--tag", default=None, help="file name tag (default: the year)")
    a = ap.parse_args(); tag = a.tag or a.year; a.out.mkdir(parents=True, exist_ok=True)

    images = find_images(a.data, a.year, a.folders)
    if not images:
        raise SystemExit("no images found")
    pix = {}
    for name, path in images:
        print("processing", name, flush=True)
        im = preprocess(path, cache_dir=a.cache)["image"]
        pix[name] = im[np.isfinite(im)]
    lo = min(v.min() for v in pix.values()); hi = max(v.max() for v in pix.values())
    edges = np.arange(np.floor(lo / BIN_WIDTH) * BIN_WIDTH, np.ceil(hi / BIN_WIDTH) * BIN_WIDTH + BIN_WIDTH, BIN_WIDTH)
    df = pd.DataFrame({"bin_left_nm": edges[:-1].round(3), "bin_right_nm": edges[1:].round(3)})
    for name, v in pix.items():
        df[name] = np.histogram(v, bins=edges)[0]
    df["pooled"] = df[list(pix)].sum(axis=1)
    df.to_csv(a.out / f"pixel_height_histogram_{tag}.csv", index=False)

    # figure in the style of histogram_fibrils.ipynb: bars coloured by height, dashed threshold lines
    allpix = np.concatenate(list(pix.values()))
    cmap = plt.get_cmap(COLORMAP); norm = plt.Normalize(VMIN, VMAX, clip=True)
    fig, axes = plt.subplots(1, 2, figsize=(18, 5), constrained_layout=True)
    for ax, log in zip(axes, [False, True]):
        counts, e, patches = ax.hist(allpix, bins=edges, log=log, edgecolor="none")
        for c, p in zip((e[:-1] + e[1:]) / 2, patches):
            p.set_facecolor(cmap(norm(c)))
        ax.axvline(PARAMS_STANDARD.material_threshold, color="black", ls="--", lw=1.5, label=f"Material threshold = {PARAMS_STANDARD.material_threshold} nm")
        ax.axvline(B_REFERENCE_NM, color="red", ls="--", lw=1.5, label=f"B threshold = {B_REFERENCE_NM:g} nm")
        ax.set_xlabel("Pixel height (nm)"); ax.set_ylabel("Pixel count")
        ax.set_title(("Logarithmic" if log else "Linear") + f" distribution, {len(pix)} images pooled, {len(allpix):,} pixels")
        ax.legend(); ax.grid(alpha=0.15)
    for ext in ("png", "svg"):
        fig.savefig(a.out / f"pixel_height_histogram_{tag}_log.{ext}", dpi=200 if ext == "png" else None)
    print(len(pix), "images,", f"{len(allpix):,}", "pixels; min", round(allpix.min(), 2), "max", round(allpix.max(), 2))


if __name__ == "__main__":
    main()
