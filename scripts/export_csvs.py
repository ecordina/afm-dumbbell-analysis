#!/usr/bin/env python
"""Export the pooled CSV tables (topology class histogram, B height histogram, E object heights).

    python scripts/export_csvs.py --data /path/to/data --out results --year 2026 [--cache cache]

`--data` holds sub-folders matching `--folders` (default `export*`, e.g. "export P1 short") with .jpk-qi-image files whose names contain "-fit-<year>.".
Every image is preprocessed once and segmented twice (standard thresholds -> "clean" tables and E table, relaxed
thresholds -> "all" tables).
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # run from a clone without installing

import pandas as pd

from afm_dumbbell import (PARAMS_RELAXED, PARAMS_STANDARD, analyse_image, height_histogram, keep_mask, pooled_class_table,
                          preprocess, single_b_table)
from afm_dumbbell.config import SAMPLE_LABELS


def find_images(data: Path, year: str, folders: str = "export*"):
    out = []
    for folder in sorted(p for p in data.glob(folders) if p.is_dir()):
        label = SAMPLE_LABELS.get(folder.name, folder.name.replace("export ", ""))
        for f in sorted(folder.glob("*.jpk-qi-image")):
            m = re.search(rf"fit-({year}\.\d{{2}}\.\d{{2}}-\d{{2}}\.\d{{2}})", f.name)
            if m:
                out.append((f"{label} {m.group(1)}", f))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True, type=Path); ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--year", default="2026"); ap.add_argument("--folders", default="export*", help="glob of the sample sub-folders to use (default: export*)"); ap.add_argument("--cache", type=Path, default=None, help="folder for the filtered images (speeds up re-runs)")
    a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=True)

    images = find_images(a.data, a.year, a.folders)
    if not images:
        raise SystemExit(f"no *-fit-{a.year}.* images found under {a.data}")
    res = {"clean": {}, "all": {}}; e_rows = []
    for name, path in images:
        print("processing", name, flush=True)
        prep = preprocess(path, cache_dir=a.cache)
        std, rel = analyse_image(prep, PARAMS_STANDARD), analyse_image(prep, PARAMS_RELAXED)
        res["clean"][name], res["all"][name] = std, rel
        o, lab, im = std["objects"], std["labels"], prep["image"]
        for r in o[o.topology == "E"].itertuples():                         # E-only objects, standard thresholds
            v = im[lab == r.object_id]
            e_rows.append(dict(image=name, sample=name.rsplit(" ", 1)[0], object_id=r.object_id, E_height_max_nm=v.max(), E_height_p95_nm=pd.Series(v).quantile(.95),
                               E_height_median_nm=pd.Series(v).median(), E_height_mean_nm=v.mean(), length_nm=r.length_nm, mean_width_nm=r.mean_width_nm,
                               area_nm2=r.area_nm2, quality=r.quality, flags=r.flags, is_aggregate=bool(r.is_aggregate), px_nm=round(prep["px_nm"], 3)))
    pd.DataFrame(e_rows).round(3).to_csv(a.out / f"E_objects_heights_{a.year}.csv", index=False)

    for scope, per_image in res.items():
        counts, bs = {}, []
        for name, r in per_image.items():
            o = r["objects"]; kept = o[keep_mask(o, scope)]
            counts[name] = kept.topology.value_counts()
            sb = single_b_table(o, r["bumps"])
            if len(sb):
                bs.append(sb[sb.object_id.isin(kept.object_id)].assign(image=name))
        counts = pd.DataFrame(counts).T.fillna(0).astype(int)
        cls = pooled_class_table(counts)
        cls.to_csv(a.out / f"topology_class_histogram_{a.year}_{scope}.csv", index=False)
        counts.T.assign(pooled=counts.sum()).loc[cls["class"]].to_csv(a.out / f"topology_class_counts_per_image_{a.year}_{scope}.csv")
        B = pd.concat(bs, ignore_index=True)
        B[["image", "object_id", "b_id", "topology", "h_max", "b_diameter_nm"]].rename(columns={"h_max": "B_height_nm_calibrated", "topology": "object_class"}) \
            .to_csv(a.out / f"B_heights_raw_values_{a.year}_{scope}.csv", index=False)
        height_histogram(B.h_max).to_csv(a.out / f"B_height_histogram_{a.year}_{scope}.csv", index=False)
        print(scope, ":", int(counts.values.sum()), "objects,", len(B), "B's")


if __name__ == "__main__":
    main()
