"""From a preprocessed image to object, B and pair tables, and the pooled tables exported as CSV."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .config import AGGREGATE_AREA_NM2, AGGREGATE_HEIGHT_NM
from .segmentation import Params, run


def _rename(x: str) -> str:
    return x.translate(str.maketrans("C", "E"))   # the pipeline's chain segment "C" is called E (end segment)


def analyse_image(prep: dict, params: Params) -> dict:
    """Segment and measure one preprocessed image. Topology uses B (bump) and E (end segment).

    Adds `is_aggregate` (peak > 12 nm and area > 400 nm2); aggregates are marked flagged and never counted as clean.
    """
    res = run(prep["image"], prep["px_nm"], prep["recon_mask"], params)
    o = res["objects"]
    o["topology"] = o["topology"].map(_rename); o["sequence"] = o["sequence"].map(_rename)
    agg = (o.h_max > AGGREGATE_HEIGHT_NM) & (o.area_nm2 > AGGREGATE_AREA_NM2)
    o["is_aggregate"] = agg
    o.loc[agg, "quality"] = "flagged"
    o.loc[agg, "flags"] = (o.loc[agg, "flags"].fillna("") + ",aggregate").str.strip(",")
    return res


def keep_mask(objects: pd.DataFrame, scope: str) -> pd.Series:
    """'clean': objects without any flag. 'all': every object except aggregates."""
    if scope == "clean":
        return objects.quality == "clean"
    if scope == "all":
        return ~objects.is_aggregate.astype(bool)
    raise ValueError(scope)


def single_b_table(objects: pd.DataFrame, bumps: pd.DataFrame) -> pd.DataFrame:
    """One row per B lying on the centreline of an object that has exactly one B on its axis."""
    if bumps.empty:
        return pd.DataFrame()
    d = bumps.merge(objects[["object_id", "topology", "length_nm", "quality", "n_B_on_axis", "is_aggregate"]], on="object_id", suffixes=("", "_obj"))
    d = d[d.n_B_on_axis == 1].copy()
    d["end_dist_nm"] = np.minimum(d.s_mid_nm, d.length_nm - d.s_mid_nm).clip(lower=0)
    d["b_diameter_nm"] = 2 * np.sqrt(d.area_nm2 / np.pi)
    return d


def pooled_class_table(counts: pd.DataFrame) -> pd.DataFrame:
    """counts: images x classes. Returns class, n_objects, share_percent, n_images sorted by frequency."""
    t = counts.sum().sort_values(ascending=False, kind="stable")
    return pd.DataFrame({"class": t.index, "n_objects": t.values, "share_percent": (100 * t.values / t.sum()).round(2), "n_images": len(counts)})


def height_histogram(values, width: float = 0.5) -> pd.DataFrame:
    """Histogram of B heights with fixed-width bins starting at a whole nm."""
    v = np.asarray(values, float)
    edges = np.arange(np.floor(v.min()), np.ceil(v.max()) + width, width)
    cnt, e = np.histogram(v, bins=edges)
    return pd.DataFrame({"bin_left_nm": e[:-1], "bin_right_nm": e[1:], "n_B": cnt, "share_percent": (100 * cnt / cnt.sum()).round(2)})
