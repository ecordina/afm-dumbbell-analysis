"""Segmentation, B detection and topology of dumbbell objects. Lengths and heights in nm.

Objects are segmented from a smoothed height mask; B regions are found with one detector (h-maxima seeds + watershed,
footprint at half-maximum above the object median); a B region much longer than a typical B is cut into several B's.
Each object is read along its centreline as a sequence of B (bump) and C (chain) segments; in the exported tables C is
renamed E (end segment) by `afm_dumbbell.tables`. Anything doubtful is reported in `flags` and `quality`.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from skimage.morphology import h_maxima, skeletonize
from skimage.segmentation import watershed

S8 = np.ones((3, 3), bool)


@dataclass
class Params:
    material_threshold: float = 1.5   # nm, above substrate mode
    mask_sigma: float = 0.7           # px, light smoothing for the material mask
    object_p95_min: float = 4.0       # nm, min 95th percentile height of an object
    min_extent_nm: float = 8.0        # min bbox side
    min_area_nm2: float = 60.0
    b_peak: float = 5.4               # nm, a B needs a (smoothed) peak above this
    b_edge: float = 5.0               # nm, B footprint = basin pixels above this
    b_prom: float | None = None       # if set: a B peak must also exceed the object's median height by this much (nm)
    b_frac: float | None = 0.5        # if set: footprint = pixels above base + b_frac*(peak-base), base = object median height
    b_saddle: float = 0.7             # nm, two peaks are distinct B if saddle drop >= this
    b_sigma: float = 0.8              # px, smoothing for B detection
    min_b_area_nm2: float = 15.0
    b_split: bool = True              # B's are stereotyped: a region much longer than a typical B is cut into n B's
    b_split_factor: float = 2.0       # split if major axis > factor * reference B length
    b_ref_len_nm: float | None = None # reference B length; None = median major axis of compact (aspect<1.5) B regions
    min_end_c_nm: float = 6.0         # terminal C run shorter than this is dropped
    spur_frac: float = 0.15           # skeleton pixels off the main path > frac => branched
    min_axis_nm: float = 15.0         # shorter centreline => fragment/globule, flagged
    edge_margin: int = 1


# ---------------------------------------------------------------- centreline
def main_path(mask):
    """Longest geodesic path along the skeleton -> (path (N,2) in (y,x), n_skeleton_px)."""
    sk = skeletonize(mask)
    coords = np.argwhere(sk)
    n = len(coords)
    if n < 2:
        return coords, n
    idx = -np.ones(mask.shape, int)
    idx[tuple(coords.T)] = np.arange(n)
    rows, cols, w = [], [], []
    for dy, dx in [(0, 1), (1, 0), (1, 1), (1, -1)]:
        ny_, nx_ = coords[:, 0] + dy, coords[:, 1] + dx
        ok = (ny_ >= 0) & (ny_ < mask.shape[0]) & (nx_ >= 0) & (nx_ < mask.shape[1])
        a = np.where(ok)[0]
        b = idx[ny_[a], nx_[a]]
        keep = b >= 0
        rows += [a[keep]]; cols += [b[keep]]; w += [np.full(keep.sum(), np.hypot(dy, dx))]
    r, c, ww = map(np.concatenate, (rows, cols, w))
    g = csr_matrix((ww, (r, c)), shape=(n, n))
    g = g + g.T
    d0 = dijkstra(g, indices=0)
    d0[~np.isfinite(d0)] = -1
    a = int(np.argmax(d0))
    da, pred = dijkstra(g, indices=a, return_predecessors=True)
    da[~np.isfinite(da)] = -1
    b = int(np.argmax(da))
    seq = [b]
    while seq[-1] != a:
        seq.append(pred[seq[-1]])
    return coords[seq[::-1]], n


# ---------------------------------------------------------------- segmentation
def segment_objects(image, px_nm, p: Params):
    """Label material objects and apply size/height filters. Returns (labels, df_rejected)."""
    sm = ndi.gaussian_filter(image, p.mask_sigma)
    raw, _ = ndi.label(np.isfinite(sm) & (sm > p.material_threshold), structure=S8)
    labels = np.zeros(raw.shape, np.int32)
    rejected, k = [], 0
    for i, sl in enumerate(ndi.find_objects(raw), start=1):
        comp = raw[sl] == i
        area = comp.sum() * px_nm**2
        ext = min(sl[0].stop - sl[0].start, sl[1].stop - sl[1].start) * px_nm
        h95 = np.percentile(image[sl][comp], 95)
        why = []
        if ext < p.min_extent_nm: why.append("extent")
        if area < p.min_area_nm2: why.append("area")
        if h95 < p.object_p95_min: why.append("height")
        if why:
            rejected.append(dict(raw_id=i, area_nm2=area, h95=h95, reason="+".join(why),
                                 cy=(sl[0].start + sl[0].stop) / 2, cx=(sl[1].start + sl[1].stop) / 2))
            continue
        k += 1
        labels[sl][comp] = k
    return labels, pd.DataFrame(rejected)


def segment_b(image, labels, px_nm, p: Params):
    """B regions: h-maxima seeds on smoothed image, watershed basins clipped at b_edge."""
    sm = ndi.gaussian_filter(image, p.b_sigma)
    inside = labels > 0
    work = np.where(inside, sm, sm[inside].min() - 1)
    base = np.zeros(labels.max() + 1)
    for i, sl in enumerate(ndi.find_objects(labels), start=1):
        if sl is not None:
            base[i] = np.median(sm[sl][labels[sl] == i])
    thr = p.b_peak if p.b_prom is None else np.maximum(p.b_peak, base[labels] + p.b_prom)
    peaks = h_maxima(work, p.b_saddle) & (work >= thr) & inside
    markers, _ = ndi.label(peaks, structure=S8)
    if p.b_frac is None:
        ws = watershed(-work, markers, mask=inside & (sm >= p.b_edge))
    else:
        ws = watershed(-work, markers, mask=inside)
        for i, sl in enumerate(ndi.find_objects(ws), start=1):
            if sl is None:
                continue
            comp = ws[sl] == i
            vals = sm[sl]
            pk = vals[comp].max()
            b0 = base[labels[sl][comp][0]]
            keep = comp & (vals >= b0 + p.b_frac * (pk - b0))
            ws[sl][comp & ~keep] = 0
            # keep only the connected piece holding the maximum
            lab_k, _ = ndi.label(keep, structure=S8)
            ymax = np.unravel_index(np.argmax(np.where(keep, vals, -np.inf)), vals.shape)
            ws[sl][keep & (lab_k != lab_k[ymax])] = 0
    out = np.zeros(ws.shape, np.int32)
    k = 0
    for i, sl in enumerate(ndi.find_objects(ws), start=1):
        if sl is None:
            continue
        comp = ws[sl] == i
        if comp.sum() * px_nm**2 < p.min_b_area_nm2:
            continue
        k += 1
        out[sl][comp] = k
    return out


def split_long_b(b_labels, px_nm, p: Params):
    """Cut B regions that are much longer than a typical B into n equal pieces along their major axis.

    Returns (labels, reference_length_nm, n_split_regions, parent) where parent[new_label] = original label.
    """
    from skimage.measure import regionprops
    props = [r for r in regionprops(b_labels) if r.area > 2]
    parent = np.arange(b_labels.max() + 1)
    if not props:
        return b_labels, np.nan, 0, parent
    major = np.array([r.axis_major_length for r in props]) * px_nm
    aspect = np.array([r.axis_major_length / max(r.axis_minor_length, 1e-6) for r in props])
    compact = major[aspect < 1.5]
    ref = p.b_ref_len_nm or (np.median(compact) if len(compact) >= 5 else np.median(major))
    out = b_labels.copy()
    nxt = out.max() + 1
    n_split = 0
    for r, L in zip(props, major):
        if L <= p.b_split_factor * ref:
            continue
        n = max(2, int(round(L / ref)))
        yx = r.coords.astype(float)
        c = yx - yx.mean(axis=0)
        w, v = np.linalg.eigh(np.cov(c.T))
        t = c @ v[:, -1]
        edges = np.linspace(t.min(), t.max() + 1e-9, n + 1)
        idx = np.clip(np.digitize(t, edges[1:-1]), 0, n - 1)
        if min(np.bincount(idx, minlength=n)) * px_nm**2 < p.min_b_area_nm2:
            continue
        parent = np.append(parent, np.full(n - 1, r.label))
        for k in range(1, n):
            sel = idx == k
            out[tuple(r.coords[sel].T)] = nxt
            nxt += 1
        n_split += 1
    return out, float(ref), n_split, parent


# ---------------------------------------------------------------- topology
def _runs(tokens):
    runs = []
    for t in tokens:
        if runs and runs[-1][0] == t:
            runs[-1][1] += 1
        else:
            runs.append([t, 1])
    return runs


def analyse(image, labels, b_labels, px_nm, recon_mask, p: Params):
    """Per-object table, per-B table, B-B distance table, and centrelines."""
    ny, nx = image.shape
    objs, bumps, pairs, paths = [], [], [], {}
    for oid, sl in enumerate(ndi.find_objects(labels), start=1):
        if sl is None:
            continue
        y0, x0 = sl[0].start, sl[1].start
        mask = labels[sl] == oid
        area_px = int(mask.sum())
        heights = image[sl][mask]
        path_l, n_sk = main_path(mask)
        path = path_l + [y0, x0]
        paths[oid] = path
        arc = np.r_[0, np.cumsum(np.hypot(*np.diff(path, axis=0).T))] if len(path) > 1 else np.zeros(len(path))
        length_nm = float(arc[-1]) * px_nm if len(arc) else 0.0

        ids_in = [int(i) for i in np.unique(b_labels[sl][mask]) if i > 0]
        flags = []
        if sl[0].start <= p.edge_margin or sl[1].start <= p.edge_margin or \
           sl[0].stop >= ny - p.edge_margin or sl[1].stop >= nx - p.edge_margin:
            flags.append("edge")
        if recon_mask[sl][mask].any():
            flags.append("reconstructed_rows")
        if len(path) > 1 and (n_sk - len(path)) > max(5, p.spur_frac * len(path)):
            flags.append("branched")
        if ndi.binary_fill_holes(mask).sum() > area_px:
            flags.append("hole")
        if length_nm < p.min_axis_nm:
            flags.append("short_axis")

        # walk along the centreline
        tok = [int(b_labels[y, x]) for y, x in path]
        runs = _runs(tok)
        # drop short terminal C runs
        min_end = max(1, int(round(p.min_end_c_nm / px_nm)))
        while len(runs) > 1 and runs[0][0] == 0 and runs[0][1] < min_end: runs.pop(0)
        while len(runs) > 1 and runs[-1][0] == 0 and runs[-1][1] < min_end: runs.pop()
        # a B seen twice with C between (path re-enters it): keep only first run's identity order
        seq_ids = [r[0] for r in runs]
        letters = ["B" if t else "C" for t in seq_ids]
        # merge consecutive identical letters from different B ids -> touching B is legitimate (kept as a column, not a flag)
        seq = []
        touching = False
        for k, (t, l) in enumerate(zip(seq_ids, letters)):
            if seq and seq[-1] == "B" and l == "B":
                touching = True
            seq.append(l)
        seq = "".join(seq)
        on_path = [t for t in dict.fromkeys(seq_ids) if t > 0]
        if len(set(on_path)) < len(ids_in):
            flags.append("B_off_axis")
        if len(on_path) != sum(1 for t in seq_ids if t > 0):
            flags.append("B_reentered")
        if not seq_ids:
            seq = "?"
        canon = min(seq, seq[::-1])

        # per-B table, ordered along path
        pos = 0
        spans = []
        for t, n in runs:
            if t > 0:
                spans.append((t, pos, pos + n - 1))
            pos += n
        # runs were trimmed at the ends -> recompute positions from the original token list
        spans = []
        pos = 0
        for t, n in _runs(tok):
            if t > 0:
                spans.append((t, pos, pos + n - 1))
            pos += n
        spans = [s for k, s in enumerate(spans) if s[0] in on_path]
        first = {}
        for t, a, b in spans:
            first.setdefault(t, [a, b])[1] = b
        ordered = sorted(first.items(), key=lambda kv: kv[1][0])
        for order, (t, (a, b)) in enumerate(ordered):
            m = b_labels == t
            hh = image[m]
            yy, xx = np.nonzero(m)
            bumps.append(dict(object_id=oid, b_id=t, order=order, area_nm2=m.sum() * px_nm**2,
                              h_max=hh.max(), h_mean=hh.mean(), cy=yy.mean(), cx=xx.mean(),
                              s_start_nm=arc[a] * px_nm, s_end_nm=arc[b] * px_nm,
                              s_mid_nm=0.5 * (arc[a] + arc[b]) * px_nm))
        for (t1, (a1, b1)), (t2, (a2, b2)) in zip(ordered[:-1], ordered[1:]):
            pairs.append(dict(object_id=oid, b1=t1, b2=t2,
                              center_dist_nm=0.5 * (arc[a2] + arc[b2] - arc[a1] - arc[b1]) * px_nm,
                              gap_nm=max(0.0, (arc[a2] - arc[b1]) * px_nm),
                              i_mid1=(a1 + b1) // 2, i_mid2=(a2 + b2) // 2, i_end1=b1, i_start2=a2,
                              y1=path[(a1 + b1) // 2][0], x1=path[(a1 + b1) // 2][1],
                              y2=path[(a2 + b2) // 2][0], x2=path[(a2 + b2) // 2][1]))
        flags = sorted(set(flags))
        yy, xx = np.nonzero(mask)
        objs.append(dict(object_id=oid, topology=canon, sequence=seq, n_B=len(ids_in),
                         n_B_on_axis=len(on_path), area_nm2=area_px * px_nm**2, length_nm=length_nm,
                         mean_width_nm=area_px * px_nm**2 / length_nm if length_nm else np.nan,
                         h_p95=float(np.percentile(heights, 95)), h_max=float(heights.max()),
                         cy=yy.mean() + y0, cx=xx.mean() + x0, touching_B=touching, flags=",".join(flags),
                         quality="clean" if not flags else "flagged"))
    return pd.DataFrame(objs), pd.DataFrame(bumps), pd.DataFrame(pairs), paths


def run(image, px_nm, recon_mask, p: Params | None = None):
    p = p or Params()
    labels, rejected = segment_objects(image, px_nm, p)
    b_labels = segment_b(image, labels, px_nm, p)
    ref_len, n_split, parent = np.nan, 0, np.arange(b_labels.max() + 1)
    if p.b_split:
        b_labels, ref_len, n_split, parent = split_long_b(b_labels, px_nm, p)
    df_obj, df_b, df_pairs, paths = analyse(image, labels, b_labels, px_nm, recon_mask, p)
    if len(df_pairs):
        df_pairs["from_split"] = parent[df_pairs.b1.to_numpy()] == parent[df_pairs.b2.to_numpy()]
    return dict(labels=labels, b_labels=b_labels, objects=df_obj, bumps=df_b, pairs=df_pairs,
                rejected=rejected, paths=paths, params=p, b_ref_len_nm=ref_len, n_b_split=n_split)
