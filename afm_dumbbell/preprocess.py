"""Preprocessing of a JPK QI height image (nm): row flatten, adaptive FFT filter, column/row background
correction, bad-row repair and baseline recentring. All steps keep a mask of what they modified.

Despiking is deliberately not applied: on these images the very tall isolated pixels are real B tips.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d, percentile_filter

# ---- parameters of the row flatten and of the adaptive FFT filter
FLATTEN_SIGMA = 2.5            # robust line fit: clip residuals at this many sigma
FLATTEN_ITERATIONS = 5
NOISE_BANDS = [(0.24, 0.34), (0.37, 0.47)]   # spatial frequencies (cycles/px) of the periodic scan noise
BACKGROUND_WINDOW = 151        # percentile filter window on the power spectrum
BACKGROUND_PERCENTILE = 30
STRENGTH = 1.0
MIN_TRANSMISSION = 0.15
FILTER_SMOOTHING = 3
PADDING = 100                  # px, reflect padding for the FFT


def flatten_horizontal(image):
    """Independent robust first-order fit of each horizontal scan line; returns (flattened, background)."""
    image = np.asarray(image, dtype=float)
    ny, nx = image.shape
    x = np.linspace(-1, 1, nx)
    background = np.full_like(image, np.nan)
    for i, line in enumerate(image):
        valid = np.isfinite(line)
        if valid.sum() < 3:
            continue
        mask = valid.copy()
        for _ in range(FLATTEN_ITERATIONS):
            a, b = np.polyfit(x[mask], line[mask], 1)
            residual = line - (a * x + b)
            center = np.median(residual[mask])
            scale = 1.4826 * np.median(np.abs(residual[mask] - center))
            if scale <= 0 or not np.isfinite(scale):
                break
            new_mask = valid & (np.abs(residual - center) <= FLATTEN_SIGMA * scale)
            if new_mask.sum() < 3 or np.array_equal(mask, new_mask):
                break
            mask = new_mask
        a, b = np.polyfit(x[mask], line[mask], 1)
        background[i] = a * x + b
    return image - background, background


def _fill_for_fft(image):
    data = np.asarray(image, dtype=float).copy()
    invalid = ~np.isfinite(data)
    if invalid.all():
        raise ValueError("Image contains no finite data.")
    x = np.arange(data.shape[1])
    for i in np.flatnonzero(invalid.any(axis=1)):
        good = ~invalid[i]
        if good.any():
            data[i, ~good] = np.interp(x[~good], x[good], data[i, good])
        else:
            data[i] = 0
    return data, invalid


def adaptive_fourier(image):
    """Estimate excess horizontal power in the noise bands and attenuate only those bands."""
    data, invalid = _fill_for_fft(image)
    ny, nx = data.shape
    valid_rows = (~invalid).mean(axis=1) >= 0.9
    if not valid_rows.any():
        raise ValueError("No rows with at least 90% valid pixels for FFT estimation.")
    low, high = np.percentile(data[~invalid], [5, 85])
    diagnostic = np.clip(data[valid_rows], low, high)
    diagnostic -= np.median(diagnostic, axis=1, keepdims=True)
    fft_diagnostic = np.fft.rfft(diagnostic * np.hanning(nx)[None, :], axis=1)
    frequencies = np.fft.rfftfreq(nx)
    power = gaussian_filter1d(np.median(np.abs(fft_diagnostic) ** 2, axis=0), 2)
    eps = max(np.max(power) * 1e-15, np.finfo(float).tiny)
    window = min(BACKGROUND_WINDOW, power.size if power.size % 2 else power.size - 1)
    background_power = percentile_filter(power, percentile=BACKGROUND_PERCENTILE, size=max(1, window), mode="reflect")
    background_power = np.maximum(gaussian_filter1d(background_power, 5), eps)
    transmission = np.ones_like(power)
    for fmin, fmax in NOISE_BANDS:
        mask = (frequencies >= fmin) & (frequencies <= fmax)
        ratio = np.sqrt(background_power[mask] / np.maximum(power[mask], eps))
        ratio = np.clip(ratio, MIN_TRANSMISSION, 1)
        transmission[mask] = 1 - STRENGTH * (1 - ratio)
    transmission = np.clip(gaussian_filter1d(transmission, FILTER_SMOOTHING), MIN_TRANSMISSION, 1)
    transmission[0] = 1
    padding = min(PADDING, nx - 1)
    padded = np.pad(data, ((0, 0), (padding, padding)), mode="reflect")
    fp = np.fft.rfftfreq(padded.shape[1])
    hp = np.interp(fp, frequencies, transmission)
    filtered = np.fft.irfft(np.fft.rfft(padded, axis=1) * hp[None, :], n=padded.shape[1], axis=1)
    filtered = filtered[:, padding:padding + nx].copy()
    filtered[invalid] = np.nan
    return filtered


def load_and_filter(path, channel="height_trace"):
    """Read a .jpk-qi-image with AFMReader; row flatten + adaptive FFT filter. Returns (image_nm, pixel_nm)."""
    from AFMReader.jpk import load_jpk

    scan = load_jpk(file_path=Path(path), channel=channel)
    raw = np.asarray(scan.image, dtype=float)
    flat, _ = flatten_horizontal(raw)
    return adaptive_fourier(flat), float(scan.pixel_to_nanometre_scaling)


def column_row_background(img, thr=1.0, iters=3):
    """Alternating column / row medians of the background pixels (< thr above the current estimate).

    Removes the column sag (2-5 nm over the first ~100 px) that the per-row flatten cannot remove.
    """
    img = np.asarray(img, float)
    col = np.zeros(img.shape[1]); row = np.zeros(img.shape[0])
    for _ in range(iters):
        res = img - col[None, :] - row[:, None]
        col = col + np.nanmedian(np.where(res < thr, res, np.nan), axis=0)
        res = img - col[None, :] - row[:, None]
        row = row + np.nanmedian(np.where(res < thr, res, np.nan), axis=1)
    return col, row


def detect_bad_rows(image, window=21, threshold=6, expand=2):
    ref = ndi.median_filter(image, size=(window, 1), mode="reflect")
    scores = np.nanmedian(np.abs(image - ref), axis=1)
    centre = np.nanmedian(scores)
    mad = np.nanmedian(np.abs(scores - centre))
    limit = centre + threshold * 1.4826 * mad
    rows = set()
    for r in np.where(scores > limit)[0]:
        rows.update(range(max(0, r - expand), min(len(scores), r + expand + 1)))
    return np.array(sorted(rows), dtype=int)


def interpolate_bad_bands(image, bad_rows, support=10):
    """Column-wise natural cubic spline across each band of bad rows; returns (image, repaired_mask)."""
    out = np.asarray(image, float).copy()
    mask = np.zeros(out.shape, bool)
    if len(bad_rows) == 0:
        return out, mask
    ny = out.shape[0]
    is_bad = np.zeros(ny, bool)
    is_bad[bad_rows] = True
    for band in np.split(bad_rows, np.where(np.diff(bad_rows) > 1)[0] + 1):
        s, e = band[0], band[-1]
        above = np.where(~is_bad[:s])[0][-support:]
        below = np.where(~is_bad[e + 1:])[0][:support] + e + 1
        nb = np.concatenate([above, below])
        if len(above) < 2 or len(below) < 2:
            continue  # band at the image edge: left as is (objects there get flagged)
        z = np.nan_to_num(out[nb], nan=np.nanmedian(out))
        new = CubicSpline(nb, z, axis=0, bc_type="natural")(band)
        out[band] = np.clip(new, z.min(axis=0), z.max(axis=0))
        mask[band] = True
    return out, mask


def recentre_baseline(image, bg_max=1.5, bin_width=0.05):
    """Shift so the substrate mode is 0 nm; returns (image, sigma_noise, mode).

    Mode = histogram peak among pixels below `bg_max`; noise sigma from the MAD of the pixels below the mode.
    """
    px = image[np.isfinite(image) & (image < bg_max)]
    counts, edges = np.histogram(px, bins=np.arange(px.min(), px.max() + bin_width, bin_width))
    counts = ndi.gaussian_filter1d(counts.astype(float), 2)
    mode = 0.5 * (edges[np.argmax(counts)] + edges[np.argmax(counts) + 1])
    shifted = image - mode
    below = shifted[np.isfinite(shifted) & (shifted < 0)]
    sigma = 1.4826 * np.median(np.abs(below - np.median(below)))
    return shifted, float(sigma), float(mode)


def preprocess(path, channel="height_trace", cache_dir=None):
    """Full chain. Returns dict(image, px_nm, recon_mask, bad_rows, sigma, mode).

    `cache_dir`: optional folder where the (slow) flattened + filtered image is stored as .npz.
    """
    cache = None
    if cache_dir is not None:
        Path(cache_dir).mkdir(parents=True, exist_ok=True)
        cache = Path(cache_dir) / (Path(path).stem + "_filtered.npz")
    if cache is not None and cache.exists():
        d = np.load(cache); filtered, px_nm = d["filtered"], float(d["px_nm"])
    else:
        filtered, px_nm = load_and_filter(path, channel)
        if cache is not None:
            np.savez_compressed(cache, filtered=filtered, px_nm=px_nm)
    col, row = column_row_background(filtered)
    corrected = filtered - col[None, :] - row[:, None]
    bad_rows = detect_bad_rows(corrected)
    repaired, recon_mask = interpolate_bad_bands(corrected, bad_rows)
    final, sigma, mode = recentre_baseline(repaired)
    return dict(image=final, px_nm=px_nm, recon_mask=recon_mask, bad_rows=bad_rows, sigma=sigma, mode=mode)
