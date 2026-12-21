"""Parameter sets and rules used for the exported CSV files."""
from dataclasses import replace

from .segmentation import Params

# Standard thresholds ("clean" tables, E-object table): well-formed objects only.
PARAMS_STANDARD = Params(
    object_p95_min=2.5,    # nm, minimum 95th-percentile height of an object
    min_area_nm2=50.0,
    min_axis_nm=8.0,       # a centreline shorter than this flags the object as `short_axis`
    b_peak=3.5,
    b_prom=1.9,            # nm, a B must stand this far above the median height of its object
    b_sigma=0.7,
    min_b_area_nm2=8.0,
    b_saddle=0.5,
)

# Relaxed thresholds ("all" tables): also keeps small and low spots.
PARAMS_RELAXED = replace(PARAMS_STANDARD, object_p95_min=1.8, min_area_nm2=15.0, min_extent_nm=4.0, material_threshold=1.2)

# Tall AND wide round objects are aggregates, never analysed.
AGGREGATE_HEIGHT_NM = 12.0
AGGREGATE_AREA_NM2 = 400.0

# Folder name -> sample label (other folder names are used as they are, without the leading "export ").
SAMPLE_LABELS = {
    "export P1 short": "short",
    "export p1 long": "long",
    "export P1log 50uM": "long 50 µM",
    "export P1log 50uM qPBIOAC": "50 µM qPBIOAC",
}
