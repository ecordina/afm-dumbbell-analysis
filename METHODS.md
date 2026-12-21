# Materials and methods: pooled topology and B/E height tables

**Images.** AFM height images (JPK QI mode, channel `height_trace`) of ARQ dumbbell objects were exported from the JPK software
as `.jpk-qi-image` files and read with AFMReader [5] (`jpk.load_jpk`); heights are the JPK *calibrated height* (0.766 x nominal height), in nm.
The tables cover the ten images acquired in 2026 (2.0 or 2.5 µm fields, 1024 x 1024 px, 1.95 or 2.44 nm per pixel).
The exports hold raw heights, so all processing below is done in Python 3.12 with NumPy [1], SciPy [2], scikit-image [3] and pandas [4];
the JPK processing recipe stored in the files is not used.

**Preprocessing.** Each scan line was flattened with a robust first-order fit (NumPy `polyfit`, iterative 2.5-sigma clipping), periodic scan noise was
attenuated with an adaptive Fourier filter (NumPy `fft`; power-spectrum smoothing with SciPy `ndimage.gaussian_filter1d` and `percentile_filter`) acting only on the
noise bands (0.24-0.34 and 0.37-0.47 cycles/px), and the residual column/row background (a 2-5 nm column sag over the first ~100 px) was removed
by alternating column and row medians of the background pixels (NumPy `nanmedian`). Bad scan lines were detected against a running median of
neighbouring lines (SciPy `ndimage.median_filter`), replaced by a column-wise cubic spline (SciPy `interpolate.CubicSpline`) and kept in a mask.
The substrate mode, taken from a smoothed histogram of the low pixels (SciPy `ndimage.gaussian_filter1d`), was set to 0 nm. No despiking
and no smoothing of the data used for measurements; the 3x3 median filter appears only in display figures, not in these tables.

**Segmentation.** Objects are connected regions (SciPy `ndimage.label`, 8-connectivity) of the lightly smoothed image (SciPy `ndimage.gaussian_filter`, 0.7 px)
above 1.5 nm that have a bounding box of at least 8 nm, an area of at least 50 nm2 and a 95th-percentile height of at least 2.5 nm
(*standard* thresholds); bounding boxes and per-object pixels were obtained with `ndimage.find_objects`. A second, *relaxed* set (1.2 nm, 4 nm,
15 nm2, 1.8 nm) also keeps small and low spots. Tall and wide round objects (peak > 12 nm and area > 400 nm2) are treated as defects and are excluded.

**B and E segments.** B (bump) regions are the basins of height maxima of the smoothed image (SciPy `ndimage.gaussian_filter`, 0.8 px) found with
h-maxima seeds (0.5 nm saddle; scikit-image `morphology.h_maxima`) and a watershed (scikit-image `segmentation.watershed`); a peak must stand at least 1.9 nm
above the median height of its object, and the footprint is the part of the basin above the half-maximum between that median and the peak.
B regions of at least 8 nm2 are kept; a region longer than twice the reference B length (major axis from scikit-image `measure.regionprops`) is divided into
equal parts along its major axis (B's are stereotyped). Each object is read along its centreline, the longest path of its skeleton
(scikit-image `morphology.skeletonize`; shortest paths with SciPy `sparse.csgraph.dijkstra`); the sequence of B
and non-B runs gives its class, with E (end segment) for the non-B parts, written so that a sequence and its reverse are the same class
(E, BE, EBE, B, BEB ...). Objects are *clean* when none of the flags (touching the image edge, containing repaired rows, branched,
holes (`ndimage.binary_fill_holes`), centreline shorter than 8 nm, B off the axis or re-entered) applies.
Tables and histograms were built with pandas and NumPy (`histogram`).

**Tables.**
- `topology_class_histogram_2026_clean.csv` / `_all.csv`: number of objects per class pooled over the ten images (clean: standard thresholds and
  clean objects only; all: relaxed thresholds, every object that is not a defect, flagged ones included).
- `B_height_histogram_2026_clean.csv` / `_all.csv`: histogram (0.5 nm bins) of the peak height of every B that lies on the centreline of an object
  with exactly one B, same selection as above. `B_heights_raw_values_*.csv` lists the individual values.
- `E_objects_heights_2026.csv`: every object of class E (no B), standard thresholds, with the maximum, 95th-percentile, median and mean height
  of its pixels, length, width and area; `quality` is `clean` or `flagged`.

**Limits.** The B/E assignment rests on a prominence criterion and has not been validated against manual annotation. Objects are only a
few pixels wide, so lengths and diameters are inflated by tip broadening; heights are less affected. Images differ in typical B height
and width, so pooled histograms mix those differences. Heights would be 1.30 times larger in nominal height units.

**References.**
1. Harris, C.R. et al. Array programming with NumPy. *Nature* 585, 357-362 (2020). doi:10.1038/s41586-020-2649-2
2. Virtanen, P. et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods* 17, 261-272 (2020). doi:10.1038/s41592-019-0686-2
3. van der Walt, S. et al. scikit-image: image processing in Python. *PeerJ* 2, e453 (2014). doi:10.7717/peerj.453
4. McKinney, W. Data structures for statistical computing in Python. *Proceedings of the 9th Python in Science Conference*, 56-61 (2010). doi:10.25080/Majora-92bf1922-00a
5. AFMReader, AFM-SPM, https://github.com/AFM-SPM/AFMReader (version 0.0.8).
