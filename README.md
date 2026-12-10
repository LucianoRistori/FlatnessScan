# FlatnessScan

**Author:** Luciano Ristori  
**Date:** October 2025  

---

## Overview

`FlatnessScan` analyzes CMM (Coordinate Measurement Machine) surface measurements to determine the flatness of a scanned surface.  
It fits a plane to the measured points, computes residuals (ΔZ, ΔR), and generates histograms and 2D color maps using ROOT.

**Versioning:** the version is the Git tag of this repository, taken at build
time with `git describe --tags --always --dirty` (for example `v2.1.1-9-gd2488eb`
means 9 commits after tag `v2.1.1`; a `-dirty` suffix means uncommitted changes).
The version of `common` is recorded the same way. Both are printed at the top
of every run's `.log` and stored in the `.root` file as `FlatnessScanVersion`
and `CommonVersion`. Build with `make` so these get filled in.

The program integrates with the shared `common` module, which now provides unified point handling and optional label support.

---

## Features

- Reads 3D point data files (`X Y Z` or `label X Y Z`, with optional CSV format)
- Fits a plane using Minuit2 minimization
- Computes residuals and flatness statistics (mean, sigma)
- Produces ROOT histograms and 2D color maps
- Compatible with labeled point data via `common v1.2.1`

---

## Dependencies

- **common module:** v1.2.1  
  Provides the `Points` structure and `readPoints()` function with label and CSV support  
  (Tag: `v1.2.1` in the `common` repository)

- **ROOT Framework:** v6.30+  
  Required for histogramming and visualization  
  [https://root.cern](https://root.cern)

- **C++17 compiler (clang++)**

---

## Build Instructions

```bash
make clean
make

---

## Results table

`makeResultsTable.py` collects the results of many scans into one table:

```bash
python3 makeResultsTable.py /path/to/_Results ["Title"]
```

It reads the `.log` of every run folder (`<Plank><Top|Bottom>Scan_<YYYYMMDDhhmmss>_<N>`)
and writes `FlatnessSummary.csv`, `FlatnessSummary.pdf` (printable) and
`FlatnessSummary.html` (each result links to that scan's `_summary.png`) into the
results folder. Requires matplotlib.
