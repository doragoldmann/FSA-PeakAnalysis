# FSA-PeakAnalysis

A Python tool for processing ABI Fragment Analysis (`.fsa`) files.

This script detects fluorescent fragment peaks, calibrates fragment sizes using the ABI LIZ 600 size standard, calculates peak areas, and exports fragment information to CSV. It also generates electropherogram plots.

## Requirements

* Python 3.9 or newer
* ABI `.fsa` fragment analysis files
* LIZ 600 size standard data

Install required Python packages:

```bash
pip install -r requirements.txt
```

## Usage

1. Place your `.fsa` file in the project folder.

2. Update the input/output settings and the dyes to analyze and plot in `FSA-PeakAnalysis.py`:

```python
IN_FILE = "sample.fsa"
OUT_FILE = "fragments.csv"
OUT_PLOT = "electropherogram.png"
SAMPLE_DYES = ["6-FAM", "VIC", "NED", "PET"]          # dyes to analyse
PLOT_DYES   = ["6-FAM", "VIC", "NED", "PET", "LIZ"]   # dyes to include in plot
```

3. Run:

```bash
python FSA-PeakAnalysis.py
```

The script will generate:

* a CSV file containing detected fragments
* an electropherogram plot

## Output

The CSV output includes:

| Column        | Description                               |
| ------------- | ----------------------------------------- |
| `dye`         | Fluorescent dye channel                   |
| `scan`        | Peak position in electrophoresis scans    |
| `scan_start`  | Scan index of left boundary               |
| `scan_end`    | Scan index of right boundary              |
| `size_bp`     | Fragment size in base pairs               |
| `bp_start`    | Left boundary in base pairs               |
| `bp_end`      | Right boundary in base pairs              |
| `auc`         | Area under the curve (baseline-corrected) |

## How It Works

**LIZ 600 ladder detection:**

* Identifies the dye front peaks early in the trace and sets a start point for ladder detection
* Detects ladder peaks using a dynamic RFU threshold (20% of median ladder peak height)
* Removes artifact peaks using an iterative least-squares fitting approach
* Builds a linear interpolation size map from scan position to base pairs

**Peak Detection:**

Sample dye peaks are detected using `scipy.signal.find_peaks` with configurable height, distance, and prominence thresholds.

**Boundary Detection:**

For each detected peak, boundaries are found by walking outward from the peak centre and stopping at:
* A valley below 30% of the peak height
* A valley with no recovery on the other side

**Baseline Calculation:**

The baseline for AUC integration is determined by looking one valley further out beyond each boundary, taking the lower of the two valleys as the baseline for the given side.

* If one side is above 20% → flat baseline at the lower side
* Otherwise → slanted line between the two boundary values

**Adjacent peaks are merged if:**

* Within 0.9 bp and valley drop < 70%, or
* Within 1.6 bp and valley drop < 20%

The AUC of the merged region is recalculated as a single peak.

## Notes and limitations

* The current implementation is optimized for ABI files using the **LIZ 600 size standard**.
* Tested on standard capillary electrophoresis fragment analysis data.
* Detection thresholds may require adjustment depending on sample quality and experimental conditions.
* The tool is intended for research and exploratory data analysis.

## Background

Fragment analysis data often requires manual interpretation of electropherograms and careful peak boundary selection, especially when peaks overlap. This project was developed to explore automated fragment detection and quantification from ABI `.fsa` files.