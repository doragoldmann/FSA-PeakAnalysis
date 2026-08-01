"""
FSA fragment analysis converter.

Processes ABI .fsa files using the Applied Biosystems LIZ 600 size standard.
Detects fluorescent sample peaks, calibrates fragment size, calculates peak
areas, and exports results as a CSV file and png plot.

Author: Dora Goldmann
Date: 2026.08.01.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from Bio import SeqIO
from scipy.interpolate import interp1d
from scipy.integrate import trapezoid
from scipy.signal import find_peaks

# ---------------- CONFIG ----------------

IN_FILE = r"sample.fsa"

OUT_FILE = "fragments.csv"         # set None for no CSV output

OUT_PLOT = "electropherogram.png"  # set None for no plot output

# Dyes to analyse (excluding LIZ which is used for sizing only)
SAMPLE_DYES = ["6-FAM", "VIC", "NED", "PET"]

# Dyes to include in the electropherogram plot
PLOT_DYES = ["6-FAM", "VIC", "LIZ", "NED", "PET"]

# Expected fragment sizes (bp) for Applied Biosystems LIZ 600 size standard
LIZ_FRAGMENTS = [
    20, 40, 60, 80, 100, 114, 120, 140, 160, 180,
    200, 214, 220, 240, 250, 260, 280, 300, 314,
    320, 340, 360, 380, 400, 414, 420, 440, 460,
    480, 500, 514, 520, 540, 560, 580, 600
]

DYE_CHANNELS = {
    "6-FAM": "DATA1",
    "VIC":   "DATA2",
    "NED":   "DATA3",
    "PET":   "DATA4",
    "LIZ":   "DATA205"
}

PLOT_COLORS = {
    "6-FAM": "blue",
    "VIC":   "green",
    "NED":   "orange",
    "PET":   "red",
    "LIZ":   "black"
}

# ---------------- HELPERS ----------------

def detect_sample_peaks(trace, height=200, distance=6, prominence=100):
    peaks, _ = find_peaks(trace, height=height, distance=distance, prominence=prominence)
    return peaks


def calculate_baseline(trace, lo, hi):
    """
    Determines the baseline for AUC integration between scan lo and hi.
    Uses second valleys beyond each boundary to anchor the baseline,
    taking the minimum of the boundary and the second valley on each side.
    Boundary is considered 'high' if it exceeds 20% of the peak height.
    - One side high      → flat baseline at the lower boundary value
    - Otherwise          → slanted baseline between the two estimated values
    """
    peak_height = np.max(trace[lo:hi + 1])
    n = len(trace)

    # Search outward until the next valley is found.
    def find_next_valley(pos, direction):
        while 0 <= pos + direction < n:
            if trace[pos + direction] < trace[pos]:
                break
            pos += direction
        while 0 <= pos + direction < n:
            if trace[pos + direction] > trace[pos]:
                break
            pos += direction
        return pos

    left_base  = min(trace[lo], trace[find_next_valley(lo, -1)])
    right_base = min(trace[hi], trace[find_next_valley(hi, +1)])

    left_high  = left_base  > peak_height * 0.2
    right_high = right_base > peak_height * 0.2

    if left_high and not right_high:
        return np.full(hi - lo + 1, right_base)

    if right_high and not left_high:
        return np.full(hi - lo + 1, left_base)

    return np.linspace(left_base, right_base, hi - lo + 1)


def auc(trace, center, shallow_threshold=0.3, max_rises=2):
    """
    Calculates the area under the curve for a peak centred at 'center'.
    Boundary detection walks outward from the peak centre, stopping at:
    - A valley below 30% of peak height (deep_cutoff) — the only hard stop
    - A valley with no recovery (no rising scans beyond it)
    - A valley where the trace is still rising after recovery (real neighbour peak)
    Shallow valleys between overlapping peaks are skipped if the trace recovers.
    """
    n = len(trace)
    peak_height = trace[center]
    deep_cutoff = peak_height * shallow_threshold

    def find_boundary(start, direction):
        pos = start
        while True:
            nxt = pos + direction
            if nxt < 1 or nxt >= n - 1:
                return pos

            is_valley = (
                trace[nxt] <= trace[nxt - 1] and
                trace[nxt] <= trace[nxt + 1] and
                not (trace[nxt] == trace[nxt - 1] and trace[nxt] == trace[nxt + 1])
            )

            if is_valley:
                if trace[nxt] < deep_cutoff:
                    return nxt

                rises = 0
                for k in range(1, max_rises + 1):
                    a = nxt + direction * k
                    if a < 0 or a >= n:
                        break
                    if trace[a] > trace[a - direction]:
                        rises += 1
                    else:
                        break

                if rises == 0:
                    return nxt

                after = nxt + direction * (rises + 1)
                if after < 0 or after >= n:
                    return nxt

                if trace[after] < trace[after - direction]:
                    pos = nxt
                    continue
                else:
                    return nxt

            pos = nxt

    left  = find_boundary(center, direction=-1)
    right = find_boundary(center, direction=+1)

    lo = min(left, right, center)
    hi = max(left, right, center)

    baseline = calculate_baseline(trace, lo, hi)
    auc_val  = trapezoid(trace[lo:hi + 1] - baseline)

    return auc_val, lo, hi


def remove_ladder_artifacts(peaks, liz_fragments):
    """
    Iteratively removes artifact peaks from the LIZ ladder by finding
    the peak whose removal gives the best least-squares linear fit
    between remaining peaks and known fragment sizes.
    Stops when the number of detected peaks matches the expected ladder size.
    """
    peaks     = list(peaks)
    fragments = np.array(liz_fragments)

    while len(peaks) > len(fragments):
        best_score  = np.inf
        best_remove = None

        for i in range(len(peaks)):
            candidate          = np.array(peaks[:i] + peaks[i + 1:])[:len(fragments)]
            slope, intercept   = np.polyfit(candidate, fragments, 1)
            residuals          = fragments - (slope * candidate + intercept)
            score              = np.sum(residuals ** 2)
            if score < best_score:
                best_score  = score
                best_remove = i

        print(f"Removing ladder artifact at scan {peaks[best_remove]}")
        peaks.pop(best_remove)

    return np.array(peaks)


def merge_peaks(df, trace_dict):
    """
    Merges adjacent peaks that are likely the same fragment:
    - Within 0.9 bp AND valley drop < 70% (close peaks with shallow valley)
    - Within 1.6 bp AND valley drop < 20% (slightly further but very shallow valley)
    AUC of the merged region is recalculated using calculate_baseline.
    scan_start, scan_end, bp_start and bp_end represent the merged region.
    The dominant peak (higher AUC) provides the size_bp.
    """

    merged_rows = []
    for dye in df["dye"].unique():
        sub   = df[df["dye"] == dye].sort_values("size_bp").reset_index(drop=True)
        trace = trace_dict[dye]
        skip  = set()

        i = 0
        while i < len(sub):
            if i in skip:
                i += 1
                continue

            current = sub.iloc[i].to_dict()

            while i + 1 < len(sub) and (i + 1) not in skip:
                next_row = sub.iloc[i + 1]

                bp_diff      = abs(current["size_bp"] - next_row["size_bp"])
                p1_scan      = int(current["scan"])
                p2_scan      = int(next_row["scan"])
                valley        = np.min(trace[p1_scan:p2_scan + 1])
                smaller_peak  = min(trace[p1_scan], trace[p2_scan])
                drop          = (smaller_peak - valley) / smaller_peak if smaller_peak != 0 else 1.0

                if (bp_diff <= 0.9 and drop < 0.7) or (bp_diff <= 1.6 and drop < 0.2):
                    merged_scan_start = int(min(current["scan_start"], next_row["scan_start"]))
                    merged_scan_end = int(max(current["scan_end"],   next_row["scan_end"]))
                    bp_start = min(current["bp_start"], float(next_row["bp_start"]))
                    bp_end   = max(current["bp_end"],   float(next_row["bp_end"]))

                    baseline = calculate_baseline(trace, merged_scan_start, merged_scan_end)
                    total_auc = trapezoid(trace[merged_scan_start:merged_scan_end + 1] - baseline)

                    if next_row["auc"] > current["auc"]:
                        current = next_row.to_dict()

                    current["auc"]      = total_auc
                    current["scan_start"] = merged_scan_start
                    current["scan_end"]   = merged_scan_end
                    current["bp_start"]   = bp_start
                    current["bp_end"]     = bp_end
                    skip.add(i + 1)
                    i += 1
                else:
                    break

            merged_rows.append(current)
            i += 1

    return pd.DataFrame(merged_rows).sort_values(["dye", "size_bp"]).reset_index(drop=True)

def plot_electropherogram(plot_data, x_axis=None):
    """
    Plots electropherogram traces.

    Parameters:
        plot_data: list of dictionaries containing dye names and traces
        x_axis: function converting scan numbers to fragment sizes
    """

    plt.figure(figsize=(14, 4))

    for item in plot_data:
        dye = item["dye"]
        trace = item["trace"]

        if dye not in PLOT_DYES:
            continue

        scans = np.arange(len(trace))
        sizes = x_axis(scans) if x_axis else scans

        plt.plot(
            sizes,
            trace,
            color=PLOT_COLORS[dye],
            label=dye
        )

    plt.xlabel("Fragment size (bp)" if x_axis else "Scan")
    plt.ylabel("RFU")
    plt.title("Electropherogram")

    if x_axis:
        plt.xlim(0, 700)

    plt.legend()
    plt.tight_layout()
    if OUT_PLOT is not None:
        plt.savefig(OUT_PLOT, dpi=150, bbox_inches="tight")
    plt.show()


# ---------------- MAIN ANALYSIS ----------------
def analyze_fsa(fsa_file, dyes=None):
    if dyes is None:
        dyes = SAMPLE_DYES

    record = SeqIO.read(fsa_file, "abi")
    abif   = record.annotations["abif_raw"]

    rows      = []
    plot_data = []

    # ---- LIZ TRACE ----
    liz_trace = np.asarray(abif[DYE_CHANNELS["LIZ"]])

    peaks, props   = find_peaks(liz_trace, height=50, distance=10)
    peak_heights   = props["peak_heights"]
    median_height  = np.median(peak_heights)
    large_threshold = median_height * 4
    early_limit    = int(len(liz_trace) * 0.2)
    large_peaks    = peaks[(peak_heights > large_threshold) & (peaks < early_limit)]

    ladder_start = large_peaks[-1] + 60 if len(large_peaks) > 0 else 0

    strong_liz_signal = liz_trace[liz_trace > 100]

    if len(strong_liz_signal) == 0:
        raise RuntimeError("LIZ signal too weak or missing")

    median_liz = np.median(strong_liz_signal)
    min_rfu_liz = median_liz * 0.2

    liz_peaks, _ = find_peaks(
        liz_trace[ladder_start:],
        height=min_rfu_liz,
        distance=10,
        prominence=20
    )
    liz_peaks += ladder_start
    liz_peaks  = remove_ladder_artifacts(liz_peaks, LIZ_FRAGMENTS)

    if len(liz_peaks) != len(LIZ_FRAGMENTS):
        raise RuntimeError(
            f"Ladder detection returned {len(liz_peaks)} peaks, expected {len(LIZ_FRAGMENTS)}"
    )

    liz_bp = np.array(LIZ_FRAGMENTS)


    # ---- EXTEND SIZE MAP TO 0 bp ----
    x     = liz_peaks
    y     = liz_bp
    slope = (y[1] - y[0]) / (x[1] - x[0])
    x0    = x[0] - (y[0] / slope)

    x_ext = np.insert(x, 0, x0)
    y_ext = np.insert(y, 0, 0)

    size_map = interp1d(
        x_ext, y_ext,
        kind="linear",
        bounds_error=False,
        fill_value="extrapolate"
    )

    # ---- SAMPLE DYES ----
    for dye in dyes:
        trace = np.asarray(abif[DYE_CHANNELS[dye]])
        peaks = detect_sample_peaks(trace)

        plot_data.append({"dye": dye, "trace": trace, "peaks": peaks})

        for p in peaks:
            auc_val, scan_start, scan_end = auc(trace, p)
            rows.append({
                "dye":        dye,
                "scan":       p,
                "scan_start": scan_start,
                "scan_end":   scan_end,
                "size_bp":    float(size_map(p)),
                "bp_start":   float(size_map(scan_start)),
                "bp_end":     float(size_map(scan_end)),
                "auc":        auc_val,
            })

    # store LIZ trace for plotting even though it's not analysed as a sample dye
    plot_data.append({"dye": "LIZ", "trace": liz_trace, "peaks": liz_peaks})

    df = pd.DataFrame(rows).sort_values(["dye", "size_bp"])
    df = df[df["size_bp"] > 0].reset_index(drop=True)

    return df, plot_data, size_map, liz_trace, liz_peaks


# ---------------- RUN ----------------

if __name__ == "__main__":

    try:
        df, plot_data, size_map, liz_trace, liz_peaks = analyze_fsa(IN_FILE)
        trace_dict = {item["dye"]: item["trace"] for item in plot_data}
        df = merge_peaks(df, trace_dict)
        print(df.to_string())
        df.to_csv(OUT_FILE, index=False)
        x_axis = size_map  # plot in bp
    except RuntimeError as e:
        print(f"Analysis failed: {e}")
        print("Plotting raw traces by scan number instead.")
        record = SeqIO.read(IN_FILE, "abi")
        abif   = record.annotations["abif_raw"]
        plot_data = [
            {"dye": dye, "trace": np.asarray(abif[DYE_CHANNELS[dye]])}
            for dye in PLOT_DYES if dye in DYE_CHANNELS
        ]
        x_axis = None  # plot in scans

    plot_electropherogram(
        plot_data,
        x_axis=x_axis,
    )