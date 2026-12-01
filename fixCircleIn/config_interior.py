"""Discretizations and output times used for the moving-circle figures."""

LEVELS = {64: 0.1, 128: 0.025, 256: 0.00625, 512: 0.0015625, 1024: 0.000390625}
T_FINAL = 2.0
SAVE_INTERVAL = 0.1
TARGET_TIMES = tuple(round(i * 0.2, 1) for i in range(1, 11))
DIAGNOSTIC_GRID = 512
DIAGNOSTIC_TIMES = (0.2, 0.8, 1.4, 2.0)
SUITE_DIR = "conv_simultaneous"
SUMMARY_FILE = "simultaneous_summary.json"


def run_name(nx):
    return f"run_{list(LEVELS).index(nx) + 1:02d}_nx{nx}"
