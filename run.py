"""Local, offline build. Each computation starts with fresh Python module state."""

import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
ANALYSIS = ROOT / "analysis"
RESULTS = [
    "arrays",
    "air_check",
    "izh_geometry",
    "pressure_repeat",
    "reproduce",
    "bands",
    "regional/public_check",
    "regional/control_check",
    "regional/additional_check",
    "regional/divs_compare",
    "regional/regional",
    "yields/paper",
    "weather",
    "stations",
    "summary",
]
FIGURES = [
    "plots/receivers",
    "plots/chronology",
    "regional/location_figure",
    "plots/bprime",
    "plots/pulse_comparison",
]
LEGACY_FIGURES = (
    "timeline",
    "arrivals",
    "avala-pairs",
    "travel-times",
    "bprime",
    "bprime-waveforms",
    "location",
    "sequence",
    "avala-timing",
    "divs-windows",
    "repeats",
    "divs-bands",
)
# Check the old header as well as the name before removing generated tables.
LEGACY_TABLES = {
    "array_bands": "packet,band_Hz,seconds,hypothesis,",
    "array_lags": "packet,band_Hz,seconds,hypothesis,",
    "array_recovery": "packet,center_CET,target,start_CET,",
    "opposite_lags": "measure,group,AVAS_s,TEKS_s,",
    "packet_vrss": "event,column,column_from_expected,",
    "relative_size": "group,n,B_minus_j_ML,p025,p975,",
    "seismic/public_exclusions": "station,reason\n",
    "station_gate": "period,shape,grid_shift_s,A_scale,trials,recovered_no_gate,",
    "timing": "group,stations,median_s,MAD_s,",
}
TIMING_TABLES = (
    "origins",
    "station_pairs",
    "chronology",
    "seismic/public_targets",
)
FIGURE_TABLES = (
    "chart_primary",
    "avala_pairs",
    "divs_pairs",
    "regional_fits",
    "regional_stations",
    "airwave_check",
    "array_geometry",
    "packet_offsets",
    "yields/pressure_picks",
) + TIMING_TABLES


def require_tables(names, action):
    for name in names:
        if not (ROOT / "results" / f"{name}.csv").is_file():
            sys.exit(f"Missing results/{name}.csv. Run make results before {action}.")


def remove_legacy_figures():
    """Only retire old generated PDFs after all current plotting scripts succeed."""
    folder = ROOT / "figures"
    if folder.is_symlink():
        return
    for name in LEGACY_FIGURES:
        path = folder / f"{name}.pdf"
        if path.is_file() and not path.is_symlink():
            path.unlink()


def remove_legacy_tables():
    folder = ROOT / "results"
    if folder.is_symlink():
        return
    for name, header in LEGACY_TABLES.items():
        path = folder / f"{name}.csv"
        if path.parent.is_symlink() or path.is_symlink() or not path.is_file():
            continue
        with path.open(encoding="utf-8", errors="replace") as stream:
            matches = stream.readline().startswith(header)
        if matches:
            path.unlink()


def run(target):
    if target == "web":
        require_tables(FIGURE_TABLES + ("delay_divs",), "exporting the web pages")
        scripts = [ROOT / "web/export.py", ROOT / "web/pictures.py"]
    else:
        if target == "figures":
            require_tables(FIGURE_TABLES, "plotting figures")
        directories = ("results/seismic", "results/yields") if target == "results" else ("figures",)
        for directory in directories:
            (ROOT / directory).mkdir(parents=True, exist_ok=True)
        scripts = [ANALYSIS / (n + ".py") for n in (RESULTS if target == "results" else FIGURES)]
    env = os.environ.copy()
    paths = [ANALYSIS, ANALYSIS / "regional", ANALYSIS / "plots"]
    env["PYTHONPATH"] = os.pathsep.join(
        [str(p) for p in paths] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])
    )
    env.update(
        MPLBACKEND="Agg",
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONUTF8="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    env.pop("PYTHONOPTIMIZE", None)
    with TemporaryDirectory() as tmp:
        env["MPLCONFIGDIR"] = tmp
        for script in scripts:
            print("  " + str(script.relative_to(ROOT)), flush=True)
            result = subprocess.run(
                [sys.executable, "-B", str(script)],
                env=env,
                cwd=ROOT,
                stdout=subprocess.PIPE,
                text=True,
            )
            if result.returncode or env.get("VERBOSE"):
                print(result.stdout, end="")
            if result.returncode:
                sys.exit(result.returncode)
    if target == "results":
        remove_legacy_tables()
    elif target == "figures":
        remove_legacy_figures()


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("results", "figures", "web"):
        sys.exit("Usage: python run.py {results|figures|web}")
    run(sys.argv[1])
