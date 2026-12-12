"""Regenerate every committed figure and its machine-readable results.

    dm-radon reproduce --output figures            # full precision (tens of minutes)
    dm-radon reproduce --output results/quick --quick   # smoke test (about a minute)
"""

from dataclasses import replace
import json
from pathlib import Path
import platform
import time

import matplotlib
import numpy as np

from . import __version__
from .figures import plot_annual, plot_flow_maps, plot_isotropy, plot_readout, plot_validation
from .studies import (Benchmark, study_annual, study_isotropy, study_maps, study_readout,
                      study_validation)


def _jsonable(value):
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items() if k != "grid"}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, (np.floating, float)):
        return None if not np.isfinite(value) else float(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    return value


def run(output, quick=False, log=print):
    """Run all studies, write figures (PDF + PNG) and ``results.json`` to ``output``."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    benchmark = Benchmark()
    if quick:
        benchmark = replace(benchmark, nlon=36, nlat=18, n_energy=40, n_realizations=300, grid=None)
    timings, results = {}, {}

    def step(name, function, *args, **kwargs):
        start = time.perf_counter()
        log(f"[dm-radon] {name} ...")
        results[name] = function(*args, **kwargs)
        timings[name] = round(time.perf_counter() - start, 1)
        return results[name]

    maps = step("maps", study_maps, benchmark, nlon=48 if quick else 144, nlat=24 if quick else 72)
    plot_flow_maps(maps, output)
    if quick:
        iso = step("isotropy", study_isotropy, benchmark, flow_scan=(-75, 0, 75, 150),
                   masses=(10.0, 100.0, 1000.0), mc_flows=(0.0, 75.0), mc_masses=(100.0,))
        ro = step("readout", study_readout, benchmark, efficiencies=(0.5, 0.75, 1.0),
                  resolutions_deg=(0.0, 30.0), mc_points=((1.0, 0.0),))
        annual = step("annual", study_annual, benchmark, n_times=8,
                      energy_edges_kev=(0.25, 1.0, 10.0))
        valid = step("validation", study_validation, benchmark, n_particles=20000,
                     event_counts=(5, 20, 60))
    else:
        iso = step("isotropy", study_isotropy, benchmark)
        ro = step("readout", study_readout, benchmark)
        annual = step("annual", study_annual, benchmark)
        valid = step("validation", study_validation, benchmark)
    plot_isotropy(iso, output)
    plot_readout(ro, output)
    plot_annual(annual, output, benchmark.date)
    plot_validation(valid, output)
    summary = {
        "package_version": __version__,
        "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                    "matplotlib": matplotlib.__version__},
        "quick": bool(quick), "seconds": timings,
        "benchmark": benchmark.describe(),
        "maps": maps["summary"],
        "isotropy": iso, "readout": ro,
        "annual": {"seasonal": annual["seasonal"], "mirror": annual["mirror"],
                   "times_utc": annual["times_utc"],
                   "mean_lab_velocity_km_s": annual["mean_lab_velocity_km_s"]},
        "validation": {"radon_rms_relative": valid["radon"]["rms_relative"],
                       "spectrum_max_relative_difference": valid["spectrum"]["max_relative_difference"],
                       "lab_max_speed_date": valid["lab"]["max_speed_date"],
                       "ephemeris_deviation_km_s": valid["lab"]["ephemeris_tolerance_km_s"]},
    }
    (output / "results.json").write_text(json.dumps(_jsonable(summary), indent=1) + "\n",
                                         encoding="utf-8", newline="\n")
    log(f"[dm-radon] wrote figures and results.json to {output.resolve()}")
    return summary
