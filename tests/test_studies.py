"""Study pipelines at coarse resolution: physical orderings, exact checks and figure layout."""

from dataclasses import replace

import matplotlib.pyplot as plt
import pytest

from dm_radon import figures
from dm_radon.statistics import asimov_events
from dm_radon.studies import (
    AXIAL,
    SIGNED,
    Benchmark,
    study_annual,
    study_isotropy,
    study_maps,
    study_readout,
    study_validation,
)
from test_figure_layout import assert_text_clear


@pytest.fixture(scope="module")
def benchmark():
    return Benchmark(nlon=24, nlat=12, n_energy=24, n_realizations=200)


def test_counter_rotating_flow_and_head_tail_ordering(benchmark):
    shm = benchmark.sky_probabilities(benchmark.shm())
    flow = benchmark.sky_probabilities(benchmark.flow_halo())
    signed = [asimov_events(SIGNED.apply(p, benchmark.grid)) for p in (shm, flow)]
    axial = [asimov_events(AXIAL.apply(p, benchmark.grid)) for p in (shm, flow)]
    assert signed[1] < signed[0] < axial[0]
    assert axial[1] < axial[0]
    # The flow helps axial readouts more than signed ones.
    assert axial[0] / axial[1] > signed[0] / signed[1] > 1.0


def test_annual_study_reproduces_the_exact_mirror_symmetries(benchmark):
    result = study_annual(benchmark, n_times=8, energy_edges_kev=(0.25, 2.0, 10.0))
    for halo in ("shm", "flow"):
        mirror = result["mirror"][halo]
        assert abs(mirror["axial_one_day_instantaneous_mirror"]["kl_per_event"]) < 1e-12
        assert mirror["axial_year_time_integrated"]["kl_per_event"] < 1e-8
        assert (mirror["signed_one_day"]["kl_per_event"]
                > 50 * mirror["axial_year_time_resolved"]["kl_per_event"] > 0)


def _no_text_collisions(monkeypatch):
    def inspect(fig, path, formats=None):
        try:
            assert_text_clear(fig)
        finally:
            plt.close(fig)
    monkeypatch.setattr(figures, "_save", inspect)


def test_study_figures_have_clear_text(benchmark, monkeypatch, tmp_path):
    _no_text_collisions(monkeypatch)
    maps = study_maps(benchmark, nlon=24, nlat=12)
    figures.plot_flow_maps(maps, tmp_path)
    figures.plot_isotropy(study_isotropy(benchmark, flow_scan=(-75, 0, 75), masses=(10.0, 100.0),
                                         mc_flows=(), mc_masses=()), tmp_path)
    figures.plot_readout(study_readout(benchmark, efficiencies=(0.5, 1.0),
                                       resolutions_deg=(0.0, 30.0), mc_points=()), tmp_path)
    figures.plot_annual(study_annual(benchmark, n_times=6, energy_edges_kev=(0.25, 10.0)),
                        tmp_path, benchmark.date)
    small = replace(benchmark, n_realizations=50)
    figures.plot_validation(study_validation(small, n_particles=2000, event_counts=(5, 20)),
                            tmp_path)


def test_axial_blind_spot_sits_at_the_quadrupole_zero(benchmark):
    from dm_radon.studies import _blind_spot
    spot = _blind_spot(benchmark, benchmark.shm())
    assert 12.0 < spot["p2_zero_mass_gev"] < 40.0
    assert spot["peak_mass_gev"] == pytest.approx(spot["p2_zero_mass_gev"], rel=0.1)
    assert spot["peak_axial_asimov_3sigma"] > 10 * spot["axial_asimov_3sigma_at_100_gev"]
