"""Laboratory velocity: reference epochs, orbital physics and (optionally) Astropy's ephemeris."""

from datetime import UTC, datetime

import numpy as np
import pytest

from dm_radon.lab import (
    ICRS_TO_GALACTIC,
    LNGS,
    earth_orbital_velocity,
    earth_rotation_velocity,
    julian_date,
    lab_velocity,
    solar_velocity,
)

YEAR = np.arange("2026-01-01", "2027-01-01", dtype="datetime64[D]")


def _radec(ra_deg, dec_deg):
    ra, dec = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def test_julian_date_reference_epochs_and_inputs():
    assert julian_date("2000-01-01T12:00") == pytest.approx(2451545.0)
    assert julian_date(datetime(2000, 1, 1, 12, tzinfo=UTC)) == pytest.approx(2451545.0)
    assert julian_date(datetime(2000, 1, 1, 12)) == pytest.approx(2451545.0)  # naive = UTC
    assert julian_date(np.datetime64("1970-01-01T00:00")) == pytest.approx(2440587.5)
    np.testing.assert_allclose(np.diff(julian_date(YEAR[:3])), 1.0)
    with pytest.raises(ValueError):
        julian_date(np.array([1.0, 2.0]))


def test_icrs_to_galactic_rotation_maps_the_pole_and_the_centre():
    rotation = ICRS_TO_GALACTIC
    np.testing.assert_allclose(rotation @ rotation.T, np.eye(3), atol=1e-9)
    assert np.linalg.det(rotation) == pytest.approx(1.0, abs=1e-9)
    # North Galactic pole and Galactic centre in ICRS (Hipparcos definitions).
    np.testing.assert_allclose(rotation @ _radec(192.85948, 27.12825), [0, 0, 1], atol=3e-6)
    np.testing.assert_allclose(rotation @ _radec(266.40510, -28.936175), [1, 0, 0], atol=3e-6)


def test_orbital_speed_follows_keplerian_perihelion_and_aphelion():
    velocity = earth_orbital_velocity(YEAR)
    speed = np.linalg.norm(velocity, axis=1)
    assert speed.max() == pytest.approx(30.29, abs=0.02)
    assert speed.min() == pytest.approx(29.29, abs=0.02)
    assert np.datetime64("2026-01-01") <= YEAR[np.argmax(speed)] <= np.datetime64("2026-01-07")
    assert np.datetime64("2026-07-01") <= YEAR[np.argmin(speed)] <= np.datetime64("2026-07-09")
    # A closed orbit has zero time-averaged velocity.
    assert np.linalg.norm(velocity.mean(axis=0)) < 0.05
    # The orbit lies in the ecliptic: velocities are orthogonal to the ecliptic pole.
    pole = ICRS_TO_GALACTIC @ _radec(270.0, 66.560708888889)
    assert np.max(np.abs(velocity @ pole)) < 1e-7


def test_lab_speed_peaks_on_2_june_with_15_km_s_modulation():
    speeds = np.linalg.norm(lab_velocity(YEAR), axis=1)
    assert np.datetime64("2026-05-30") <= YEAR[np.argmax(speeds)] <= np.datetime64("2026-06-05")
    assert (speeds.max() - speeds.min()) / 2 == pytest.approx(14.6, abs=0.6)
    np.testing.assert_allclose(solar_velocity(), [11.1, 232.24, 7.25])


def test_rotation_velocity_magnitude_and_direction():
    velocity = earth_rotation_velocity("2026-06-02T12:00", LNGS)
    expected = 7.2921150e-5 * 6378.137 * np.cos(np.deg2rad(LNGS.latitude_deg))
    assert np.linalg.norm(velocity) == pytest.approx(expected, rel=1e-12)
    celestial_pole = ICRS_TO_GALACTIC @ np.array([0.0, 0.0, 1.0])
    assert abs(velocity @ celestial_pole) < 1e-9
    # Half a sidereal day later the velocity reverses.
    later = earth_rotation_velocity(np.datetime64("2026-06-02T12:00")
                                    + np.timedelta64(43082, "s"), LNGS)
    np.testing.assert_allclose(later, -velocity, atol=2e-4)


def test_orbital_velocity_agrees_with_astropy_erfa_ephemeris():
    # Astropy's default "builtin" solar-system ephemeris is ERFA's epv00 series (not a JPL
    # DE kernel); it is far more accurate than the 0.02 km/s tolerance tested here.
    pytest.importorskip("astropy")
    import astropy.units as u
    from astropy.coordinates import (CartesianRepresentation, EarthLocation, Galactic, ICRS,
                                     get_body_barycentric_posvel)
    from astropy.time import Time

    columns = [ICRS(CartesianRepresentation(*axis * u.one)).transform_to(Galactic()).cartesian.xyz.value
               for axis in np.eye(3)]
    rotation = np.array(columns).T
    np.testing.assert_allclose(rotation, ICRS_TO_GALACTIC, atol=1e-7)
    for day in YEAR[::5]:
        moment = Time(str(day) + "T06:00:00", scale="utc")
        _, earth = get_body_barycentric_posvel("earth", moment)
        _, sun = get_body_barycentric_posvel("sun", moment)
        reference = rotation @ (earth - sun).xyz.to(u.km / u.s).value
        actual = earth_orbital_velocity(np.datetime64(str(day) + "T06:00"))
        assert np.linalg.norm(actual - reference) < 0.02
    from astropy.utils import iers

    site = EarthLocation.from_geodetic(LNGS.longitude_deg * u.deg, LNGS.latitude_deg * u.deg, 0 * u.m)
    # Stay offline: a UT1 error below 1 s changes the rotation velocity by < 1e-4 km/s.
    with iers.conf.set_temp("auto_download", False), \
            iers.conf.set_temp("iers_degraded_accuracy", "ignore"):
        for hour in range(0, 24, 6):
            moment = Time(f"2026-06-02T{hour:02d}:00:00", scale="utc")
            _, velocity = site.get_gcrs_posvel(moment)
            reference = rotation @ velocity.xyz.to(u.km / u.s).value
            actual = earth_rotation_velocity(np.datetime64(f"2026-06-02T{hour:02d}:00"), LNGS)
            assert np.linalg.norm(actual - reference) < 0.003
