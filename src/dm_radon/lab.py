"""Laboratory velocity relative to the Galactic rest frame.

V_lab(t) = v_LSR + v_pec + v_orbit(t) + v_rotation(t), in km/s along Galactic
Cartesian axes. The Earth's orbital velocity uses the Astronomical Almanac
low-precision solar coordinates with Keplerian eccentricity terms, rotated from
ecliptic to ICRS to Galactic axes. It agrees with Astropy's default solar-system
ephemeris (ERFA epv00) to better than 0.02 km/s over 2026; the optional test
suite checks this.
"""

from dataclasses import dataclass
from datetime import UTC, datetime

import numpy as np

from ._validation import finite_array, vector3

#: ICRS (J2000 equatorial) to Galactic rotation (Hipparcos catalogue, ESA 1997, Sec. 1.5.3).
ICRS_TO_GALACTIC = np.array([
    [-0.0548755604, -0.8734370902, -0.4838350155],
    [+0.4941094279, -0.4448296300, +0.7469822445],
    [-0.8676661490, -0.1980763734, +0.4559837762],
])

#: Solar peculiar velocity relative to the LSR (Schoenrich, Binney & Dehnen 2010), km/s.
SOLAR_PECULIAR_VELOCITY = (11.1, 12.24, 7.25)

_OBLIQUITY_J2000 = np.deg2rad(23.4392911)
_AU_KM = 1.495978707e8
_SIDEREAL_YEAR_S = 365.256363004 * 86400.0
_EARTH_PERIHELION_LONGITUDE = np.deg2rad(102.93735)
_EARTH_ANGULAR_SPEED = 7.2921150e-5          # rad/s
_EARTH_EQUATORIAL_RADIUS_KM = 6378.137
_J2000 = 2451545.0


@dataclass(frozen=True)
class Location:
    """Detector site: geodetic latitude and east longitude in degrees."""

    name: str
    latitude_deg: float
    longitude_deg: float


#: Laboratori Nazionali del Gran Sasso, coordinates as used for CYGNO-like forecasts.
LNGS = Location("LNGS", 42.45, 13.57)
#: Boulby Underground Laboratory.
BOULBY = Location("Boulby", 54.55, -0.82)
#: Sanford Underground Research Facility.
SURF = Location("SURF", 44.35, -103.75)


def julian_date(time):
    """Julian date (UTC) of a datetime, numpy datetime64, ISO string or array of them.

    Naive datetimes are interpreted as UTC. The UTC/TT difference (~69 s) is
    far below the precision needed for the lab velocity.
    """
    if isinstance(time, (str, datetime, np.datetime64)):
        return float(_one_julian_date(time))
    values = np.asarray(time)
    if values.dtype.kind in "iuf":
        raise ValueError("pass datetimes or ISO strings, not bare numbers")
    return np.array([_one_julian_date(value) for value in values.reshape(-1)]).reshape(values.shape)


def _one_julian_date(value):
    if isinstance(value, str):
        value = np.datetime64(value)
    if isinstance(value, np.datetime64):
        seconds = (value - np.datetime64("1970-01-01T00:00:00")) / np.timedelta64(1, "s")
        return float(seconds) / 86400.0 + 2440587.5
    if isinstance(value, datetime):
        if value.tzinfo is None:
            value = value.replace(tzinfo=UTC)
        return value.timestamp() / 86400.0 + 2440587.5
    raise ValueError(f"unsupported time value {value!r}")


def _ecliptic_to_galactic(vectors):
    cos_e, sin_e = np.cos(_OBLIQUITY_J2000), np.sin(_OBLIQUITY_J2000)
    x, y, z = vectors[..., 0], vectors[..., 1], vectors[..., 2]
    equatorial = np.stack((x, cos_e * y - sin_e * z, sin_e * y + cos_e * z), axis=-1)
    return equatorial @ ICRS_TO_GALACTIC.T


def earth_orbital_velocity(time):
    """Earth's heliocentric velocity in Galactic Cartesian axes (km/s), shape (..., 3)."""
    days = np.asarray(julian_date(time), dtype=float) - _J2000
    mean_longitude = np.deg2rad(280.460 + 0.9856474 * days)
    mean_anomaly = np.deg2rad(357.528 + 0.9856003 * days)
    sun_longitude = (mean_longitude + np.deg2rad(1.915) * np.sin(mean_anomaly)
                     + np.deg2rad(0.020) * np.sin(2.0 * mean_anomaly))
    # Refer the longitude of date back to the J2000 equinox (precession 50.29"/yr).
    sun_longitude -= np.deg2rad(50.29 / 3600.0) * days / 365.25
    eccentricity = 0.01671022 - 1.15e-9 * days
    speed = 2.0 * np.pi * _AU_KM / (_SIDEREAL_YEAR_S * np.sqrt(1.0 - eccentricity**2))
    perihelion = _EARTH_PERIHELION_LONGITUDE
    # Earth's heliocentric longitude is the Sun's geocentric longitude + pi.
    ecliptic = np.stack((
        speed * (np.sin(sun_longitude) - eccentricity * np.sin(perihelion)),
        -speed * (np.cos(sun_longitude) - eccentricity * np.cos(perihelion)),
        np.zeros_like(days),
    ), axis=-1)
    return _ecliptic_to_galactic(ecliptic)


def earth_rotation_velocity(time, location):
    """Velocity of a site due to Earth's rotation, Galactic axes (km/s), shape (..., 3)."""
    days = np.asarray(julian_date(time), dtype=float) - _J2000
    sidereal = np.deg2rad(280.46061837 + 360.98564736629 * days + location.longitude_deg)
    speed = (_EARTH_ANGULAR_SPEED * _EARTH_EQUATORIAL_RADIUS_KM
             * np.cos(np.deg2rad(location.latitude_deg)))
    equatorial = np.stack((-speed * np.sin(sidereal), speed * np.cos(sidereal),
                           np.zeros_like(days)), axis=-1)
    return equatorial @ ICRS_TO_GALACTIC.T


def solar_velocity(circular_speed=220.0, peculiar_velocity=SOLAR_PECULIAR_VELOCITY):
    """Sun's Galactic velocity v_LSR + v_pec, with v_LSR = (0, circular_speed, 0)."""
    circular = finite_array(circular_speed, "circular_speed")
    if circular.ndim != 0 or circular <= 0:
        raise ValueError("circular_speed must be a positive scalar")
    return np.array([0.0, float(circular), 0.0]) + vector3(peculiar_velocity, "peculiar_velocity")


def lab_velocity(time, circular_speed=220.0, peculiar_velocity=SOLAR_PECULIAR_VELOCITY,
                 location=None):
    """Detector velocity relative to the Galactic rest frame (km/s), shape (..., 3).

    Includes Earth's rotation when ``location`` is given; it contributes at most
    0.47 km/s and is otherwise omitted.
    """
    velocity = solar_velocity(circular_speed, peculiar_velocity) + earth_orbital_velocity(time)
    if location is not None:
        velocity = velocity + earth_rotation_velocity(time, location)
    return velocity
