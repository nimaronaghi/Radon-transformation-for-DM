"""Target nuclei, Helm form factors and detector gas mixtures.

Spin-independent, isospin-conserving scattering is coherent in A^2 and
suppressed at finite momentum transfer by the Helm form factor with the Lewin
& Smith (1996) parameters: s = 0.9 fm, a = 0.52 fm, c = 1.23 A^(1/3) - 0.60 fm.
Each element is represented by its most abundant isotope.
"""

from dataclasses import dataclass
import re

import numpy as np

from ._validation import finite_array
from .constants import ATOMIC_MASS_UNIT_GEV, HBAR_C_GEV_FM


@dataclass(frozen=True)
class Nucleus:
    """A target isotope: symbol, mass number A and atomic mass in u."""

    symbol: str
    mass_number: int
    atomic_mass_u: float

    @property
    def mass_gev(self):
        """Nuclear mass in GeV/c^2 (atomic mass; electron binding is negligible)."""
        return self.atomic_mass_u * ATOMIC_MASS_UNIT_GEV

    def helm_form_factor_squared(self, energy_kev):
        """|F(q)|^2 of the Helm form factor at recoil energy ``energy_kev``."""
        energy = finite_array(energy_kev, "energy_kev")
        if np.any(energy < 0):
            raise ValueError("energy_kev must be nonnegative")
        q = np.sqrt(2.0 * self.mass_gev * energy * 1e-6) / HBAR_C_GEV_FM   # fm^-1
        skin, a = 0.9, 0.52
        c = 1.23 * self.mass_number ** (1.0 / 3.0) - 0.60
        radius = np.sqrt(c**2 + 7.0 / 3.0 * np.pi**2 * a**2 - 5.0 * skin**2)
        qr = q * radius
        small = qr < 1e-3
        safe = np.where(small, 1.0, qr)
        bessel_ratio = 3.0 * (np.sin(safe) - safe * np.cos(safe)) / safe**3
        bessel_ratio = np.where(small, 1.0 - qr**2 / 10.0, bessel_ratio)
        return (bessel_ratio * np.exp(-(q * skin) ** 2 / 2.0)) ** 2


#: Most abundant isotopes of common directional and noble-liquid targets.
NUCLEI = {
    "H": Nucleus("H", 1, 1.00782503),
    "He": Nucleus("He", 4, 4.00260325),
    "C": Nucleus("C", 12, 12.0),
    "N": Nucleus("N", 14, 14.00307401),
    "O": Nucleus("O", 16, 15.99491462),
    "F": Nucleus("F", 19, 18.99840316),
    "S": Nucleus("S", 32, 31.97207117),
    "Ar": Nucleus("Ar", 40, 39.96238312),
    "Ge": Nucleus("Ge", 74, 73.92117776),
    "Xe": Nucleus("Xe", 132, 131.90415509),
}

_FORMULA = re.compile(r"([A-Z][a-z]?)(\d*)")


def parse_formula(formula):
    """Return {element: count} for simple formulas such as 'CF4', 'SF6' or 'He'."""
    if not isinstance(formula, str) or not formula:
        raise ValueError("formula must be a nonempty string")
    counts, position = {}, 0
    for match in _FORMULA.finditer(formula):
        if match.start() != position:
            break
        element, number = match.group(1), int(match.group(2) or 1)
        if element not in NUCLEI:
            raise ValueError(f"unknown element {element!r} in {formula!r}")
        counts[element] = counts.get(element, 0) + number
        position = match.end()
    if position != len(formula) or not counts:
        raise ValueError(f"cannot parse formula {formula!r}")
    return counts


@dataclass(frozen=True)
class Target:
    """Detector target: nuclei with their MASS fractions (summing to one)."""

    name: str
    components: tuple   # ((Nucleus, mass_fraction), ...)

    def __post_init__(self):
        fractions = finite_array([f for _, f in self.components], "mass fractions")
        if fractions.size == 0 or np.any(fractions < 0) or not np.isclose(fractions.sum(), 1.0):
            raise ValueError("mass fractions must be nonnegative and sum to one")
        keys = [(nucleus.symbol, nucleus.mass_number) for nucleus, _ in self.components]
        if len(set(keys)) != len(keys):
            raise ValueError("each nucleus may appear once; add up its mass fractions")

    @classmethod
    def from_molar_composition(cls, name, molecules):
        """Build from molar (volume or partial-pressure) fractions of molecules.

        ``molecules`` maps formulas to relative amounts, e.g.
        {"He": 60, "CF4": 40} for a 60:40 He:CF4 gas by volume.
        """
        if not molecules:
            raise ValueError("molecules must not be empty")
        atoms = {}
        for formula, amount in molecules.items():
            amount = float(amount)
            if not np.isfinite(amount) or amount < 0:
                raise ValueError("molar amounts must be finite and nonnegative")
            for element, count in parse_formula(formula).items():
                atoms[element] = atoms.get(element, 0.0) + amount * count
        masses = {element: n * NUCLEI[element].atomic_mass_u for element, n in atoms.items()}
        total = sum(masses.values())
        if total <= 0:
            raise ValueError("total target mass must be positive")
        return cls(name, tuple((NUCLEI[element], m / total) for element, m in masses.items()))

    @classmethod
    def single(cls, symbol):
        return cls(symbol, ((NUCLEI[symbol], 1.0),))

    def labels(self):
        """One label per component: the symbol, or A + symbol when isotopes share one."""
        symbols = [nucleus.symbol for nucleus, _ in self.components]
        return [nucleus.symbol if symbols.count(nucleus.symbol) == 1
                else f"{nucleus.mass_number}{nucleus.symbol}" for nucleus, _ in self.components]

    def mass_fractions(self):
        return {label: fraction for label, (_, fraction) in zip(self.labels(), self.components,
                                                                  strict=True)}

    def describe(self):
        return {"name": self.name,
                "mass_fractions": {k: round(v, 6) for k, v in self.mass_fractions().items()}}


#: CYGNO-like He:CF4 60:40 by volume at atmospheric pressure (Reynoso-Cordova et al. 2026).
HE_CF4 = Target.from_molar_composition("He:CF4 (60:40)", {"He": 60, "CF4": 40})
#: CYGNUS reference gas He:SF6 at 755:5 Torr (Vahsen et al. 2020).
HE_SF6 = Target.from_molar_composition("He:SF6 (755:5 Torr)", {"He": 755, "SF6": 5})
FLUORINE = Target.single("F")
XENON = Target.single("Xe")
