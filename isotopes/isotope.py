"""Here we define an isotope, which is a more defined ZAID with physical attributes.
Unlike ZAID, which should only be thought of as a fancy number that could, on a
good day, represent an actual physical thing, Isotopes are a representation of
the physical concept of an isotope. They are named appropriately, they can only
be generated if they are known to exist, and they contain physical attributes.

Currently, these physical attributes are limited in scope, to limit the memory
footprint of using these isotopes.

"""
import csv
from functools import cache
from importlib.resources import files
from math import nan
from typing import ClassVar, NamedTuple

from isotopes.zaid import ZAID


class _NubaseRecord(NamedTuple):
    """One row of the bundled NUBASE 2020 table (see ``parse_nubase.py``)."""
    z: int
    a: int
    m: int
    name: str
    mass: float
    decay: float
    abundance: float  # NaN for natural elements (A=0)


def _load_nubase() -> dict[int, _NubaseRecord]:
    """Read the bundled CSV into a dict keyed by the integer ZAID value.

    """
    with files("isotopes").joinpath("nubase2020.csv").open(newline='') as f:
        reader = csv.reader(f)
        next(reader)  # header 
        return {int(zaid): _NubaseRecord(int(z), int(a), int(m), name,
                                         float(mass), float(decay),
                                         float(abundance) if abundance else nan)
                for zaid, z, a, m, name, mass, decay, abundance in reader}


class UnknownIsotopeError(ValueError):
    """An error for when the required Isotope for creation isn't in the database.

    """


class Isotope(ZAID):
    """An Isotope is a ZAID that has special information, because it is
    actually a physical isotope, like O16 or U235. It contains physical
    information about the physical isotope to assist in material generation.
    As a convention, an Isotope with Z>0 and A=m=0 represents the natural element
    with Z protons. While it is useful for material generation, and thus supported,
    users should use them with caution, since they do not actually represent
    objects that can be assigned nuclear properties, which is what most users
    of this package are expected to eventually want to do.

    Isotopes are singletons: ``Isotope(92, 235, 0) is Isotope(92, 235, 0)``.
    Instances hold no data of their own. The physical properties (``mass``,
    ``decay`` and ``abundance``) are looked up in a shared class-level table, so
    an Isotope costs about as much memory as a plain int.

    See Also
    --------
    :class:`isotopes.zaid.ZAID`: For ZAID representation with Z, A and m

    Examples
    --------
    >>> from math import floor
    >>> i1 = Isotope(6, 0, 0)
    >>> floor(i1.mass)
    12
    >>> i1.abundance
    {C12: 0.9894, C13: 0.0106}
    >>> type(i1.mass)
    <class 'float'>

    """
    __slots__ = ()

    _data: ClassVar[dict[int, _NubaseRecord]] = _load_nubase()
    # Natural-element abundance dicts, built on first access (keyed by Z).
    _element_abundances: ClassVar[dict[int, dict["Isotope", float]]] = {}

    # noinspection PyPep8Naming
    @cache
    def __new__(cls, Z: int, A: int, m: int, /):
        obj = super().__new__(cls, Z, A, m)
        if obj not in cls._data:
            raise UnknownIsotopeError(f"Unknown isotope for {(Z, A, m)=}")
        return obj

    @property
    def mass(self) -> float:
        """Mass of a nucleus of this isotope, in unified atomic mass units
        (1u = 1g/mol). For natural elements (A=0), it is the abundance-weighted
        mass.
        """
        return self._data[self].mass

    @property
    def decay(self) -> float:
        """Decay rate (1/s) of the isotope, that is ln(2)/half-life.
        It is 0.0 for stable isotopes and for natural elements.
        """
        return self._data[self].decay

    @property
    def abundance(self) -> "float | dict[Isotope, float]":
        """Fractional natural abundance of the isotope in nature.

        For natural elements (A=0), this is instead a dictionary that maps each
        naturally occurring isotope of the element to its abundance. The same
        dictionary object is returned on every access, so do not mutate it.
        """
        record = self._data[self]
        if record.a != 0:
            return record.abundance
        Z = record.z
        try:
            return self._element_abundances[Z]
        except KeyError:
            ab = {Isotope(r.z, r.a, r.m): r.abundance
                  for r in self._data.values()
                  if r.z == Z and r.abundance > 0.0}
            return self._element_abundances.setdefault(Z, ab)

    @classmethod
    def from_zaid(cls, zaid: ZAID) -> "Isotope":
        """Creates an Isotope from a ZAID.

        Parameters
        ----------
        zaid: ZAID
            The ZAID to transform.

        """
        return cls(zaid.Z, zaid.A, zaid.m)

    @classmethod
    def from_zaid_with_fallback(cls, zaid: ZAID) -> "Isotope | ZAID":
        """Tries to return an Isotope from a ZAID, and if fails reverts to ZAID.

        Parameters
        ----------
        zaid: ZAID
            The ZAID to try and transform.

        """
        try:
            return cls.from_zaid(zaid)
        except UnknownIsotopeError:
            return zaid

    @classmethod
    def from_int_with_fallback(cls, num: int) -> "Isotope | ZAID":
        """Tries to return an Isotope from an integer, and if fails reverts to ZAID.

        Parameters
        ----------
        num: int
            The number to try to transform

        """
        return cls.from_zaid_with_fallback(ZAID.from_int(num))

    def __str__(self) -> str:
        """For Isotopes, symbol names will always exist, so they are safe and
        better to use for user readability.

        """
        return self.symbol

    __repr__ = __str__

    def __getstate__(self):
        return None
