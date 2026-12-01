"""Isotopes: ZAIDs that are known to exist, with their physical data.

Unlike :class:`~isotopes.zaid.ZAID`, which should only be thought of as a fancy
number that could, on a good day, represent an actual physical thing, an
:class:`Isotope` represents an actual nuclide (or isomer). It can only be created
if it is known to exist, and it carries physical data: ``mass``, ``decay`` and
``abundance``.

The data comes from the NUBASE2020 evaluation, bundled as ``nubase2020.csv``.
That file was generated from the NUBASE2020 ASCII table by
``isotopes/parse_nubase.py``:

    F.G. Kondev, M. Wang, W.J. Huang, S. Naimi and G. Audi,
    "The NUBASE2020 evaluation of nuclear physics properties",
    Chinese Physics C 45, 030001 (2021).

Only isomeric states ``m <= 6`` are included. Natural elements (``A = 0``) are
included for the 84 elements whose natural isotopic abundances are given in
NUBASE.

The physical attributes are deliberately few, to keep the memory footprint of
the package small.

"""
import csv
from functools import cache
from importlib.resources import files
from math import isnan, nan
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
    excitation_energy: float | None


def _load_nubase() -> dict[int, _NubaseRecord]:
    """Read the bundled CSV into a dict keyed by the integer ZAID value."""
    with files("isotopes").joinpath("nubase2020.csv").open(newline='') as f:
        reader = csv.reader(f)
        next(reader)  # header 
        return {int(zaid): _NubaseRecord(int(z), int(a), int(m), name,
                                         float(mass), float(decay),
                                         float(abundance) if abundance else nan,
                                         float(exc_ener) if exc_ener else None,
                                         )
                for zaid, z, a, m, name, mass, decay, abundance, exc_ener in reader}


class UnknownIsotopeError(ValueError):
    """Raised when creating an Isotope that is not in the NUBASE2020 data.

    It is a :class:`ValueError`, so ``except ValueError`` also catches it.
    """


class Isotope(ZAID):
    """A ZAID that is a known physical nuclide or isomer, such as O16 or U235.

    An Isotope has the physical data needed for material generation: ``mass``,
    ``decay`` and ``abundance``. It can only be created for nuclei in the
    NUBASE2020 data (see the module documentation).

    As a convention, an Isotope with Z>0 and A=m=0 represents the natural element
    with Z protons. While it is useful for material generation, and thus supported,
    users should use them with caution, since they do not actually represent
    objects that can be assigned nuclear properties, which is what most users
    of this package are expected to eventually want to do.

    Isotopes are singletons: ``Isotope(92, 235, 0) is Isotope(92, 235, 0)``.
    Instances hold no data of their own. The physical properties (``mass``,
    ``decay`` and ``abundance``) are looked up in a shared class-level table, so
    an Isotope costs about as much memory as a plain int.

    Parameters
    ----------
    Z: int
        The number of protons.
    A: int
        The total number of nucleons, or 0 for the natural element.
    m: int
        The isomeric state, 0 for the ground state.

    Raises
    ------
    UnknownIsotopeError
        If ``(Z, A, m)`` is not in the data.
    ValueError
        If any of ``Z``, ``A`` or ``m`` is out of range (see :class:`ZAID`).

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
        """Return the (cached) Isotope, or raise if it is not in the data."""
        obj = super().__new__(cls, Z, A, m)
        if obj not in cls._data:
            raise UnknownIsotopeError(f"Unknown isotope for {(Z, A, m)=}")
        return obj

    @property
    def mass(self) -> float:
        """Atomic mass, in unified atomic mass units (1 u = 1 g/mol).

        This is the mass of the neutral atom, electrons included, as tabulated
        in NUBASE. For natural elements (A=0), it is the abundance-weighted
        mean of the atomic masses of the naturally occurring isotopes.
        """
        return self._data[self].mass

    @property
    def decay(self) -> float:
        """Decay constant, in 1/s, that is ln(2)/half-life.

        It is 0.0 for stable isotopes and for natural elements, and ``inf`` for
        nuclei that NUBASE lists as particle-unbound or without a half-life.
        """
        return self._data[self].decay

    @property
    def abundance(self) -> "float | dict[Isotope, float]":
        """Natural abundance, as a fraction (0.0 to 1.0) of the element's atoms.

        It is 0.0 for isotopes that do not occur in nature. For natural elements (A=0), this is instead a dictionary that maps each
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

    @property
    def excitation_energy(self) -> float | None:
        """Excitation energy, in eV, of the isomer relative to its ground state.

        It is nan if the information is missing in the data, 0 for ground states.

        """
        return self._data[self].excitation_energy

    @classmethod
    def from_zaid(cls, zaid: ZAID) -> "Isotope":
        """Create an Isotope from a ZAID.

        Parameters
        ----------
        zaid: ZAID
            The ZAID to transform.

        Returns
        -------
        Isotope

        Raises
        ------
        UnknownIsotopeError
            If the ZAID is not in the data.

        """
        return cls(zaid.Z, zaid.A, zaid.m)

    @classmethod
    def from_zaid_with_fallback(cls, zaid: ZAID) -> "Isotope | ZAID":
        """Return the Isotope for a ZAID, or the ZAID itself if it is not in the data.

        Parameters
        ----------
        zaid: ZAID
            The ZAID to try and transform.

        Returns
        -------
        Isotope or ZAID
            The Isotope if one exists, otherwise ``zaid`` unchanged.

        """
        try:
            return cls.from_zaid(zaid)
        except UnknownIsotopeError:
            return zaid

    @classmethod
    def from_int_with_fallback(cls, num: int) -> "Isotope | ZAID":
        """Return the Isotope for an integer ZAID value, or a ZAID if it is not in the data.

        This is the usual way to restore isotopes from integers, for example
        when reading them from a file.

        Parameters
        ----------
        num: int
            The encoded value (``Z * 10000 + A * 10 + m``) to transform.

        Returns
        -------
        Isotope or ZAID

        Raises
        ------
        ValueError
            If ``num`` does not encode a valid ZAID (e.g. it is negative).

        Examples
        --------
        >>> Isotope.from_int_with_fallback(922350)
        U235
        >>> type(Isotope.from_int_with_fallback(922990)).__name__
        'ZAID'

        """
        return cls.from_zaid_with_fallback(ZAID.from_int(num))

    def __str__(self) -> str:
        """Return the symbol, e.g. ``U235``; it always exists for an Isotope."""
        return self.symbol

    __repr__ = __str__

    def __getstate__(self):
        """Pickle no state: an Isotope is restored by its ``(Z, A, m)`` alone."""
        return
