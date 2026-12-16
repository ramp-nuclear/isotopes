"""The ZAID: a compact integer encoding of a nucleus.

A ZAID packs the proton number ``Z``, the nucleon number ``A`` and the isomeric
state ``m`` of a nucleus into a single integer::

    ZAID = Z * 10000 + A * 10 + m        # e.g. U235 -> 922350, Am242m1 -> 952421

This is the ``ZZZAAAM`` convention, as used by ENDF-based tools. ``A = 0``, by
convention, denotes the natural element (e.g. ``60000`` is natural carbon).

:class:`ZAID` is only an encoding. It carries no physical data, and a ZAID may
describe a nucleus that does not exist. Use :class:`isotopes.isotope.Isotope`
when you need a nucleus that is known to exist, along with its data.
"""
from typing import Self

from isotopes._format import (
    _isomer_symbols,
    _isotope_names,
    _isotope_regex,
    _isotope_regex_isomer_m_format,
    _isotope_symbols,
)


def _represent_isotope(symbol: str, a: int, m: int) -> str:
    """Format a name like ``U235``, ``Xe135m1`` or ``C`` (``a == 0``)."""
    m = f'm{m}' if m else ''
    return f'{symbol}{a or ""}{m}'


class ZAID(int):
    """An integer representation of a nucleus: its Z, A and isomeric state.

    A ZAID *is* an ``int`` (``Z * 10000 + A * 10 + m``), so it can be used
    anywhere an integer is expected. It also compares and hashes equal to its
    integer value, so ``ZAID(92, 235, 0) == 922350`` and the two are
    interchangeable as dictionary keys.

    Since this is only a representation, the value might not correspond to an
    actual physical nucleus. Use :class:`~isotopes.isotope.Isotope` for nuclei
    that are known to exist and for their physical data.

    Users should be aware that not all possible ZAIDs represent objects that
    can be used in all cases. Some programs/libraries do not include data even
    for real isotopes like C14, and some ZAIDs could be used by a user for their
    own purposes and be ill-suited when encountered by other programs.
    For example, if one's library does not contain an isotope in a mixture
    you defined, you could have a problem when using a Monte Carlo program such
    as OpenMC, unless these isotopes are filtered out before use.

    ZAIDs are not cached, so two equal ZAIDs are not necessarily the same
    object: compare them with ``==``, not with ``is``.

    Parameters
    ----------
    Z: int
        The number of protons. Must be non-negative (``Z = 0`` is the neutron).
    A: int
        The total number of nucleons, in ``range(1000)``. ``A = 0`` denotes
        the natural element.
    m: int
        The isomeric state of the nucleus, in ``range(10)``. 0 is the ground
        state, and up it goes.
        See the wikipedia page on the subject of `isomers <isomers_>`_.

    Raises
    ------
    ValueError
        If any of ``Z``, ``A`` or ``m`` is out of its range.

    See Also
    --------
    :class:`isotopes.isotope.Isotope`: A ZAID with physical data, for known nuclei.

    References
    ----------
    .. _isomers: https://en.wikipedia.org/wiki/Isomer

    Examples
    --------
    >>> U235 = ZAID(92, 235, 0)
    >>> U235
    922350
    >>> U235.Z, U235.A, U235.m
    (92, 235, 0)
    >>> U235.symbol, U235.name
    ('U235', 'Uranium235')
    >>> U235 == 922350
    True

    """

    # No per-instance __dict__, so a ZAID is barely larger than a plain int.
    __slots__ = ()

    # noinspection PyInitNewSignature
    def __new__(cls, Z: int, A: int, m: int, /):
        """Validate ``Z``, ``A`` and ``m``, and encode them as an integer."""
        if Z < 0:
            raise ValueError(f"{Z=} must be non-negative.")
        if A not in (r := range(1000)):
            raise ValueError(f"{A=} must be in {r}.")
        if m not in (r := range(10)):
            raise ValueError(f"{m=} must be in {r}.")
        return super().__new__(cls, Z * 10000 + A * 10 + m)

    def __getnewargs__(self):
        """Serialize by the decoded values."""
        return self.Z, self.A, self.m

    @classmethod
    def from_int(cls, num: int) -> Self:
        """Create the object from its integer value (``Z * 10000 + A * 10 + m``).

        Parameters
        ----------
        num: int
            The encoded value, e.g. ``922350`` for U235.

        Returns
        -------
        ZAID
            An instance of the class this was called on. For
            :class:`~isotopes.isotope.Isotope` it is an Isotope.

        Raises
        ------
        ValueError
            If ``num`` is negative. :meth:`Isotope.from_int` also raises
            :class:`~isotopes.isotope.UnknownIsotopeError` (a ValueError) for
            nuclei that are not in the data.

        Examples
        --------
        >>> z = ZAID.from_int(952421)
        >>> z.Z, z.A, z.m
        (95, 242, 1)

        """
        Z, res = divmod(num, 10000)
        A, m = divmod(res, 10)
        return cls(Z, A, m)

    @classmethod
    def from_name(cls, s: str) -> Self:
        """Create the object from an isotope symbol or name.

        The name is an element symbol or element name, optionally followed by
        the nucleon number and an isomeric state. The isomeric state can be
        written either as ``m<digit>`` or as a single NUBASE-style letter
        (``m``, ``n``, ``p``, ``q``, ``r``, ``x`` for states 1 to 6). Without a
        nucleon number, the name denotes the natural element (``A = 0``).
        Names are case-sensitive.

        ============================  ==============================
        Name                          Meaning
        ============================  ==============================
        ``U235``, ``Uranium235``      ``(92, 235, 0)``
        ``Xe135m``, ``Xe135m1``       ``(54, 135, 1)``
        ``Am242n``, ``Am242m2``       ``(95, 242, 2)``
        ``C``, ``Carbon``             ``(6, 0, 0)``, natural carbon
        ============================  ==============================

        Parameters
        ----------
        s: str
            The symbol or name to parse.

        Returns
        -------
        ZAID
            An instance of the class this was called on.

        Raises
        ------
        ValueError
            If ``s`` is not a valid name, or names an unknown element, or if
            the resulting values are out of range.
            :meth:`Isotope.from_name` also raises
            :class:`~isotopes.isotope.UnknownIsotopeError` (a ValueError) for
            nuclei that are not in the data.

        Examples
        --------
        >>> ZAID.from_name('Xe135m1') == ZAID.from_name('Xenon135m') == ZAID(54, 135, 1)
        True

        """
        if (match := _isotope_regex.fullmatch(s)) and match[3] in _isomer_symbols.inverse:
            name, A, m = match[1], match[2], _isomer_symbols.inverse[match[3]]
        elif match := _isotope_regex_isomer_m_format.fullmatch(s):
            name, A, m = match[1], match[2], int(match[3])
        else:
            raise ValueError(f"{s!r} is not a valid isotope symbol or name.")
        Z = _isotope_names.inverse.get(name)
        if Z is None:
            Z = _isotope_symbols.inverse.get(name)
        if Z is None:
            raise ValueError(f"{s!r}: unknown element {name!r}.")
        A = int(A or 0)
        return cls(Z, A, m)

    @property
    def Z(self) -> int:
        """Number of protons in the nucleus (atomic number)."""
        return self // 10000

    @property
    def A(self) -> int:
        """Number of nucleons in the nucleus (mass number); 0 for a natural element."""
        return (self % 10000) // 10

    @property
    def m(self) -> int:
        """Isomeric state of the nucleus; 0 is the ground state.

        Isomers are nuclei with the same number of protons and neutrons, in
        different nuclear energy states. They have different cross-sections
        and nuclear properties, like their decay modes. The ground state is
        often the only stable one, though some nuclides have isomers that are
        more stable than their ground state.
        """
        return self % 10

    @property
    def symbol(self) -> str | None:
        """The symbol of this nucleus, such as ``U235``, ``Xe135m1`` or ``C``.

        Returns
        -------
        str or None
            None if ``Z`` is not a known element, for example ``ZAID(150, 0, 0)``.
            Only ``Z`` is checked: a symbol is returned even if no nucleus with
            this ``A`` and ``m`` exists.

        """
        try:
            return _represent_isotope(_isotope_symbols[self.Z], self.A, self.m)
        except KeyError:
            return None

    @property
    def name(self) -> str | None:
        """The full name of this nucleus, such as ``Uranium235`` or ``Carbon``.

        Returns
        -------
        str or None
            None if ``Z`` is not a known element, and also for the neutron
            (``Z = 0``), which has a symbol but no element name.

        """
        try:
            return _represent_isotope(_isotope_names[self.Z], self.A, self.m)
        except KeyError:
            return None
