r"""A minimal Python interface to nuclear isotopes and their NUBASE2020 data.

It provides isotope data based on NUBASE2020, and the integer representations
of isotopes used by libraries such as ENDF.
Two distinct objects are defined:

- :class:`~zaid.ZAID`, which is an encoding of isotope enumeration by
  its atomic number (Z), nucleon number (A) and isomeric state.
- :class:`~isotope.Isotope`, which builds upon :class:`~zaid.ZAID` and adds data
  such as mass, natural abundance and decay rates.


For ease of use, all known isotopes are available to be imported directly from
the top package level, by symbol or by name (``U235``, ``Uranium235``,
``Xe135m1``, ``C``). They are created only when first used.

The package also defines ``avogadro``, Avogadro's constant scaled by 1e-24, so
that number densities come out in atoms/(barn*cm).


Examples
--------
>>> from isotopes import ZAID, H, H3, Hydrogen2, Xenon135m1
>>> ZAID(92, 235, 0)
922350
>>> H.name
'Hydrogen'
>>> f"{H.mass:.10f}"
'1.0079709420'
>>> H.abundance
{H1: 0.999855, H2: 0.000145}
>>> H3.decay
1.7828715741004621e-09
>>> Hydrogen2.A
2
>>> Xenon135m1.m
1
"""

from ._format import (
    _isomer_symbols as _isomer_symbols,
    _isotope_symbols as _isotope_symbols,
    _isotope_names as _isotope_names,
)
from .isotope import Isotope as Isotope
from .zaid import ZAID as ZAID


# The naming using uppercase letters here is preferable since these are known
# scientific notations.
# noinspection PyPep8Naming
def __getattr__(name):
    """Create isotopes on demand when they are imported or accessed by name.

    Instead of having the entire landscape of possible isotopes in the namespace,
    this function only creates the isotopes you actually use, e.g. by
    ``from isotopes import U235`` or ``isotopes.Uranium235``. Any name accepted
    by :meth:`Isotope.from_name <isotopes.zaid.ZAID.from_name>` works.
    The ``__init__.pyi`` file lists all known isotopes, so most static tools
    and IDEs still offer auto-completion for them.

    Raises
    ------
    AttributeError
        If ``name`` is not a known isotope.

    """
    try:
        return Isotope.from_name(name)
    except ValueError:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}") from None


#: Avogadro constant (exact SI 2019 value), scaled by 1e-24 (barn = 1e-24 cm^2),
#: so that number densities come out in atoms/(barn*cm).
avogadro = 6.02214076e23 * 1e-24
