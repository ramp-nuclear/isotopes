#!/usr/bin/env python3
"""Generate the contents of ``isotopes/__init__.pyi`` and print them.

Run through ``scripts/create_pyi.sh``. ``tests/test_automatic_complete_pyi.py``
checks that the committed ``.pyi`` file is up to date.
"""
from isotopes import Isotope


def pyi_string() -> str:
    """Return the ``.pyi`` stub text, with one entry per symbol and name of each known isotope."""
    # noinspection PyProtectedMember
    s1 = '''from .isotope import Isotope
from .zaid import ZAID

avogadro: float
ZAID = ZAID
Isotope = Isotope'''
    isos = (Isotope.from_name(r.name) for r in Isotope._data.values() if r.z > 0)
    isostrings = (f"\n{iso.symbol}: Isotope" + (f"\n{iso.name}: Isotope" if iso.name else "") for iso in isos)
    return s1 + ''.join(isostrings) + '\n'


if __name__ == '__main__':
    print(pyi_string())
