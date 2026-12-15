#!/usr/bin/env python3
"""A short script that generates the .pyi file contents and prints them to screen.

"""
from isotopes import Isotope


def pyi_string() -> str:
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
