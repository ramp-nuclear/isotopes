#!/bin/env python
"""Parse a NUBASE ASCII table into the ``nubase2020.csv`` bundled with the package.

This is a development script. It is not imported by the package, and it needs
the ``nubase`` extra (numpy, pandas, scipy, parse, more-itertools)::

    python isotopes/parse_nubase.py 2020 nubase_4.mas20.txt isotopes/nubase2020.csv

The NuBase2020 file can be found at (Checked 11.2.2026):
    https://www.anl.gov/sites/www/files/2022-11/nubase_4.mas20.txt

The output CSV is indexed by the ZAID value, with columns ``z, a, m, name, mass,
decay, abundance``:

- ``mass``: atomic mass in u, computed from the NUBASE mass excess.
- ``decay``: ln(2)/half-life in 1/s. It is 0 for stable nuclei and ``inf`` for
  particle-unbound nuclei or those without a half-life.
- ``abundance``: natural abundance fraction, from the ``IS=`` entry in NUBASE's
  decay-modes column; 0 if absent.

Only states with ``m <= 6`` and a known mass are kept. A natural-element row
(``A = 0``) is added for every element whose isotopic abundances sum to 1. Its
mass is the abundance-weighted mean and its abundance is left empty.
"""
import re
from io import StringIO
from math import inf, nan

import numpy as np
import pandas as pd
import parse
from more_itertools import unzip
from scipy.constants import (
    atomic_mass,
    atto,
    c,
    day,
    eV,
    exa,
    femto,
    giga,
    hour,
    kilo,
    mega,
    micro,
    milli,
    minute,
    nano,
    peta,
    pico,
    tera,
    yotta,
    zepto,
    zetta,
)

# NUBASE's isomer letters, by the isomer index that NUBASE gives each state.
# Unlike isotopes._format._isomer_symbols, this also lists indices 8 and 9
# (i, j), which NUBASE uses for isobaric analog states. Those states are
# parsed here but dropped from the output (only m <= 6 is kept).
isomers = {0: '',
           1: 'm',
           2: 'n',
           3: 'p',
           4: 'q',
           5: 'r',
           6: 'x',
           8: 'i',
           9: 'j',
           }

UNITS = {
    '': 1.0,
    'm': milli,
    'u': micro,
    'n': nano,
    'p': pico,
    'f': femto,
    'a': atto,
    'z': zepto,
    'y': 1e-24,  # yocto
    'k': kilo,
    'M': mega,
    'G': giga,
    'T': tera,
    'P': peta,
    'E': exa,
    'Z': zetta,
    'Y': yotta,
}

TIME_UNITS = {
    's': 1.0,  # seconds
    'm': minute,
    'h': hour,
    'd': day,
    'y': 365.2422 * day,  # annoying nubase-defined year (taken from the paper)
}


@np.vectorize
def parse_time_unit(x: str, /):
    """Return the length, in seconds, of a NUBASE half-life unit such as ``ms`` or ``My``.

    Returns NaN for an empty or unrecognized unit.

    >>> parse_time_unit('My')
    31556926080000.0
    >>> parse_time_unit('s')
    1.0
    """
    if not x:
        return np.nan
    unit_char, time_unit_char = re.match(r'([a-zA-Z]?)([a-zA-Z])', x).groups()
    try:
        return UNITS[unit_char] * TIME_UNITS[time_unit_char]
    except LookupError:
        return np.nan


def calc_mass(A: int, mass_excess: float) -> float:
    """Calculate an atomic mass from its NUBASE mass excess.

    Parameters
    ----------
    A: int
        The number of nucleons in the nucleus.
    mass_excess: float
        The mass excess (M - A u) c^2, in keV.

    Returns
    -------
    float
        The atomic mass, in u.

    """
    kev = kilo * eV
    eu = atomic_mass * c ** 2
    return A + (mass_excess * kev / eu)


def nubase_colspecs(format):
    """Return the fixed-width column specifications for a NUBASE edition.

    Parameters
    ----------
    format: str
        The NUBASE edition: '1997', '2003', '2012', '2016' or '2020'.

    Returns
    -------
    list of (name, (start, end), dtype)
        Only the columns that are read are included.

    """
    level = {
        '1997': 0,
        '2003': 0,
        '2012': 1,
        '2016': 1,
        '2020': 2,
    }[format]
    columns = [
        ('a', 3, int),
        (None, 1, None),
        ('zzzi', 4, int),
        (None, 3, None),
        ('name', 6, str),
        (None, 1, None),
        ('mass', 11 if level <= 1 else 13, float),
        ('dmass', 9 if level <= 1 else 11, float),
        ('exc', 10 if level <= 1 else 12, float),
        ('dexc', 8 if level <= 1 else 11, float),
        ('or', 2, str),
        ('u', 1, str),
        ('i', 1, str),
        ('T', 9, half_life),
        ('Tu', 2, str),
        (None, 1, None),
        ('dT', 7, None),
        ('jpi', 14, str),
        ('ey', 2, str),
        (None, 10, None),
        ('disc', 0 if level <= 0 else 4, str),
        (None, 1, None),
        ('BR', 90, str),
    ]
    i = -1
    colspecs = []
    for name, length, dtype in columns:
        if name and length and dtype:
            colspecs.append(
                (name, (i + 1, i + 1 + length), dtype)
            )
        i += length
    return colspecs


def half_life(string):
    """Parse a NUBASE half-life value (without its unit).

    Returns ``inf`` for stable nuclei, 0.0 for particle-unbound ones, and NaN
    for resonances or missing values. Uncertainty markers (``#<>~``) are
    stripped.
    """
    if not string or 'R' in string:
        return nan
    string = string.strip(' #<>~')
    if string in ('stbl','contamnt'):
        return inf
    elif not string or string == 'p-unst':
        return 0.0
    else:
        return float(string)


def optional_float(string):
    """Parse a float, returning NaN for an empty or 'non-exist' value."""
    if not string:
        return nan
    string = string.strip(' #<>~')
    if string in ('non-exist',):
        return nan
    return float(string)


@np.vectorize
def parse_name(name, i):
    """Convert a NUBASE name such as ``235U`` or ``242Amm`` to ``U235`` or ``Am242m``.

    Parameters
    ----------
    name: str
        The NUBASE nuclide name, with the mass number first.
    i: int
        The NUBASE isomer index (see ``isomers``).
    """
    match = parse.search('{:d}{:l}', name.replace(' ', ''))
    if i > 0:
        return match[1].removesuffix(isomers[i]).rstrip('x') + str(match[0]) + isomers[i]
    else:
        return match[1].capitalize() + str(match[0])


@np.vectorize
def parse_abundance(string):
    """Return the natural abundance fraction from an ``IS=<percent>`` entry, or 0.0."""
    if not string:
        return 0.0
    if match := parse.search('IS={:g}', string):
        return match[0] / 100.0
    else:
        return 0.0


def ispositive(x):
    """Elementwise ``x`` is finite and positive."""
    return np.isfinite(x) & (x > 0)


def parse_nubase(input, output, format):
    """Parse the NUBASE file ``input`` and write the package CSV to ``output``.

    See the module documentation for the output format.

    Raises
    ------
    ValueError
        If an element's natural abundances are nonzero but do not sum to 1.
    """
    (*names,), (*colspecs,), (*_dtypes,) = unzip(nubase_colspecs(format))
    converters = {
        'mass': optional_float,
        'dmass': optional_float,
        'exc': optional_float,
        'dexc': optional_float,
        'T': half_life,
    }
    with open(input) as file:
        str_io = StringIO(''.join(line for line in file if not line.startswith('#')))
        df = pd.read_fwf(str_io,
                         colspecs=colspecs,
                         names=names,
                         converters=converters,
                         keep_default_na=False,
                         )
    df = df[~np.isin(df['or'], ['EU', 'RN'])]
    Z, m = np.divmod(df['zzzi'], 10)
    df['T'] = np.nan_to_num(df['T'], nan=0.0, posinf=inf)
    A = df['a']
    mass = calc_mass(A, df['mass'])
    hl = np.where(ispositive(df['T']),
                  df['T'] * parse_time_unit(df['Tu']),
                  df['T'])
    decay = np.log(2) / hl
    excitation_energy = np.where(m == 0, 0.0,
                                 np.where(df['exc'] > 0.0, df['exc'] * kilo, np.nan))
    abundance = parse_abundance(df['BR'])
    zaid = Z * 10000 + A * 10 + m
    dg = pd.DataFrame({'z': Z.values,
                       'a': A.values,
                       'm': m.values,
                       'name': parse_name(df['name'], m),
                       'mass': mass.values,
                       'decay': decay,
                       'abundance': abundance,
                       'excitation_energy': excitation_energy,
                       }, index=zaid)
    dg = dg.loc[(dg['m'] <= 6) & (dg['mass'] > 0.0)]
    dn = {}
    for z, dd in dg.groupby('z'):
        if dd['abundance'].sum() == 0.0:
            continue
        if np.isclose(dd['abundance'].sum(), 1.0, atol=1e-4, rtol=0.0):
            dd = dd[dd['abundance'] > 0.0]
            dn[z * 10000] = {
                'z': z,
                'a': 0,
                'm': 0,
                'name': parse.search('{:l}', dd['name'].iloc[0])[0],
                'mass': np.average(dd['mass'],
                                   weights=dd['abundance']),
                'decay': 0.0,
                'abundance': np.nan,
                'excitation_energy': np.nan,
            }
        else:
            raise ValueError('Wrong sum of abundances')
    dn = pd.DataFrame.from_dict(dn, orient='index')
    dg = pd.concat((dg, dn)).sort_index()
    dg.to_csv(output)


if __name__ == '__main__':
    from argparse import ArgumentParser

    parser = ArgumentParser()
    parser.add_argument('format', choices=['1997',
                                           '2003',
                                           '2012',
                                           '2016',
                                           '2020'],
                        help='nubase file format')
    parser.add_argument('inp', help='input nubase file')
    parser.add_argument('out', help='output csv file')
    args = parser.parse_args()

    parse_nubase(args.inp, args.out, args.format)

