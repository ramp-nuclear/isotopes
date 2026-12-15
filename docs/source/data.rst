Data Source
===========
The physical data of :class:`~isotopes.isotope.Isotope` comes from the
NUBASE2020 evaluation:

   F.G. Kondev, M. Wang, W.J. Huang, S. Naimi and G. Audi,
   "The NUBASE2020 evaluation of nuclear physics properties",
   *Chinese Physics C* 45, 030001 (2021).

The package bundles it as ``isotopes/nubase2020.csv``, which holds one row per
nuclide or isomer and one row per natural element:

=============  ===================================================================
Column         Meaning
=============  ===================================================================
(index)        The ZAID value, ``Z * 10000 + A * 10 + m``.
``z, a, m``    Proton number, nucleon number (0 for a natural element), isomeric
               state.
``name``       Symbol-style name, e.g. ``U235``.
``mass``       Atomic mass (neutral atom, electrons included) in u. For natural
               elements, the abundance-weighted mean.
``decay``      ln(2)/half-life in 1/s. 0 for stable nuclei and natural elements;
               ``inf`` for nuclei NUBASE lists as particle-unbound or without a
               half-life.
``abundance``  Natural abundance as a fraction; 0 if not naturally occurring;
               empty for natural elements.
=============  ===================================================================

Only isomeric states up to ``m = 6`` are included. Natural elements are included
for the 84 elements whose isotopic abundances are given in NUBASE.

Regenerating the data
---------------------
The CSV is produced by ``isotopes/parse_nubase.py`` from the NUBASE2020 ASCII
file (``nubase_4.mas20.txt``, available from ANL). The script needs the
``nubase`` extra:

.. code-block:: bash

   pip install .[nubase]
   python isotopes/parse_nubase.py 2020 nubase_4.mas20.txt isotopes/nubase2020.csv

The script's module docstring describes the parsing in more detail.
