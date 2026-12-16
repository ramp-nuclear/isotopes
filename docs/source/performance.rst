Memory and Performance
======================
ZAIDs and Isotopes are used everywhere in larger codebases, for example as
dictionary keys for material compositions, so the package keeps them as cheap
as plain integers.

ZAID objects
------------
A :class:`~isotopes.zaid.ZAID` is an ``int`` subclass with no per-instance
``__dict__`` (it uses ``__slots__ = ()``). It hashes and compares like its
integer value, so ``{ZAID(92, 235, 0): 1.0}[922350]`` works.

ZAIDs are not cached. Creating the same ZAID twice gives two equal objects,
which are not necessarily the same object, so compare ZAIDs with ``==``, never
with ``is``.

Isotope objects
---------------
Isotopes are singletons: each ``(Z, A, m)`` is created once, then reused, so
``Isotope(92, 235, 0) is U235``. Like ZAIDs, they have no per-instance data.
``mass``, ``decay`` and ``abundance`` are read-only properties that look up a
single table, which is loaded from the bundled CSV when the package is imported.
The abundance dictionary of a natural element is built the first time it is
read, and then reused.

Importing the package needs only the standard library and ``bidict``.
pandas, numpy and scipy are needed only to regenerate the data
(see :doc:`data`).

Costs and trade-offs
--------------------
Approximate numbers, measured on CPython 3.14:

=========================================  ==================
Operation                                  Cost
=========================================  ==================
``import isotopes``                        ~0.25 s, ~5.5 MB
A ZAID object                              44 bytes
Creating a new Isotope                     ~1 µs
Creating an Isotope that already exists    ~0.2 µs
Reading ``mass`` or ``decay``              ~100 ns
Reading ``abundance``                      ~140 ns
=========================================  ==================

Because the attributes are looked up rather than stored on each object, reading
them is a few times slower than reading a plain attribute. This only matters in
tight loops that read the same attributes many times. In that case, read them
once into local variables or a dictionary before the loop:

.. code-block:: python

   masses = {iso: iso.mass for iso in composition}
