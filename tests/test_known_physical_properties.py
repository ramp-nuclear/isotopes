"""Tests that the data contained in some Isotopes fits the known values.

If these tests break, it could be because the underlying data was updated,
but in any other case this is probably a big no-no.

"""
import pytest

import isotopes


def test_u235_properties():
    U235 = isotopes.U235
    assert U235.symbol == 'U235'
    assert U235.name == 'Uranium235'
    assert U235.abundance == pytest.approx(0.0072, 1e-3)
    assert U235.mass == pytest.approx(235.044, 1e-6)


def test_al_properties():
    Al27 = isotopes.Al27
    assert Al27.symbol == 'Al27'
    assert Al27.name == 'Aluminium27'
    assert Al27.abundance == 1.0
    assert Al27.mass == pytest.approx(27, 1e-2)


def test_ground_state_excitation_energy_is_zero_by_Co60_example():
    assert isotopes.Co60.excitation_energy == 0.0


@pytest.mark.parametrize(
    'name, energy',
    [('Na24m', 472.2074e3),     # NUBASE2020, keV -> eV
     ('Ta180m', 75.3e3),        # the naturally occurring isomer
     ('Ag110m', 1.112e3),       # NUBASE's first state of Ag110, a 0.66 us level...
     ('Ag110n', 117.59e3),      # ...and its second, the 250 d isomer
     ])
def test_isomer_excitation_energy_is_a_float_in_eV(name, energy):
    excitation_energy = getattr(isotopes, name).excitation_energy
    assert type(excitation_energy) is float
    assert excitation_energy == pytest.approx(energy, rel=1e-9)


def test_excitation_energy_is_a_float():
    assert type(isotopes.Na24m.excitation_energy) is float


@pytest.mark.parametrize('name', ['H', 'Fe', 'U'])
def test_element_excitation_energy_is_none(name):
    assert getattr(isotopes, name).excitation_energy is None


def test_excitation_energy_is_zero_for_every_ground_state():
    d = isotopes.Isotope._data
    nuclides = [isotopes.Isotope.from_int(key) for key in d]
    ground = [nuc for nuc in nuclides if nuc.m == 0 and nuc.A > 0]
    assert all(nuc.excitation_energy == 0.0 for nuc in ground)


@pytest.mark.parametrize(
    'name',
    ['H', 'Fe',                 # elements
     'Pm154m', 'Sc56m',         # NUBASE2020: -230(50) keV and 0#(100) keV, level order uncertain
     ])
def test_unknown_excitation_energy_is_none(name):
    assert getattr(isotopes, name).excitation_energy is None
