"""Tests that the data contained in some Isotopes fits the known values.

If these tests break, it could be because the underlying data was updated,
but in any other case this is probably a big no-no.

"""
import math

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
def test_isomer_excitation_energy_in_eV(name, energy):
    assert getattr(isotopes, name).excitation_energy == pytest.approx(energy, rel=1e-9)


def test_excitation_energy_is_a_float():
    assert type(isotopes.Na24m.excitation_energy) is float


@pytest.mark.parametrize('name', ['H', 'Fe', 'U'])
def test_element_excitation_energy_is_nan(name):
    assert math.isnan(getattr(isotopes, name).excitation_energy)


def test_excitation_energy_is_zero_for_every_ground_state_and_known_for_every_isomer():
    d = isotopes.Isotope._data
    nuclides = [isotopes.Isotope.from_int(key) for key in d]
    ground = [nuc for nuc in nuclides if nuc.m == 0 and nuc.A > 0]
    isomers = [nuc for nuc in nuclides if nuc.m > 0 and nuc.A > 0]
    assert all(nuc.excitation_energy == 0.0 for nuc in ground)
    assert all(not math.isnan(nuc.excitation_energy) for nuc in isomers)


@pytest.mark.parametrize('name', ['Ru91m', 'Pm154m', 'Sc56m'])
def test_isomer_excitation_energy_is_clipped_to_zero_when_nubase_gives_it_below_zero(name):
    # NUBASE2020: 91Ru m at -340(500) keV, 154Pm m at -230(50) keV, 56Sc m at 0#(100) keV
    assert getattr(isotopes, name).excitation_energy == 0.0
