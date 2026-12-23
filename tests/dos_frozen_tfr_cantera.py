"""Compare DOS Frex/Tfr against Cantera with the same NASA9 thermochemistry.

Usage: py -3.12 tests/dos_frozen_tfr_cantera.py <ethermo.exe>
Numerical comparison only; this does not validate the underlying data.
"""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct
from scipy.optimize import brentq

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
import nasa_alkali_cantera as nasa

exe = Path(sys.argv[1]).resolve()
names = ['H2', 'O2', 'H2O', 'H', 'O', 'OH']
species, phases, _ = nasa.load_species(names)
assert all(phases[name] == 'gas' for name in names)


def invoke(source):
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/'case.txt'
        path.write_text(source, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), '--candidates', ','.join(names),
                               '--t-min', '1200', '--t-max', '4000'],
                              capture_output=True, encoding='utf-8')


def run(source):
    proc = invoke(source)
    assert proc.returncode == 0, (proc.returncode, proc.stdout, proc.stderr)
    doc = json.loads(proc.stdout)
    assert doc['status'] == 'complete' and doc['points'][0]['status'] == 'ok'
    return doc


def near(actual, expected, tolerance=.003):
    assert math.isfinite(actual) and math.isfinite(expected)
    assert abs(actual-expected) <= tolerance*max(abs(expected), 1.), (actual, expected)


suffix = 'P=.2,T=3500,PA=.15,.05,(50%H2),(50%O2);'
source = '<Noion<Frex>' + suffix.replace('PA=', 'Tfr=3300,PA=')
doc = run(source)
atoms = doc['input']['element_moles']
gas = ct.Solution(name='H-O', thermo='ideal-gas', species=[species[n] for n in names])
gas.TPX = 3500, 200000, {'H2': atoms['H']/2, 'O2': atoms['O']/2}
gas.equilibrate('TP', rtol=1e-11)
entropy, chamber_h = gas.entropy_mass, gas.enthalpy_mass


def equilibrium_at(p):
    gas.SP = entropy, p
    gas.equilibrate('SP', rtol=1e-10)
    return gas.T, gas.enthalpy_mass, 1/gas.density


root_p = math.exp(brentq(lambda logp: equilibrium_at(math.exp(logp))[0]-3300,
                         math.log(50000), math.log(150000), xtol=1e-11))
equilibrium_at(root_p)
frozen_fractions = {name: gas[name].X[0] for name in names}
gas.SP = entropy, 50000  # fixed equilibrium composition at Tfr
frozen_expected = gas.T, gas.enthalpy_mass, 1/gas.density
frozen_speed = math.sqrt(2*(chamber_h-gas.enthalpy_mass))
eq_expected = equilibrium_at(150000)
sections = doc['points'][0]['nozzle']['sections']
assert len(sections) == 2
eq, frozen = sections
assert eq.get('model') != 'frozen' and frozen['model'] == 'frozen'
near(eq['exit_state']['temperature_K'], eq_expected[0])
near(eq['exit_state']['properties']['enthalpy_J'], eq_expected[1])
state = frozen['exit_state']
assert 'max_kkt_residual' not in state
near(state['temperature_K'], frozen_expected[0])
near(state['enthalpy_J'], frozen_expected[1])
near(state['entropy_J_per_K'], entropy)
near(state['ideal_gas_volume_m3'], frozen_expected[2])
near(frozen['velocity_m_s'], frozen_speed)
amounts = {entry['name']: entry['amount_mol'] for entry in state['species']}
total = sum(amounts.values())
for name in names:
    assert abs(amounts.get(name, 0.)/total-frozen_fractions[name]) < 4e-5, name
near(eq['exit_state']['temperature_K'], 3411.92, .02)
near(state['temperature_K'], 2771.07, .02)
near(frozen['velocity_m_s'], 4671.53, .02)

# No Frex and out-of-path Tfr must stay on the equilibrium path.
for prefix in ('<Noion>', '<Noion<Frex>'):
    for boundary in (2800, 3600):
        value = run(prefix + suffix.replace('PA=', f'Tfr={boundary},PA='))
        assert all(s.get('model') != 'frozen' for s in value['points'][0]['nozzle']['sections'])
for boundary in (0, 3500):
    value = run('<Noion<Frex>' + suffix.replace('PA=', f'Tfr={boundary},PA='))
    assert all(s.get('model') == 'frozen' for s in value['points'][0]['nozzle']['sections'])
print('Frex/Tfr gas nozzle agrees with Cantera and one ASTRA H2/O2 example')


def check_hydrogen_series():
    # Resolve each exit independently using the 23 automatically selected
    # gases. NASA and Cantera round atomic weights differently, so preserve
    # atom counts and convert Cantera's mass-specific values to this feed.
    example = Path(__file__).resolve().parents[1] / 'examples' / 'frex-hydrogen.inp'
    proc = subprocess.run([exe, '--dos-file', example], capture_output=True, check=True)
    series = json.loads(proc.stdout)
    assert series['status'] == 'complete' and len(series['points']) == 5
    products = series['points'][0]['candidates']
    assert len(products) == 23 and {'e-', 'H3O+', 'OH-'}.issubset(products)
    records, _, _ = nasa.load_species(products)
    mixture = ct.Solution(thermo='ideal-gas', species=[records[name] for name in products])
    hydrogen, oxygen = (1/7)/.00100794, (6/7)/.0159994
    feed = {'H2': hydrogen/2, 'O2': oxygen/2}
    h0 = (-4353.91 - 6*398.3)*1000/7
    mixture.TPX = 3500, 20e6, feed
    mass = mixture.mean_molecular_weight * sum(feed.values()) / 1000

    def thermo(temperature, pressure):
        mixture.TPX = temperature, pressure, feed
        mixture.equilibrate('TP', solver='element_potential', rtol=1e-11, max_steps=5000)
        return mixture.enthalpy_mass*mass, mixture.entropy_mass*mass

    def verify(state):
        assert abs(state['temperature_K'] - mixture.T) < .001
        amounts = {item['name']: item['amount_mol'] for item in state['species']}
        assert set(amounts) == set(products)
        total = mass*1000 / mixture.mean_molecular_weight
        for name, fraction in zip(products, mixture.X):
            assert abs(fraction*total - amounts[name]) < 1e-5, name

    for pressure, point in zip((20, 19, 18, 17, 16), series['points']):
        chamber_p = pressure*1e6
        chamber_t = brentq(lambda t: thermo(t, chamber_p)[0] - h0, 3200, 3800)
        _, s0 = thermo(chamber_t, chamber_p)
        verify(point['result']['tp_result'])
        nozzle = point['nozzle']
        assert len(nozzle['sections']) == 2
        for exit_p, section in zip((1e5, 5e4), nozzle['sections']):
            exit_t = brentq(lambda t: thermo(t, exit_p)[1] - s0, 1400, 1900)
            assert (exit_t < 1500) == (section.get('model') == 'frozen')
            if exit_t < 1500:
                freeze_p = brentq(lambda p: thermo(1500, p)[1] - s0, exit_p, 1e5)
                assert abs(freeze_p - nozzle['freeze_temperature']['pressure_Pa']) < .1
                thermo(1500, freeze_p)
                mixture.SP = s0/mass, exit_p
            else:
                thermo(exit_t, exit_p)
            verify(section['exit_state'])
            velocity = math.sqrt(2*(h0 - mixture.enthalpy_mass*mass))
            assert abs(velocity - section['velocity_m_s']) < .01


check_hydrogen_series()
print('Frex/Tfr ionized hydrogen series agrees with Cantera at five chamber pressures')
