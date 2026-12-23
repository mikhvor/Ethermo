"""Check chamber-frozen gas nozzle against Cantera with the same NASA9 data.

Usage: py -3.12 tests/dos_frozen_nozzle_cantera.py <ethermo.exe>
This compares numerical implementations, not independent measurements.
"""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
import nasa_alkali_cantera as nasa

exe = Path(sys.argv[1]).resolve()
names = ['H2', 'O2', 'H2O', 'H', 'O', 'OH']
species, phases, _ = nasa.load_species(names)
assert all(phases[n] == 'gas' for n in names)


def invoke(source, *more):
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/'case.txt'
        path.write_text(source, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), '--candidates', ','.join(names),
                               '--t-min', '1200', '--t-max', '4000', *more],
                              capture_output=True, encoding='utf-8')


def near(actual, expected, tolerance=.003):
    assert math.isfinite(actual) and math.isfinite(expected)
    assert abs(actual-expected) <= tolerance*max(abs(expected), 1.), (actual, expected)


source = '<Noion<Frex>P=.2,T=3500,PA=.05,.1,(50%H2),(50%O2);'
proc = invoke(source)
assert proc.returncode == 0, (proc.returncode, proc.stdout, proc.stderr)
doc = json.loads(proc.stdout)
assert doc['status'] == 'complete' and doc['input']['frozen_nozzle']
point = doc['points'][0]
assert point['status'] == 'ok' and len(point['nozzle']['sections']) == 2
atoms = doc['input']['element_moles']
gas = ct.Solution(name='H-O', thermo='ideal-gas', species=[species[n] for n in names])
gas.TPX = 3500, 200000, {'H2': atoms['H']/2, 'O2': atoms['O']/2}
gas.equilibrate('TP', rtol=1e-11)
entropy, chamber_h = gas.entropy_mass, gas.enthalpy_mass
chamber_fractions = {name: gas[name].X[0] for name in names}
for section, pressure in zip(point['nozzle']['sections'], (50000., 100000.)):
    assert section['model'] == 'frozen'
    state = section['exit_state']
    assert 'max_kkt_residual' not in state
    gas.SP = entropy, pressure  # No equilibration: all mole fractions stay fixed.
    near(state['pressure_Pa'], pressure, 1e-12)
    near(state['temperature_K'], gas.T)
    near(state['enthalpy_J'], gas.enthalpy_mass)
    near(state['entropy_J_per_K'], entropy)
    near(state['ideal_gas_volume_m3'], 1/gas.density)
    near(section['velocity_m_s'], math.sqrt(2*(chamber_h-gas.enthalpy_mass)))
    assert abs(section['entropy_residual_J_per_K']) < 1e-4
    amounts = {entry['name']: entry['amount_mol'] for entry in state['species']}
    total = sum(amounts.values())
    for name in names:
        assert abs(amounts.get(name, 0.)/total - chamber_fractions[name]) < 3e-5, name

# ASTRA's frozen exit for this one mixture; database/model differ from NASA9.
exit_first = point['nozzle']['sections'][0]
near(exit_first['exit_state']['temperature_K'], 2474.54, .02)
near(exit_first['velocity_m_s'], 4531.69, .02)
text = invoke(source, '--dos-output')
assert text.returncode == 0 and 'заморож' in text.stdout.lower()
# The equilibrium path reaches the outlet before cooling to 2800 K.
# A Frex request alone does not imply a frozen outlet when Tfr is set.
delayed = invoke('<Noion<Frex>P=.2,T=3500,PA=.05,Tfr=2800,(50%H2),(50%O2);')
assert delayed.returncode == 0, delayed.stderr
nozzle = json.loads(delayed.stdout)['points'][0]['nozzle']
assert nozzle['freeze_temperature']['pressure_Pa'] is None
section, = nozzle['sections']
assert section.get('model') != 'frozen'
gas.SP = entropy, 50000.
gas.equilibrate('SP', rtol=1e-11)
assert gas.T > 2800
near(section['exit_state']['temperature_K'], gas.T)
near(section['velocity_m_s'], math.sqrt(2*(chamber_h-gas.enthalpy_mass)))
assert invoke(source.replace('PA=', 'Tfr=-1,PA=')).returncode != 0
print('Frozen nozzle: composition, entropy, energy and speed agree with Cantera and one ASTRA case')
