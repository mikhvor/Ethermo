"""Compare throat-frozen nozzle with Cantera using the same NASA9 data.

Usage: py -3.12 tests/dos_frozen_throat_cantera.py <ethermo.exe>
Numerical comparison only; this does not validate thermodynamic data.
"""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct
from scipy.optimize import brentq, minimize_scalar

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
import nasa_alkali_cantera as nasa

exe = Path(sys.argv[1]).resolve()
names = ['H2', 'O2', 'H2O', 'H', 'O', 'OH']
species, phases, _ = nasa.load_species(names)
assert all(phases[n] == 'gas' for n in names)


def invoke(source):
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/'case.txt'
        path.write_text(source, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), '--candidates', ','.join(names),
                               '--t-min', '1200', '--t-max', '4000'],
                              capture_output=True, encoding='utf-8')


def near(actual, expected, tolerance=.003):
    assert math.isfinite(actual) and math.isfinite(expected)
    assert abs(actual-expected) <= tolerance*max(abs(expected), 1.), (actual, expected)


source = '<Noion<Frex>P=.2,T=3500,PA=KP,.05,(50%H2),(50%O2);'
proc = invoke(source)
assert proc.returncode == 0, (proc.returncode, proc.stdout, proc.stderr)
doc = json.loads(proc.stdout)
assert doc['status'] == 'complete'
point = doc['points'][0]
assert point['status'] == 'ok'
atoms = doc['input']['element_moles']
gas = ct.Solution(name='H-O', thermo='ideal-gas', species=[species[n] for n in names])
gas.TPX = 3500, 200000, {'H2': atoms['H']/2, 'O2': atoms['O']/2}
gas.equilibrate('TP', rtol=1e-11)
entropy, chamber_h = gas.entropy_mass, gas.enthalpy_mass


def equilibrium_at(p):
    gas.SP = entropy, p
    gas.equilibrate('SP', rtol=1e-10)
    velocity = math.sqrt(2*(chamber_h-gas.enthalpy_mass))
    return gas.T, velocity, velocity*gas.density


opt = minimize_scalar(lambda logp: -equilibrium_at(math.exp(logp))[2],
                      bounds=(math.log(.25*200000), math.log(.8*200000)),
                      method='bounded', options={'xatol': 1e-10})
assert opt.success
critical_p = math.exp(opt.x)
critical = equilibrium_at(critical_p)
frozen_fractions = {name: gas[name].X[0] for name in names}
critical_flux = critical[2]


def frozen_at(p):
    gas.SP = entropy, p  # Do not equilibrate: retain the throat composition.
    speed = math.sqrt(2*(chamber_h-gas.enthalpy_mass))
    return gas.T, gas.enthalpy_mass, 1/gas.density, speed, speed*gas.density


def check_section(section, pressure, pressure_tolerance=1e-10):
    reference = frozen_at(pressure)
    assert section['model'] == 'frozen'
    state = section['exit_state']
    assert 'max_kkt_residual' not in state
    near(state['pressure_Pa'], pressure, pressure_tolerance)
    near(state['temperature_K'], reference[0])
    near(state['enthalpy_J'], reference[1])
    near(state['entropy_J_per_K'], entropy)
    near(state['ideal_gas_volume_m3'], reference[2])
    near(section['velocity_m_s'], reference[3])
    near(section['mass_flux_kg_m2_s'], reference[4])
    amounts = {entry['name']: entry['amount_mol'] for entry in state['species']}
    total = sum(amounts.values())
    for name in names:
        assert abs(amounts.get(name, 0.)/total-frozen_fractions[name]) < 4e-5, name


throat, exit_section = point['nozzle']['sections']
assert throat['critical']
near(throat['exit_state']['pressure_Pa'], critical_p)
near(throat['exit_state']['temperature_K'], critical[0])
near(throat['velocity_m_s'], critical[1])
check_section(exit_section, 50000.)
# One ASTRA run with a different thermodynamic database.
near(throat['exit_state']['pressure_Pa'], 115223., .02)
near(exit_section['exit_state']['temperature_K'], 2717.57, .02)
near(exit_section['velocity_m_s'], 4653.75, .02)

# ASTRA prints one throat first even when KP is repeated and comes after PA.
reordered = invoke('<Noion<Frex>P=.2,T=3500,PA=.05,.15,KP,.08,KP,(50%H2),(50%O2);')
assert reordered.returncode == 0, (reordered.returncode, reordered.stdout, reordered.stderr)
sections = json.loads(reordered.stdout)['points'][0]['nozzle']['sections']
assert len(sections) == 4 and sections[0]['critical']
for section, pressure in zip(sections[1:], (50000., 150000., 80000.)):
    check_section(section, pressure)
assert sections[2]['exit_state']['temperature_K'] > 3500
near(sections[2]['exit_state']['temperature_K'], 3551.36, .02)
near(sections[2]['velocity_m_s'], 2223.78, .02)

for key, value, ratio in [('FOTH', '2', 2.), ('DOTH', '2', 4.)]:
    proc = invoke(f'<Noion<Frex>P=.2,T=3500,{key}=KP,{value},(50%H2),(50%O2);')
    assert proc.returncode == 0, (proc.returncode, proc.stdout, proc.stderr)
    sections = json.loads(proc.stdout)['points'][0]['nozzle']['sections']
    assert sections[0]['critical']
    target_pressure = math.exp(brentq(lambda logp: frozen_at(math.exp(logp))[4]-critical_flux/ratio,
                                      math.log(.01*200000), math.log(critical_p), xtol=1e-11))
    check_section(sections[1], target_pressure, .003)
    near(critical_flux/sections[1]['mass_flux_kg_m2_s'], ratio)

without_kp = invoke('<Noion<Frex>P=.2,T=3500,FOTH=2,(50%H2),(50%O2);')
assert without_kp.returncode == 0, (without_kp.returncode, without_kp.stdout, without_kp.stderr)
sections = json.loads(without_kp.stdout)['points'][0]['nozzle']['sections']
assert len(sections) == 2 and sections[0]['critical'] and sections[1]['model'] == 'frozen'
near(sections[1]['exit_state']['pressure_Pa'], 19887.7, .02)

print('Throat-frozen nozzle agrees with Cantera and one ASTRA H2/O2 example')
