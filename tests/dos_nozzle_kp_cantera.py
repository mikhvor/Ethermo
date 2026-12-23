"""Independent gas-only DOS KP test, using Cantera/SciPy and NASA9.

Usage: py -3.12 tests/dos_nozzle_kp_cantera.py <ethermo.exe>
Both programs use the same NASA9 data; this is neither experimental
validation nor a claim of full ASTRA nozzle equivalence.
"""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct
from scipy.optimize import minimize_scalar

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
import nasa_alkali_cantera as nasa

exe = Path(sys.argv[1]).resolve()
species, phases, _ = nasa.load_species(['N2'])
assert phases['N2'] == 'gas'
gas = ct.Solution(name='N2', thermo='ideal-gas', species=[species['N2']])
p0, t0 = 200000., 2000.
n_mol = 1/.0280134
R = ct.gas_constant/1000
gas.TPX = t0, p0, {'N2': 1}
entropy, h0 = gas.entropy_mass, gas.enthalpy_mole/1000*n_mol


def at_pressure(p):
    gas.SP = entropy, p
    temperature, enthalpy = gas.T, gas.enthalpy_mole/1000*n_mol
    volume = n_mol*R*temperature/p
    velocity = math.sqrt(2*(h0-enthalpy))
    return temperature, enthalpy, volume, velocity, velocity/volume


opt = minimize_scalar(lambda logp: -at_pressure(math.exp(logp))[4],
                      bounds=(math.log(.25*p0), math.log(.8*p0)),
                      method='bounded', options={'xatol': 1e-12})
assert opt.success
pressure = math.exp(opt.x)
temperature, enthalpy, volume, velocity, flux = at_pressure(pressure)
dp = pressure*1e-4
v_minus = at_pressure(pressure-dp)[2]
v_plus = at_pressure(pressure+dp)[2]
sound = math.sqrt(-volume*volume*(2*dp)/(v_plus-v_minus))
assert abs(sound/velocity-1) < 1e-5


def invoke(source, *args):
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/'job.txt'
        path.write_text(source, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), *args],
                              capture_output=True, encoding='utf-8')


def success(source, *args):
    result = invoke(source, *args)
    assert result.returncode == 0, (source, result.returncode, result.stdout, result.stderr)
    document = json.loads(result.stdout)
    assert document['status'] == 'complete' and document['points'][0]['status'] == 'ok'
    return document


def near(actual, expected, tolerance=.002):
    assert math.isfinite(actual) and abs(actual/expected-1) < tolerance, (actual, expected)


args = ('--candidates', 'N2', '--t-min', '1000', '--t-max', '2200')
source = '<Noion>P=.2,T=2000,PA=KP,.1,KP,(100%N2);'
doc = success(source, *args)
assert doc['input']['nozzle_conditions'] == ['KP', .1, 'KP']
sections = doc['points'][0]['nozzle']['sections']
assert len(sections) == 3 and sections[0]['critical'] and sections[2]['critical']
assert not sections[1].get('critical', False)
near(sections[1]['exit_state']['pressure_Pa'], 100000., 1e-12)
assert sections[0] == sections[2]
kp = sections[0]
state = kp['exit_state']
for actual, reference in ((state['pressure_Pa'], pressure), (state['temperature_K'], temperature),
                          (state['properties']['enthalpy_J'], enthalpy),
                          (state['properties']['ideal_gas_volume_m3'], volume),
                          (kp['velocity_m_s'], velocity), (kp['mass_flux_kg_m2_s'], flux),
                          (kp['sound_speed_m_s'], sound)):
    near(actual, reference)
assert state['max_kkt_residual'] < 1e-8
assert kp['local_pressure_bracket_Pa'][0] < state['pressure_Pa'] < kp['local_pressure_bracket_Pa'][1]
assert any('local' in w.lower() and 'uniqueness' in w.lower() for w in kp['warnings'])
report = invoke(source, *args, '--dos-output')
assert report.returncode == 0 and 'КРИТИЧЕСКОЕ СЕЧЕНИЕ' in report.stdout

technical = f'<Noion<InTE<PrTE>P={p0/98066.5:.17g},T=2000,PA=KP,{100000/98066.5:.17g},(100%N2);'
technical_doc = success(technical, *args)
near(technical_doc['points'][0]['nozzle']['sections'][0]['exit_state']['pressure_Pa'], pressure)
technical_report = invoke(technical, *args, '--dos-output')
assert technical_report.returncode == 0 and 'P выхода, ата' in technical_report.stdout

automatic = success('<Noion>P=.2,T=2000,PA=KP,(100%N2);', '--t-min', '1000', '--t-max', '2200')
assert {'N2', 'N'} <= set(automatic['points'][0]['candidates'])
assert automatic['points'][0]['nozzle']['sections'][0]['critical']

ion = invoke('<Ion>P=.2,T=2000,PA=KP,(100%N2);', '--t-min', '1000', '--t-max', '2200')
if ion.returncode == 0:
    ion_state = json.loads(ion.stdout)['points'][0]['nozzle']['sections'][0]['exit_state']
    pos = sum(a['amount_mol']*max(a['charge'], 0) for a in ion_state['species'])
    neg = sum(a['amount_mol']*max(-a['charge'], 0) for a in ion_state['species'])
    assert pos > 0 and neg > 0 and abs(pos-neg) < 1e-9*max(pos, neg)
else:
    assert ion.returncode == 3 and 'deadline' in json.loads(ion.stdout)['points'][0]['error'].lower()

too_narrow = invoke('<Noion>P=.2,T=2000,PA=KP,(100%N2);', '--candidates', 'N2', '--t-min', '1900', '--t-max', '2200')
assert too_narrow.returncode == 3 and json.loads(too_narrow.stdout)['status'] == 'failed'
# Frex uses the equilibrium throat before freezing the downstream flow.
# Each chamber in the pressure list has its own critical pressure.
frozen = success('<Noion<Frex>P=.2,.3,T=2000,PA=KP,(100%N2);', *args)
assert [p['value'] for p in frozen['points']] == [.2, .3]
for point in frozen['points']:
    throat, = point['nozzle']['sections']
    assert throat['critical']
    near(throat['exit_state']['pressure_Pa'], pressure * point['value'] / .2)
    near(throat['exit_state']['temperature_K'], temperature)
    near(throat['velocity_m_s'], velocity)
    near(throat['sound_speed_m_s'], sound)

for bad in ('<Noion<NoSol>P=.2,T=2000,PA=KP,(100%N2);',
            '<Noion>P=.2,T=2000,FOTH=2,DOTH=2,(100%N2);',
            '<Noion>P=.2,T=2000,PA=KP,FOTH=2,(100%N2);'):
    result = invoke(bad, *args)
    assert result.returncode != 0 and not result.stdout, (bad, result.stdout, result.stderr)
print('KP: pressure, temperature, flow, sound speed and DOS order agree with Cantera/SciPy')
