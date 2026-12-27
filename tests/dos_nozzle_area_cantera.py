"""Independent ideal-gas FOTH/DOTH nozzle checks against Cantera/SciPy.

Usage: py -3.12 tests/dos_nozzle_area_cantera.py <ethermo.exe>
Both solvers use the same NASA9 data. ASTRA comparisons cover selected inputs only.
They do not establish full equivalence or provide experimental validation.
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
species, phases, _ = nasa.load_species(['N2'])
assert phases['N2'] == 'gas'
gas = ct.Solution(name='N2', thermo='ideal-gas', species=[species['N2']])
p0, t0 = 200000., 2000.
n_mol = 1/.0280134
gas.TPX = t0, p0, {'N2': 1}
entropy = gas.entropy_mass
h0 = gas.enthalpy_mole/1000*n_mol


def state(p):
    gas.SP = entropy, p
    temp = gas.T
    enthalpy = gas.enthalpy_mole/1000*n_mol
    volume = n_mol*(ct.gas_constant/1000)*temp/p
    velocity = math.sqrt(2*(h0-enthalpy))
    return temp, volume, velocity, velocity/volume


def critical_state():
    opt = minimize_scalar(lambda logp: -state(math.exp(logp))[3],
                          bounds=(math.log(.25*p0), math.log(.8*p0)),
                          method='bounded', options={'xatol': 1e-12})
    assert opt.success
    pressure = math.exp(opt.x)
    return pressure, state(pressure)[3]


critical_pressure, critical_flux = critical_state()


def reference(area_ratio):
    p = math.exp(brentq(lambda logp: state(math.exp(logp))[3]/critical_flux - 1/area_ratio,
                        math.log(.01*p0), math.log(critical_pressure), xtol=1e-12))
    return p, state(p)


def invoke(source, *args):
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/'job.txt'
        path.write_text(source, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), *args],
                              capture_output=True, encoding='utf-8')


def success(source, *args):
    proc = invoke(source, *args)
    assert proc.returncode == 0, (source, proc.returncode, proc.stdout, proc.stderr)
    doc = json.loads(proc.stdout)
    assert doc['status'] == 'complete' and doc['points'][0]['status'] == 'ok', doc
    return doc['points'][0]['nozzle']['sections']


def near(actual, expected, tolerance=.002):
    assert math.isfinite(actual) and abs(actual/expected-1) < tolerance, (actual, expected)


args = ('--candidates', 'N2', '--t-min', '300', '--t-max', '2200')
sources = ('<Noion>P=.2,T=2000,FOTH=KP,2,4,(100%N2);',
           f'<Noion>P=.2,T=2000,DOTH=KP,{math.sqrt(2):.17g},2,(100%N2);')
all_sections = [success(source, *args) for source in sources]
for sections in all_sections:
    assert len(sections) == 3 and sections[0]['critical']
    critical = sections[0]
    near(critical['exit_state']['pressure_Pa'], critical_pressure)
    near(critical['mass_flux_kg_m2_s'], critical_flux)
    for section, ratio, astra_p, astra_t in zip(sections[1:], (2., 4.),
                                                (20765.3, 6797.6), (1165.21, 877.469)):
        p, (temp, volume, velocity, flux) = reference(ratio)
        actual = section['exit_state']
        assert actual['pressure_Pa'] < critical['exit_state']['pressure_Pa']
        near(actual['pressure_Pa'], p)
        near(actual['temperature_K'], temp)
        near(actual['properties']['ideal_gas_volume_m3'], volume)
        near(section['velocity_m_s'], velocity)
        near(section['mass_flux_kg_m2_s'], flux)
        near(critical['mass_flux_kg_m2_s']/section['mass_flux_kg_m2_s'], ratio)
        metadata = section['area_ratio']
        near(metadata['requested'], ratio, 1e-12)
        near(metadata['actual'], ratio)
        assert abs(metadata['relative_residual']) < .002
        low, high = metadata['pressure_bracket_Pa']
        assert low <= actual['pressure_Pa'] <= high < critical['exit_state']['pressure_Pa']
        assert metadata['iterations'] > 0
        near(actual['pressure_Pa'], astra_p, .01)
        near(actual['temperature_K'], astra_t, .01)
for a, b in zip(all_sections[0], all_sections[1]):
    near(a['exit_state']['pressure_Pa'], b['exit_state']['pressure_Pa'], 1e-5)

for bad in ('<Noion>P=.2,T=2000,FOTH=.9,(100%N2);',
            '<Noion>P=.2,T=2000,DOTH=.9,(100%N2);',
            '<Noion>P=.2,T=2000,FOTH=2,PA=.1,(100%N2);',
            '<Noion>P=.2,T=2000,FOTH=2,DOTH=2,(100%N2);',
            '<Noion>P=.2,T=2000,FOTH=KP,2,2,2,2,2,2,(100%N2);'):
    proc = invoke(bad, *args)
    assert proc.returncode != 0, (bad, proc.stdout, proc.stderr)

unreachable = invoke('<Noion>P=.2,T=2000,FOTH=100,(100%N2);', *args)
assert unreachable.returncode != 0, unreachable.stdout
# Exercise automatic candidates and the full default search, including
# the case where the throat itself loses the colder adjacent pressure.
for t0 in (950., 1000., 1100., 1200.):
    gas.TPX = t0, p0, {'N2': 1}
    entropy = gas.entropy_mass
    h0 = gas.enthalpy_mole/1000*n_mol
    critical_pressure, critical_flux = critical_state()
    for directive, ratios in [('FOTH=KP,2,4', (2., 4.)), ('DOTH=1,1.3,2', (1.69, 4.))]:
        sections = success(f'<Noion>P=.2,T={t0},{directive},(100%N2);')
        assert len(sections) == 3 and sections[0]['critical']
        near(sections[0]['exit_state']['pressure_Pa'], critical_pressure)
        near(sections[0]['mass_flux_kg_m2_s'], critical_flux)
        for section, ratio in zip(sections[1:], ratios):
            pressure, (temperature, volume, speed, flux) = reference(ratio)
            near(section['exit_state']['pressure_Pa'], pressure)
            near(section['exit_state']['temperature_K'], temperature)
            near(section['exit_state']['properties']['ideal_gas_volume_m3'], volume)
            near(section['velocity_m_s'], speed)
            near(section['mass_flux_kg_m2_s'], flux)
        if t0 == 1200.:
            middle = 658.401 if directive.startswith('FOTH') else 714.429
            for section, astra_t in zip(sections, (1027.95, middle, 479.141)):
                near(section['exit_state']['temperature_K'], astra_t, .002)
print('FOTH/DOTH: N2 supersonic area ratios match Cantera/SciPy and selected ASTRA cases')

# With N fixed, the remaining nitrogen can only be N2. Cantera's
# constant-composition isentrope is an independent reference for both
# nozzle models, including a specified freeze temperature on either side
# of the throat. Use the same input mass basis as the DOS reader.
species, phases, _ = nasa.load_species(['N', 'N2'])
gas = ct.Solution(name='fixed-N', thermo='ideal-gas', species=[species['N'], species['N2']])
t0 = 2000.
for atomic_n in (.1, 7.):
    amounts = {'N': atomic_n, 'N2': (1/.0140067-atomic_n)/2}
    n_mol = sum(amounts.values())
    gas.TPX = t0, p0, amounts
    entropy = gas.entropy_mass
    h0 = gas.enthalpy_mole/1000*n_mol
    critical_pressure, critical_flux = critical_state()
    sonic_t = state(critical_pressure)[0]
    for model, freeze in (('', ''), ('<Frex', ''), ('<Frex', ',Tfr=1500'), ('<Frex', ',Tfr=1850'),
                          ('<Frex', f',Tfr={sonic_t:.6f}')):
        for target, ratio in (('FOTH=KP,2', 2.), ('DOTH=KP,1.5', 2.25), ('PA=KP,.02', None)):
            source = f'<Noion{model}>P=.2,T=2000,{target}{freeze},(100%N2),FIX=N-{atomic_n};'
            sections = success(source)
            assert len(sections) == 2, source
            expected = reference(ratio) if ratio else (20000., state(20000.))
            for section, (p, values) in zip(sections, [(critical_pressure, state(critical_pressure)), expected]):
                actual = section['exit_state']
                moles = {s['name']: s['amount_mol'] for s in actual['species']}
                assert moles['N'] == atomic_n
                near(moles['N2'], amounts['N2'], 1e-10)
                near(actual['pressure_Pa'], p)
                near(actual['temperature_K'], values[0])
                near(section['velocity_m_s'], values[2])
                near(section['mass_flux_kg_m2_s'], values[3])
print('Fixed N: both nozzle models conserve atomic N and match Cantera/SciPy')

# Independent gases can span more than one NASA polynomial. A loose
# entropy solve can move the peak by almost a kelvin at high T0.
inert, _, _ = nasa.load_species(['Ar', 'Ne', 'He'])
for t0, keys in [(2000., ['Ar']), (4500., ['Ar', 'Ne']), (9000., ['He'])]:
    gas = ct.Solution(name='inert', thermo='ideal-gas', species=[inert[k] for k in keys])
    gas.TPX = t0, p0, {k: 1 for k in keys}
    n_mol = 1000/gas.mean_molecular_weight
    h0 = gas.enthalpy_mole/1000*n_mol
    entropy = gas.entropy_mass
    critical_pressure, _ = critical_state()
    expected_t = state(critical_pressure)[0]
    for model in ('', '<Frex'):
        feed = ','.join(f'[{k}]=1' for k in keys)
        throat, = success(f'<Noion{model}>P=.2,T={t0},PA=KP,{feed};')
        assert throat['critical']
        near(throat['exit_state']['pressure_Pa'], critical_pressure, 2e-5)
        assert abs(throat['exit_state']['temperature_K']-expected_t) < .02
print('Inert gases: equilibrium and Frex peaks match Cantera/SciPy across NASA fits')
