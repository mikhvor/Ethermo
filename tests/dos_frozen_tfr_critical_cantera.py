"""Compare a mixed equilibrium/frozen nozzle with Cantera and NASA9 data.

Usage: py -3.12 tests/dos_frozen_tfr_critical_cantera.py <ethermo.exe>
Both implementations use the same NASA9 data; this is not physical validation.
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
assert all(phases[name] == 'gas' for name in names)


def invoke(source, candidates=names, tmax=4000):
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/'case.txt'
        path.write_text(source, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), '--candidates', ','.join(candidates),
                               '--t-min', '1200', '--t-max', str(tmax)],
                              capture_output=True, encoding='utf-8')


def run(source, candidates=names, tmax=4000):
    proc = invoke(source, candidates, tmax)
    assert proc.returncode == 0, (source, proc.returncode, proc.stdout, proc.stderr)
    doc = json.loads(proc.stdout)
    assert doc['status'] == 'complete' and doc['points'][0]['status'] == 'ok'
    return doc


def near(actual, expected, tolerance=.004):
    assert math.isfinite(actual) and math.isfinite(expected)
    assert abs(actual-expected) <= tolerance*max(abs(expected), 1.), (actual, expected)


for boundary, astra in ((3300, (115223., 3334.11, 2771.07, 4671.53)),
                        (3400, (114879., 3217.73, 2617.70, 4612.2))):
    source = f'<Noion<Frex>P=.2,T=3500,Tfr={boundary},PA=KP,.05,(50%H2),(50%O2);'
    doc = run(source)
    atoms = doc['input']['element_moles']
    gas = ct.Solution(name='H-O', thermo='ideal-gas', species=[species[n] for n in names])
    initial = {'H2': atoms['H']/2, 'O2': atoms['O']/2}
    gas.TPX = 3500, 200000, initial
    gas.equilibrate('TP', rtol=1e-11)
    entropy, chamber_h = gas.entropy_mass, gas.enthalpy_mass

    def equilibrium(p):
        gas.SP = entropy, p
        gas.equilibrate('SP', rtol=1e-10)
        speed = math.sqrt(2*(chamber_h-gas.enthalpy_mass))
        return gas.T, gas.enthalpy_mass, 1/gas.density, speed, speed*gas.density

    freeze_p = math.exp(brentq(lambda logp: equilibrium(math.exp(logp))[0]-boundary,
                               math.log(50000), math.log(199999), xtol=1e-11))
    equilibrium(freeze_p)
    freeze_x = gas.X.copy()

    def mixed(p):
        if p >= freeze_p:
            return equilibrium(p)
        gas.TPX = boundary, freeze_p, freeze_x
        gas.SP = entropy, p  # Fixed composition, no equilibrium solve.
        speed = math.sqrt(2*(chamber_h-gas.enthalpy_mass))
        return gas.T, gas.enthalpy_mass, 1/gas.density, speed, speed*gas.density

    # ASTRA's observed criterion retains equilibrium critical enthalpy even
    # when the composition was frozen before the critical section. Its
    # frozen state is generally not the maximum of the mixed mass flux.
    optimum = minimize_scalar(lambda logp: -equilibrium(math.exp(logp))[4],
                              bounds=(math.log(.25*200000), math.log(.8*200000)),
                              method='bounded', options={'xatol': 1e-10})
    assert optimum.success
    eq_critical_p = math.exp(optimum.x)
    eq_critical = equilibrium(eq_critical_p)
    if freeze_p > eq_critical_p:
        critical_p = math.exp(brentq(lambda logp: mixed(math.exp(logp))[1]-eq_critical[1],
                                     math.log(50000), math.log(freeze_p), xtol=1e-11))
    else:
        critical_p = eq_critical_p
    critical_ref = mixed(critical_p)
    exit_ref = mixed(50000)
    critical, output = doc['points'][0]['nozzle']['sections']
    assert critical['critical']
    near(critical['exit_state']['pressure_Pa'], critical_p)
    near(critical['exit_state']['temperature_K'], critical_ref[0])
    near(critical['velocity_m_s'], critical_ref[3])
    assert (critical.get('model') == 'frozen') == (boundary == 3400)
    assert output['model'] == 'frozen'
    near(output['exit_state']['temperature_K'], exit_ref[0])
    near(output['velocity_m_s'], exit_ref[3])
    near(critical['exit_state']['pressure_Pa'], astra[0], .02)
    near(critical['exit_state']['temperature_K'], astra[1], .05)
    near(output['exit_state']['temperature_K'], astra[2], .02)
    near(output['velocity_m_s'], astra[3], .02)

    for mode, ratio in (('FOTH', 2.), ('DOTH', 4.)):
        area = run(f'<Noion<Frex>P=.2,T=3500,Tfr={boundary},{mode}=2,(50%H2),(50%O2);')
        c, section = area['points'][0]['nozzle']['sections']
        assert c['critical']
        target_p = math.exp(brentq(lambda logp: mixed(math.exp(logp))[4]-critical_ref[4]/ratio,
                                   math.log(.01*200000), math.log(critical_p), xtol=1e-11))
        expected = mixed(target_p)
        near(section['exit_state']['pressure_Pa'], target_p)
        near(section['exit_state']['temperature_K'], expected[0])
        near(section['velocity_m_s'], expected[3])
        near(critical['mass_flux_kg_m2_s']/section['mass_flux_kg_m2_s'], ratio)

# ASTRA treats Tfr exactly at chamber temperature as a special case: it
# reports the equilibrium throat but freezes numeric exits at the chamber.
equal = run('<Noion<Frex>P=.2,T=3500,Tfr=3500,PA=.15,KP,.05,(50%H2),(50%O2);')
sections = equal['points'][0]['nozzle']['sections']
assert len(sections) == 3 and sections[0]['critical'] and sections[0].get('model') != 'frozen'
near(sections[0]['exit_state']['pressure_Pa'], 115223., .02)
assert all(section['model'] == 'frozen' for section in sections[1:])
near(sections[1]['exit_state']['temperature_K'], 3262.07, .02)
near(sections[2]['exit_state']['temperature_K'], 2474.54, .02)
equal_area = run('<Noion<Frex>P=.2,T=3500,Tfr=3500,FOTH=2,(50%H2),(50%O2);')
critical, section = equal_area['points'][0]['nozzle']['sections']
assert critical['critical'] and critical.get('model') != 'frozen' and section['model'] == 'frozen'
near(section['exit_state']['pressure_Pa'], 18223.6, .02)
near(section['exit_state']['temperature_K'], 1898.85, .02)

# A second original ASTRA mixture shows the constant-enthalpy criterion is an
# approximation: the printed critical enthalpy differs by about 0.054%.
air_names = ['N2', 'O2', 'N', 'O', 'NO']
air_species, air_phases, _ = nasa.load_species(air_names)
assert all(air_phases[name] == 'gas' for name in air_names)
air = run('<Noion<Frex>P=.2,T=4000,Tfr=3900,PA=KP,.05,(80%N2),(20%O2);', air_names, 5000)
atoms = air['input']['element_moles']
gas = ct.Solution(name='N-O', thermo='ideal-gas', species=[air_species[n] for n in air_names])
gas.TPX = 4000, 200000, {'N2': atoms['N']/2, 'O2': atoms['O']/2}
gas.equilibrate('TP', rtol=1e-11)
air_entropy, air_h0 = gas.entropy_mass, gas.enthalpy_mass


def air_equilibrium(p):
    gas.SP = air_entropy, p
    gas.equilibrate('SP', rtol=1e-10)
    speed = math.sqrt(2*(air_h0-gas.enthalpy_mass))
    return gas.T, gas.enthalpy_mass, speed*gas.density


air_eq_opt = minimize_scalar(lambda logp: -air_equilibrium(math.exp(logp))[2],
                             bounds=(math.log(50000), math.log(160000)), method='bounded')
assert air_eq_opt.success
air_eq_p = math.exp(air_eq_opt.x)
air_eq_h = air_equilibrium(air_eq_p)[1]
air_freeze_p = math.exp(brentq(lambda logp: air_equilibrium(math.exp(logp))[0]-3900,
                               math.log(50000), math.log(199999)))
air_equilibrium(air_freeze_p)
air_freeze_x = gas.X.copy()


def air_frozen(p):
    gas.TPX = 3900, air_freeze_p, air_freeze_x
    gas.SP = air_entropy, p
    return gas.T, gas.enthalpy_mass, math.sqrt(2*(air_h0-gas.enthalpy_mass))


air_p = math.exp(brentq(lambda logp: air_frozen(math.exp(logp))[1]-air_eq_h,
                        math.log(50000), math.log(air_freeze_p)))
air_expected = air_frozen(air_p)
air_throat, air_exit = air['points'][0]['nozzle']['sections']
assert air_throat['critical'] and air_throat['model'] == 'frozen'
near(air_throat['exit_state']['pressure_Pa'], air_p)
near(air_throat['exit_state']['temperature_K'], air_expected[0])
near(air_throat['velocity_m_s'], air_expected[2])
near(air_throat['exit_state']['pressure_Pa'], 112624., .02)
near(air_throat['exit_state']['temperature_K'], 3548.58, .02)
near(air_throat['velocity_m_s'], 1182.42, .02)
assert air_exit['model'] == 'frozen'

# Tfr only 0.1 K below the chamber must be found without requiring a
# numerically resolvable flow velocity at the intermediate freeze point.
near_chamber = run('<Noion<Frex>P=.2,T=3500,Tfr=3499.9,PA=KP,.05,(50%H2),(50%O2);')
point = near_chamber['points'][0]
near(point['nozzle']['freeze_temperature']['pressure_Pa'], 199936.000869, 2e-6)
assert abs(point['nozzle']['freeze_temperature']['entropy_residual_J_per_K']) < 1e-4
critical, section = point['nozzle']['sections']
assert critical['critical'] and critical['model'] == 'frozen' and section['model'] == 'frozen'
near(critical['exit_state']['pressure_Pa'], 113027., .02)
near(critical['exit_state']['temperature_K'], 3041.52, .02)
print('Frex/Tfr critical and area sections agree with Cantera and ASTRA examples')
