"""Check fuel/oxidizer nozzle series against Cantera using the same NASA9 data.

Usage: py -3.12 tests/dos_fuel_nozzle_cantera.py <ethermo.exe>
This compares numerical implementations, not independent measurements.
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
names = ['H2', 'O2', 'H2O', 'H', 'O', 'OH']
species, phases, _ = nasa.load_species(names)
assert all(phases[n] == 'gas' for n in names)


def invoke(source):
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/'case.txt'
        path.write_text(source, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), '--candidates', ','.join(names),
                               '--t-min', '1000', '--t-max', '2500'],
                              capture_output=True, encoding='utf-8')


def near(actual, expected, tolerance=.003):
    assert math.isfinite(actual) and math.isfinite(expected)
    assert abs(actual-expected) <= tolerance*max(abs(expected), 1.), (actual, expected)


source = '<Noion>P=.2,T=2000,PA=KP,.1,FUEL=(H2),OX=(O2),ALPHA=1,2;'
proc = invoke(source)
assert proc.returncode == 0, (proc.returncode, proc.stdout, proc.stderr)
doc = json.loads(proc.stdout)
assert doc['status'] == 'complete' and [p['value'] for p in doc['points']] == [1, 2]
for point, astra in zip(doc['points'], [(113392., 1837.01, 1801.33), (112370., 1814.79, 1778.16)]):
    assert point['status'] == 'ok'
    atoms = point['element_moles']
    gas = ct.Solution(name='H-O', thermo='ideal-gas', species=[species[n] for n in names])
    gas.TPX = 2000, 200000, {'H2': atoms['H']/2, 'O2': atoms['O']/2}
    gas.equilibrate('TP', rtol=1e-11)
    entropy, chamber_enthalpy = gas.entropy_mass, gas.enthalpy_mass

    def exit_state(p):
        gas.SP = entropy, p
        gas.equilibrate('SP', rtol=1e-10)
        delta = chamber_enthalpy - gas.enthalpy_mass
        if delta <= 0:
            raise AssertionError(('nonpositive enthalpy drop', p, delta))
        velocity = math.sqrt(2*delta)
        return gas.T, 1/gas.density, velocity, velocity*gas.density

    opt = minimize_scalar(lambda logp: -exit_state(math.exp(logp))[3],
                          bounds=(math.log(.25*200000), math.log(.8*200000)),
                          method='bounded', options={'xatol': 1e-10})
    assert opt.success
    critical_p = math.exp(opt.x)
    critical = exit_state(critical_p)
    exit_values = exit_state(100000)
    throat, downstream = point['nozzle']['sections']
    assert throat['critical']
    near(throat['exit_state']['pressure_Pa'], critical_p)
    near(throat['exit_state']['temperature_K'], critical[0])
    near(throat['mass_flux_kg_m2_s'], critical[3])
    near(downstream['exit_state']['temperature_K'], exit_values[0])
    near(downstream['exit_state']['properties']['ideal_gas_volume_m3'], exit_values[1])
    near(downstream['velocity_m_s'], exit_values[2])
    # One original ASTRA run; its data/model differ from NASA9.
    near(throat['exit_state']['pressure_Pa'], astra[0], .02)
    near(throat['exit_state']['temperature_K'], astra[1], .02)
    near(downstream['exit_state']['temperature_K'], astra[2], .02)

print('Fuel/nozzle ALPHA series matches Cantera and one ASTRA H2/O2 example')
