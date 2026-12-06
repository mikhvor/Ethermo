"""Optional: py -3.12 tests/nasa_al2_equilibrium_cantera.py <ethermo.exe>.

Cantera VCS reference uses the same pinned NASA9 coefficients and pure
volume-free condensed phases. Agreement checks numerical implementation,
not experimental validity or equivalence to ASTRA's thermochemical data.
"""
import json
from pathlib import Path
import re
import subprocess
import sys
import cantera as ct

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
exe = str(Path(sys.argv[1]).resolve())
root = Path(__file__).resolve().parents[1]
lines = (root / 'data/thermo-subset.inp').read_text(encoding='utf-8').splitlines()
names = {'O2':'O2', 'O':'O', 'O3':'O3', 'AL':'Al', 'ALO':'AlO', 'ALO2':'AlO2',
         'AL2O':'Al2O', 'AL2O2':'Al2O2', 'AL2O3':'Al2O3', 'AL2':'Al2',
         'AL2O3(a)':'Al2O3(a)', 'AL2O3(L)':'Al2O3(L)'}
species = {}
i = 0
while i < len(lines):
    source = lines[i][:18].strip()
    metadata = lines[i+1]
    count = int(metadata[:2])
    if source in names:
        atoms = {}
        for offset in range(10, 50, 8):
            el = metadata[offset:offset+2].strip()
            amount = float(metadata[offset+2:offset+8])
            if el and amount:
                atoms[el.capitalize()] = amount
        coefficients = [count]
        for j in range(count):
            limits = lines[i+2+3*j]
            values = re.findall(r'[+-]?\d\.\d+D[+-]\d+', lines[i+3+3*j]+lines[i+4+3*j])
            assert len(values) in (9,10), (source, values)
            coefficients.extend([float(limits[:11]), float(limits[11:22])] +
                                [float(x.replace('D','E')) for x in values[:7]+values[-2:]])
        sp = ct.Species(names[source], atoms)
        sp.thermo = ct.Nasa9PolyMultiTempRegion(coefficients[1], coefficients[-10], 100000, coefficients)
        species[names[source]] = sp
    i += 2+3*count
assert set(species) == set(names.values())

for temperature in (2326, 2328, 3000):
    phase = 'Al2O3(a)' if temperature < 2327 else 'Al2O3(L)'
    gas_names = [n for n in names.values() if n not in ('Al2O3(a)','Al2O3(L)')]
    gas = ct.Solution(name='gas', thermo='ideal-gas', species=[species[n] for n in gas_names])
    gas.TPX = temperature, 100000, {'Al':2,'O':4}
    solid = ct.Solution(name='solid', thermo='fixed-stoichiometry', species=[species[phase]])
    solid.TP = temperature, 100000
    mix = ct.Mixture([(gas,6),(solid,0)])
    mix.T, mix.P = temperature, 100000
    mix.equilibrate('TP', solver='vcs', rtol=1e-13, max_steps=50000)
    expected = dict(zip(mix.species_names, map(float,mix.species_moles)))
    proc = subprocess.run([exe,'--temperature',str(temperature),'--pressure-pa','100000',
                           '--element','Al=2','--element','O=4'],
                          capture_output=True, encoding='utf-8')
    assert proc.returncode == 0, (temperature,proc.returncode,proc.stdout,proc.stderr)
    result = json.loads(proc.stdout)
    actual = {entry['name']:entry for entry in result['species']}
    assert set(actual) == set(expected), (set(actual),set(expected))
    for name in expected:
        value = actual[name]['amount_mol']
        assert value >= 0 and abs(value-expected[name]) < 1e-9, (temperature,name,value,expected[name])
        assert actual[name]['phase'] == ('condensed' if name == phase else 'gas')
    assert actual['Al2']['amount_mol'] > 0 and expected['Al2'] > 0
    assert abs(actual['Al2']['amount_mol']/expected['Al2']-1) < 1e-5
    assert actual[phase]['amount_mol'] > .99
    for element,target in (('Al',2),('O',4)):
        total = sum(actual[n]['amount_mol']*species[n].composition.get(element,0) for n in expected)
        assert abs(total-target) < 1e-9*target
        assert abs(result['element_residuals_mol'][element]) < 1e-9*target
    assert result['max_kkt_residual'] < 1e-8
    gas_total = sum(expected[n] for n in gas_names)
    h = sum(expected[n]*species[n].thermo.h(temperature)/1000 for n in expected)
    entropy = sum(expected[n]*species[n].thermo.s(temperature)/1000 for n in expected)
    import math
    entropy -= ct.gas_constant/1000*sum(expected[n]*math.log(expected[n]/gas_total)
                                       for n in gas_names if expected[n] > 0)
    for key,want in (('enthalpy_J',h),('entropy_J_per_K',entropy)):
        got = result['properties'][key]
        assert abs(got-want) < 1e-8*max(1,abs(want)), (temperature,key,got,want)
    print(f'{temperature} K: Al/O species, Al2, condensed phase, H/S and balances agree with Cantera')
