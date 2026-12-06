"""Optional independent S/F TP comparison: py -3.12 tests/nasa_sf_cantera.py <exe>.

Both solvers use the pinned NASA coefficients; this is not experimental validation.
"""
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import cantera as ct

exe = str(Path(sys.argv[1]).resolve())
catalog = json.loads(subprocess.run([exe, '--catalog'], capture_output=True,
                                    encoding='utf-8', check=True).stdout)
species_by_id = {s['id']: s for s in catalog['species']}
for name in ('S', 'F', 'S+', 'S-', 'F+', 'F-', 'SF6', 'KF', 'NaF', 'MgF2', 'AlF3', 'SiF4'):
    assert name in species_by_id, name
assert species_by_id['S+']['charge'] == species_by_id['F+']['charge'] == 1
assert species_by_id['S-']['charge'] == species_by_id['F-']['charge'] == -1
for name in ('FO2,FOO', 'FO2,OFO', 'NH4F(cr)', 'K2S(cr)', 'Na2S(cr)'):
    assert name not in species_by_id, name

lines = Path('data/thermo-subset.inp').read_text(encoding='utf-8').splitlines()
records = {}
i = 0
while i < len(lines):
    name, metadata = lines[i][:18].strip(), lines[i + 1]
    count = int(metadata[:2])
    records[name] = lines[i:i + 2 + 3 * count]
    i += 2 + 3 * count

def reference(ids):
    result = []
    for name in ids:
        record = records[name]
        metadata = record[1]
        atoms = {metadata[j:j+2].strip().capitalize(): float(metadata[j+2:j+8])
                 for j in range(10, 50, 8) if metadata[j:j+2].strip()}
        charge = -atoms.get('E', 0)
        count = int(metadata[:2])
        coeff = [count]
        for k in range(count):
            row = record[2 + 3 * k]
            values = re.findall(r'[+-]?\d\.\d+D[+-]\d+', record[3 + 3*k] + record[4 + 3*k])
            coeff.extend([float(row[:11]), float(row[11:22])] +
                         [float(v.replace('D', 'E')) for v in values[:7] + values[-2:]])
        item = ct.Species(name, atoms, charge=charge)
        item.thermo = ct.Nasa9PolyMultiTempRegion(coeff[1], coeff[-10], 100000, coeff)
        result.append(item)
    gas = ct.Solution(name='sf', thermo='ideal-gas', species=result)
    gas.TPX = 3000, 100000, {'S': 1, 'F': 2}
    gas.equilibrate('TP', solver='vcs', rtol=1e-12, max_steps=10000)
    # Validate that the selected condensed sulfur phase is inactive, so the
    # gas-only reference is a valid multiphase equilibrium for this fixture.
    record = records['S(L)']
    coeff = [int(record[1][:2])]
    for k in range(coeff[0]):
        row = record[2 + 3*k]
        values = re.findall(r'[+-]?\d\.\d+D[+-]\d+', record[3 + 3*k] + record[4 + 3*k])
        coeff.extend([float(row[:11]), float(row[11:22])] +
                     [float(v.replace('D', 'E')) for v in values[:7] + values[-2:]])
    solid = ct.Nasa9PolyMultiTempRegion(coeff[1], coeff[-10], 100000, coeff)
    affinity = (solid.h(3000) - 3000 * solid.s(3000) -
                gas.chemical_potentials[gas.species_index('S')]) / (ct.gas_constant * 3000)
    assert affinity >= -1e-8, affinity
    mean_s = sum(gas.X[gas.species_index(s.name)] * s.composition.get('S', 0) for s in result)
    return {s.name: float(gas.X[gas.species_index(s.name)] / mean_s) for s in result}

with tempfile.TemporaryDirectory(prefix='ethermo-sf-') as temp:
    path = Path(temp) / 'job.txt'
    for ion in (False, True):
        path.write_text(f'<{"Ion" if ion else "Noion"}>P=.1,T=3000,[S]=1,[F]=2;', encoding='utf-8')
        result = json.loads(subprocess.run([exe, '--dos-file', str(path)], capture_output=True,
                                           encoding='utf-8', check=True).stdout)
        point = result['points'][0]
        candidates = point['candidates']
        gases = [name for name in candidates if species_by_id[name]['phase'] == 'gas']
        assert {'S', 'F', 'SF6'} <= set(gases)
        if ion:
            assert {'S+', 'S-', 'F+', 'F-', 'e-'} <= set(gases)
        expected = reference(gases)
        actual = {s['name']: s['amount_mol'] * (32.065 + 2 * 18.9984032) / 1000
                  for s in point['result']['species']}
        for name in gases:
            assert abs(actual[name] - expected[name]) < 2e-6, (ion, name, actual[name], expected[name])
        assert point['result']['max_kkt_residual'] < 1e-8
        if ion:
            assert abs(point['result']['charge_residual_mol']) < 1e-8
        print('ion' if ion else 'neutral', 'SF TP agrees with Cantera')
