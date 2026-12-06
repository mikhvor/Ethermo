"""Compare noble-gas DOS equilibria against Cantera using the same pinned NASA9 records."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct

if len(sys.argv) != 2:
    raise SystemExit('Usage: py -3.12 tests/nasa_noble_cantera.py <ethermo.exe>')
exe = Path(sys.argv[1]).resolve()
# Reuse the repository's NASA9 record reader and catalog cross-check.
import nasa_alkali_cantera as nasa

for ionized in (False, True):
    names = ['He', 'Ne'] + (['He+', 'Ne+', 'e-'] if ionized else [])
    species, phases, intervals = nasa.load_species(names)
    assert all(phases[name] == 'gas' for name in names)
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / 'noble.txt'
        path.write_text(f'<{"Ion" if ionized else "Noion"}>P=.1,T=12000,(30%He),(70%Ne);', encoding='utf-8')
        run = subprocess.run([str(exe), '--dos-file', str(path)], capture_output=True, encoding='utf-8')
    assert run.returncode == 0, (run.returncode, run.stdout, run.stderr)
    doc = json.loads(run.stdout)
    point = doc['points'][0]
    assert doc['status'] == 'complete' and set(point['candidates']) == set(names)
    state = point['result']
    atoms = doc['input']['element_moles']
    gas = ct.Solution(name='gas', thermo='ideal-gas', species=[species[name] for name in names])
    gas.TPX = 12000, 100000, {'He': atoms['He'], 'Ne': atoms['Ne']}
    mix = ct.Mixture([(gas, atoms['He'] + atoms['Ne'])])
    mix.T = 12000
    mix.P = 100000
    mix.equilibrate('TP', solver='vcs', rtol=1e-12, max_steps=10000)
    reference = dict(zip(mix.species_names, map(float, mix.species_moles)))
    actual = {entry['name']: entry['amount_mol'] for entry in state['species']}
    scale = max(atoms['He'], atoms['Ne'])
    for name in names:
        assert abs(actual[name] - reference[name]) < 2e-7 * scale, (name, actual[name], reference[name])
    for element in ('He', 'Ne'):
        assert abs(sum(actual[n] * species[n].composition.get(element, 0) for n in names) - atoms[element]) < 1e-9 * atoms[element]
    assert abs(sum(actual[n] * species[n].charge for n in names)) < 1e-8 * scale
    assert state['max_kkt_residual'] < 1e-8
    volume = sum(actual.values()) * (ct.gas_constant / 1000) * 12000 / 100000
    assert abs(state['properties']['ideal_gas_volume_m3'] / volume - 1) < 1e-9
    print(('ionized' if ionized else 'neutral') + ' He/Ne agrees with Cantera/VCS')
