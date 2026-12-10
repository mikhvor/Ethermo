"""Independent oracle for Incomp addition of a new neutral species.

Usage: python tests/dos_incomp_add_oracle.py <ethermo.exe>

H3 coefficients are synthetic, not a physical model or validation of ASTRA.
The multi-record JSON contract uses astra_overlays[].kind as "added" inside
the interval and "omitted" outside.
"""

import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 2:
    raise SystemExit(__doc__)

EXE = Path(sys.argv[1]).resolve()
R_J = 8.31446261815324
R_CAL = R_J / 4.184
PRESSURE = STANDARD_PRESSURE = 101325.0
ATOMS = 1000.0 / 1.00794

# Each tuple is (number of H atoms, f1, f2, Hf); f3..f7 are zero.
RECORDS = {'H': (1, 40.0, 5.0, 0.0),
           'H2': (2, 60.0, 7.0, 2000.0),
           'H3': (3, 75.0, 9.0, 500.0)}


def near(actual, expected, rtol=3e-6, atol=1e-8):
    assert math.isfinite(actual) and abs(actual - expected) <= atol + rtol * abs(expected), (actual, expected)


def reference(temperature, names, pressure=PRESSURE):
    # For each gas mu_k = g_k + RT ln(y_k P/p0) = k lambda.
    # Solve sum y_k = 1 for the dimensionless atomic chemical potential.
    terms = []
    for name in names:
        atoms, f1, f2, hf = RECORDS[name]
        phi = f1 + f2 * math.log(temperature / 10000.0)
        g = hf - temperature * phi
        terms.append((name, atoms, phi, f2, hf, g / (R_CAL * temperature)))

    def fractions(lam):
        return [math.exp(k * lam - g_rt) * STANDARD_PRESSURE / pressure
                for _, k, _, _, _, g_rt in terms]

    lo, hi = -50.0, 50.0
    assert sum(fractions(lo)) < 1 and sum(fractions(hi)) > 1
    for _ in range(220):
        mid = (lo + hi) / 2
        if sum(fractions(mid)) < 1:
            lo = mid
        else:
            hi = mid
    ys = fractions((lo + hi) / 2)
    assert abs(sum(ys) - 1) < 1e-12
    total = ATOMS / sum(y * term[1] for y, term in zip(ys, terms))
    amounts = {term[0]: y * total for y, term in zip(ys, terms)}
    enthalpy = sum(amounts[name] * (hf + f2 * temperature)
                   for name, _, _, f2, hf, _ in terms) * 4.184
    entropy = sum(amounts[name] * (phi + f2 - R_CAL * math.log(y * pressure / STANDARD_PRESSURE))
                  for y, (name, _, phi, f2, _, _) in zip(ys, terms)) * 4.184
    return amounts, enthalpy, entropy


def run(path, source, candidates=None, encoding='utf-8'):
    path.write_bytes(source.encode(encoding))
    args = [str(EXE), '--dos-file', str(path)]
    if encoding == 'cp866':
        args += ['--dos-encoding', 'cp866']
    if candidates is not None:
        args += ['--candidates', candidates]
    return subprocess.run(args, capture_output=True, encoding='utf-8', timeout=60)


def assert_unavailable(proc):
    # A requested omitted species must never be silently dropped.
    assert proc.returncode in (2, 3), (proc.returncode, proc.stdout)
    detail = proc.stderr + proc.stdout
    assert 'H3' in detail and any(word in detail.lower() for word in ('unavailable', 'interval', 'temperature', 'недоступ'))
    if proc.stdout.strip():
        result = json.loads(proc.stdout)
        assert result['status'] != 'complete'
        assert not any(p.get('status') == 'ok' for p in result.get('points', []))


catalog = subprocess.run([str(EXE), '--catalog'], capture_output=True,
                         encoding='utf-8', timeout=60, check=True)
ids = [item['id'] for item in json.loads(catalog.stdout)['species']]
assert len(ids) == len(set(ids)) and 'H3' not in ids and {'H', 'H2'} <= set(ids)

with tempfile.TemporaryDirectory(prefix='ethermo-incomp-add-oracle-') as tmp:
    path = Path(tmp) / 'input.txt'
    for temperature in (799, 800, 1000, 1200, 1201):
        active = 800 <= temperature <= 1200
        names = ['H', 'H2'] + (['H3'] if active else [])
        source = (f'<Noion<Incomp>P=.101325,T={temperature},[H]=2;\n'
                  'H,200,6000,40,5,0,0,0,0,0,0;\n'
                  'H2,200,6000,60,7,0,0,0,0,0,2000;\n'
                  'H3,800,1200,75,9,0,0,0,0,0,500;\nEND\n')
        manual = ','.join(names)
        for candidates in (None, manual):
            proc = run(path, source, candidates)
            assert proc.returncode == 3, (temperature, candidates, proc.returncode, proc.stderr, proc.stdout)
            doc = json.loads(proc.stdout)
            assert doc['status'] == 'partial' and doc['points'][0]['status'] == 'ok'
            assert doc['input']['source_text'] == source
            data = doc['thermodynamic_data']
            assert data['kind'] == 'mixed_pinned_nasa_astra_unverified'
            entries = data['astra_overlays']
            assert len(entries) == 3
            h3 = [entry for entry in entries if entry['species'] == 'H3']
            assert len(h3) == 1 and h3[0]['canonical_species'] == 'H3'
            assert h3[0]['active'] is active
            assert h3[0]['kind'] == ('added' if active else 'omitted')
            point = doc['points'][0]
            assert set(point['candidates']) == set(names)
            state = point['result']
            actual = {item['name']: item['amount_mol'] for item in state['species']}
            assert set(actual) == set(names)
            expected, enthalpy, entropy = reference(temperature, names)
            for name in names:
                assert actual[name] > 0 and expected[name] > 0
                near(actual[name], expected[name], atol=0)
            near(sum(RECORDS[name][0] * actual[name] for name in names), ATOMS, rtol=2e-8)
            near(state['properties']['enthalpy_J'], enthalpy)
            near(state['properties']['entropy_J_per_K'], entropy)
        if not active:
            assert_unavailable(run(path, source, 'H,H2,H3'))

    # Pressure conversion and encoding are exercised on a mixture containing
    # the added gas, rather than only testing the parser in isolation.
    records = ('H,200,6000,40,5,0,0,0,0,0,0;\n'
               'H2,200,6000,60,7,0,0,0,0,0,2000;\n'
               'H3,800,1200,75,9,0,0,0,0,0,500;\nEND\n')
    modes = [('<Noion<Incomp<InTE>P=1', 'utf-8'),
             ('<Noion<Incomp<InSI>P=.0980665', 'utf-8'),
             ('<Noion<Incomp<InTE>P=1', 'cp866')]
    normalized_states = []
    for prefix, encoding in modes:
        source = prefix + ',T=1000,[H]=2;\n' + records
        assert source.encode('cp866') == source.encode('utf-8')  # ASCII-only fixture.
        proc = run(path, source, 'H,H2,H3', encoding=encoding)
        assert proc.returncode == 3, (encoding, proc.returncode, proc.stderr, proc.stdout)
        doc = json.loads(proc.stdout)
        assert doc['status'] == 'partial' and doc['points'][0]['status'] == 'ok'
        state = doc['points'][0]['result']
        amounts = {item['name']: item['amount_mol'] for item in state['species']}
        expected, enthalpy, entropy = reference(1000, ['H', 'H2', 'H3'], 98066.5)
        assert set(amounts) == set(expected)
        for name in expected:
            near(amounts[name], expected[name], atol=0)
        near(state['properties']['enthalpy_J'], enthalpy)
        near(state['properties']['entropy_J_per_K'], entropy)
        normalized_states.append((amounts, state['properties']))
    assert normalized_states[0] == normalized_states[1] == normalized_states[2]

    # Each multi-range job must give the same physical state as the active
    # source row in isolation (or the pinned catalog in a gap).
    for species, shared_edge in [('H2', True), ('H3', True), ('H2', False), ('H3', False)]:
        high_min = 1000 if shared_edge else 1100
        low = f'{species},800,1000,75,9,0,0,0,0,0,500;'
        high = f'{species},{high_min},1200,40,5,0,0,0,0,0,2000;'
        for temperature in (900, 1000, 1050, 1150, 1300):
            high_active = high_min <= temperature <= 1200  # high row occurs first
            low_active = 800 <= temperature <= 1000 and not high_active
            active = low_active or high_active
            header = f'<Noion<Incomp>P=.101325,T={temperature},[H]=2;\n'
            source = header + high + '\n' + low + '\nEND'
            if active:
                ref_source = header + (low if low_active else high) + '\nEND'
            else:
                ref_source = f'<Noion>P=.101325,T={temperature},[H]=2;'
            # Confirm fallback against the ordinary neutral gas calculation.
            names = 'H,H2,H3' if species == 'H3' and active else 'H,H2'
            for candidates in (None, names):
                proc = run(path, source, candidates)
                assert proc.returncode == 3, (temperature, species, candidates, proc.stderr)
                doc = json.loads(proc.stdout)
                overlays = doc['thermodynamic_data']['astra_overlays']
                assert [(e['minimum_K'], e['maximum_K']) for e in overlays] == [(high_min, 1200), (800, 1000)]
                assert [e['active'] for e in overlays] == [high_active, low_active]
                for entry in overlays:
                    assert entry['canonical_species'] == species
                    if active and not entry['active']:
                        assert entry['kind'] == 'inactive'
                    elif species == 'H2':
                        assert entry['kind'] == 'replace'
                    else:
                        assert entry['kind'] == ('added' if active else 'omitted')
                reference_run = run(path, ref_source, candidates)
                assert reference_run.returncode == (3 if active else 0), reference_run.stderr
                point = doc['points'][0]
                assert point['status'] == 'ok' and sorted(point['candidates']) == sorted(names.split(','))
                assert point['result'] == json.loads(reference_run.stdout)['points'][0]['result']
            if species == 'H3' and not active:
                assert_unavailable(run(path, source, 'H,H2,H3'))

    # A newly added singleton is identified in the array; the old singleton
    # replacement field remains reserved for its legacy schema.
    for temperature in (799, 800, 1200, 1201):
        active = 800 <= temperature <= 1200
        source = (f'<Noion<Incomp>P=.101325,T={temperature},[H]=2;\n'
                  'H3,800,1200,75,9,0,0,0,0,0,500;\nEND\n')
        proc = run(path, source)
        assert proc.returncode == 3, (temperature, proc.returncode, proc.stderr, proc.stdout)
        doc = json.loads(proc.stdout)
        assert doc['status'] == 'partial' and doc['points'][0]['status'] == 'ok'
        overlays = doc['thermodynamic_data']['astra_overlays']
        assert len(overlays) == 1
        overlay = overlays[0]
        assert overlay['species'] == 'H3' and overlay['canonical_species'] == 'H3'
        assert overlay['active'] is active and overlay['kind'] == ('added' if active else 'omitted')
        assert ('H3' in doc['points'][0]['candidates']) is active
        if not active:
            assert_unavailable(run(path, source, 'H,H2,H3'))

    # Alias-normalized duplicate new entries must fail instead of overriding.
    duplicate = ('<Noion<Incomp>P=.101325,T=1000,[H]=2;\n'
                 'H3,800,1200,75,9,0,0,0,0,0,500;\n'
                 'H03,800,1200,75,9,0,0,0,0,0,500;\nEND\n')
    proc = run(path, duplicate)
    assert proc.returncode == 2, (proc.returncode, proc.stdout, proc.stderr)
    assert 'duplicate' in proc.stderr.lower() or 'повтор' in proc.stderr.lower()

    # Existing singleton metadata stays available for old consumers.
    singleton = ('<Noion<Incomp>P=.101325,T=1000,[H]=2;\n'
                 'H2,300,1200,60,7,0,0,0,0,0,2000;\nEND\n')
    proc = run(path, singleton, 'H,H2')
    assert proc.returncode == 3, (proc.returncode, proc.stderr)
    overlay = json.loads(proc.stdout)['thermodynamic_data']['astra_overlay']
    assert overlay['species'] == 'H2' and overlay['active'] is True

# Separate process calls check externally observable catalogue preservation;
# they do not replace a same-process C++ test for mutation of the NASA snapshot.
catalog_after = subprocess.run([str(EXE), '--catalog'], capture_output=True,
                               encoding='utf-8', timeout=60, check=True)
assert json.loads(catalog_after.stdout) == json.loads(catalog.stdout)

print('Added H3 / omitted interval and independent H-H2-H3 equilibrium verified')
