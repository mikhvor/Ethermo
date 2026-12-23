"""Independent oracle for Incomp addition of a new neutral species.

Usage: python tests/dos_incomp_add_oracle.py <ethermo.exe>

H3 coefficients are synthetic, not a physical model or validation of ASTRA.
The concentration and thermodynamic properties are checked using mass action
and independently evaluated user coefficients, including extrapolation.
"""

import json
import math
import shutil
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


def run(path, source, candidates=None, encoding='utf-8', exe=EXE):
    path.write_bytes(source.encode(encoding))
    args = [str(exe), '--dos-file', str(path)]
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
        in_range = 800 <= temperature <= 1200
        names = ['H', 'H2', 'H3']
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
            assert any('крайний пользовательский полином' in w and 'внутренних разрывах' in w
                       and 'NASA' in w for w in doc['warnings'])
            data = doc['thermodynamic_data']
            assert data['kind'] == 'mixed_pinned_nasa_astra_unverified'
            entries = data['astra_overlays']
            assert len(entries) == 3
            h3 = [entry for entry in entries if entry['species'] == 'H3']
            assert len(h3) == 1 and h3[0]['canonical_species'] == 'H3'
            assert h3[0]['active'] and (h3[0]['minimum_K'], h3[0]['maximum_K']) == (800,1200)
            assert h3[0]['kind'] == ('added' if in_range else 'extrapolated')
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
        for temperature in (700, 900, 1000, 1050, 1150, 1300):
            high_active = high_min <= temperature <= 1200  # high row occurs first
            low_active = 800 <= temperature <= 1000 and not high_active
            extrapolated = species == 'H3' and (temperature < 800 or temperature > 1200)
            if extrapolated:
                low_active = temperature < 800
                high_active = temperature > 1200
            active = low_active or high_active
            header = f'<Noion<Incomp>P=.101325,T={temperature},[H]=2;\n'
            source = header + high + '\n' + low + '\nEND'
            if active:
                expected_row = low if low_active else high
                if extrapolated:
                    # Reference with wide limits exposes a wrong endpoint's coefficients.
                    fields = expected_row.split(',')
                    fields[1:3] = ['200','6000']
                    expected_row = ','.join(fields)
                ref_source = header + expected_row + '\nEND'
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
                    elif extrapolated:
                        assert entry['kind'] == 'extrapolated'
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
        in_range = 800 <= temperature <= 1200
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
        assert overlay['active'] and overlay['kind'] == ('added' if in_range else 'extrapolated')
        assert 'H3' in doc['points'][0]['candidates']

    # Original DOSBox Ar3 overlay, 1 kg of Ar at 0.101325 MPa. The archived
    # report lists 8.34418 mol/kg of Ar3 throughout. Artificial coefficients.
    temperatures = (3998, 3999, 4000, 4001)
    original_h = (166.800, 166.842, 166.884, 166.925)   # kcal/kg
    original_s = (2.50673, 2.50674, 2.50675, 2.50676)   # kcal/(kg K)
    n_ar3 = 1000 / (3 * 39.948)
    ar3_job = '<Noion<Incomp>P=.101325,T={},[Ar]=1;Ar3,3999,4000,300,5,0,0,0,0,0,0;END'
    for candidates in (None, 'Ar3'):
        series_run = run(path, ar3_job.format(','.join(map(str, temperatures))), candidates)
        assert series_run.returncode == 3, series_run.stderr
        points = json.loads(series_run.stdout)['points']
        assert len(points) == len(temperatures)
        for point, temperature, h, s in zip(points, temperatures, original_h, original_s):
            in_range = 3999 <= temperature <= 4000
            assert point['status'] == 'ok' and point['value'] == temperature
            assert point['candidates'] == (['Ar','Ar3'] if candidates is None else ['Ar3'])
            single = run(path, ar3_job.format(temperature), candidates)
            assert single.returncode == 3
            doc = json.loads(single.stdout)
            assert doc['points'][0]['result'] == point['result']
            assert doc['thermodynamic_data']['astra_overlays'] == point['astra_overlays']
            overlay, = point['astra_overlays']
            assert overlay['kind'] == ('added' if in_range else 'extrapolated') and overlay['active']
            assert (overlay['minimum_K'], overlay['maximum_K']) == (3999,4000)
            warnings = point.get('warnings', [])
            assert any('Ar3' in w and 'экстрапол' in w.lower() for w in warnings) == (not in_range)
            assert doc['points'][0].get('warnings', []) == warnings
            state = point['result']
            qty = {v['name']:v['amount_mol'] for v in state['species']}
            near(qty['Ar3'], 8.34418, rtol=0, atol=0.000005)
            prop = state['properties']
            near(prop['enthalpy_J']/4184, h, rtol=0, atol=0.0005)
            near(prop['entropy_J_per_K']/4184, s, rtol=0, atol=0.000005)
            # At the reference pressure and with Ar3 the only candidate,
            # phi(T)=300+5 ln(T/10000), H per mole=5T and S per mole=phi+5.
            if candidates == 'Ar3':
                near(qty['Ar3'], n_ar3, rtol=1e-10)
                near(prop['enthalpy_J'], n_ar3 * 4.184 * 5 * temperature, rtol=1e-10)
                near(prop['entropy_J_per_K'], n_ar3 * 4.184 * (305 + 5 * math.log(temperature/10000)), rtol=1e-10)

    # Each edge tie was run in the original DOS program in both input orders.
    # The middle row in the unsorted cases has neither extreme endpoint.
    a = 'Ar3,3000,5000,300,5,0,0,0,0,0,0;'
    b_lo = 'Ar3,3000,4800,350,10,0,0,0,0,0,5000;'
    b_hi = 'Ar3,3600,5000,350,10,0,0,0,0,0,5000;'
    middle = 'Ar3,3100,3800,325,7,0,0,0,0,0,800;'
    for t, rows, selected, dos_enthalpy in (
        (2000, (a, b_lo), 0, 83.4418), (2000, (b_lo, a), 0, 208.605),
        (7000, (a, b_hi), 0, 292.046), (7000, (b_hi, a), 0, 625.814),
        (2000, (middle, b_lo, a), 1, 208.605), (7000, (b_hi, middle, a), 0, 625.814),
    ):
        source = f'<Noion<Incomp>P=.101325,T={t},[Ar]=1;' + ''.join(rows) + 'END'
        proc = run(path, source, 'Ar3')
        assert proc.returncode == 3, proc.stderr
        doc = json.loads(proc.stdout)
        overlays = doc['thermodynamic_data']['astra_overlays']
        assert [i for i, row in enumerate(overlays) if row['active']] == [selected]
        assert [r['kind'] for r in overlays] == ['extrapolated' if i == selected else 'inactive' for i in range(len(rows))]
        properties = doc['points'][0]['result']['properties']
        near(properties['enthalpy_J']/4184, dos_enthalpy, rtol=0, atol=0.0005)

    # A polynomial that overflows when extrapolated must not produce a state
    # or poison the next point's catalog.
    failed = run(path, ar3_job.format("3999,1e100,4000"))
    assert failed.returncode == 3, failed.stderr
    points = json.loads(failed.stdout)['points']
    assert [point['status'] for point in points] == ['ok', 'error', 'ok']
    assert 'result' not in points[1] and 'Non-finite thermodynamic data' in points[1]['error']
    assert points[2]['astra_overlays'][0]['kind'] == 'added'

    # A second spelling of a new gas preserves the first fit on an exact tie.
    duplicate = ('<Noion<Incomp>P=.101325,T=1000,[H]=2;\n'
                 'H3,800,1200,75,9,0,0,0,0,0,500;\n'
                 'H03,800,1200,75,12,0,0,0,0,0,500;\nEND\n')
    proc = run(path, duplicate, 'H3')
    assert proc.returncode == 3, (proc.returncode, proc.stdout, proc.stderr)
    tied = json.loads(proc.stdout)
    assert any('H03' in w and 'первая строка' in w for w in tied['warnings'])
    near(tied['points'][0]['result']['properties']['enthalpy_J'], ATOMS / 3 * 4.184 * (9 * 1000 + 500))

    # Explicit unit counts and padded indices identify the same gas.
    for mode, marker in (('Inbibl', 'ENDEND'), ('Incomp', 'ENDEND'), ('Incomp', 'END')):
        for alias, bounds in (('HE1', '300,1500'), ('He01', '1500,6000')):
            repeated = bounds == '300,1500'
            t = 1000 if repeated else 2000
            source = (f'<Noion<{mode}>P=.1,T={t},[He]=1;\n'
                      'He,300,1500,40,5,0,0,0,0,0,0;\n'
                      f'{alias},{bounds},40,6,0,0,0,0,0,0;\n{marker}\n')
            proc = run(path, source)
            assert proc.returncode == 3, (source, proc.stderr)
            doc = json.loads(proc.stdout)
            assert any(alias in w and 'первая строка' in w for w in doc['warnings']) == repeated
            state = doc['points'][0]['result']
            assert [row['name'] for row in state['species']] == ['He']
            near(state['properties']['enthalpy_J'], state['species'][0]['amount_mol'] * 4.184 * (5 if repeated else 6) * t)

    # Existing singleton metadata stays available for old consumers.
    singleton = ('<Noion<Incomp>P=.101325,T=1000,[H]=2;\n'
                 'H2,300,1200,60,7,0,0,0,0,0,2000;\nEND\n')
    proc = run(path, singleton, 'H,H2')
    assert proc.returncode == 3, (proc.returncode, proc.stderr)
    overlay = json.loads(proc.stdout)['thermodynamic_data']['astra_overlay']
    assert overlay['species'] == 'H2' and overlay['active'] is True

    if sys.platform.startswith(('win', 'linux')):
        installed = Path(tmp) / EXE.name
        shutil.copy2(EXE, installed)
        local_data = installed.parent / 'data'
        local_data.mkdir()
        rows = 'H1O2,800,1200,40,5,0,0,0,0,0,12000;\nEND'
        (local_data / 'astra-incomp.txt').write_text(rows, encoding='ascii')
        job = '<Noion>P=.1,T=270,350,800,(100%H2O);'
        proc = run(path, job, exe=installed)
        assert proc.returncode == 3, (proc.stderr, proc.stdout)
        cold, fallback, active = json.loads(proc.stdout)['points']
        assert [p['status'] for p in (cold, fallback, active)] == ['ok'] * 3
        assert 'HO2' not in cold['candidates'] and 'H2O' in cold['candidates']
        assert any('HO2' in w and 'NASA' in w for w in cold['warnings'])
        for point, kind, applied in [(cold, 'omitted', False), (fallback, 'replace', False), (active, 'replace', True)]:
            row, = point['astra_overlays']
            assert row['canonical_species'] == 'HO2' and row['kind'] == kind and row['active'] == applied
        assert all('HO2' in p['candidates'] for p in (fallback, active))
        cold_job = job.replace('270,350,800', '270')
        single = run(path, cold_job, exe=installed)
        assert single.returncode == 3 and json.loads(single.stdout)['points'][0]['status'] == 'ok'
        explicit = run(path, cold_job.replace('<Noion>', '<Noion<Incomp>') + '\n' + rows, exe=installed)
        assert explicit.returncode == 2 and 'Temperature outside data interval for HO2' in explicit.stderr

# Separate process calls check externally observable catalogue preservation;
# they do not replace a same-process C++ test for mutation of the NASA snapshot.
catalog_after = subprocess.run([str(EXE), '--catalog'], capture_output=True,
                               encoding='utf-8', timeout=60, check=True)
assert json.loads(catalog_after.stdout) == json.loads(catalog.stdout)

print('Incomp interior gaps, outer extrapolation, DOS Ar3 and independent H-H2-H3 equilibrium verified')
