"""Direct and inverse ideal-gas checks for ASTRA Inbibl and Incomp documents.

Usage: py -3.12 tests/dos_inbibl_oracle.py <ethermo.exe>

All coefficients are artificial. Agreement checks the stated ideal-gas model.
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
P_STANDARD = 101325.0
ATOMS_PER_KG = 1000.0 / 1.00794  # NASA atomic mass, g/mol

# Rounded values recorded from the local DOS ASTRA for independent comparison.
# Its reference constants and output rounding are not identical to Ethermo's.
ASTRA = {
    ('base', 1000): (4956.73, 33.2231, 989.441, 1.36028),
    ('base', 1500): (7437.89, 35.2352, 990.684, .738937),
    ('f2', 1000): (4894.28, 33.185, 965.549, 13.3066),
    ('f2', 1500): (7404.29, 35.2212, 982.315, 4.92339),
    ('hf', 1000): (4960.31, 33.2251, 991.165, .498498),
    ('hf', 1500): (7440.27, 35.2361, 991.406, .378168),
    ('p01', 1000): (4956.78, 33.2491, 989.477, 1.34257),
    ('p01', 1500): (7437.93, 35.2612, 990.703, .729295),
}


def near(actual, expected, rtol=3e-6, atol=1e-8):
    assert math.isfinite(actual) and abs(actual - expected) <= atol + rtol * abs(expected), (actual, expected)


def reference(temperature, pressure, f2_h2, h0_h2):
    # Phi = f1 + f2 ln(T/10000); G° = H0 - T Phi.
    phi_h = 40 + 5 * math.log(temperature / 10000)
    phi_h2 = 60 + f2_h2 * math.log(temperature / 10000)
    g_h = -temperature * phi_h
    g_h2 = h0_h2 - temperature * phi_h2
    log_k = (2 * g_h - g_h2) / (R_CAL * temperature)
    w = math.exp(log_k) * pressure / P_STANDARD
    # y_H2/(1-y_H2)^2 = K * P/p0. Stable positive quadratic root.
    y_h2 = 2 * w / (2 * w + 1 + math.sqrt(4 * w + 1))
    y_h = 1 - y_h2
    n_total = ATOMS_PER_KG / (1 + y_h2)
    n_h, n_h2 = n_total * y_h, n_total * y_h2
    h_cal = n_h * (5 * temperature) + n_h2 * (h0_h2 + f2_h2 * temperature)
    s_cal = (n_h * (phi_h + 5 - R_CAL * math.log(y_h * pressure / P_STANDARD))
             + n_h2 * (phi_h2 + f2_h2 - R_CAL * math.log(y_h2 * pressure / P_STANDARD)))
    return n_h, n_h2, h_cal * 4.184, s_cal * 4.184


cases = [('base', .101325, 7, 0), ('f2', .101325, 5, 0),
         ('hf', .101325, 7, 2000), ('p01', .1, 7, 0)]
with tempfile.TemporaryDirectory(prefix='ethermo-inbibl-oracle-') as tmp:
    path = Path(tmp) / 'input.txt'
    for label, p_mpa, f2_h2, h0_h2 in cases:
        for temperature in (1000, 1500):
            source = (f'<Noion<Inbibl>P={p_mpa},T={temperature},[H]=2;\n'
                      'H,300,6000,40,5,0,0,0,0,0,0;\n'
                      f'H2,300,6000,60,{f2_h2},0,0,0,0,0,{h0_h2};\nENDEND\n')
            path.write_text(source, encoding='utf-8')
            proc = subprocess.run([str(EXE), '--dos-file', str(path)],
                                  capture_output=True, encoding='utf-8', timeout=60)
            assert proc.returncode == 3, (label, temperature, proc.returncode, proc.stderr, proc.stdout)
            document = json.loads(proc.stdout)
            assert document['status'] == 'partial'
            assert document['thermodynamic_data']['kind'] == 'user_supplied_astra_unverified'
            assert len(document['points']) == 1
            point = document['points'][0]
            assert point['status'] == 'ok' and set(point['candidates']) == {'H', 'H2'}
            state = point['result']
            amounts = {item['name']: item['amount_mol'] for item in state['species']}
            assert set(amounts) == {'H', 'H2'}, amounts
            n_h, n_h2, h_j, s_j = reference(temperature, p_mpa * 1e6, f2_h2, h0_h2)
            near(amounts['H'], n_h)
            near(amounts['H2'], n_h2)
            near(amounts['H'] + 2 * amounts['H2'], ATOMS_PER_KG, rtol=2e-8)
            near(state['properties']['enthalpy_J'], h_j)
            near(state['properties']['entropy_J_per_K'], s_j)
            # ASTRA uses rounded report fields and a slightly different atomic mass.
            h_ref, s_ref, h_atoms_ref, h2_ref = ASTRA[label, temperature]
            near(h_j / 4184, h_ref, rtol=6e-4)
            near(s_j / 4184, s_ref, rtol=6e-4)
            near(n_h, h_atoms_ref, rtol=6e-4)
            near(n_h2, h2_ref, rtol=6e-4)

# 1 ata is 98066.5 Pa. Check both unit-switch orders against the
# independent equilibrium model, not just against another parser mode.
with tempfile.TemporaryDirectory(prefix='ethermo-inbibl-inte-') as tmp:
    path = Path(tmp) / 'input.txt'
    for switches, pressure in [('InTE', '1'), ('InTE<InSI', '.0980665'), ('InSI<InTE', '1')]:
        path.write_text(f'<Noion<Inbibl<{switches}>P={pressure},T=1000,[H]=2;\n'
                        'H,300,6000,40,5,0,0,0,0,0,0;\n'
                        'H2,300,6000,60,7,0,0,0,0,0,0;\nENDEND\n', encoding='utf-8')
        proc = subprocess.run([str(EXE), '--dos-file', str(path)], capture_output=True, encoding='utf-8', timeout=60)
        assert proc.returncode == 3, (switches, proc.returncode, proc.stderr, proc.stdout)
        document = json.loads(proc.stdout)
        state = document['points'][0]['result']
        amounts = {item['name']: item['amount_mol'] for item in state['species']}
        n_h, n_h2, h_j, s_j = reference(1000, 98066.5, 7, 0)
        near(amounts['H'], n_h)
        near(amounts['H2'], n_h2)
        near(state['properties']['enthalpy_J'], h_j)
        near(state['properties']['entropy_J_per_K'], s_j)

# Two simultaneously active Incomp replacements; the reference is calculated
# directly from the user coefficients, not from either NASA or the converter.
with tempfile.TemporaryDirectory(prefix='ethermo-incomp-multi-oracle-') as tmp:
    path = Path(tmp) / 'input.txt'
    source = ('<Noion<Incomp>P=.101325,T=1000,[H]=2;\n'
              'H,300,1000,40,5,0,0,0,0,0,0;\n'
              'H2,800,1200,60,7,0,0,0,0,0,2000;\nEND\n')
    path.write_text(source, encoding='utf-8')
    for args in ([], ['--candidates', 'H,H2']):
        proc = subprocess.run([str(EXE), '--dos-file', str(path), *args], capture_output=True, encoding='utf-8', timeout=60)
        assert proc.returncode == 3, (proc.returncode, proc.stderr, proc.stdout)
        doc = json.loads(proc.stdout)
        assert doc['status'] == 'partial' and doc['points'][0]['status'] == 'ok'
        entries = doc['thermodynamic_data']['astra_overlays']
        assert [(a['canonical_species'], a['active']) for a in entries] == [('H', True), ('H2', True)]
        state = doc['points'][0]['result']
        amounts = {item['name']: item['amount_mol'] for item in state['species']}
        assert set(amounts) == {'H', 'H2'}
        n_h, n_h2, h_j, s_j = reference(1000, 101325, 7, 2000)
        near(amounts['H'], n_h, atol=0)
        near(amounts['H2'], n_h2)
        near(state['properties']['enthalpy_J'], h_j)
        near(state['properties']['entropy_J_per_K'], s_j)


def inverse_cases(path, directive, marker):
    overlay = marker == 'END'
    kind = 'mixed_pinned_nasa_astra_unverified' if overlay else 'user_supplied_astra_unverified'
    records_key = 'astra_overlays' if overlay else 'astra_intervals'

    def run(conditions, rows, candidates=None, bounds=(1000, 4000)):
        source = f'<Noion<{directive}>{conditions};\n{rows}\n{marker}'
        path.write_text(source, encoding='utf-8')
        args = [str(EXE), '--dos-file', str(path)]
        if bounds:
            args.extend(['--t-min', str(bounds[0]), '--t-max', str(bounds[1])])
        if candidates:
            args.extend(['--candidates', candidates])
        proc = subprocess.run(args, capture_output=True, encoding='utf-8', timeout=60)
        assert proc.returncode == 3, (source, proc.returncode, proc.stderr, proc.stdout[:300])
        doc = json.loads(proc.stdout)
        assert doc['status'] == 'partial' and doc['thermodynamic_data']['kind'] == kind, source
        assert 'local_astra_catalog_source' not in doc['thermodynamic_data']
        return doc['points']

    def result(point, key):
        assert point['status'] == 'ok', (directive, marker, point.get('error'))
        assert 'temperature_candidates' not in point
        active = [r for r in point[records_key] if r['active']]
        names = [r['canonical_species' if overlay else 'species'] for r in active]
        assert len(names) == len(set(names)) and set(point['candidates']) <= set(names), (point['candidates'], active)
        state = point['result'][key]
        assert all(r['minimum_K'] <= state['temperature_K'] <= r['maximum_K'] for r in active)
        return state

    def multiple(point):
        assert point['status'] == 'error' and 'несколько решений' in point['error'] and 'result' not in point
        states = point['temperature_candidates']
        temperatures = [s['temperature_K'] for s in states]
        assert len(states) >= 2 and temperatures == sorted(set(temperatures)), temperatures
        return states

    # Subtract the same energy per H atom. The dissociation equilibrium stays
    # unchanged while I and U become negative, including for a manual subset.
    h_rows = ('H,300,6000,40,5,0,0,0,0,0,-20000;\n'
              'H2,300,6000,60,7,0,0,0,0,0,-40000;')
    for candidates in (None, 'H2'):
        for coord, axes, key in (('P=.101325', 'IS', 'tp_result'), ('V=1', 'US', 'tv_result')):
            direct, = run(f'{coord},T=2500,[H]=2', h_rows, candidates)
            expected = direct['result']
            props = expected['properties']
            quantities = {'I': props['enthalpy_J'], 'S': props['entropy_J_per_K'],
                          'U': props['enthalpy_J'] - expected['pressure_Pa'] * props['ideal_gas_volume_m3']}
            assert quantities['I'] < 0 and quantities['U'] < 0
            expected_amounts = {s['name']: s['amount_mol'] for s in expected['species']}
            assert set(expected_amounts) == ({'H2'} if candidates else {'H', 'H2'})
            if not candidates:
                n_h, n_h2, h, s = reference(2500, expected['pressure_Pa'], 7, 0)
                near(expected_amounts['H'], n_h)
                near(expected_amounts['H2'], n_h2)
                near(quantities['I'], h - 20000 * 4.184 * ATOMS_PER_KG)
                near(quantities['S'], s)
            for axis in axes:
                conditions = f'{coord},{axis}={quantities[axis]/1000:.17g},[H]=2'
                point, = run(conditions, h_rows, candidates)
                state = result(point, key)
                near(state['temperature_K'], 2500)
                near(state['pressure_Pa'], expected['pressure_Pa'])
                if axis == 'U' and not candidates:
                    implicit, = run(conditions, h_rows, bounds=None)
                    near(result(implicit, key)['temperature_K'], 2500)
                assert set(point['candidates']) == set(expected_amounts)
                amounts = {s['name']: s['amount_mol'] for s in state['species']}
                assert amounts.keys() == expected_amounts.keys()
                for name, amount in amounts.items():
                    near(amount, expected_amounts[name])

    # Compute each grid temperature independently from the per-mole fits.
    # N changes the inventory from Ar to He/Ar. Exchange the two axis orders.
    gas_rows = ('He,300,6000,40,5,0,0,0,0,0,-18000;\n'
                'Ar,300,6000,40,5,0,0,0,0,0,-18000;')
    for axis, key in (('I', 'tp_result'), ('U', 'tv_result')):
        c = 5 * 4.184 - (R_J if axis == 'U' else 0)
        targets = [(c * t - 18000 * 4.184) / 39.948 for t in (1500, 2500)]
        values = ','.join(f'{v:.17g}' for v in targets)
        header = f'P=.1,.2,I={values}' if axis == 'I' else f'U={values},V=1,2'
        points = run(header + ',(N0%He),(N1%Ar),N0=0,1,N1=100,99', gas_rows)
        assert len(points) == 8
        for i, point in enumerate(points):
            he = i // 4
            target = targets[i % 2 if axis == 'I' else i % 4 // 2]
            assert point['composition']['variables'] == {'N0': he, 'N1': 100-he}
            assert set(point['candidates']) == ({'He', 'Ar'} if he else {'Ar'})
            state = result(point, key)
            n = 10 * (he / 4.002602 + (100-he) / 39.948)
            near(state['temperature_K'], (1000 * target / n + 18000 * 4.184) / c)
            if axis == 'I':
                near(state['pressure_Pa'], 100000 * (1 + i % 4 // 2))
            else:
                near(state['properties']['ideal_gas_volume_m3'], 1 + i % 2)

    # The first row in file order owns the overlap and its closed endpoints.
    # A positive jump in H leaves a gap. A negative jump gives two roots.
    def enthalpy(t, hf):
        return (5 * t + hf) * 4.184 / 4.002602

    # Optional unit indices can vary between fits. Keep the original row
    # labels in the report and one product ID throughout both searches.
    for first, second in (('He', 'He1'), ('He', 'HE1'), ('HE1', 'He')):
        table = (f'{first},300,1500,40,5,0,0,0,0,0,0;\n'
                 f'{second},1500,6000,40,6,0,0,0,0,0,0;')
        expected = 'He' if overlay else first
        temperatures = (1000, 1500, 2000)
        targets = [(5 if t <= 1500 else 6) * t * 4.184 / 4.002602 for t in temperatures]
        values = ','.join(f'{v:.17g}' for v in targets)
        for axis in ('T=1000,1500,2000', f'I={values}'):
            points = run(f'P=.1,{axis},[He]=1', table)
            assert len(points) == 3
            for point, t, target in zip(points, temperatures, targets):
                assert point['status'] == 'ok' and point['candidates'] == [expected], point
                rows = point[records_key]
                assert [r['species'] for r in rows] == [first, second]
                assert [r['active'] for r in rows] == [t <= 1500, t > 1500]
                if overlay:
                    assert all(r['canonical_species'] == expected for r in rows)
                state = point['result'] if axis.startswith('T') else point['result']['tp_result']
                gas, = state['species']
                assert gas['name'] == expected and gas['phase'] == 'gas'
                near(gas['amount_mol'], 1000 / 4.002602)
                near(state['temperature_K'], t)
                near(state['properties']['enthalpy_J'], 1000 * target)

    continuous = ('He,300,1500,40,5,0,0,0,0,0,0;\n'
                  'He,1500,6000,40,5,0,0,0,0,0,0;')
    joint, = run(f'P=.1,I={enthalpy(1500, 0):.17g},[He]=1', continuous)
    assert result(joint, 'tp_result')['temperature_K'] == 1500
    assert [r['active'] for r in joint[records_key]] == [True, False]
    # All three representable temperatures match one continuous table join.
    neighbors = (math.nextafter(1500, 0), math.nextafter(1500, math.inf))
    for limits in (neighbors, (math.nextafter(neighbors[0], 0), 1500),
                   (1500, math.nextafter(neighbors[1], math.inf))):
        narrow, = run(f'P=.1,I={enthalpy(1500, 0):.17g},[He]=1', continuous, bounds=limits)
        assert result(narrow, 'tp_result')['temperature_K'] == 1500
        assert narrow['result']['temperature_bracket_K'] == [1500, 1500]

    # Only the absent gas changes polynomial. Adjacent representable
    # temperatures describe the same condensate on either side of the join.
    absent = ('K*He,300,6000,40,5,0,0,0,0,0,0;\n'
              'He,300,1500,10,5,0,0,0,0,0,0;\n'
              'He,1500,6000,10,5,0,0,0,0,0,2000;')
    forward, = run('P=.1,T=1500,[He]=1', absent)
    props = forward['result']['properties']
    for axis, attr in [('I', 'enthalpy_J'), ('S', 'entropy_J_per_K')]:
        point, = run(f'P=.1,{axis}={props[attr]/1000:.17g},[He]=1', absent)
        solved = result(point, 'tp_result')
        assert solved['temperature_K'] == 1500 and point['result']['temperature_bracket_K'] == [1500, 1500]
        assert solved['properties']['ideal_gas_volume_m3'] == 0
        assert {s['name'] for s in solved['species'] if s['amount_mol']} == {'He(c)'}

    # At exactly 1500 K the last condensed row overrides both open
    # intervals. Identical entropies conceal different enthalpies.
    isolated = ('He,300,6000,10,5,0,0,0,0,0,0;\n'
                'K*He,300,1500,40,5,0,0,0,0,0,0;\n'
                'K*He,1500,6000,40,5,0,0,0,0,0,0;\n'
                'K*He,1500,2000,40,5,0,0,0,0,0,2000;')
    left, edge, right = run('P=.1,T=1499.9999999999998,1500,1500.0000000000002,[He]=1', isolated)
    values = [p['result']['properties'] for p in (left, edge, right)]
    for neighbor in (values[0], values[2]):
        near(neighbor['entropy_J_per_K'], values[1]['entropy_J_per_K'])
        assert abs(neighbor['enthalpy_J'] - values[1]['enthalpy_J']) > 1e6
    control, = run('P=.1,T=1250,[He]=1', isolated)
    target = control['result']['properties']['entropy_J_per_K']/1000
    valid, ambiguous = run(f"P=.1,S={target:.17g},{values[1]['entropy_J_per_K']/1000:.17g},[He]=1",
                           isolated, bounds=(1000, 1850))
    near(result(valid, 'tp_result')['temperature_K'], 1250)
    states = multiple(ambiguous)
    assert [s['temperature_K'] for s in states] == [neighbors[0], 1500, neighbors[1]]
    for state, direct in zip(states, (left, edge, right)):
        assert state['species'] == direct['result']['species']
        for key in ('enthalpy_J', 'entropy_J_per_K'):
            near(state['properties'][key], direct['result']['properties'][key])

    if not overlay:
        # A single common endpoint outside the default bracket is enough.
        touching = ('He,300,500,40,5,0,0,0,0,0,0;\n'
                    'Ar,500,700,40,5,0,0,0,0,0,0;')
        target = (200/4.002602 + 800/39.948) * (5*4.184-R_J) * .5
        one, = run(f'V=1,U={target:.17g},(20%He),(80%Ar)', touching, bounds=None)
        assert result(one, 'tv_result')['temperature_K'] == 500

        # A required but unrequested row defines the last admissible T.
        # Its endpoint must be probed without adding He2 to the equilibrium.
        records = ('He,300,6000,40,5,0,0,0,0,0,0;\n'
                   'He2,1000,1500,40,5,0,0,0,0,0,0;')
        edge, beyond = run(f'P=.1,I={enthalpy(1500,0):.17g},{enthalpy(1600,0):.17g},[He]=1',
                           records, candidates='He')
        assert result(edge, 'tp_result')['temperature_K'] == 1500 and edge['candidates'] == ['He']
        assert beyond['status'] == 'error' and 'result' not in beyond
        assert 'temperature_candidates' not in beyond

    for reverse in (False, True):
        edge = 1700 if reverse else 2300
        for hf in (2000, -2000):
            rows = ['He,800,2300,40,5,0,0,0,0,0,0;', f'He,1700,4200,40,5,0,0,0,0,0,{hf};']
            table = '\n'.join(reversed(rows) if reverse else rows)
            middle = enthalpy(edge, hf / 2)
            targets = (enthalpy(1200, 0), enthalpy(edge, hf if reverse else 0), middle, enthalpy(3200, hf))
            values = ','.join(f'{value:.17g}' for value in targets)
            points = run(f'P=.1,I={values},[He]=1', table)
            assert len(points) == 4
            for i, point in enumerate(points):
                if i == 2 or (hf < 0 and i == 1):
                    assert point['status'] == 'error' and point.get('error') and 'result' not in point, point
                    if hf > 0:
                        assert 'temperature_candidates' not in point
                    else:
                        low, high = multiple(point)
                        # The second fit lowers H by the equivalent of 400 K.
                        first = targets[i] * 4.002602 / (5 * 4.184)
                        for state, t in ((low, first), (high, first + 400)):
                            near(state['temperature_K'], t)
                            near(state['properties']['enthalpy_J'], targets[i] * 1000)
                            gas, = state['species']
                            assert gas['name'] == 'He' and gas['phase'] == 'gas'
                            near(gas['amount_mol'], 1000 / 4.002602)
                    continue
                state = result(point, 'tp_result')
                near(state['temperature_K'], (1200, edge, None, 3200)[i])
                if i == 1:
                    assert state['temperature_K'] == edge
                active, = (r for r in point[records_key] if r['active'])
                upper = i == 3 or (i == 1 and reverse)
                assert (active['minimum_K'], active['maximum_K']) == ((1700, 4200) if upper else (800, 2300))
            if hf < 0:
                for bounds, t in (((1000, edge-1), edge-200), ((edge+1, 4000), edge+200)):
                    point, = run(f'P=.1,I={middle:.17g},[He]=1', table, bounds=bounds)
                    near(result(point, 'tp_result')['temperature_K'], t)

    if overlay:
        # V,U extends the default search down to 500 K. He2 must still
        # use its exterior polynomial, as it does in a direct V,T job.
        extension = 'He2,1000,2000,-10,5,0,0,0,0,0,5000;'
        forward, = run('V=1,T=500,[He]=1', extension)
        vt = forward['result']
        energy = (vt['properties']['enthalpy_J'] - vt['pressure_Pa']) / 1000
        extended, = run(f'V=1,U={energy:.17g},[He]=1', extension, bounds=None)
        assert extended['status'] == 'ok' and set(extended['candidates']) == {'He', 'He2'}
        assert extended['astra_overlays'][0]['kind'] == 'extrapolated'
        near(extended['result']['tv_result']['temperature_K'], 500)

        # A local replacement owns both ends of a closed interval. Its lower
        # slope creates upward jumps at both joins with the original NASA fit.
        row = 'He,1700,2300,40,3,0,0,0,0,0,2700;'
        temperatures = (1500, 1700, 2000, 2300, 2600)
        direct = run('P=.1,T=1500,1700,2000,2300,2600,[He]=1', row)
        values = ','.join(f"{p['result']['properties']['enthalpy_J']/1000:.17g}" for p in direct)
        inverse = run(f'P=.1,I={values},[He]=1', row)
        assert len(inverse) == len(direct) == len(temperatures)
        for point, t in zip(inverse, temperatures):
            assert point['status'] == 'ok', point.get('error')
            near(point['result']['tp_result']['temperature_K'], t)
            entry, = point['astra_overlays']
            assert entry['canonical_species'] == 'He' and entry['active'] == (1700 <= t <= 2300)
            assert (entry['minimum_K'], entry['maximum_K']) == (1700, 2300)

        # A new gas can be omitted from automatic selection inside its gap.
        # A manual request for that gas must never turn into a monomer result.
        rows = ('Ar3,1000,1500,45,5,0,0,0,0,0,6000;\n'
                'Ar3,2000,3500,45,5,0,0,0,0,0,6000;')
        temperatures = (1250, 1800, 2750)
        direct = run('P=.1,T=1250,1800,2750,[Ar]=1', rows)
        values = ','.join(f"{p['result']['properties']['enthalpy_J']/1000:.17g}" for p in direct)
        automatic = run(f'P=.1,I={values},[Ar]=1', rows)
        values = ','.join(f'{(5*t+6000)*4.184/(3*39.948):.17g}' for t in temperatures)
        manual = run(f'P=.1,I={values},[Ar]=1', rows, candidates='Ar3')
        assert len(automatic) == len(manual) == len(temperatures)
        for auto, requested, t in zip(automatic, manual, temperatures):
            assert auto['status'] == 'ok'
            near(auto['result']['tp_result']['temperature_K'], t)
            assert set(auto['candidates']) == ({'Ar'} if t == 1800 else {'Ar', 'Ar3'})
            if t == 1800:
                assert len(auto['astra_overlays']) == 2
                assert all(r['kind'] == 'omitted' and not r['active'] for r in auto['astra_overlays'])
                assert requested['status'] == 'error' and 'result' not in requested
            else:
                assert requested['candidates'] == ['Ar3']
                near(result(requested, 'tp_result')['temperature_K'], t)


with tempfile.TemporaryDirectory(prefix='ethermo-astra-inverse-') as tmp:
    for directive, marker in (('Inbibl', 'ENDEND'), ('Incomp', 'ENDEND'), ('Incomp', 'END')):
        inverse_cases(Path(tmp) / 'input.txt', directive, marker)

print('ASTRA Inbibl and Incomp direct and inverse gas checks passed')
