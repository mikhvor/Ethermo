"""Independent Incomp TP checks on shared NASA9 data, not ASTRA validation.

Usage: py -3.12 tests/dos_incomp_cantera.py <ethermo.exe>

The synthetic H2 coefficients are not physical properties.  Only the observed
closed-interval replacement rule is compared; NASA is not the ASTRA database.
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

# This loader checks the bundled NASA records against the CLI catalog.
import nasa_alkali_cantera as nasa

species, _, _ = nasa.load_species(['H', 'H2'])
R = 8.31446261815324  # J/(mol K)
P = 101325.0
P_BAR = 100000.0
ATOMS = 1000.0 / 1.00794  # mol H atoms per kg, pinned atomic mass


def near(actual, expected, *, rtol=3e-6, atol=1e-8):
    assert math.isfinite(actual) and abs(actual - expected) <= atol + rtol * abs(expected), (actual, expected)


def reference(t, use_custom, custom_h=False):
    # Cantera's NASA9 h,s are J/kmol and J/(kmol K), at one bar.
    h_h = species['H'].thermo.h(t) / 1000.0
    s_h = species['H'].thermo.s(t) / 1000.0
    if custom_h:
        phi_h = 40.0 + 6.0 * math.log(t / 10000.0)
        h_h = 4.184 * (1000.0 + 6.0 * t)
        s_h = 4.184 * (phi_h + 6.0) + R * math.log(101325.0 / P_BAR)
    if use_custom:
        # Original ASTRA Phi is cal/(mol K), Hf is cal/mol, at one atm.
        phi = 60.0 + 7.0 * math.log(t / 10000.0)
        h_h2 = 4.184 * (2000.0 + 7.0 * t)
        s_h2 = 4.184 * (phi + 7.0) + R * math.log(101325.0 / P_BAR)
    else:
        h_h2 = species['H2'].thermo.h(t) / 1000.0
        s_h2 = species['H2'].thermo.s(t) / 1000.0
    g_h = h_h - t * s_h
    g_h2 = h_h2 - t * s_h2
    log_k = (2 * g_h - g_h2) / (R * t)
    w = math.exp(log_k) * P / P_BAR
    # Stable quadratic root for y_H2/(y_H**2)=K*P/p0.
    y_h = 2.0 / (1.0 + math.sqrt(1.0 + 4.0 * w))
    y_h2 = 1.0 - y_h
    total = ATOMS / (1.0 + y_h2)
    n_h, n_h2 = y_h * total, y_h2 * total
    h = n_h * h_h + n_h2 * h_h2
    s = (n_h * (s_h - R * math.log(y_h * P / P_BAR)) +
         n_h2 * (s_h2 - R * math.log(y_h2 * P / P_BAR)))
    return n_h, n_h2, h, s


def run(path, source, expected_exit, manual=True):
    path.write_bytes(source.encode('utf-8'))
    cmd = [str(EXE), '--dos-file', str(path)]
    if manual:
        cmd += ['--candidates', 'H,H2']
    proc = subprocess.run(cmd,
                          capture_output=True, encoding='utf-8', timeout=60)
    assert proc.returncode == expected_exit, (proc.returncode, proc.stderr, proc.stdout)
    return json.loads(proc.stdout)


with tempfile.TemporaryDirectory(prefix='ethermo-incomp-oracle-') as tmp:
    path = Path(tmp) / 'input.txt'
    for t in (250, 300, 1000, 1200, 1201, 1500):
        active = 300 <= t <= 1200
        ordinary = f'<Noion>P=.101325,T={t},[H]=2;'
        source = (f'<Noion<Incomp>P=.101325,T={t},[H]=2;\n'
                  'H2,300,1200,60,7,0,0,0,0,0,2000;\nEND\n')
        doc = run(path, source, 3)
        assert doc['status'] == 'partial'
        provenance = doc['thermodynamic_data']
        assert provenance['kind'] == 'mixed_pinned_nasa_astra_unverified', provenance
        overlay = provenance['astra_overlay']
        assert overlay['species'] == 'H2' and overlay['active'] is active, overlay
        assert overlay['minimum_K'] == 300 and overlay['maximum_K'] == 1200, overlay
        assert overlay['source_standard_pressure_Pa'] == 101325 and overlay['user_data_verified'] is False
        assert doc['input']['source_text'] == source
        assert len(doc['points']) == 1
        point = doc['points'][0]
        assert point['status'] == 'ok' and set(point['candidates']) == {'H', 'H2'}, point
        state = point['result']
        actual = {item['name']: item['amount_mol'] for item in state['species']}
        assert set(actual) == {'H', 'H2'}, actual
        n_h, n_h2, h, s = reference(t, active)
        # All six sampled trace amounts remain representable and positive;
        # a relative check must not allow dropping H below an absolute floor.
        assert n_h>0 and actual['H']>0
        near(actual['H'], n_h, atol=0)
        near(actual['H2'], n_h2)
        near(actual['H'] + 2 * actual['H2'], ATOMS, rtol=2e-8)
        near(state['properties']['enthalpy_J'], h)
        near(state['properties']['entropy_J_per_K'], s)
        # A subsequent ordinary request must use the unmodified NASA snapshot.
        pinned = run(path, ordinary, 0)
        assert pinned['thermodynamic_data']['kind'] == 'NASA9_pinned'
        if not active:
            assert pinned['points'][0]['result'] == state

    # Independent mass-action check for two simultaneous distinct replacements,
    # including boundaries, each active alone, and both inactive.
    for t in (299, 300, 799, 800, 1000, 1001, 1200, 1201):
        h_active = 300 <= t <= 1000
        h2_active = 800 <= t <= 1200
        source = (f'<Noion<Incomp>P=.101325,T={t},[H]=2;\n'
                  'H,300,1000,40,6,0,0,0,0,0,1000;\n'
                  'H2,800,1200,60,7,0,0,0,0,0,2000;\nEND\n')
        doc = run(path, source, 3)
        overlays = doc['thermodynamic_data']['astra_overlays']
        assert [(a['species'], a['canonical_species'], a['active']) for a in overlays] == [
            ('H', 'H', h_active), ('H2', 'H2', h2_active)]
        result = doc['points'][0]['result']
        actual = {item['name']: item['amount_mol'] for item in result['species']}
        n_h, n_h2, h, s = reference(t, h2_active, h_active)
        near(actual['H'], n_h, atol=0)
        near(actual['H2'], n_h2)
        near(result['properties']['enthalpy_J'], h)
        near(result['properties']['entropy_J_per_K'], s)
        near(actual['H'] + 2 * actual['H2'], ATOMS, rtol=2e-8)
        automatic = run(path, source, 3, manual=False)
        auto_result = automatic['points'][0]['result']
        auto_amounts = {item['name']: item['amount_mol'] for item in auto_result['species']}
        near(auto_amounts['H'], n_h, atol=0)
        near(auto_amounts['H2'], n_h2)
        near(auto_result['properties']['enthalpy_J'], h)
        near(auto_result['properties']['entropy_J_per_K'], s)

print('Incomp interval selection and analytic H/H2 equilibrium agree with NASA9 data')
