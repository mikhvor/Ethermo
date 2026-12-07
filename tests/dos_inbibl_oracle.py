"""Independent ideal-gas oracle for a restricted ASTRA Inbibl document.

Usage: py -3.12 tests/dos_inbibl_oracle.py <ethermo.exe>

H/H2 parameters are artificial. Agreement checks the stated ideal-gas model,
not the accuracy of the supplied thermochemical data or full ASTRA parity.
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

print('Inbibl and multi-Incomp H/H2 agree with independent analytic equilibrium')
