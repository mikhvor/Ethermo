"""FROST1 and FROST2 with graphite. Run manually with
py -3.12 tests/dos_frozen_condensed_cantera.py <ethermo.exe>
Uses Cantera with the same NASA9 data as Ethermo.
"""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct
from scipy.optimize import brentq

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
import nasa_alkali_cantera as nasa

R = ct.gas_constant / 1000


def near(value, expected, tolerance=1e-8):
    assert math.isclose(value, expected, rel_tol=tolerance), (value, expected)


def amounts(state):
    n = {a['name']: a['amount_mol'] for a in state['species']}
    assert len(n) == len(state['species'])
    return n


def run(mode, area):
    # The two nearby exits provide a numerical derivative at fixed composition.
    condition = 'FOTH=18.315,18.318,18.321' if area else 'PA=.03949,.0395,.03951'
    source = f'<{mode}<Frex>P=7.5,I=817,{condition},(1%C52.43 H83.888 O17.858);'
    with tempfile.TemporaryDirectory() as td:
        path = Path(td) / 'frost.inp'
        path.write_text(source, encoding='ascii')
        proc = subprocess.run([nasa.exe, '--dos-file', path], capture_output=True, encoding='utf-8')
    assert proc.returncode == 3, proc.stderr
    point, = json.loads(proc.stdout)['points']
    assert point['status'] == 'partial', point.get('error')
    chamber = point['result']['tp_result']
    sections = point['nozzle']['sections']
    anchor = sections[0]['exit_state'] if area else chamber
    initial, frozen = amounts(chamber), amounts(anchor)
    data, phases, _ = nasa.load_species(initial)
    assert ('e-' in data) == (mode == 'Ion')

    def props(n, t, p):
        gas = {k: v for k, v in n.items() if phases[k] == 'gas' and v}
        total = sum(gas.values())
        h = sum(v*data[k].thermo.h(t) for k, v in n.items()) / 1000
        cp = sum(v*data[k].thermo.cp(t) for k, v in n.items()) / 1000
        s = sum(v*data[k].thermo.s(t) for k, v in n.items()) / 1000
        s -= R*sum(v*math.log(v/total*p/1e5) for v in gas.values())
        return h, s, cp, total*R*t/p

    def check(state, n):
        h, s, cp, vol = props(n, state['temperature_K'], state['pressure_Pa'])
        values = state.get('properties', state)
        near(values['enthalpy_J'], h)
        near(values['entropy_J_per_K'], s)
        near(values['ideal_gas_volume_m3'], vol)
        if 'properties' in state:
            near(values['frozen_heat_capacity_J_per_K'], cp)
        return h, s, cp, vol

    h0, s0, _, _ = check(chamber, initial)
    near(chamber['pressure_Pa'], 7.5e6)
    near(h0, 817000., 1e-6)
    near(chamber['temperature_K'], 1567.240, 1e-5)
    near(initial['C(gr)'], 32.433223, 1e-5)
    if area:
        assert sections[0]['critical']
        # Local maximum from an equilibrium PA scan over 3.2 to 5.2 MPa.
        near(anchor['pressure_Pa'], 4266171., 1e-4)
        near(anchor['temperature_K'], 1446.39047, 2e-5)
        near(frozen['C(gr)'], 32.773899, 1e-5)
        h, s, _, vol = check(anchor, frozen)
        near(s, s0)
        flux = math.sqrt(2*(h0-h))/vol
        near(flux, 5677.625876, 2e-6)
        sections = sections[1:]

    first, middle, last = [sec['exit_state'] for sec in sections]
    for sec in sections:
        assert sec['model'] == 'frozen'
        state = sec['exit_state']
        assert amounts(state).keys() == frozen.keys()
        for a in state['species']:
            near(a['amount_mol'], frozen[a['name']])
            assert a['phase'] == phases[a['name']]
        h, s, _, _ = check(state, frozen)
        near(s, s0)
        near(sec['velocity_m_s'], math.sqrt(2*(h0-h)))
    near((last['enthalpy_J']-first['enthalpy_J'])/(last['temperature_K']-first['temperature_K']),
         props(frozen, middle['temperature_K'], middle['pressure_Pa'])[2], 1e-7)

    # At fixed composition S(T,P) = S(T,1 bar) - n_gas R log(P/1 bar).
    gas_r = R*sum(v for k, v in frozen.items() if phases[k] == 'gas')

    def pressure(t):
        return 1e5*math.exp((props(frozen, t, 1e5)[1]-s0)/gas_r)

    def residual(t):
        p = pressure(t)
        h, _, _, v = props(frozen, t, p)
        return flux*v/math.sqrt(2*(h0-h))-18.318 if area else p-39500.

    t = brentq(residual, 500., 900.)
    near(middle['temperature_K'], t, 1e-7)
    near(middle['pressure_Pa'], pressure(t), 5e-7)
    near(sections[1]['velocity_m_s'], math.sqrt(2*(h0-props(frozen, t, pressure(t))[0])), 1e-7)


for ionization in ('Ion', 'Noion'):
    run(ionization, True)
    run(ionization, False)
print('FROST1 and FROST2 frozen gas and graphite properties agree with Cantera')
