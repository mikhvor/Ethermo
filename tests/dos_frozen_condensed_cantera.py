"""FROST1, FROST2 and Ar/C with graphite. Run manually with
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


def check_freeze(data, phases, initial, frozen, t, p):
    # At Tfr all the neutral gas species must be in equilibrium with graphite.
    # Include even trace C_n vapours, which distinguish freezing from equilibrium in Ar/C.
    assert frozen.keys() == initial.keys() and frozen['C(gr)'] > 0
    gases = {k: v for k, v in frozen.items() if phases[k] == 'gas'}
    gas = ct.Solution(thermo='ideal-gas', species=[data[k] for k in gases])
    gas.TPX = t, p, gases
    mu = dict(zip(gas.species_names, gas.chemical_potentials / (ct.gas_constant*t)))
    graphite = data['C(gr)'].thermo
    elements = {'C': (graphite.h(t)/t - graphite.s(t))/ct.gas_constant}
    if 'Ar' in gases:
        elements['Ar'] = mu['Ar']
    else:
        elements.update(H=mu['H2']/2, O=mu['CO']-elements['C'])
    for k in gases:
        expected = sum(count*elements[e] for e, count in data[k].composition.items())
        assert abs(mu[k]-expected) < 1e-8, (k, mu[k], expected)

    def total(n, e):
        return sum(v*data[k].composition.get(e, 0) for k, v in n.items())

    for e in elements:
        near(total(frozen, e), total(initial, e))


def run(mode, area, tfr=None, argon=False):
    # The two nearby exits provide a numerical derivative at fixed composition.
    if argon:
        job = 'P=.2,T=1100,FOTH=1.9997,2,2.0003,(99.99%Ar),(.01%C)'
    else:
        condition = 'FOTH=18.315,18.318,18.321' if area else 'PA=.03949,.0395,.03951'
        job = f'P=7.5,I=817,{condition},(1%C52.43 H83.888 O17.858)'
    source = f'<{mode}<Frex>' + (f'Tfr={tfr},' if tfr else '') + job + ';'
    with tempfile.TemporaryDirectory() as td:
        path = Path(td) / 'frost.inp'
        path.write_text(source, encoding='ascii')
        proc = subprocess.run([nasa.exe, '--dos-file', path], capture_output=True, encoding='utf-8')
    assert proc.returncode == 3, proc.stderr
    point, = json.loads(proc.stdout)['points']
    assert point['status'] == 'partial', point.get('error')
    chamber = point['result'].get('tp_result', point['result'])
    sections = point['nozzle']['sections']
    anchor = sections[0]['exit_state'] if area else chamber
    initial = amounts(chamber)
    frozen = amounts(sections[-1]['exit_state'] if tfr else anchor)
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
        for item in state['species']:
            assert item['phase'] == phases[item['name']]
        h, s, cp, vol = props(n, state['temperature_K'], state['pressure_Pa'])
        values = state.get('properties', state)
        near(values['enthalpy_J'], h)
        near(values['entropy_J_per_K'], s)
        near(values['ideal_gas_volume_m3'], vol)
        if 'properties' in state:
            near(values['frozen_heat_capacity_J_per_K'], cp)
        return h, s, cp, vol

    h0, s0, _, _ = check(chamber, initial)
    if argon:
        near(chamber['pressure_Pa'], 2e5)
        near(chamber['temperature_K'], 1100.)
        near(initial['C(gr)'], .1/12.0107)
        near(initial['Ar'], 999.9/39.948)
    else:
        near(chamber['pressure_Pa'], 7.5e6)
        near(h0, 817000., 1e-6)
        near(chamber['temperature_K'], 1567.240, 1e-5)
        near(initial['C(gr)'], 32.433223, 1e-5)
    if tfr:
        freeze = point['nozzle']['freeze_temperature']
        near(freeze['temperature_K'], tfr)
        p = freeze['pressure_Pa']
        check_freeze(data, phases, initial, frozen, tfr, p)
        near(props(frozen, tfr, p)[1], s0)
    if area:
        assert sections[0]['critical']
        throat = amounts(anchor)
        h, s, _, vol = check(anchor, throat)
        near(s, s0)
        flux = math.sqrt(2*(h0-h))/vol
        if tfr and tfr > anchor['temperature_K']:
            assert sections[0]['model'] == 'frozen'
            assert throat == frozen
            near(h, sections[0]['reference_enthalpy_J'])
            near(anchor['temperature_K'], 825.11443 if argon else 1437.17, 5e-5)
        else:
            # Local maximum from an equilibrium PA scan over 3.2 to 5.2 MPa.
            assert sections[0].get('model') != 'frozen'
            near(anchor['pressure_Pa'], 4266171., 1e-4)
            near(anchor['temperature_K'], 1446.39047, 2e-5)
            near(throat['C(gr)'], 32.773899, 1e-5)
            near(flux, 5677.625876, 2e-6)
        sections = sections[1:]

    first, middle, last = [sec['exit_state'] for sec in sections]
    for sec in sections:
        assert sec['model'] == 'frozen'
        state = sec['exit_state']
        assert amounts(state).keys() == frozen.keys()
        for a in state['species']:
            near(a['amount_mol'], frozen[a['name']])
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
        if not area:
            return p-39500.
        h, _, _, v = props(frozen, t, p)
        return flux*v/math.sqrt(2*(h0-h)) - (2. if argon else 18.318)

    t = brentq(residual, 300., 600.) if argon else brentq(residual, 500., 900.)
    near(middle['temperature_K'], t, 1e-7)
    near(middle['pressure_Pa'], pressure(t), 5e-7)
    near(sections[1]['velocity_m_s'], math.sqrt(2*(h0-props(frozen, t, pressure(t))[0])), 1e-7)


for ionization in ('Ion', 'Noion'):
    run(ionization, True)
    run(ionization, False)
run('Noion', True, tfr=1500)  # Freeze upstream of the throat.
run('Noion', True, tfr=1300)  # Freeze downstream of the throat.
run('Noion', True, tfr=1000, argon=True)
print('FROST1, FROST2 and Ar/C frozen gas and graphite properties agree with Cantera')
