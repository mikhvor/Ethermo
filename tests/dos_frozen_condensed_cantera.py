"""FROST1, FROST2, Ar/C with graphite and Na/Ar near condensation. Run manually with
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


def frozen_point(source):
    with tempfile.TemporaryDirectory() as td:
        path = Path(td) / 'frost.inp'
        path.write_text(source, encoding='ascii')
        proc = subprocess.run([nasa.exe, '--dos-file', path], capture_output=True, encoding='utf-8')
    assert proc.returncode == 3, proc.stderr
    point, = json.loads(proc.stdout)['points']
    assert point['status'] == 'partial', point.get('error')
    return point


def props(data, phases, n, t, p):
    gas = {k: v for k, v in n.items() if phases[k] == 'gas' and v}
    total = sum(gas.values())
    h = sum(v*data[k].thermo.h(t) for k, v in n.items()) / 1000
    cp = sum(v*data[k].thermo.cp(t) for k, v in n.items()) / 1000
    s = sum(v*data[k].thermo.s(t) for k, v in n.items()) / 1000
    s -= R*sum(v*math.log(v/total*p/1e5) for v in gas.values())
    return h, s, cp, total*R*t/p


def check(data, phases, state, n):
    for item in state['species']:
        assert item['phase'] == phases[item['name']]
    h, s, cp, vol = props(data, phases, n, state['temperature_K'], state['pressure_Pa'])
    values = state.get('properties', state)
    near(values['enthalpy_J'], h)
    near(values['entropy_J_per_K'], s)
    near(values['ideal_gas_volume_m3'], vol)
    if 'properties' in state:
        near(values['frozen_heat_capacity_J_per_K'], cp)
    return h, s, cp, vol


def frozen_pressure(data, phases, frozen, t, s0):
    # At fixed composition S(T,P) = S(T,1 bar) - n_gas R log(P/1 bar).
    gas_r = R*sum(v for k, v in frozen.items() if phases[k] == 'gas')
    return 1e5*math.exp((props(data, phases, frozen, t, 1e5)[1]-s0)/gas_r)


def run(mode, area, tfr=None, argon=False):
    # The two nearby exits provide a numerical derivative at fixed composition.
    if argon:
        job = 'P=.2,T=1100,FOTH=1.9997,2,2.0003,(99.99%Ar),(.01%C)'
    else:
        condition = 'FOTH=18.315,18.318,18.321' if area else 'PA=.03949,.0395,.03951'
        job = f'P=7.5,I=817,{condition},(1%C52.43 H83.888 O17.858)'
    source = f'<{mode}<Frex>' + (f'Tfr={tfr},' if tfr else '') + job + ';'
    point = frozen_point(source)
    chamber = point['result'].get('tp_result', point['result'])
    sections = point['nozzle']['sections']
    anchor = sections[0]['exit_state'] if area else chamber
    initial = amounts(chamber)
    frozen = amounts(sections[-1]['exit_state'] if tfr else anchor)
    data, phases, _ = nasa.load_species(initial)
    assert ('e-' in data) == (mode == 'Ion')

    h0, s0, _, _ = check(data, phases, chamber, initial)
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
        near(props(data, phases, frozen, tfr, p)[1], s0)
    if area:
        assert sections[0]['critical']
        throat = amounts(anchor)
        h, s, _, vol = check(data, phases, anchor, throat)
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
        h, s, _, _ = check(data, phases, state, frozen)
        near(s, s0)
        near(sec['velocity_m_s'], math.sqrt(2*(h0-h)))
    near((last['enthalpy_J']-first['enthalpy_J'])/(last['temperature_K']-first['temperature_K']),
         props(data, phases, frozen, middle['temperature_K'], middle['pressure_Pa'])[2], 1e-7)

    def pressure(t):
        return frozen_pressure(data, phases, frozen, t, s0)

    def residual(t):
        p = pressure(t)
        if not area:
            return p-39500.
        h, _, _, v = props(data, phases, frozen, t, p)
        return flux*v/math.sqrt(2*(h0-h)) - (2. if argon else 18.318)

    t = brentq(residual, 300., 600.) if argon else brentq(residual, 500., 900.)
    near(middle['temperature_K'], t, 1e-7)
    near(middle['pressure_Pa'], pressure(t), 5e-7)
    near(sections[1]['velocity_m_s'], math.sqrt(2*(h0-props(data, phases, frozen, t, pressure(t))[0])), 1e-7)


def cusp_sounds(flow, p, flux, v):
    # One-sided second-order dV/dP on the isentrope. Keep both samples
    # on the same side of the liquid onset and check that flux falls.
    def sound(dp):
        first, second = flow(p+dp), flow(p+2*dp)
        assert flux > first[0] > second[0]
        for sample in (first, second):
            assert (sample[3]['Na(L)'] > 0) == (dp < 0)
        slope = (-3*v+4*first[1]-second[1])/(2*dp)
        return v*math.sqrt(-1/slope)

    lower, higher = sound(-.0005*p), sound(.0005*p)
    near(lower, sound(-.001*p), 2e-5)
    near(higher, sound(.001*p), 2e-5)
    assert lower < flux*v < higher
    return lower, higher


def sodium_reference(t0, data, phases):
    # Use the same elemental masses as the one-kilogram Ethermo feed.
    feed = {'Ar': 100/39.948, 'Na': 900/22.98977}
    gas = ct.Solution(name='gas', thermo='ideal-gas', species=[data[k] for k in ('Ar', 'Na', 'Na2')])
    # The nozzle model neglects liquid volume and its pressure correction.
    record = dict(data['Na(L)'].input_data)
    record['equation-of-state'] = {'model': 'constant-volume', 'molar-volume': '1e-20 m^3/kmol'}
    liquid = ct.Solution(name='liquid', thermo='fixed-stoichiometry', species=[ct.Species.from_dict(record)])

    def equilibrium(t, p):
        gas.TPX = t, p, feed
        liquid.TP = t, p
        mix = ct.Mixture([(gas, sum(feed.values())), (liquid, 0.)])
        mix.T, mix.P = t, p
        mix.equilibrate('TP', solver='vcs', rtol=1e-12, max_steps=50000)
        n = dict(zip(mix.species_names, map(float, mix.species_moles)))
        near(n['Ar'], feed['Ar'])
        near(n['Na'] + 2*n['Na2'] + n['Na(L)'], feed['Na'])
        return n

    initial = equilibrium(t0, 2e6)
    h0, s0, _, _ = props(data, phases, initial, t0, 2e6)

    def flow(p):
        def residual(t):
            return props(data, phases, equilibrium(t, p), t, p)[1] - s0

        t = brentq(residual, 1400., 1600., xtol=1e-9)
        n = equilibrium(t, p)
        h, _, _, v = props(data, phases, n, t, p)
        return math.sqrt(2*(h0-h))/v, v, t, n

    # Locate the local maximum independently with liquid allowed throughout.
    lo, hi = 1e6, 1.2e6
    # Resolve the kink more tightly than a smooth peak for one-sided derivatives.
    for _ in range(48 if t0 == 1750 else 24):
        left, right = (2*lo+hi)/3, (lo+2*hi)/3
        if flow(left)[0] < flow(right)[0]:
            lo = left
        else:
            hi = right
    p = (lo+hi)/2
    flux, v, t, n = flow(p)
    if t0 == 1750:
        assert 0 <= n['Na(L)'] < 1e-6
        sound = cusp_sounds(flow, p, flux, v)
    else:
        # At 1768 K the usual outer derivative probe has already condensed.
        assert flow(p*math.exp(-.01))[3]['Na(L)'] > 0
        assert (n['Na(L)'] > 0) == (t0 == 1700)
        for step in (.005, .0025):
            pl, pr = p*math.exp(-step), p*math.exp(step)
            left, right = flow(pl), flow(pr)
            assert left[0] < flux > right[0]
            for sample in (left, right):
                assert (sample[3]['Na(L)'] > 0) == (t0 == 1700)
            sound = v*math.sqrt((pr-pl)/(left[1]-right[1]))
            near(sound, flux*v, 2e-5)

    def pressure(temp):
        return frozen_pressure(data, phases, n, temp, s0)

    def residual(temp):
        h, _, _, vol = props(data, phases, n, temp, pressure(temp))
        return flux*vol/math.sqrt(2*(h0-h)) - 2.

    exit_t = brentq(residual, 600., 950.)
    return equilibrium, p, t, flux, flux*v, sound, exit_t, pressure(exit_t)


def run_sodium(t0):
    data, phases, _ = nasa.load_species(['Na', 'Na2', 'Ar', 'Na(L)'])
    equilibrium, p, t, flux, speed, sound, exit_t, exit_p = sodium_reference(t0, data, phases)
    point = frozen_point(f'<Noion<Frex>P=2,T={t0},FOTH=2,(90%Na),(10%Ar);')
    chamber = point['result']
    critical, outlet = point['nozzle']['sections']
    assert critical['critical'] and critical.get('model') != 'frozen'
    assert outlet['model'] == 'frozen'
    throat, exit_state = critical['exit_state'], outlet['exit_state']
    near(chamber['temperature_K'], t0)
    near(chamber['pressure_Pa'], 2e6)
    for state in (chamber, throat):
        expected = equilibrium(state['temperature_K'], state['pressure_Pa'])
        actual = amounts(state)
        assert actual.keys() <= expected.keys()
        for k, v in expected.items():
            if t0 == 1750 and state is throat and k == 'Na(L)':
                # VCS may leave a tiny amount at the onset. Relative error is undefined at zero.
                assert 0 <= v < 1e-6 and 0 <= actual.get(k, 0.) < 1e-6
            else:
                near(actual.get(k, 0.), v, 1e-5)
    frozen = amounts(throat)
    if t0 != 1750:
        assert (frozen.get('Na(L)', 0.) > 0) == (t0 == 1700)
    assert amounts(exit_state) == frozen
    h0, s0, _, _ = check(data, phases, chamber, amounts(chamber))
    for section in (critical, outlet):
        h, s, _, vol = check(data, phases, section['exit_state'], frozen)
        near(s, s0, 3e-8)
        near(section['velocity_m_s'], math.sqrt(2*(h0-h)))
        near(section['mass_flux_kg_m2_s'], section['velocity_m_s']/vol)
    near(critical['mass_flux_kg_m2_s'], flux, 2e-6)
    if t0 == 1750:
        near(throat['pressure_Pa'], p, 1e-5)
        near(throat['temperature_K'], t, 1e-5)
        near(critical['velocity_m_s'], speed, 1e-5)
        assert 'sound_speed_m_s' not in critical
        lower = critical['sound_speed_lower_pressure_m_s']
        higher = critical['sound_speed_higher_pressure_m_s']
        near(lower, sound[0], 1e-4)
        near(higher, sound[1], 1e-4)
        assert lower < critical['velocity_m_s'] < higher
    else:
        # A smooth maximum is flat in pressure. Compare flux more tightly than its location.
        near(throat['pressure_Pa'], p, 1e-3)
        near(throat['temperature_K'], t, 5e-4)
        near(critical['sound_speed_m_s'], sound, 1e-3)
        near(critical['velocity_m_s'], sound, 2e-3)
    near(critical['mass_flux_kg_m2_s']/outlet['mass_flux_kg_m2_s'], 2., 2e-5)
    near(exit_state['temperature_K'], exit_t, 5e-4)
    near(exit_state['pressure_Pa'], exit_p, 1e-3)


for ionization in ('Ion', 'Noion'):
    run(ionization, True)
    run(ionization, False)
run('Noion', True, tfr=1500)  # Freeze upstream of the throat.
run('Noion', True, tfr=1300)  # Freeze downstream of the throat.
run('Noion', True, tfr=1000, argon=True)
run_sodium(1700)
run_sodium(1750)
run_sodium(1768)
print('FROST1, FROST2, Ar/C and Na/Ar nozzle properties agree with Cantera')
