"""Cross-check equilibrium Ar/Na nozzle sections with NASA9 vapor pressures.

Usage: py -3.12 tests/nozzle_sodium_cantera.py <ethermo.exe>
The thermochemical fits are shared. This calculation obtains the gas
composition analytically and solves the isentrope independently.
"""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct
from scipy.optimize import brentq, minimize_scalar

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
import nasa_alkali_cantera as nasa

species, _, _ = nasa.load_species(["Ar", "Na", "Na2", "Na(L)"])
R = ct.gas_constant / 1000
p0 = 200000.
argon = .9/.039948
sodium = .1/.02298977


def equilibrium(t, p):
    def g(name):
        fit = species[name].thermo
        return (fit.h(t)/t-fit.s(t))/ct.gas_constant

    # For Na2 = 2 Na, y(Na2) = k y(Na)^2. Solve the atom balance
    # without liquid, then cap the Na partial pressure at saturation.
    k = (p/1.e5)*math.exp(2*g("Na")-g("Na2"))
    r = sodium/argon
    gas = 2*r/(1+r+math.sqrt((1+r)**2+4*(2+r)*k*r))
    # Never extrapolate the liquid fit into the hotter chamber.
    available = t <= species["Na(L)"].thermo.max_temp
    saturation = (1.e5/p)*math.exp(g("Na(L)")-g("Na")) if available else math.inf
    x = min(gas, saturation)
    y = k*x*x
    total = argon/(1-x-y)
    liquid = sodium-total*(x+2*y)
    assert liquid >= -1.e-11
    amounts = {"Ar": argon, "Na": total*x, "Na2": total*y}
    if available:
        amounts["Na(L)"] = max(liquid, 0.)
    h = sum(n*species[name].thermo.h(t)/1000 for name, n in amounts.items())
    s = sum(n*species[name].thermo.s(t)/1000 for name, n in amounts.items())
    s -= R*sum(n*math.log(n*p/(total*1.e5)) for name, n in amounts.items() if name != "Na(L)")
    return h, s, total*R*t/p, amounts


def reference(inlet):
    h0, s0, _, _ = equilibrium(inlet, p0)

    def state(t):
        p = brentq(lambda p: equilibrium(t, p)[1]-s0, 10., p0*1.01, xtol=1.e-8)
        h, s, v, amounts = equilibrium(t, p)
        w = math.sqrt(2*(h0-h))
        return p, w, w/v, amounts

    opt = minimize_scalar(lambda t: -state(t)[2], bounds=(500., inlet-.01),
                          method="bounded", options={"xatol": 1.e-7})
    assert opt.success
    throat = opt.x
    peak = state(throat)[2]
    targets = {"KP": throat}
    for area in (1.05, 1.05**2, 1.5, 1.5**2, 2., 4.):
        targets[area] = brentq(lambda t: peak/state(t)[2]-area, 400., throat)
    for pressure in (20000, 150000, 190000):
        targets[pressure] = brentq(lambda t: state(t)[0]-pressure, 400., inlet-.01)
    # Estimate dP/dV on each side of the flux maximum, using samples
    # strictly inside one phase regime. Ethermo differentiates in ln(P).
    def sound(step):
        def pv(offset):
            p, w, flux, _ = state(throat+offset*step)
            return p, w/flux
        p1, v1 = pv(1)
        p2, v2 = pv(2)
        p3, v3 = pv(3)
        return (3*v1-3*v2+v3)*math.sqrt(-(5*p1-8*p2+3*p3)/(5*v1-8*v2+3*v3))

    return ({key: (t, *state(t)) for key, t in targets.items()},
            sound(-.01), sound(.01))


def check(inlet):
    expected, low, high = reference(inlet)
    cases = {
        "PA=KP,.19,.15,.02": ("KP", 190000, 150000, 20000),
        "FOTH=KP,1.05,1.5,2": ("KP", 1.05, 1.5, 2.),
        "DOTH=KP,1.05,1.5,2": ("KP", 1.05**2, 1.5**2, 4.),
    }
    for request, keys in cases.items():
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder)/"sodium.inp"
            source.write_text(f"<Noion>P=.2,T={inlet},{request},(90%Ar),(10%Na);", encoding="ascii")
            result = subprocess.run([nasa.exe, "--dos-file", source], capture_output=True, encoding="utf-8")
        assert result.returncode == 3, (result.stderr, result.stdout[:200])
        point, = json.loads(result.stdout)["points"]
        assert point["status"] == "partial" and not point.get("error"), point.get("error")
        sections = point["nozzle"]["sections"]
        assert len(sections) == len(keys)
        for key, section in zip(keys, sections):
            t, p, w, flux, amounts = expected[key]
            state = section["exit_state"]
            actual = {item["name"]: item["amount_mol"] for item in state["species"]}
            assert set(actual) == set(amounts)
            assert abs(state["temperature_K"]-t) < .003, (request, key, t, state["temperature_K"])
            assert math.isclose(state["pressure_Pa"], p, rel_tol=3.e-5)
            assert math.isclose(section["velocity_m_s"], w, rel_tol=3.e-5)
            assert math.isclose(section["mass_flux_kg_m2_s"], flux, rel_tol=1.e-6)
            for name, value in amounts.items():
                assert abs(actual[name]-value) < 1.e-4, (request, key, name, actual[name], value)
            if key == "KP" and inlet == 1220:
                assert "sound_speed_m_s" not in section
                assert math.isclose(section["sound_speed_lower_pressure_m_s"], low, rel_tol=2.e-5)
                assert math.isclose(section["sound_speed_higher_pressure_m_s"], high, rel_tol=2.e-5)
                assert low < w < high
            if t < 1000:
                assert any("Na2" in text and "1000" in text for text in section["warnings"])


if __name__ == "__main__":
    for inlet in (1000, 1010, 1020, 1030, 1050, 1100, 1200, 1220, 1300, 2301, 3500):
        check(inlet)
    print("Ar/Na equilibrium nozzle agrees with analytic vapor balances and Cantera thermochemistry")
