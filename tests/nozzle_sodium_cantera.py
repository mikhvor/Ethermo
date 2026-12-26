"""Cross-check Ar/Na, Ar/K and Ar/K/Na equilibrium nozzle sections with NASA9 vapor pressures.

Usage: py -3.12 tests/nozzle_sodium_cantera.py <ethermo.exe>
The thermochemical fits are shared. This calculation obtains the gas
composition from monomer partial pressures and solves the isentrope independently.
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

species, _, _ = nasa.load_species(["Ar", "Na", "Na2", "Na(L)", "K", "K2", "K(L)", "KNa"])
R = ct.gas_constant / 1000
p0 = 200000.
argon = .9/.039948


def equilibrium(t, p, k_mass=0.):
    sodium = (.1-k_mass)/.02298977
    potassium = k_mass/.0390983

    def g(name):
        fit = species[name].thermo
        return (fit.h(t)/t-fit.s(t))/ct.gas_constant

    def cap(name):
        liquid = name+"(L)"
        if t > species[liquid].thermo.max_temp:
            return math.inf
        return (1.e5/p)*math.exp(g(liquid)-g(name))

    # Three dimer fractions follow from the two monomers by mass
    # action. Solve the two remaining atom balances relative to Ar.
    kk = (p/1.e5)*math.exp(2*g("K")-g("K2"))
    nn = (p/1.e5)*math.exp(2*g("Na")-g("Na2"))
    kn = (p/1.e5)*math.exp(g("K")+g("Na")-g("KNa"))
    sat_k, sat_na = cap("K"), cap("Na")

    def monomer(r, other, own_pair, other_pair):
        a = (2+r)*own_pair
        b = (1+r)*(1+kn*other)
        c = r*(1-other-other_pair*other**2)
        return 2*c/(b+math.sqrt(b*b+4*a*c))

    x = y = 0.
    for _ in range(60):
        k, na = x, y
        x = min(sat_k, monomer(potassium/argon, y, kk, nn))
        y = min(sat_na, monomer(sodium/argon, x, nn, kk))
        if max(abs(x-k), abs(y-na)) < 1.e-15:
            break
    else:
        raise AssertionError((t, p))

    fractions = {}
    if sodium:
        fractions.update({"Na": y, "Na2": nn*y*y})
    if potassium:
        fractions.update({"K": x, "K2": kk*x*x})
    if sodium and potassium:
        fractions["KNa"] = kn*x*y
    fractions["Ar"] = 1-sum(fractions.values())
    gas = argon/fractions["Ar"]
    amounts = {name: v*gas for name, v in fractions.items()}
    for name, atoms, sat in (("Na", sodium, sat_na), ("K", potassium, sat_k)):
        if not atoms:
            continue
        left = atoms-amounts[name]-2*amounts[name+"2"]-amounts.get("KNa", 0.)
        assert left >= -1.e-10
        assert abs(left)<1.e-10 or fractions[name]==sat
        if math.isfinite(sat):
            amounts[name+"(L)"] = max(0., left)
    h = sum(n*species[name].thermo.h(t)/1000 for name, n in amounts.items())
    s = sum(n*species[name].thermo.s(t)/1000 for name, n in amounts.items())
    s -= R*sum(amounts[name]*math.log(v*p/1.e5) for name, v in fractions.items())
    return h, s, gas*R*t/p, amounts


def reference(inlet, k_mass=0.):
    h0, s0, _, _ = equilibrium(inlet, p0, k_mass)

    def state(t):
        p = brentq(lambda p: equilibrium(t, p, k_mass)[1]-s0, 10., p0*1.01, xtol=1.e-8)
        h, s, v, amounts = equilibrium(t, p, k_mass)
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


def check(inlet, k_mass=0.):
    expected, low, high = reference(inlet, k_mass)
    feed = {0.: "(90%Ar),(10%Na)", .1: "(90%Ar),(10%K)",
            .05: "(90%Ar),(5%K),(5%Na)"}[k_mass]
    cases = {
        "PA=KP,.19,.15,.02": ("KP", 190000, 150000, 20000),
        "FOTH=KP,1.05,1.5,2": ("KP", 1.05, 1.5, 2.),
        "DOTH=KP,1.05,1.5,2": ("KP", 1.05**2, 1.5**2, 4.),
    }
    for request, keys in cases.items():
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder)/"sodium.inp"
            source.write_text(f"<Noion>P=.2,T={inlet},{request},{feed};", encoding="ascii")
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
            assert abs(state["temperature_K"]-t) < (.006 if k_mass else .003), (request, key, t, state["temperature_K"])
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
                for name in ("K2", "Na2"):
                    if name in amounts:
                        assert any(name in text and "1000" in text for text in section["warnings"])


def check_existing_liquid():
    # The upper K(L) limit is crossed with a small but finite amount
    # of Na(L). Verify the existing liquid by solving the full balances.
    entropy = equilibrium(2301, 210.e6, .05)[1]
    pressure = brentq(lambda p: equilibrium(2200, p, .05)[1]-entropy, 1.e6, 210.e6)
    edge = equilibrium(2200, pressure, .05)[3]
    assert edge["Na(L)"] > .01 and edge["K(L)"] < 1.e-10
    # Compare both candidate sets at exactly the same T and P. The nozzle
    # calculation below must keep Na(L) when allowing K(L) on the cold side.
    with tempfile.TemporaryDirectory() as folder:
        source = Path(folder)/"edge.inp"
        source.write_text(f"<Noion>P={pressure/1.e6:.17g},T=2200,(90%Ar),(5%K),(5%Na);", encoding="ascii")
        states = []
        for phases in ("Na(L)", "Na(L),K(L)"):
            result = subprocess.run([nasa.exe, "--dos-file", source, "--candidates",
                                     "Ar,K,K2,KNa,Na,Na2,"+phases], capture_output=True, encoding="utf-8")
            point, = json.loads(result.stdout)["points"]
            assert point["status"] == "ok", point.get("error")
            state = point["result"]
            amounts = {a["name"]: a["amount_mol"] for a in state["species"]}
            assert set(amounts) == set(edge)-({"K(L)"} if phases == "Na(L)" else set())
            for name, value in amounts.items():
                assert abs(value-edge[name]) < 1.e-6, (name, value, edge[name])
            states.append(state["properties"])
        warm, full = states
        assert warm.keys() == full.keys()
        for name, value in warm.items():
            assert math.isclose(value, full[name], rel_tol=1.e-9, abs_tol=1.e-9), name
    t = brentq(lambda t: equilibrium(t, 147.e6, .05)[1]-entropy, 1900, 2200)
    expected = equilibrium(t, 147.e6, .05)[3]
    with tempfile.TemporaryDirectory() as folder:
        source = Path(folder)/"both.inp"
        source.write_text("<Noion>P=210,T=2301,PA=147,(90%Ar),(5%K),(5%Na);", encoding="ascii")
        result = subprocess.run([nasa.exe, "--dos-file", source], capture_output=True, encoding="utf-8")
    assert result.returncode == 3, result.stderr
    point, = json.loads(result.stdout)["points"]
    assert point["status"]=="partial" and not point.get("error"), point.get("error")
    outlet, = point["nozzle"]["sections"]
    state = outlet["exit_state"]
    assert abs(state["temperature_K"]-t)<.003
    actual = {item["name"]: item["amount_mol"] for item in state["species"]}
    assert set(actual) == set(expected)
    for name in expected:
        assert abs(actual[name]-expected[name])<1.e-6, (name, actual[name], expected[name])


if __name__ == "__main__":
    for inlet in (1000, 1010, 1020, 1030, 1050, 1100, 1200, 1220, 1300, 2301, 3500):
        check(inlet)
    for inlet in (2100, 2250, 2301):
        check(inlet, .05)
    check(2201, .1)
    check_existing_liquid()
    print("Ar/Na, Ar/K and Ar/K/Na equilibrium nozzles agree with analytic vapor balances and Cantera thermochemistry")
