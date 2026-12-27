"""Equivalent chambers, changes in phase coverage and a saturated liquid with its vapor."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
pairs = ("V=2,T=2000", "V=2,U=469.253", "P=.208137,S=4.71394", "V=2,S=4.71394")


def run(pair, request, mode="", expected="complete", feed="[Ar]=1", args=(), ion="Noion", *, table=""):
    source = f"<{ion}{mode}>{pair},{request},{feed};{table}"
    path.write_text(source, encoding="utf-8")
    result = subprocess.run([exe, "--dos-file", path, *args], capture_output=True, cwd=path.parent)
    assert result.returncode in (0, 3), (source, result.stderr, result.stdout)
    doc = json.loads(result.stdout)
    assert doc["status"] in ((expected,) if isinstance(expected, str) else expected), (source, doc["status"])
    assert result.returncode == (0 if doc["status"] == "complete" else 3), (source, doc["status"])
    return doc["points"]


def check_chamber(pair, result):
    state = result.get("tv_result", result.get("tp_result", result))
    props = state["properties"]
    volume = props["ideal_gas_volume_m3"]
    pressure, temperature = state["pressure_Pa"], state["temperature_K"]
    if pair.startswith("V="):
        assert math.isclose(volume, 2)
    else:
        assert math.isclose(pressure, 208137)
    if "U=" in pair:
        assert abs(props["enthalpy_J"] - pressure * volume - 469253) < .05
    elif "S=" in pair:
        assert abs(props["entropy_J_per_K"] - 4713.94) < .0001
    else:
        assert temperature == 2000
    return f"P={pressure / 1e6:.17g},T={temperature:.17g}"


def check_sections(pair, mode, freeze, condition):
    request = freeze + condition
    point, = run(pair, request, mode)
    assert point["status"] == "ok", (pair, mode, request, point)
    pt = check_chamber(pair, point["result"])
    reference, = run(pt, request, mode)
    assert reference["status"] == "ok"
    nozzle = point["nozzle"]
    if freeze:
        assert abs(nozzle["freeze_temperature"]["temperature_K"] - 1700) < .001
    sections = nozzle["sections"]
    baseline = reference["nozzle"]["sections"]
    # Frex area requests also return the throat.
    count = 2 if mode and not condition.startswith("PA=") else 1
    assert len(sections) == len(baseline) == count, (pair, mode, request)
    if condition == "PA=KP":
        assert sections[0]["critical"]
    if mode and (freeze or condition != "PA=KP"):
        assert sections[-1]["model"] == "frozen"
    for section, ref in zip(sections, baseline):
        assert section.get("critical") == ref.get("critical")
        assert section.get("model") == ref.get("model")
        for key in ("temperature_K", "pressure_Pa"):
            actual, expected = section["exit_state"][key], ref["exit_state"][key]
            assert math.isclose(actual, expected, rel_tol=1e-6), (pair, request, key, actual, expected)
        for key in ("velocity_m_s", "mass_flux_kg_m2_s", "vacuum_isp_s"):
            assert math.isclose(section[key], ref[key], rel_tol=1e-6), (pair, request, key)


def check_pressures(point, status, pressures, rejected=()):
    assert point["status"] == status, (status, point["status"], point.get("error"))
    sections = point.get("nozzle", {}).get("sections", [])
    assert [s["exit_state"]["pressure_Pa"] for s in sections] == pressures
    if status != "ok":
        assert point["error"] and "result" not in point
        assert ("chamber" in point) == (status == "partial")
        entries = point["nozzle_condition_results"]
        assert [e["pressure_MPa"] * 1e6 for e in entries] == [*pressures, *rejected]
        for entry in entries:
            pressure = entry["pressure_MPa"] * 1e6
            if pressure in pressures:
                assert entry["status"] == "ok" and entry["section_index"] == pressures.index(pressure)
            else:
                assert entry["status"] == "error" and entry["error"]


def check_private_chamber_limits():
    # The upper end of a search interval is not a downstream state.
    # An out-of-range inlet must still fail, without affecting its neighbors.
    for table, axis, request, outlets in (
            ("Inbibl", "P=.2", "PA=KP,.1", (1518.408, 1366.567)),
            ("Incomp", "V=2", "FOTH=1.5", (879.883, 791.895)),
            ("Incomp", "P=.2", "DOTH=1.2", (912.844, 821.560))):
        for flow, freeze in (("", ""), ("<Frex", ""), ("<Frex", ",Tfr=1700")):
            mode = flow + "<" + table
            pair = axis + ",T=2000,6500,1800"
            records = "\nAr,300,2200,50,5,0,0,0,0,0,0;\nENDEND"
            for args in ((), ("--candidates", "Ar", "--t-min", "300", "--t-max", "4000")):
                first, missing, last = run(pair, request + freeze, mode, "partial", args=args, table=records)
                assert missing["status"] == "error" and "Ar" in missing["error"]
                assert "nozzle" not in missing
                for point, expected in zip((first, last), outlets):
                    assert point["status"] == "ok" and point["candidates"] == ["Ar"]
                    outlet = point["nozzle"]["sections"][-1]["exit_state"]
                    assert abs(outlet["temperature_K"] - expected) < .002


def check_nosol_carbon_grid():
    # The gas-only snapshot uses NASA on both sides of the 6000 K join.
    for request in ("PA=KP,.1", "FOTH=1.5"):
        normal, = run("P=.2,T=6500", request)
        nosol, = run("P=.2,T=6500", request, "<NoSol")
        assert nosol["nozzle"]["sections"] == normal["nozzle"]["sections"]

    # A join above a known chamber cannot obstruct expansion. The
    # pressure and volume formulations must keep the same path.
    for pair in ("P=.2,T=1500", "V=2,T=1500"):
        for mode in ("", "<NoSol", "<Frex", "<NoSol<Frex"):
            for request in ("PA=KP,.1", "FOTH=2", "DOTH=1.5"):
                def path_to_exit(upper):
                    point, = run(pair, request, mode, args=("--t-min", "300", "--t-max", upper))
                    assert point["status"] == "ok" and point["nozzle"]["sections"]
                    return point["nozzle"]["sections"]

                assert path_to_exit("6000") == path_to_exit("1500")

    # An out-of-range carbon chamber cannot change the pressure or composition
    # of another chamber. In the N grid the second feed is pure argon.
    for mode in ("<NoSol", "<NoSol<Frex"):
        for axis, feed in (("P=.2,.3", "(80%Ar),(20%C)"),
                           ("V=1,2", "(80%Ar),(20%C)"),
                           ("P=.2", "(80%Ar),(N0%C),N0=20,0"),
                           ("V=1", "FUEL=(C),OX=(O2),ALPHA=.2,.25")):
            def series(t):
                return run(f"{axis},T={t}", "PA=.1", mode, "partial", feed)
            reference = series("2000,1500")
            for temps, index in (("6500,2000,1500", 0), ("2000,6500,1500", 1)):
                points = series(temps)
                assert len(points) == 6 and len(reference) == 4
                valid = [p for i, p in enumerate(points) if i % 3 != index]
                for actual, expected in zip(valid, reference):
                    assert actual["status"] == expected["status"] != "error", actual
                    assert actual["candidates"] == expected["candidates"]
                    assert actual["result"] == expected["result"]
                    assert actual["nozzle"]["sections"] == expected["nozzle"]["sections"]
                for i in (index, index + 3):
                    point = points[i]
                    if "N0" in feed and i >= 3:
                        assert point["status"] == "ok", point
                        exit_state = point["nozzle"]["sections"][0]["exit_state"]
                        assert abs(exit_state["temperature_K"] - 4926.66) < .01
                    else:
                        assert point["status"] == "error" and "nozzle" not in point
                        assert "C(L)" in point["error"] and "6500" in point["error"]


def check_segmented_chambers(mode):
    # Na(L) ends at 2300 K. Its absence above this boundary must not hide a
    # chamber at 2000 K or change either section relative to a shorter search.
    def solve(pair, status, bounds=()):
        args = ("--t-min", str(bounds[0]), "--t-max", str(bounds[1])) if bounds else ()
        point, = run(pair, "PA=.15,.12", mode, status, "(90%Ar),(10%Na)", args)
        return point

    success = "complete" if mode else "partial"
    chamber = solve("V=2,T=2000", success)
    direct = chamber["result"]
    original = amounts(direct)
    assert set(chamber["candidates"]) == original.keys() == {"Ar", "Na", "Na2", "Na(L)"}
    assert original["Na2"] > 0 and original["Na(L)"] == 0

    def check_composition(pair, point):
        assert point["candidates"] == chamber["candidates"]
        state = point["result"]["tp_result" if pair.startswith("P=") else "tv_result"]
        values = amounts(state)
        assert values.keys() == original.keys()
        for name, value in original.items():
            assert math.isclose(values[name], value, rel_tol=1e-6), (pair, mode, name, values)
        return state

    p = direct["pressure_Pa"]
    s = direct["properties"]["entropy_J_per_K"] / 1000
    u = (direct["properties"]["enthalpy_J"] - 2*p) / 1000
    for pair in (f"V=2,U={u:.17g}", f"V=2,S={s:.17g}", f"P={p/1e6:.17g},S={s:.17g}"):
        reference = solve(pair, success, (1000, 2300))
        check_composition(pair, reference)
        baseline = reference["nozzle"]["sections"]
        for bounds in ((), (1000, 4000)):
            point = solve(pair, ("complete", "partial") if mode else "partial", bounds)
            warnings = point["warnings"]
            assert any("камер" in w and "участ" in w for w in warnings), (pair, mode, warnings)
            if not mode or any("проверен не полностью" in w for w in warnings):
                assert point["status"] == "partial"
            state = check_composition(pair, point)
            assert abs(state["temperature_K"] - 2000) < .001
            assert math.isclose(state["pressure_Pa"], p, rel_tol=1e-6)
            sections = point["nozzle"]["sections"]
            assert len(sections) == len(baseline) == 2
            for section, ref, pa in zip(sections, baseline, (150000, 120000)):
                assert section["exit_state"]["pressure_Pa"] == pa
                assert abs(section["exit_state"]["temperature_K"] - ref["exit_state"]["temperature_K"]) < .001
                assert math.isclose(section["velocity_m_s"], ref["velocity_m_s"], rel_tol=1e-6)
        # No species cover the band above 20000 K. An unverified band
        # makes even a gas-only Frex solution partial, without losing exits.
        wide = solve(pair, "partial", (1000, 25000))
        assert wide["status"] == "partial"
        assert any("20000–25000 К проверен не полностью" in w and
                   "Нет подходящих веществ" in w for w in wide["warnings"]), wide["warnings"]
        assert abs(check_composition(pair, wide)["temperature_K"] - 2000) < .001
        assert len(wide["nozzle"]["sections"]) == 2
        for section, ref in zip(wide["nozzle"]["sections"], baseline):
            assert abs(section["exit_state"]["temperature_K"] - ref["exit_state"]["temperature_K"]) < .001
        if not mode:
            # At 250 K Ar has data but there is no carrier for Na.
            cold = solve(pair, "partial", (250, 4000))
            assert any("250–300 К проверен не полностью" in w and "элементом Na" in w and
                       "моль/кг" in w for w in cold["warnings"]), cold["warnings"]
            assert len(cold["nozzle"]["sections"]) == 2

        # Na2 changes fits at 1000 K even when all species cover the bounds.
        across_join = solve(pair, ("complete", "partial"), (500, 2300))
        check_composition(pair, across_join)
        joined = across_join["nozzle"]["sections"]
        assert len(joined) == 2
        for section, ref in zip(joined, baseline):
            assert abs(section["exit_state"]["temperature_K"] - ref["exit_state"]["temperature_K"]) < .001
        failed = solve(pair, "failed", (2100, 4000))
        assert failed["status"] == "error" and "nozzle" not in failed and "result" not in failed


def check_terminal_chamber_fit(mode):
    # A real entropy discontinuity gives distinct roots in the chamber.
    # Preserve both even though the same gas is active on both sides.
    ambiguous, = run("P=.2,S=5.293906364639188", "PA=.15", mode, "failed",
                     args=("--t-min", "1000", "--t-max", "9000"))
    assert "nozzle" not in ambiguous and "result" not in ambiguous
    assert "5999.9995" in ambiguous["error"] and "6000.0004" in ambiguous["error"]

    # At the last temperature of a liquid table the next binary64
    # temperature also satisfies the inverse target, but drops the liquid.
    for metal, edge in (("Na", 2300), ("K", 2200)):
        def chamber(pair):
            point, = run(pair, "PA=.15,.12", mode, "complete" if mode else "partial",
                         f"(90%Ar),(10%{metal})")
            return point

        direct = chamber(f"V=2,T={edge}")
        state = direct["result"]
        assert amounts(state)[metal + "(L)"] == 0
        p = state["pressure_Pa"] / 1e6
        h = state["properties"]["enthalpy_J"] / 1000
        s = state["properties"]["entropy_J_per_K"] / 1000
        u = (state["properties"]["enthalpy_J"] - 2*state["pressure_Pa"]) / 1000
        for pair in (f"V=2,U={u:.17g}", f"V=2,S={s:.17g}",
                     f"P={p:.17g},S={s:.17g}", f"P={p:.17g},I={h:.17g}"):
            point = chamber(pair)
            result = point["result"]
            inlet = result["tv_result" if pair.startswith("V=") else "tp_result"]
            assert inlet["temperature_K"] == edge, (mode, pair, inlet["temperature_K"])
            assert result["temperature_bracket_K"][1] == edge
            assert point["candidates"] == direct["candidates"]
            assert amounts(inlet)[metal + "(L)"] == 0
            sections = point["nozzle"]["sections"]
            assert len(sections) == 2
            for section, ref in zip(sections, direct["nozzle"]["sections"]):
                assert abs(section["exit_state"]["temperature_K"] - ref["exit_state"]["temperature_K"]) < .001


def check_frex_ion_fit_above_chamber():
    # The upper NASA table for K2+ ends at 3000 K. Gas-only probes must
    # retain this ion without requiring a fit all the way up to 4000 K.
    def solve(pair, request, bounds=(), expected="partial"):
        point, = run(pair, request, "<Frex", expected, "(90%Ar),(10%K)", bounds, "Ion")
        return point

    direct = "V=2,T=2000"
    manual = ("--t-min", "1000", "--t-max", "3000")
    for pair, request, target in ((direct, "PA=KP,.12", 1603.55),
                                  ("V=2,U=697.99782596409409", "FOTH=1.1", 1207.40),
                                  (direct, "DOTH=1.2", 906.44)):
        point = solve(pair, request)
        assert "K2+" in point["candidates"]
        throat, outlet = point["nozzle"]["sections"]
        assert abs(throat["exit_state"]["temperature_K"] - 1500.288) < .01
        assert abs(outlet["exit_state"]["temperature_K"] - target) < .01
        gas = amounts(throat["exit_state"])
        assert gas["K2+"] > 0 and gas == amounts(outlet["exit_state"])
        if target > 1000:
            limited = solve(pair, request, manual, ("complete", "partial"))
            for a, b in zip(limited["nozzle"]["sections"], (throat, outlet)):
                assert abs(a["exit_state"]["temperature_K"] - b["exit_state"]["temperature_K"]) < .001

    # A user-specified floor still bounds the frozen outlet. Crossing the
    # K2+ limit on the way down from a hotter chamber is not covered.
    assert "границ" in solve(direct, "DOTH=1.2", manual, "failed")["error"]
    assert "K2+" in solve("V=2,T=3001", "FOTH=1.1", expected="failed")["error"]


def check_near_throat_ratios():
    for mode, freeze in (("", ""), ("<Frex", ""), ("<Frex", ",Tfr=1700")):
        for kind, near in (("FOTH", "1.00001"), ("DOTH", "1.000001")):
            def solve(values, status):
                point, = run("V=2,T=2000", f"{kind}={values}{freeze}", mode, status)
                return point

            reference = solve("1.1", "complete")["nozzle"]["sections"][-1]
            for values, i in ((f"1.1,{near}", 0), (f"{near},1.1", 1)):
                point = solve(values, "partial")
                results = point["nozzle_condition_results"]
                assert results[i]["status"] == "ok" and results[1-i]["status"] == "error"
                assert "слишком близко к горлу" in results[1-i]["error"]
                assert results[i]["section_index"] == (1 if mode else 0)
                outlet = point["nozzle"]["sections"][results[i]["section_index"]]
                assert outlet["exit_state"] == reference["exit_state"]
            for values in ("1", "KP"):
                assert solve(values, "complete")["nozzle"]["sections"][0]["critical"]
            assert "слишком близко к горлу" in solve(near, "failed")["error"]


def amounts(state):
    return {row["name"]: row["amount_mol"] for row in state["species"]}


def check_frex_warm_throat():
    # The coarse pressure scan misses a maximum just above the 1000 K
    # gas join. Only the frozen outlets should cross that join.
    for mixture, dimer, target, expected in (
        ("(90%Ar),(10%Na)", "Na2", "FOTH=1.1,2", (1103.71, 883.13, 502.23)),
        ("(90%Ar),(10%K)", "K2", "DOTH=1.5", (1088.43, 452.30)),
        ("(90%Ar),(5%Na),(5%K)", "K2", "PA=KP,.02", (1095.16, 639.86)),
    ):
        def solve(temp, args=(), status="partial"):
            point, = run(f"V=2,T={temp}", target, "<Frex", status, mixture, args)
            return point

        point = solve(1450)
        assert any(dimer in w and "1000" in w for w in point["warnings"])
        sections = point["nozzle"]["sections"]
        reference = solve(1450, ("--t-min", "300", "--t-max", "2300"))["nozzle"]["sections"]
        assert len(sections) == len(reference) == len(expected)
        assert sections[0]["critical"] and sections[0]["sound_speed_m_s"] > 0
        frozen = amounts(sections[0]["exit_state"])
        assert frozen[dimer] > 0
        for i, (section, ref, t) in enumerate(zip(sections, reference, expected)):
            state = section["exit_state"]
            assert abs(state["temperature_K"] - t) < .02
            assert abs(state["temperature_K"] - ref["exit_state"]["temperature_K"]) < .001
            if i:
                assert section["model"] == "frozen" and amounts(state) == frozen
        if "10%Na" in mixture:
            chamber = point["result"]
            pressure = chamber["pressure_Pa"]
            props = chamber["properties"]
            u = (props["enthalpy_J"] - 2*pressure) / 1000
            s = props["entropy_J_per_K"] / 1000
            for pair in (f"V=2,U={u:.17g}", f"V=2,S={s:.17g}", f"P={pressure/1e6:.17g},S={s:.17g}"):
                inverse, = run(pair, target, "<Frex", "partial", mixture)
                restored = inverse["nozzle"]["sections"]
                assert len(restored) == len(sections)
                for a, b in zip(restored, sections):
                    assert abs(a["exit_state"]["temperature_K"] - b["exit_state"]["temperature_K"]) < .001
            limited = solve(1450, ("--t-min", "1000", "--t-max", "4000"), "failed")
            assert "нижней границы температуры" in limited["error"]
        # The equilibrium path itself cannot be extended across the jump.
        failed = solve(1100, status="failed")
        assert "nozzle" not in failed and dimer in failed["error"] and "1000" in failed["error"]


def check_frex_gas_bounds():
    # At 2000 K the chamber is gaseous. The Na2 join at 1000 K is
    # below the throat, and Na(L) ends above the chamber at 2300 K.
    def solve(pair, control, bounds=None, expected=("complete", "partial")):
        args = ("--t-min", str(bounds[0]), "--t-max", str(bounds[1])) if bounds else ()
        point, = run(pair, control, "<Frex", expected, "(90%Ar),(10%Na)", args)
        return point

    vt = "V=2,T=2000"
    inlet = solve(vt, "PA=.15")["result"]
    pressure = inlet["pressure_Pa"]
    entropy = inlet["properties"]["entropy_J_per_K"] / 1000
    energy = (inlet["properties"]["enthalpy_J"] - 2*pressure) / 1000
    vu, vs = f"V=2,U={energy:.17g}", f"V=2,S={entropy:.17g}"
    ps = f"P={pressure/1e6:.17g},S={entropy:.17g}"
    for pair, control, bounds in (
        (vu, "FOTH=1.1", (500, 4000)),
        (vs, "DOTH=1.1", (500, 2300)),
        (ps, "PA=KP,.12", (999, 2300)),
        (vu, "PA=.15,Tfr=1700", None),
        (vs, "FOTH=1.1,Tfr=1700", None),
        (ps, "PA=.12,Tfr=1700", (1000, 2301)),
        (vt, "DOTH=1.1,Tfr=1700", (500, 4000)),
    ):
        baseline = solve(pair, control, (1000, 2300))["nozzle"]["sections"]
        point = solve(pair, control, bounds)
        assert not point.get("error"), point
        sections = point["nozzle"]["sections"]
        assert len(sections) == len(baseline) > 0
        if bounds and bounds[0] < 1000:
            assert point["status"] == "partial"
            assert any("Na2" in w and "1000" in w for w in point["warnings"])
        for section, ref in zip(sections, baseline):
            state = section["exit_state"]
            assert state["temperature_K"] > 1000
            assert abs(state["temperature_K"] - ref["exit_state"]["temperature_K"]) < .001
            assert math.isclose(section["velocity_m_s"], ref["velocity_m_s"], rel_tol=1e-6)

    # The equilibrium reference enthalpy is taken at maximum mass flux.
    # An independent NASA9 calculation gives 1501.44998 K for the frozen
    # state at that enthalpy, with Tfr=1700 K and a 2000 K chamber.
    for bounds in (None, (1000, 2300), (1100, 2300), (500, 4000)):
        pt = solve(vt, "FOTH=1.1,Tfr=1700", bounds, "partial")
        throat, outlet = pt["nozzle"]["sections"]
        assert abs(throat["exit_state"]["temperature_K"] - 1501.44998) < .01
        assert abs(outlet["exit_state"]["temperature_K"] - 1207.79309) < .001

    # At higher chamber temperatures, liquid in cold P,S probes used
    # to mask the gas maximum. The reference throat must remain gaseous.
    for control, expected in (("PA=KP", 1651.21), ("FOTH=1.1", 1328.62), ("DOTH=1.1", 1185.17)):
        pt = solve("V=2,T=2200", control + ",Tfr=1700", expected="partial")
        assert any("горло" in w and "конденсации" in w for w in pt["warnings"])
        sections = pt["nozzle"]["sections"]
        assert len(sections) == (1 if control == "PA=KP" else 2)
        assert abs(sections[-1]["exit_state"]["temperature_K"] - expected) < .05
        for sec in sections:
            assert all(s["amount_mol"] == 0 for s in sec["exit_state"]["species"] if s["phase"] != "gas")

    for tfr in (1200, 1700, 1800):
        pair = "V=2,T=2200"
        single = solve(pair, f"PA=.15,Tfr={tfr}")["nozzle"]["sections"][0]
        for request in ("KP,.15", ".15,KP"):
            flow = solve(pair, f"PA={request},Tfr={tfr}", expected="partial")
            throat, outlet = flow["nozzle"]["sections"]
            assert throat["exit_state"]["temperature_K"] < 1700
            assert abs(outlet["exit_state"]["temperature_K"] - single["exit_state"]["temperature_K"]) < .001
            assert abs(outlet["exit_state"]["pressure_Pa"] - 150000) < .001

    # At (Tfr, P0) Na(L) is present, but that trial is off the isentrope.
    # The gas at the actual freeze pressure must be retained downstream.
    for request in ("PA=KP,.02", "FOTH=2", "DOTH=1.5"):
        flow = solve("V=2,T=2200", request + ",Tfr=1050", expected="partial")
        freeze = flow["nozzle"]["freeze_temperature"]
        assert abs(freeze["pressure_Pa"] - 37878.635373) < .001
        assert abs(freeze["entropy_residual_J_per_K"]) < 1e-6
        outlet = flow["nozzle"]["sections"][-1]["exit_state"]
        assert outlet["temperature_K"] < 1050
        moles = {s["name"]: s["amount_mol"] for s in outlet["species"]}
        assert abs(moles["Na"] - 4.196179164) < 1e-8
        assert abs(moles["Na2"] - .0767908105) < 1e-8 and moles["Na(L)"] == 0
        assert any("пробах давления при Tfr" in w for w in flow["warnings"])

    # This mixture actually condenses during expansion before Tfr.
    wet, = run("P=2,T=1800", "FOTH=1.1,Tfr=1200", "<Frex", "failed", "(90%Na),(10%Ar)")
    assert "gas-only" in wet["error"] and "nozzle" not in wet

    # Equilibrium stops at the throat. The frozen outlet can be colder
    # when its separate checks pass, just as in an automatic search.
    cold = solve(vt, "DOTH=1.5", (500, 2300))["nozzle"]["sections"][-1]
    reference = solve(vt, "DOTH=1.5")["nozzle"]["sections"][-1]
    assert 500 < cold["exit_state"]["temperature_K"] < 1000
    assert abs(cold["exit_state"]["temperature_K"] - reference["exit_state"]["temperature_K"]) < .001

    # Tfr below an unchecked fit does not invalidate a warmer outlet.
    # This applies to the automatic 300 K retry and explicit bounds.
    for bounds in (None, (500, 2300)):
        for tfr in (900, 2400):
            for pressures in (".15,.02", ".02,.15", "KP,.15,.02", ".02,KP,.15", ".02,.15,.02,.15"):
                point = solve(vt, f"PA={pressures},Tfr={tfr}", bounds, "partial")
                entries = point["nozzle_condition_results"]
                sections = point["nozzle"]["sections"]
                assert len(entries) == len(pressures.split(","))
                assert len(sections) == pressures.count(".15") + pressures.count("KP")
                for target, entry in zip(pressures.split(","), entries):
                    if target == ".02":
                        assert entry["status"] == "error"
                        assert "Na2" in entry["error"] and "1000" in entry["error"]
                    else:
                        assert entry["status"] == "ok"
                        state = sections[entry["section_index"]]["exit_state"]
                        assert abs(state["temperature_K"] - (1502.23 if target == "KP" else 1705.97)) < .02
            for kind, expected in (("FOTH", 1214.07), ("DOTH", 1089.38)):
                for values, i in (("1.1,2", 0), ("2,1.1", 1)):
                    point = solve(vt, f"{kind}={values},Tfr={tfr}", bounds, "partial")
                    conditions = point["nozzle_condition_results"]
                    assert conditions[i]["status"] == "ok" and conditions[i]["section_index"] == 1
                    assert conditions[1-i]["status"] == "error"
                    assert "Na2" in conditions[1-i]["error"] and "1000" in conditions[1-i]["error"]
                    throat, outlet = point["nozzle"]["sections"]
                    assert abs(throat["exit_state"]["temperature_K"] - 1502.23) < .02
                    assert abs(outlet["exit_state"]["temperature_K"] - expected) < .02

        # A failed pressure stays local even if the remaining request
        # is the throat or an invalid pressure precedes a valid one.
        for pressures in (".02,KP", ".02,.3,.15"):
            flow = solve(vt, f"PA={pressures},Tfr=900", bounds, "partial")
            entries = flow["nozzle_condition_results"]
            assert all(e["status"] == "error" for e in entries[:-1])
            assert entries[-1]["status"] == "ok" and entries[-1]["section_index"] == 0
            assert len(flow["nozzle"]["sections"]) == 1
        failed = solve(vt, "PA=.02,.01,Tfr=900", bounds, "failed")
        assert "Na2" in failed["error"] and "nozzle" not in failed

        # Above the chamber Tfr is not reached. A cold trial containing
        # liquid must not hide a warmer equilibrium exit.
        for control in ("PA=.15", "PA=KP,.15"):
            flow = solve("V=2,T=2200", control + ",Tfr=2400", bounds)
            assert abs(flow["nozzle"]["sections"][-1]["exit_state"]["temperature_K"] - 1806.19) < .01

    hot = solve(vt, "PA=KP,Tfr=900", (500, 2300), "partial")
    assert abs(hot["nozzle"]["sections"][0]["exit_state"]["temperature_K"] - 1502.23) < .02

    # A real crossing before freezing and a throat outside the manual
    # range must still fail, without publishing an unchecked section.
    failed = solve(vt, "PA=.02,Tfr=900", (500, 2300), "failed")
    assert "Na2" in failed["error"] and "nozzle" not in failed
    failed = solve(vt, "FOTH=1.1", (1600, 2300), "failed")
    assert failed["status"] == "error" and "nozzle" not in failed


def check_graphite_alkali():
    # The alkali liquid is inactive here. Its melting point is colder
    # than all three outlets, but the path crosses the dimer's fit join.
    for metal, cold in (("Na", 852.7278), ("K", 855.032)):
        feed = f"(80%Ar),(10%{metal}),(10%C)"
        for pressure, bounds in ((".1,.02,.01", ()), (".01,.02,.1", ("--t-min", "500", "--t-max", "2300"))):
            point, = run("P=.2,T=2000", "PA=" + pressure, "", "partial", feed, bounds)
            assert point["status"] == "partial" and not point.get("error")
            assert any("Объём учитывает только газ" in w for w in point["warnings"])
            assert any("расширен до 300 К" in w for w in point["warnings"]) == (not bounds)
            parts = point["nozzle"]["sections"]
            assert len(parts) == 3
            chamber = point["result"]["properties"]
            for part, requested in zip(parts, pressure.split(",")):
                state = part["exit_state"]
                assert state["pressure_Pa"] == float(requested) * 1e6
                amounts = {a["name"]: a["amount_mol"] for a in state["species"]}
                assert amounts["C(gr)"] > 8 and amounts[metal + "(L)"] == 0
                props = state["properties"]
                assert math.isclose(props["entropy_J_per_K"], chamber["entropy_J_per_K"], rel_tol=2e-8)
                drop = chamber["enthalpy_J"] - props["enthalpy_J"]
                assert math.isclose(2*drop, part["velocity_m_s"]**2, rel_tol=1e-8)
                if requested == ".01":
                    assert abs(state["temperature_K"] - cold) < .001
                    assert any(metal + "2 при 1000 К" in w for w in part["warnings"])
    volume, = run("V=2,T=2000", "PA=.1,.02,.01", "", "partial", "(80%Ar),(10%Na),(10%C)")
    assert abs(volume["nozzle"]["sections"][2]["exit_state"]["temperature_K"] - 849.924) < .001


def check_potassium_onset():
    # The midpoint near 750.22872 K is numerically indeterminate. The
    # outlet still has to satisfy entropy, energy and potassium balance.
    feed = "(90%Ar),(10%K)"
    for request in ("DOTH=1.1,1.2,1.3", "FOTH=1.44"):
        point, = run("V=2,T=1500", request, "", "partial", feed)
        chamber = point["result"]
        parts = point["nozzle"]["sections"]
        if request.startswith("DOTH"):
            assert len(parts) == 3
            assert amounts(parts[0]["exit_state"])["K(L)"] == 0
            parts = parts[1:]
        else:
            assert len(parts) == 1
        for part, t, liquid in zip(parts, (737.91477, 718.15531), (.203299, .520849)):
            state = part["exit_state"]
            n = amounts(state)
            assert abs(state["temperature_K"] - t) < .001
            assert abs(n["K(L)"] - liquid) < .00001
            assert math.isclose(n["K"] + 2*n["K2"] + n["K(L)"], 100/39.0983, rel_tol=1e-8)
            assert abs(part["entropy_residual_J_per_K"]) < .0001
            drop = chamber["properties"]["enthalpy_J"] - state["properties"]["enthalpy_J"]
            assert math.isclose(2*drop, part["velocity_m_s"]**2, rel_tol=1e-8)
            assert any("начало конденсации K(L)" in w for w in part["warnings"])


def check_vapor_inlet():
    def solve(control, expected, mode="", feed="Na", t=1300, ion="Noion"):
        point, = run(f"V=2,T={t}", control, mode, "partial", f"(100%{feed})", ion=ion)
        assert not point.get("error"), point.get("error")
        chamber = point["result"]
        def amounts(state):
            return {a["name"]: a["amount_mol"] for a in state["species"]}
        liquid = feed + "(L)"
        limit = 2300 if feed == "Na" else 2200
        if t > limit:
            assert liquid not in amounts(chamber)
            assert any(f"{liquid} при {limit} К" in w and "равно нулю" in w for w in point["warnings"])
        else:
            assert amounts(chamber)[liquid] == 0
        start = chamber["properties"]
        parts = point["nozzle"]["sections"]
        assert len(parts) == len(expected)
        warnings = list(point["warnings"])
        for part, temperature in zip(parts, expected):
            warnings.extend(part["warnings"])
            state = part["exit_state"]
            assert abs(state["temperature_K"] - temperature) < .02
            props = state.get("properties", state)
            assert math.isclose(start["entropy_J_per_K"], props["entropy_J_per_K"], rel_tol=2e-8)
            drop = start["enthalpy_J"] - props["enthalpy_J"]
            assert math.isclose(2*drop, part["velocity_m_s"]**2, rel_tol=1e-8)
            gas = sum(a["amount_mol"] for a in state["species"] if a["phase"] == "gas")
            assert math.isclose(gas * 8.314462618 * state["temperature_K"],
                                state["pressure_Pa"] * props["ideal_gas_volume_m3"], rel_tol=1e-8)
            if ion == "Noion":
                def atoms(state):
                    a = amounts(state)
                    return a[feed]+2*a.get(feed+"2", 0)+a.get(liquid, 0)
                assert math.isclose(atoms(state), atoms(chamber), rel_tol=1e-9)
        assert any("начало конденсации " + feed + "(L)" in w for w in warnings)
        return point["nozzle"], [amounts(part["exit_state"]) for part in parts]

    for ion in ("Noion", "Ion"):
        _, rows = solve("PA=.19,.1,.07", [1265.004, 1156.875, 1118.473], ion=ion)
        assert rows[0]["Na(L)"] == 0 < rows[1]["Na(L)"] < rows[2]["Na(L)"]
    _, rows = solve("FOTH=KP,1.5", [1178.845, 1068.825])
    assert 0 < rows[0]["Na(L)"] < rows[1]["Na(L)"]
    _, rows = solve("DOTH=1.2,1.5,DEL=K2", [919.745, 863.341], feed="K", t=1500)
    assert all("K2" not in row and row["K(L)"] > 0 for row in rows)
    # The first exit is above the liquid table, the second is dry
    # inside it, and the last is on the saturation curve.
    _, rows = solve("PA=.4118,.3,.02", [2300.9555, 2038.6018, 1002.0645], t=2301)
    assert "Na(L)" not in rows[0] and rows[1]["Na(L)"] == 0
    assert abs(rows[2]["Na(L)"] - 1.58417) < .00001
    _, rows = solve("FOTH=1.5,2,3", [1201.2182, 1066.0159, 1003.2409], t=2301, ion="Ion")
    assert rows[0]["Na(L)"] == rows[1]["Na(L)"] == 0 < rows[2]["Na(L)"]
    _, rows = solve("DOTH=1.5,2", [862.6403, 808.9561], feed="K", t=2201)
    assert 0 < rows[0]["K(L)"] < rows[1]["K(L)"]
    # A narrow PA range applies to the exit only. The path still
    # crosses the edge at 2300 K and the onset of condensation.
    for low, high, status in ((1001, 1003, "partial"), (1003, 1200, "failed")):
        point, = run("V=2,T=2301", "PA=.02", "", status, "(100%Na)",
                     ("--t-min", str(low), "--t-max", str(high)))
        if status == "partial":
            section, = point["nozzle"]["sections"]
            assert abs(section["exit_state"]["temperature_K"] - 1002.0645) < .001
        else:
            assert "nozzle" not in point and "Frex" not in point["error"]

    # Resolve small enthalpy drops on both sides of the table edge.
    # Reference temperatures come from direct P,T entropy matching.
    for metal, edge, pressures, temperature, speed in (
            ("Na", 2300, ".41163557,.41163,.4", 2299.988219821, 4.872644),
            ("K", 2200, ".23289655,.23289,.225", 2199.976292086, 5.184832)):
        point, = run(f"V=2,T={edge+.001}", "PA="+pressures, "", "partial", f"(100%{metal})")
        assert not point.get("error")
        warm, below, last = point["nozzle"]["sections"]
        assert warm["exit_state"]["temperature_K"] > edge > last["exit_state"]["temperature_K"]
        assert abs(below["exit_state"]["temperature_K"] - temperature) < 1e-6
        assert abs(below["velocity_m_s"] - speed) < .00005
        for part in (warm, below, last):
            decrease = point["result"]["properties"]["enthalpy_J"] - part["exit_state"]["properties"]["enthalpy_J"]
            assert math.isclose(2*decrease, part["velocity_m_s"]**2, rel_tol=1e-7)

    # Frex freezes the wet mixture either at the throat or at Tfr.
    _, rows = solve("PA=KP,.07", [1178.845, 970.850], "<Frex")
    assert rows[0] == rows[1] and rows[1]["Na(L)"] > 0
    nozzle, later = solve("FOTH=1.5,Tfr=1150", [1178.845, 788.270], "<Frex")
    assert nozzle["freeze_temperature"]["temperature_K"] == 1150
    assert later[1]["Na(L)"] > later[0]["Na(L)"] > 0
    _, same = solve("PA=.07,Tfr=1150", [1039.093], "<Frex")
    assert same[0] == later[1]

    # The area scan probes below the condensation point even when only
    # the last requested exit is wet. Report the crossing on that exit.
    point, = run("V=2,T=2000", "FOTH=1.1,2,Tfr=300", "<Frex", "partial", "(100%K)")
    onset = "начало конденсации K(L)"
    assert not any(onset in w for w in point["warnings"])
    throat, dry, wet = point["nozzle"]["sections"]
    assert not any(onset in w for part in (throat, dry) for w in part["warnings"])
    assert sum(onset in w for w in wet["warnings"]) == 1
    assert abs(wet["exit_state"]["temperature_K"] - 874.417) < .02


def check_solid_alumina():
    feed = "(90%Ar),(10%Al2O3)"
    # The 1200 K fit boundary is colder than any of the requested sections.
    # A numerical PA also has to work when no throat is requested.
    for pair, throat, warm, cold in (("P=.2,T=2200", 1797.25, 2013.41, 1879.09),
                                     ("V=2,T=2326", 1901.71, 2073.99, 1935.84)):
        point, = run(pair, "PA=KP,.15,.12", "", "partial", feed)
        numeric, = run(pair, "PA=.12,.15", "", "partial", feed)
        parts = point["nozzle"]["sections"]
        assert len(parts) == 3 and numeric["nozzle"]["sections"] == parts[2:0:-1]
        for part, target in zip(parts, (throat, warm, cold)):
            state = part["exit_state"]
            assert abs(state["temperature_K"] - target) < .02
            phases = [a["name"] for a in state["species"] if a["phase"] != "gas" and a["amount_mol"]]
            assert phases == ["Al2O3(a)"]

    # For p > p* the frozen temperature rises from the throat. The solid
    # table ends before 4000 K but still covers this entire branch.
    for request in ("PA=KP,.15,.02", "PA=.02,.15,KP"):
        point, = run("P=.2,T=2200", request, "<Frex", "partial", feed)
        assert any("Al2O3(a)" in w and "2327" in w for w in point["warnings"])
        reference, = run("P=.2,T=2200", request, "<Frex", "partial", feed,
                         ("--t-min", "1000", "--t-max", "2327"))
        parts = point["nozzle"]["sections"]
        assert len(parts) == 3 and parts == reference["nozzle"]["sections"]
        throat = parts[0]["exit_state"]
        assert abs(throat["temperature_K"] - 1797.235) < .02
        initial = point["result"]["properties"]
        frozen = {a["name"]: a["amount_mol"] for a in throat["species"]}
        assert frozen["Al2O3(a)"] > 0
        for part in parts[1:]:
            state = part["exit_state"]
            target = {150000: 2013.408, 20000: 1071.198}[state["pressure_Pa"]]
            assert abs(state["temperature_K"] - target) < .02
            assert {a["name"]: a["amount_mol"] for a in state["species"]} == frozen
            assert math.isclose(initial["entropy_J_per_K"], state["entropy_J_per_K"], rel_tol=2e-8)
            drop = initial["enthalpy_J"] - state["enthalpy_J"]
            assert math.isclose(2*drop, part["velocity_m_s"]**2, rel_tol=1e-8)


def check_phase_change_in_list():
    # A cold request without a verified phase path cannot discard the
    # later warm pressures. Preserve the mapping across invalid requests too.
    feed = "(80%Ar),(10%Mg),(10%C)"
    point, = run("P=.2,T=2000", "PA=.02,.3,.1,-.01,.12", "", "partial", feed)
    assert point["status"] == "partial" and "chamber" in point
    entries = point["nozzle_condition_results"]
    assert [entry["pressure_MPa"] for entry in entries] == [.02, .3, .1, -.01, .12]
    assert [entry["status"] for entry in entries] == ["error", "error", "ok", "error", "ok"]
    assert all(name in entries[0]["error"] for name in ("C(gr)", "Mg(L)", "2000", "1052"))
    assert [entries[i]["section_index"] for i in (2, 4)] == [0, 1]
    reference, = run("P=.2,T=2000", "PA=.1,.12", "", "partial", feed)
    assert point["nozzle"]["sections"] == reference["nozzle"]["sections"]
    failed, = run("P=.2,T=2000", "PA=.01,.02", "", "failed", feed)
    assert failed["status"] == "error" and "nozzle" not in failed
    assert all(r["status"] == "error" and "Mg(L)" in r["error"]
               for r in failed["nozzle_condition_results"])


def check_saturation_gap():
    # The upper Na2 fit starts at 1000 K. In the gap no root can be
    # bracketed, even when both temperatures adjacent to the join are included.
    for bounds in ((), ("--t-min", "800", "--t-max", "1100")):
        def solve(values):
            point, = run("V=2,T=1000", "PA="+values, "", "partial", "(100%Na)", bounds)
            return point
        reference = solve(".015,.01")["nozzle"]["sections"]
        for pos in range(3):
            values = [".015", ".01"]
            values.insert(pos, ".0195079984")
            point = solve(",".join(values))
            entries = point["nozzle_condition_results"]
            assert len(entries) == 3 and entries[pos]["status"] == "error"
            error = entries[pos]["error"]
            assert all(s in error for s in ("1000 К", "давление насыщения", "0.0195079984", "разрыв"))
            assert [e["section_index"] for e in entries if e["status"] == "ok"] == [0, 1]
            assert point["nozzle"]["sections"] == reference
        mixed = solve(".0195079984,.02,.015,.01")
        assert [e["status"] for e in mixed["nozzle_condition_results"]] == ["error", "error", "ok", "ok"]
        assert mixed["nozzle"]["sections"] == reference

    # Upstream of Tfr the same gap belongs to the equilibrium section.
    # An out-of-range Tfr also keeps that part of the expansion in equilibrium.
    for freeze in ("980", "1100", "300"):
        for throat in ("", "KP,"):
            prefix = f"Tfr={freeze},PA={throat}.015,"
            reference, = run("V=2,T=1000", prefix + ".01", "<Frex", "partial", "(100%Na)")
            actual, = run("V=2,T=1000", prefix + ".0195079984,.01", "<Frex", "partial", "(100%Na)")
            assert actual["nozzle"]["sections"] == reference["nozzle"]["sections"]
            entries = actual["nozzle_condition_results"]
            assert "разрыв" in entries[1 + bool(throat)]["error"]
            assert [e["section_index"] for e in entries if e["status"] == "ok"] == list(range(2 + bool(throat)))

    # All requested exits lie upstream of Tfr. The pressure jump
    # must stay local when there are no frozen exits at all.
    for feed, gap, valid in (("Na", ".0195079984", [".0175", ".016"]),
                             ("K", ".073392051", [".07", ".08"])):
        prefix = "Tfr=980,PA="
        def pressure(values):
            point, = run("V=1,T=1010", prefix + ",".join(values), "<Frex", "partial", f"(100%{feed})")
            return point
        reference = pressure(valid)["nozzle"]["sections"]
        assert all(s["exit_state"]["temperature_K"] > 980 for s in reference)
        mixed = pressure([valid[0], gap, valid[1]])
        assert [e["status"] for e in mixed["nozzle_condition_results"]] == ["ok", "error", "ok"]
        assert mixed["nozzle"]["sections"] == reference


def check_frozen_liquid_limit():
    # The frozen flow cannot replace K(L) with solid K below its table.
    # Pressure failures must preserve both the mapping and the freeze point.
    for suffix in ("", ",DEL=K2"):
        def solve(values, status, freeze=""):
            point, = run("V=2,T=1000", freeze + "PA=" + values, "<Frex", status, "(100%K)" + suffix)
            return point
        for freeze, kp in (("", ""), ("", "KP,"), ("Tfr=980,", "KP,")):
            reference = solve(".003," + kp + ".01", "partial", freeze)
            for pos in (0, 1, 2):
                values = [".003", ".01"]
                values.insert(pos, ".000001")
                if kp:
                    values.insert(1, "KP")
                point = solve(",".join(values), "partial", freeze)
                assert point["nozzle"]["sections"] == reference["nozzle"]["sections"]
                entries = point["nozzle_condition_results"]
                assert len(entries) == len(values)
                for value, entry in zip(values, entries, strict=True):
                    if value == ".000001":
                        assert entry["status"] == "error" and "section_index" not in entry
                        assert "K(L)" in entry["error"] and "336.86" in entry["error"]
                    else:
                        assert entry["status"] == "ok"
                        assert entry["section_index"] == {"KP": 0, ".003": int(bool(kp)), ".01": 1 + bool(kp)}[value]
        edge, = run("V=2,T=1000", "PA=.000001,.003", "<Frex", "partial", "(100%K)" + suffix,
                    ("--t-min", "336.86", "--t-max", "1100"))
        assert [e["status"] for e in edge["nozzle_condition_results"]] == ["error", "ok"]
        assert "K(L)" in edge["nozzle_condition_results"][0]["error"]
        failed = solve(".000001,.000002", "failed")
        assert "nozzle" not in failed and "K(L)" in failed["error"]
        assert [e["status"] for e in failed["nozzle_condition_results"]] == ["error", "error"]


def check_fixed_coverage(mode):
    # The free gases cover the range. Fixed O3 stops at 6000 K.
    for pair in ("V=2,U=4458.077471796159", "V=2,S=9.22379779393001",
                 "P=.5034506154325522,S=9.22379779393001"):
        point, = run(pair, "PA=.32", mode, "partial", "(100%O2),FIX=O3-.1",
                     ("--t-min", "2500", "--t-max", "7000"))
        assert point["status"] == "partial"
        assert any("6000" in w and "7000" in w and "O3" in w for w in point["warnings"])
        assert not any("относятся к выходу" in w for w in point["warnings"])
        chamber = point["result"]["tp_result" if pair.startswith("P=") else "tv_result"]
        section, = point["nozzle"]["sections"]
        exit_state = section["exit_state"]
        assert abs(chamber["temperature_K"] - 3500) < .001
        assert abs(exit_state["temperature_K"] - (3160.3662 if mode else 3353.3553)) < .001
        for state in (chamber, exit_state):
            ozone, = [a for a in state["species"] if a["name"] == "O3"]
            assert ozone["amount_mol"] == .1


def saturation(control, mode="", expected=None, feed="Na", volume=2, t=1000, ion="Noion", pair=None):
    entry = pair or f"V={volume},T={t}"
    source = f"<{ion}{mode}>{entry},{control},(100%{feed});"
    path.write_text(source, encoding="utf-8")
    result = subprocess.run([exe, "--dos-file", path], capture_output=True, cwd=path.parent)
    assert result.returncode == 3, (source, result.stderr)
    doc = json.loads(result.stdout)
    point, = doc["points"]
    if expected is None:
        assert point["status"] == "error" and "nozzle" not in point, (source, point.get("error"))
        return point["error"]
    assert doc["status"] == point["status"] == "partial", (source, point.get("error"))
    assert any("насыщенный пар" in w for w in point["warnings"])
    result = point["result"]
    chamber = result.get("tv_result", result.get("tp_result", result))
    sections = point["nozzle"]["sections"]
    assert len(sections) == len(expected)
    initial = amounts(chamber)
    if feed == "K" and ion == "Noion":
        assert set(point["candidates"]) == initial.keys()
        if "DEL=K2" in control:
            assert initial.keys() == {"K", "K(L)"}
        else:
            assert initial.keys() == {"K", "K2", "K(L)"} and initial["K2"] > 0
    assert initial[feed + "(L)"] > 0 and initial[feed] > 0
    assert math.isclose(chamber["properties"]["ideal_gas_volume_m3"], volume)
    if feed == "Na":
        assert abs(chamber["pressure_Pa"] - 19507.99864) < .001
        assert abs(initial["Na(L)"] - 38.437043) < .00001
    for result, target in zip(sections, expected):
        state = result["exit_state"]
        values = amounts(state)
        assert abs(state["temperature_K"] - target) < .01, (source, state["temperature_K"])
        assert abs(result["entropy_residual_J_per_K"]) < .0001
        props = state.get("properties", state)
        assert math.isclose(props["entropy_J_per_K"], chamber["properties"]["entropy_J_per_K"], rel_tol=2e-8)
        drop = chamber["properties"]["enthalpy_J"] - props["enthalpy_J"]
        assert math.isclose(2*drop, result["velocity_m_s"]**2, rel_tol=1e-8)
        gas = sum(s["amount_mol"] for s in state["species"] if s["phase"] == "gas")
        assert math.isclose(gas * 8.314462618 * state["temperature_K"],
                            state["pressure_Pa"] * props["ideal_gas_volume_m3"], rel_tol=1e-8)
        if ion == "Noion":
            def atoms(x):
                return x[feed] + x[feed + "(L)"] + 2*x.get(feed + "2", 0)
            assert math.isclose(atoms(initial), atoms(values), rel_tol=1e-9)
    return [amounts(x["exit_state"]) for x in sections]


with tempfile.TemporaryDirectory() as directory:
    path = Path(directory) / "nozzle.inp"
    check_private_chamber_limits()
    check_near_throat_ratios()
    check_frex_gas_bounds()
    check_frex_warm_throat()
    check_frex_ion_fit_above_chamber()
    check_nosol_carbon_grid()
    check_graphite_alkali()
    check_potassium_onset()
    check_vapor_inlet()
    check_solid_alumina()
    check_phase_change_in_list()
    check_frozen_liquid_limit()
    check_saturation_gap()
    # Keep the volume warning even when only a cold search probe condenses.
    for args in ((), ("--t-min", "1000", "--t-max", "2300")):
        probe, = run("V=2,U=1471.8135282943854", "PA=.15", "<Frex", "complete",
                     "(80%Ar),(20%Na)", args)
        assert any("UV search probe" in w for w in probe["result"]["warnings"])

    # A P,T re-solve loses the liquid fraction at saturation. Compare
    # equilibrium, freezing at the throat, in the chamber and at Tfr.
    for ion in ("Ion", "Noion"):
        saturation("PA=KP", expected=[961.0627], ion=ion)
        saturation("FOTH=2", expected=[868.2183], ion=ion)
        throat, frozen = saturation("FOTH=2", "<Frex", [961.0627, 915.5900], ion=ion)
        assert frozen == throat
        tf, exit_state = saturation("Tfr=980,DOTH=1.5", "<Frex", [972.0257, 922.5842], ion=ion)
        assert exit_state == tf and exit_state != frozen
    for pair in ("V=2,U=1452.542953444", "V=2,S=4.582155956162"):
        saturation("FOTH=2", expected=[868.2183], pair=pair)
        saturation("FOTH=2", "<Frex", [961.0627, 915.5900], pair=pair)
    saturation("PA=.015,.01,.003", expected=[978.7363, 947.6728, 866.2046])
    one, two = saturation("PA=.015,.01", "<Frex", [991.5692, 978.6956])
    assert one == two
    # The NASA vapor contains K2. DEL must remove it before the chamber,
    # throat and exit are solved, including the frozen part of the path.
    for mode, temperatures, single_atom in (("", [826.7987], [824.7265]),
                                              ("<Frex", [945.6816, 630.0620], [944.7474, 656.8748])):
        vapor = saturation("FOTH=2", mode, temperatures, feed="K")
        atoms_only = saturation("FOTH=2,DEL=K2", mode, single_atom, feed="K")
        assert all(state["K2"] > 0 for state in vapor)
        assert all("K2" not in state for state in atoms_only)
        if mode:
            assert vapor[0] == vapor[1] and atoms_only[0] == atoms_only[1]
    saturation("PA=.003", "<Frex", [454.3645], feed="K")
    saturation("PA=.003,DEL=K2", "<Frex", [491.0007], feed="K")
    # For the same 999 K chamber the inverse targets depend on the
    # retained gases. The default lower bound is above the chamber.
    for suffix, u, s, throat, outlet in (
            ("", 1882.306652124, 4.201272855188, 944.8142, 633.1087),
            (",DEL=K2", 1792.370873831, 4.103610074517, 943.8851, 659.3969)):
        for pair in (f"V=2,U={u}", f"V=2,S={s}"):
            point, = run(pair, "FOTH=2", "<Frex", "partial", "(100%K)" + suffix,
                         ("--t-min", "300", "--t-max", "4000"))
            chamber = point["result"]["tv_result"]
            first, second = point["nozzle"]["sections"]
            for state, target in ((chamber, 999), (first["exit_state"], throat), (second["exit_state"], outlet)):
                assert abs(state["temperature_K"] - target) < .001
                gases = {a["name"] for a in state["species"] if a["phase"] == "gas"}
                assert gases == ({"K"} if suffix else {"K", "K2"})
            assert amounts(first["exit_state"]) == amounts(second["exit_state"])

    # The two NASA fits at 1000 K leave a narrow gap in saturation pressure.
    saturation("PA=.0195079984")
    # Both ends can contain liquid K while it vanishes in between.
    # A shorter path and a slightly smaller inlet volume remain valid.
    error = saturation("PA=8.38853", feed="K", volume=.04256, t=2200)
    assert "жидкого калия" in error
    saturation("PA=9.65", expected=[2198.7658], feed="K", volume=.04256, t=2200)
    saturation("PA=8.38853", expected=[2100.0001], feed="K", volume=.0425, t=2200)

    for pair in pairs:
        for mode, freeze in (("", ""), ("<Frex", ""), ("<Frex", "Tfr=1700,")):
            for condition in ("PA=.1", "PA=KP", "FOTH=1.2", "DOTH=1.1"):
                check_sections(pair, mode, freeze, condition)

    for mode in ("", "<Frex"):
        check_segmented_chambers(mode)
        check_terminal_chamber_fit(mode)
        check_fixed_coverage(mode)
        first, second = run("V=2,5,T=2000", "PA=.1", mode, "partial")
        assert [first["value"], second["value"]] == [2, 5]
        check_pressures(first, "ok", [100000])
        check_pressures(second, "error", [], [100000])

        grid = run("V=2,5,T=2000,3000", "PA=.1,.25", mode, "partial")
        assert [p["parameters"] for p in grid] == [{"V": v, "T": t} for v in (2, 5) for t in (2000, 3000)]
        check_pressures(grid[0], "partial", [100000], [250000])
        check_pressures(grid[1], "ok", [100000, 250000])
        check_pressures(grid[2], "error", [], [100000, 250000])
        check_pressures(grid[3], "partial", [100000], [250000])

        for pair in pairs:
            if pair.startswith("V="):
                failed, = run(pair, "PA=.5", mode, "failed")
                check_pressures(failed, "error", [], [500000])
            mixed, = run(pair, "PA=.1,.5", mode, "partial")
            check_pressures(mixed, "partial", [100000], [500000])

    # Tfr at the chamber leaves the reference throat in equilibrium.
    # At condensation onset there are two one-sided sound speeds.
    onset, = run("P=2,T=1750", "PA=KP,Tfr=1750", "<Frex", "partial", "(90%Na),(10%Ar)")
    throat, = onset["nozzle"]["sections"]
    assert throat["critical"] and "sound_speed_m_s" not in throat
    low, high = throat["sound_speed_lower_pressure_m_s"], throat["sound_speed_higher_pressure_m_s"]
    assert low < throat["velocity_m_s"] < high
    assert abs(low - 752.293) < .03 and abs(high - 799.930) < .03
