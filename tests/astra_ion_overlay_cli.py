"""Verify Ion/Incomp END against synthetic DOS runs and independent gas balances."""
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


R = 8.31446261815324
P0 = 101325
TABLE = """Ar,300,6000,50,5,0,0,0,0,0,0;
Ar2,300,6000,100,5,0,0,0,0,0,0;
He,300,6000,45,5,0,0,0,0,0,0;
+1*Ar,300,6000,35,5,0,0,0,0,0,10000;
ЭЛ.ГAЗ,300,6000,25,5,0,0,0,0,0,0;
END
"""
# Each set contains the input axis and the printed DOS (temperature, Ar+) pairs.
# The inverse targets use the rounded output of the two direct runs.
SERIES = (
    ("P=.1", "T", "1000,1800,3000", ((1000, 1.91675), (1800, 7.4639), (3000, 10.027))),
    ("V=1", "T", "1000,1800,3000", ((1000, .606659), (1800, 2.59153), (3000, 5.3767))),
    ("P=.1", "I", "2974.53,5730.97,9611.52", ((1000, 1.91676), (1800, 7.4639), (3000, 10.027))),
    ("P=.1", "S", "22.9455,24.9677,26.6258", ((999.992, 1.9167), (1800, 7.4639), (2999.99, 10.027))),
    ("V=1", "U", "1752.85,3262.9,5587.74", ((1000.01, .606674), (1800, 2.59152), (2999.99, 5.37668))),
    ("V=1", "S", "20.0799,21.1868,22.1762", ((999.978, .606618), (1800.05, 2.59165), (3000.07, 5.37684))),
)


def run(exe, text, *, base=False, candidates=None, minimum=700, errors=(), ionized=True):
    path = exe.parent / "job.inp"
    path.write_bytes(text.encode("cp866"))
    args = [exe, "--dos-file", path]
    if minimum is not None:
        args.extend(["--t-min", str(minimum), "--t-max", "3500"])
    if candidates:
        args.extend(["--candidates", candidates])
    proc = subprocess.run(args, cwd=exe.parent, capture_output=True, timeout=30)
    assert proc.returncode == (0 if base else 3), (text, proc.returncode, proc.stderr, proc.stdout[:300])
    doc = json.loads(proc.stdout)
    if errors:
        assert doc["status"] == "failed" and len(doc["points"]) == len(errors), doc["status"]
        for point, detail in zip(doc["points"], errors):
            assert point["status"] == "error" and "result" not in point and detail in point["error"], point
        return
    assert doc["status"] == ("complete" if base else "partial"), (text, doc["points"][0].get("error"))
    assert doc["input"]["ionized"] is ionized and doc["input"]["source_text"] == text
    info = doc["thermodynamic_data"]
    assert info["kind"] == ("NASA9_pinned" if base else "mixed_pinned_nasa_astra_unverified")
    assert "local_astra_catalog_source" not in info
    for point in doc["points"]:
        assert point["status"] == "ok", (text, point.get("error"))
    return doc


def near(actual, expected, tolerance=3e-8):
    assert math.isclose(actual, expected, rel_tol=tolerance), (actual, expected)


def amounts(state, names):
    n = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
    assert n.keys() == names and len(state["species"]) == len(names)
    for sp in state["species"]:
        assert sp["phase"] == "gas" and sp["amount_mol"] > 0
        assert sp["charge"] == {"Ar+": 1, "He+": 1, "e-": -1}.get(sp["name"], 0)
    near(n["Ar+"] + n.get("He+", 0), n["e-"])
    near(sum(n.values()) * R * state["temperature_K"],
         state["pressure_Pa"] * state["properties"]["ideal_gas_volume_m3"])
    return n


def check_sources(point, names, supplied, *, implicit_electron=False):
    rows = point["thermodynamic_data"]["species"]
    expected = {name: "Incomp" if name in supplied else "NASA9_pinned" for name in names}
    if implicit_electron:
        expected["e-"] = "ASTRA.4/pc"
    assert len(rows) == len(expected)
    assert {row["species"]: row["source"] for row in rows} == expected, rows


def mixture(coord, axis, targets):
    return (f"<Ion<InSI<PrSI<PrM<PrFull<Incomp>\n{coord},{axis}={targets},"
            f"(50%Ar),(50%He),FIX=Ar2-1;\n{TABLE}")


def check_mixture(exe, manual, *, series=SERIES, minimum=700):
    free = {"Ar", "He", "Ar+", "e-"}
    if not manual:
        free.add("He+")
    f1 = {"Ar": 50, "Ar2": 100, "He": 45, "Ar+": 35, "e-": 25}
    for coord, axis, targets, printed in series:
        text = mixture(coord, axis, targets)
        if manual and coord == "P=.1" and axis in ("T", "I"):
            run(exe, text, candidates="Ar,He,Ar+", errors=("e-",) * 3)
        doc = run(exe, text, candidates="Ar,He,Ar+,e-" if manual else None, minimum=minimum)
        assert "implicit_electron" not in doc["thermodynamic_data"]
        fixed, = doc["fixed_species"]
        assert fixed["resolved"] == "Ar2" and fixed["amount_mol_per_kg"] == 1
        assert len(doc["points"]) == 3
        for point, target, (dos_t, dos_ion) in zip(doc["points"], targets.split(","), printed):
            assert set(point["candidates"]) == free
            rows = {r["canonical_species"]: r for r in point["astra_overlays"]}
            assert rows.keys() == f1.keys()  # He+ comes from NASA.
            for name, row in rows.items():
                assert row["active"] and row["kind"] == ("added" if name == "Ar2" else "replace")
            state = point["result"]
            if minimum == 300 and point["index"] == 0:
                assert 999.9 < state["tv_result"]["temperature_K"] < 1000
                warnings = state["warnings"]
                assert any("He+" in w and "300" in w and "следы" in w for w in warnings), warnings
                assert not any("не проверен" in w and "underflow" in w for w in warnings), warnings
            if axis != "T":
                state = state["tp_result" if coord == "P=.1" else "tv_result"]
            n = amounts(state, free | {"Ar2"})
            check_sources(point, n, f1)
            assert n["Ar2"] == 1
            if not manual:
                assert 0 < n["He+"] < 1e-15
            near(n["Ar"] + n["Ar+"] + 2 * n["Ar2"], 500 / 39.948)
            near(n["He"] + n.get("He+", 0), 500 / 4.002602)
            t, p = state["temperature_K"], state["pressure_Pa"]
            v = state["properties"]["ideal_gas_volume_m3"]
            near(p if coord == "P=.1" else v, 100000 if coord == "P=.1" else 1)
            near(t, dos_t, 5e-5)
            near(n["Ar+"], dos_ion, 2e-4)

            # He+ is below the precision of the extensive H and S checks.
            # Use the original 1-atm reference of the supplied polynomials.
            mu = {}
            h = s = 0.0
            for name, a in f1.items():
                hf = 10000 if name == "Ar+" else 0
                phi = a + 5 * math.log(t / 10000)
                log_activity = math.log(n[name] / sum(n.values()) * p / P0)
                mu[name] = (hf / t - phi) * 4.184 / R + log_activity
                h += n[name] * (hf + 5 * t) * 4.184
                s += n[name] * ((phi + 5) * 4.184 - R * log_activity)
            assert abs(mu["Ar+"] + mu["e-"] - mu["Ar"]) < 1e-8
            near(state["properties"]["enthalpy_J"], h)
            near(state["properties"]["entropy_J_per_K"], s)
            near({"T": t, "I": h / 1000, "S": s / 1000, "U": (h - p * v) / 1000}[axis], float(target))


def check_cold_limit(exe):
    # At 300 K Ar+ and electrons bound the negligible He+ contribution.
    # Retain this endpoint and warn in both direct and inverse reports.
    cases = [case for case in SERIES if case[0] == "V=1" and case[1] in ("U", "S")]
    assert len(cases) == 2
    check_mixture(exe, manual=False, series=cases, minimum=300)
    cold, = run(exe, mixture("V=1", "T", "300"), minimum=300)["points"]
    assert any("He+" in w and "следы" in w for w in cold["warnings"])
    rows = {r["name"]: r for r in cold["result"]["species"]}
    assert rows["He+"]["trace"] is True and rows["He+"]["amount_mol"] is None
    assert rows["Ar+"]["amount_mol"] > 0
    near(rows["e-"]["amount_mol"], rows["Ar+"]["amount_mol"])
    assert abs(cold["result"]["charge_residual_mol"]) < 1e-12
    # The entropy target has its root just below the requested 1000 K limit.
    run(exe, mixture("V=1", "S", "20.0799"), minimum=1000, errors=("Incomp",))


def check_automatic_volume_search(exe):
    # Neither run supplies temperature limits. The U target falls below the
    # initial search bracket, and the expanded range lacks ions at its cold end.
    text = "<Incomp>V=1,T=750,(50%Ar),(50%He);\nAr,300,12000,50,5,0,0,0,0,0,0;\nEND"
    direct, = run(exe, text, minimum=None)["points"]
    initial = direct["result"]
    u = initial["properties"]["enthalpy_J"] - initial["pressure_Pa"] * initial["properties"]["ideal_gas_volume_m3"]
    inverse, = run(exe, text.replace("T=750", f"U={u/1000:.17g}"), minimum=None)["points"]
    warnings = inverse["warnings"]
    assert any("Incomp" in w and "пропущены температуры" in w for w in warnings), warnings
    assert any("V,U" in w and "расширен" in w for w in warnings), warnings
    names = {"Ar", "He", "Ar+", "He+", "e-"}
    for point in (direct, inverse):
        assert set(point["candidates"]) == names
        check_sources(point, names, {"Ar"})
    recovered = inverse["result"]["tv_result"]
    expected = amounts(initial, names)
    actual = amounts(recovered, names)
    near(recovered["temperature_K"], 750)
    near(recovered["properties"]["ideal_gas_volume_m3"], 1)
    near(recovered["properties"]["enthalpy_J"] - recovered["pressure_Pa"], u)
    for name in names:
        near(actual[name], expected[name], 1e-5)


def check_ion_interval(exe):
    # Ar+ switches back to NASA outside its interval, but the electron must
    # retain its ASTRA fit at every temperature in the job.
    temps = (1499, 1500, 1700, 1800, 1801)
    job = "P=.1,T=" + ",".join(map(str, temps)) + ",[Ar]=1;\n"
    electron = "ЭЛ.ГAЗ,100,30000,17.471,4.9682,0,.1456,0,0,0,0;\n"
    names = {"Ar", "Ar+", "e-"}
    ratios = []
    for f1 in (35, 39):
        text = f"<Ion<Incomp>{job}+1*Ar,1500,1800,{f1},5,0,0,0,0,0,10000;\n"
        overlay = run(exe, text + "END\n")
        explicit = run(exe, text + electron + "END\n")
        assert overlay["thermodynamic_data"]["implicit_electron"] == {
            "source": "ASTRA.4/pc", "minimum_K": 1, "maximum_K": 100000, "source_standard_pressure_Pa": P0}
        assert "implicit_electron" not in explicit["thermodynamic_data"]
        assert len(explicit["points"]) == len(overlay["points"]) == len(temps)
        values = []
        for t, reference, point in zip(temps, explicit["points"], overlay["points"]):
            row, = point["astra_overlays"]
            assert row["canonical_species"] == "Ar+" and row["kind"] == "replace"
            assert row["active"] == (1500 <= t <= 1800)
            fallback = any("Ar+" in w and "NASA9" in w and "DOSBox" in w for w in point.get("warnings", []))
            assert fallback == (not row["active"])
            assert set(point["candidates"]) == names
            state = point["result"]
            assert state["temperature_K"] == t
            n = amounts(state, names)
            supplied = {"Ar+"} if row["active"] else set()
            check_sources(point, names, supplied, implicit_electron=True)
            check_sources(reference, names, supplied | {"e-"})
            near(n["Ar"] + n["Ar+"], 1000 / 39.948)
            expected = amounts(reference["result"], names)
            for name in names:
                near(n[name], expected[name])
            for prop in ("enthalpy_J", "entropy_J_per_K", "frozen_heat_capacity_J_per_K"):
                near(state["properties"][prop], reference["result"]["properties"][prop])
            values.append(n["Ar+"] * n["e-"] / (n["Ar"] * sum(n.values())) * state["pressure_Pa"] / P0)
        ratios.append(values)
    # Changing just the cation's f1 shifts ln(K) by delta(f1)/R inside its interval.
    for t, first, second in zip(temps, *ratios):
        near(second / first, math.exp(4 * 4.184 / R) if 1500 <= t <= 1800 else 1)

    neutral = "Ar,1500,1800,50,5,0,.2,0,0,0,0;\n"
    base = run(exe, "<Ion>" + job, base=True)
    atom_only = run(exe, "<Ion<Incomp>" + job + neutral + "END\n")
    assert "implicit_electron" not in atom_only["thermodynamic_data"]
    assert len(base["points"]) == len(atom_only["points"]) == len(temps)
    for t, original, point in zip(temps, base["points"], atom_only["points"]):
        active = 1500 <= t <= 1800
        check_sources(point, names, {"Ar"} if active else set())
        if not active:
            expected = amounts(original["result"], names)
            actual = amounts(point["result"], names)
            for name in names:
                near(actual[name], expected[name])
    noion = run(exe, "<Noion<Incomp>" + job + neutral +
                "+1*Ar,1500,1800,35,5,0,0,0,0,0,10000;\nEND\n", ionized=False)
    assert "implicit_electron" not in noion["thermodynamic_data"]
    for point in noion["points"]:
        assert point["candidates"] == ["Ar"]
        assert [sp["name"] for sp in point["result"]["species"]] == ["Ar"]


with tempfile.TemporaryDirectory(prefix="ethermo-ion-overlay-") as directory:
    executable = Path(shutil.copy2(Path(sys.argv[1]).resolve(), directory))
    check_ion_interval(executable)
    check_mixture(executable, manual=True)
    check_mixture(executable, manual=False)
    check_cold_limit(executable)
    check_automatic_volume_search(executable)

print("ASTRA ion overlay checks passed")
