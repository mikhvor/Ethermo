"""Verify DOS FIX and DEL against explicit synthetic Ar/He and C/Ar tables."""
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path


EXE = Path(sys.argv[1]).resolve()
R = 8.31446261815324
AR, HE, C = 500 / 39.948, 500 / 4.002602, 500 / 12.0107
# Expected moles per kg, f1, H0 in cal/mol. Each row has f2=5 and f3..f7=0.
DIMER = {"Ar": (AR - 2, 50, 0), "Ar2": (1, 100, 0), "He": (HE, 45, 0)}
SOLID = {"C": (C - 1, 40, 1000), "C(c)": (1, 52, 1000), "Ar": (AR, 50, 0)}


def source(directive, end, conditions, mixture, rows):
    table = "".join(f"{'K*' + name[:-3] if name.endswith('(c)') else name},300,6000,{f1},5,0,0,0,0,0,{hf};\n"
                    for name, (_, f1, hf) in rows.items())
    return f"<Noion<InSI<PrSI<PrM<PrFull<{directive}>\n{conditions},{mixture};\n{table}{end}\n"


def run(path, text, *, candidates=None, error=None, limits=("700", "1900")):
    path.write_bytes(text.encode("cp866"))
    args = [EXE, "--dos-file", path, "--t-min", limits[0], "--t-max", limits[1]]
    if candidates:
        args.extend(["--candidates", candidates])
    proc = subprocess.run(args, capture_output=True, timeout=30)
    if error and proc.returncode == 2:
        assert not proc.stdout and all(token.encode() in proc.stderr for token in error), proc.stderr
        return
    assert proc.returncode == 3, (text, proc.returncode, proc.stderr, proc.stdout[:300])
    doc = json.loads(proc.stdout)
    if error:
        point, = doc["points"]
        assert doc["status"] == "failed" and point["status"] == "error" and "result" not in point
        assert all(token in point["error"] for token in error), point
        return
    assert doc["status"] == "partial" and doc["input"]["source_text"] == text
    data = doc["thermodynamic_data"]
    expected = "user_supplied_astra_unverified" if text.endswith("ENDEND\n") else "mixed_pinned_nasa_astra_unverified"
    assert data["kind"] == expected and "local_astra_catalog_source" not in data
    return doc


def near(actual, expected, tolerance=3e-7):
    assert math.isclose(actual, expected, rel_tol=tolerance, abs_tol=1e-10), (actual, expected)


def reference(rows, t, volume):
    # Fixed gases contribute to total pressure and mixing entropy. A fixed
    # pure condensate contributes to H and S, but not to the gas volume.
    gas = sum(n for name, (n, _, _) in rows.items() if not name.endswith("(c)"))
    p = gas * R * t / volume if volume else 100000
    h = s = 0.0
    for name, (n, f1, hf) in rows.items():
        log_activity = 0 if name.endswith("(c)") else math.log(n / gas * p / 101325)
        h += n * (hf + 5 * t) * 4.184
        s += n * ((f1 + 5 * (1 + math.log(t / 10000))) * 4.184 - R * log_activity)
    return {"T": t, "P": p, "V": gas * R * t / p, "I": h, "U": h - gas * R * t, "S": s}


def check(doc, rows, fixed, targets, key=None, *, dos=None):
    entry, = doc["fixed_species"]
    amount = rows[fixed][0]
    assert entry["resolved"] == fixed and entry["amount_mol_per_kg"] == amount
    assert len(doc["points"]) == len(targets)
    for point, expected in zip(doc["points"], targets):
        assert point["status"] == "ok", (doc["input"]["source_text"], point.get("error"))
        assert set(point["candidates"]) == rows.keys() - {fixed}, point["candidates"]
        state = point["result"][key] if key else point["result"]
        n = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
        assert n.keys() == rows.keys() and len(state["species"]) == len(rows) and n[fixed] == amount
        for sp in state["species"]:
            assert sp["phase"] == ("condensed" if sp["name"].endswith("(c)") else "gas")
            near(sp["amount_mol"], rows[sp["name"]][0], 1e-9)
        inventory = doc["input"]["element_moles"]
        near(n.get("Ar", 0) + n.get("Ar(c)", 0) + 2 * n.get("Ar2", 0), inventory["Ar"], 1e-9)
        if fixed == "C(c)":
            near(n["C"] + n["C(c)"], inventory["C"], 1e-9)
        else:
            near(n["He"], inventory["He"], 1e-9)
        props = state["properties"]
        near(state["temperature_K"], expected["T"])
        near(state["pressure_Pa"], expected["P"])
        near(props["ideal_gas_volume_m3"], expected["V"])
        near(props["enthalpy_J"], expected["I"])
        near(props["entropy_J_per_K"], expected["S"])
        u = props["enthalpy_J"] - state["pressure_Pa"] * props["ideal_gas_volume_m3"]
        near(u, expected["U"])
        if dos:
            # Rounded output for P=.1, T=1000 from the DOS run of this table.
            # DOS uses slightly different gas constants and atomic masses.
            values = (props["ideal_gas_volume_m3"], props["entropy_J_per_K"] / 1000,
                      props["enthalpy_J"] / 1000, u / 1000)
            for value, printed in zip(values, dos):
                near(value, printed, 4e-5)


def check_dimer(path, directive, end):
    def job(conditions):
        return source(directive, end, conditions, "(50%Ar),(50%He),FIX=Ar2-1", DIMER)

    single = job("P=.1,T=1000")
    check(run(path, single), DIMER, "Ar2", [reference(DIMER, 1000, None)],
          dos=(11.3435, 22.7918, 2854.23, 1719.82))
    for coord, volume, axes, key in (("P=.1", None, "TIS", "tp_result"), ("V=11", 11, "TUS", "tv_result")):
        targets = [reference(DIMER, t, volume) for t in (1000, 1500)]
        for axis in axes:
            scale = 1 if axis == "T" else 1000
            values = ",".join(f"{target[axis]/scale:.17g}" for target in targets)
            for candidates in ((None, "Ar,He") if directive == "Inbibl" else (None,)):
                doc = run(path, job(f"{coord},{axis}={values}"), candidates=candidates)
                check(doc, DIMER, "Ar2", targets, None if axis == "T" else key)

    run(path, single.replace("Ar2-1", "Ar2-7"), error=("FIX", "element"))
    run(path, single.replace("Ar2-1", "Ar3-1"), error=("FIX", "Ar3"))
    run(path, single, candidates="Ar,He,Ar2,Ar2", error=("Duplicate", "Ar2"))
    run(path, job("P=.1,I=2854.23"), candidates="Ar,He,Ar2,Ar2", error=("Duplicate", "Ar2"))


def check_unmatched_boundaries(path):
    for coord,axis,lower,upper in (("P=.1","I","628.41694","837.88925"),
                                   ("V=1","U","378.65837","504.87783"),
                                   ("P=.1","S","3.08184","3.23249"),
                                   ("V=1","S","2.89133","2.98211")):
        text = source("Inbibl","ENDEND",f"{coord},{axis}=99800","[Ar]=1",{"Ar":(1,35,0)})
        run(path,text,limits=("1200","1600"),
            error=(f"Задано {axis} = 99800",f"При 1200 К получено {axis} = {lower}",
                   f"При 1600 К получено {axis} = {upper}", "кДж/(кг·К)" if axis=="S" else "кДж/кг"))
    # Automatic V,U extends the interval. Report the last verified limits
    # only, without using the DOS extrapolation above the top of the table.
    text = source("Incomp","ENDEND","V=1,U=0",
                  "FUEL=(H2[5000]),OX=(O2[5000]),ALPHA=.5,1,2",{"H2":(1,35,0),"O2":(1,35,0)})
    path.write_bytes(text.encode("cp866"))
    proc = subprocess.run([EXE, "--dos-file", path], capture_output=True, timeout=30)
    assert proc.returncode==3
    a,b,c = json.loads(proc.stdout)["points"]
    assert a["status"]==b["status"]=="ok" and c["status"]=="error" and "result" not in c
    assert "Задано U = 5000" in c["error"] and "При 6000 К получено U = 4447.09" in c["error"]
    assert "При 4000 К" not in c["error"] and "При 300 К" in c["error"]


def check_absent_gas(path, directive, end):
    # NASA knows He, but a private catalog without He must not resolve
    # the name against NASA. The remaining exclusions still take effect.
    plain = source(directive, end, "P=.1,T=1000", "(50%C),(50%Ar)", SOLID)
    for extra in ("", ",DEL=C", ",DEL=K*C", ",FIX=C-1"):
        prefix = ",DEL=Ar9,Tc" if end=="END" else ",DEL=He,Ar9,Tc"
        control = plain.replace("(50%Ar);","(50%Ar)"+extra+";")
        filtered = plain.replace("(50%Ar);","(50%Ar)"+prefix+extra.replace(",DEL=",",")+";")
        doc = run(path, filtered)
        assert doc["points"]==run(path, control)["points"]
        assert [w.split()[0] for w in doc["warnings"] if w.startswith("DEL=")] == [
            "DEL="+name for name in prefix.split("=")[1].split(",")]
    run(path, plain.replace("(50%Ar);","(50%Ar),FIX=Ar9-1;"), error=("FIX","Ar9"))
    run(path, plain.replace("(50%Ar);","(50%Ar),DEL=K*Ar9;"), error=("DEL","Ar9"))
    if end=="END":
        he = run(path, plain.replace("(50%Ar);","(50%Ar),DEL=He;"))
        assert he["excluded_species"]==[{"input":"He","resolved":"He"}]


def check_dimer_exclusion(path, directive, end):
    mixture = "(50%Ar),(50%He)"
    monomers = {"Ar": (AR, 50, 0), "He": DIMER["He"]}
    for coord, volume, axes, key in (("P=.1", None, "TIS", "tp_result"), ("V=11", 11, "TUS", "tv_result")):
        target = reference(monomers, 1000, volume)
        for axis in axes:
            value = target[axis] if axis == "T" else target[axis] / 1000
            conditions = f"{coord},{axis}={value:.17g}"
            baseline = source(directive, end, conditions, mixture, monomers)
            control, = run(path, baseline)["points"]
            assert control["status"] == "ok", control
            expected = control["result"] if axis == "T" else control["result"][key]
            text = source(directive, end, conditions, mixture + ",DEL=Ar2", DIMER)
            # A removed gas needs no active interval, even during an inverse search.
            clipped = text.replace("Ar2,300,6000", "Ar2,300,500")
            for job, candidates in ((text, None), (text, "Ar,Ar2,He"), (clipped, None)):
                doc = run(path, job, candidates=candidates)
                assert doc["excluded_species"] == [{"input": "Ar2", "resolved": "Ar2"}]
                point, = doc["points"]
                assert point["status"] == "ok", (job, point.get("error"))
                assert set(point["candidates"]) == {"Ar", "He"}
                state = point["result"] if axis == "T" else point["result"][key]
                amounts = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
                assert amounts.keys() == monomers.keys()
                near(amounts["Ar"], AR)
                near(amounts["He"], HE)
                near(state["temperature_K"], 1000)
                near(state["pressure_Pa"], expected["pressure_Pa"])
                for prop in ("ideal_gas_volume_m3", "enthalpy_J", "entropy_J_per_K"):
                    near(state["properties"][prop], expected["properties"][prop])

    text = source(directive, end, "P=.1,T=1000", mixture + ",DEL=Ar2,FIX=Ar2-1", DIMER)
    run(path, text, error=("FIX", "DEL", "Ar2"))
    # The spelling on the active interval must not let one species be
    # excluded and fixed at the same time.
    for excluded, fixed in (("He", "HE1"), ("HE1", "He")):
        for t in (1000, 1500, 2000):
            conflict = (f"<Noion<{directive}>P=.1,T={t},[He]=1,DEL={excluded},FIX={fixed}-1;\n"
                        "HE1,300,1500,40,5,0,0,0,0,0,0;\nHe,1500,6000,40,6,0,0,0,0,0,0;\n"
                        f"{end}\n")
            run(path, conflict, error=("FIX species also excluded by DEL", fixed))
    # Ar2 alone represents pure argon. Removing it must not reactivate automatic selection.
    manual = source(directive, end, "P=.1,T=1000", "(100%Ar)", DIMER)
    control, = run(path, manual, candidates="Ar2")["points"]
    assert control["status"] == "ok" and control["candidates"] == ["Ar2"]
    run(path, manual.replace("(100%Ar);", "(100%Ar),DEL=Ar2;"), candidates="Ar2", error=("DEL", "candidate"))
    fixed = run(path, text.replace("FIX=Ar2-1", f"FIX=He-{HE:.17g}"))
    assert fixed["excluded_species"] == [{"input": "Ar2", "resolved": "Ar2"}]
    check(fixed, monomers, "He", [reference(monomers, 1000, None)])

    # Cross a gap in the deleted row for each of two compositions.
    grid = source(directive, end, "P=.1,T=800,1000,1200", "(N0%Ar),(N1%He),N0=50,10,N1=50,90,DEL=Ar2", DIMER)
    grid = grid.replace("Ar2,300,6000,100,5,0,0,0,0,0,0;",
                        "Ar2,300,900,100,5,0,0,0,0,0,0;\nAr2,1100,6000,100,5,0,0,0,0,0,0;")
    points = run(path, grid)["points"]
    assert len(points) == 6
    for i, point in enumerate(points):
        assert point["status"] == "ok" and set(point["candidates"]) == {"Ar", "He"}, point
        n = {sp["name"]: sp["amount_mol"] for sp in point["result"]["species"]}
        assert n.keys() == monomers.keys()
        grams = 500 if i < 3 else 100
        near(n["Ar"], grams / 39.948)
        near(n["He"], (1000 - grams) / 4.002602)


def check_ion_exclusion(path):
    rows = {"Ar": DIMER["Ar"], "He": DIMER["He"], "+1*Ar": (0, 35, 10000)}
    text = source("Incomp", "END", "P=.1,T=2000,3000", "(50%Ar),(50%He)", rows)
    text = text.replace("Noion", "Ion").replace("+1*Ar,300,6000", "+1*Ar,300,2500")
    # Before DEL the overlay supplies Ar+ at 2000 K and NASA supplies it at 3000 K.
    control = run(path, text)["points"]
    assert [next(r["source"] for r in p["thermodynamic_data"]["species"] if r["species"] == "Ar+")
            for p in control] == ["Incomp", "NASA9_pinned"]
    for candidates in (None, "Ar,He,He+,Ar+,e-"):
        doc = run(path, text.replace("(50%He);", "(50%He),DEL=+1*Ar;"), candidates=candidates)
        assert doc["excluded_species"] == [{"input": "+1*Ar", "resolved": "Ar+"}]
        assert len(doc["points"]) == 2
        for point in doc["points"]:
            assert point["status"] == "ok", point
            n = {sp["name"]: sp["amount_mol"] for sp in point["result"]["species"]}
            assert n.keys() == set(point["candidates"]) == {"Ar", "He", "He+", "e-"}
            assert {r["species"]: r["source"] for r in point["thermodynamic_data"]["species"]} == {
                "Ar": "Incomp", "He": "Incomp", "He+": "NASA9_pinned", "e-": "ASTRA.4/pc"}
            assert n["He+"] > 0 and math.isclose(n["e-"], n["He+"], rel_tol=1e-8)
            near(n["Ar"], AR)
            near(n["He"] + n["He+"], HE)


def check_phase_exclusion(path, directive, end):
    for token, removed, kept in (("K*C", "C(c)", "C"), ("C", "C", "C(c)")):
        text = source(directive, end, "P=.1,T=1000", f"(50%C),(50%Ar),DEL={token}", SOLID)
        doc = run(path, text)
        assert doc["excluded_species"] == [{"input": token, "resolved": removed}]
        point, = doc["points"]
        assert point["status"] == "ok", (text, point.get("error"))
        assert kept in point["candidates"] and removed not in point["candidates"]
        n = {sp["name"]: sp["amount_mol"] for sp in point["result"]["species"]}
        assert removed not in n and n[kept] > 0
        near(n["Ar"], AR)
        # An END supplement may also draw gaseous C2..C5 from NASA.
        near(n[kept] + sum(i * n.get(f"C{i}", 0) for i in range(2, 6)), C)


def check_fixed_coverage(path):
    # The free gases cover the entire search range. Only the fixed dimer
    # has a gap. Its upper interval also has a different enthalpy constant.
    upper = dict(DIMER, Ar2=(1, 100, 5000))
    target = reference(upper, 1500, None)

    def gap_job(condition):
        text = source("Inbibl", "ENDEND", f"P=.1,{condition}", "(50%Ar),(50%He),FIX=Ar2-1", DIMER)
        return text.replace("Ar2,300,6000,100,5,0,0,0,0,0,0;",
                            "Ar2,300,1100,100,5,0,0,0,0,0,0;\nAr2,1400,6000,100,5,0,0,0,0,0,5000;")

    text = gap_job(f"I={target['I']/1000:.17g}")
    gap_energy = reference(DIMER, 1200, None)["I"]
    for candidates in (None, "Ar,He"):
        check(run(path, text, candidates=candidates), upper, "Ar2", [target], "tp_result")
        run(path, gap_job("T=1200"), candidates=candidates, error=("Inbibl", "Ar2"))
        run(path, gap_job(f"I={gap_energy/1000:.17g}"), candidates=candidates, error=("Inbibl",))

    # 399.48 g of Ar is exactly 10 mol. After FIX, only He is free.
    exhausted = {"Ar2": (5, 100, 0), "He": (600.52 / 4.002602, 45, 0)}
    target = reference(exhausted, 1000, None)
    for condition, key in (("T=1000", None), (f"I={target['I']/1000:.17g}", "tp_result")):
        text = source("Inbibl", "ENDEND", f"P=.1,{condition}", "(39.948%Ar),(60.052%He),FIX=Ar2-5", DIMER)
        check(run(path, text), exhausted, "Ar2", [target], key)


def check_exhausted_argon(path, directive):
    # At 3.9948% all the argon is bound. The private Ar2 data only
    # cover 1300--1800 K and must matter solely in rows with free Ar.
    monomers = {"He": (960.052 / 4.002602, 40, 0), "Ar": (1, 40, 0)}
    rows = {**monomers, "Ar2": (0, 40, 0)}
    for coord, volume in (("P=.1", None), ("V=1", 1)):
        text = source(directive, "ENDEND", coord + ",T=1000,1500",
                      "(3.9948%Ar),(96.0052%He),FIX=Ar-1", rows)
        text = text.replace("Ar2,300,6000,40,5", "Ar2,1300,1800,40,6")
        targets = [reference(monomers, t, volume) for t in (1000, 1500)]
        single = text.replace("1000,1500", "1000")
        for names in (None, "He,Ar,Ar2"):
            check(run(path, text, candidates=names), monomers, "Ar", targets)
            check(run(path, single, candidates=names), monomers, "Ar", targets[:1])
        for axis in (("U" if volume else "I"), "S"):
            values = ",".join(f"{row[axis]/1000:.17g}" for row in targets)
            inverse = text.replace("T=1000,1500", f"{axis}={values}")
            for names in (None, "He,Ar,Ar2"):
                doc = run(path, inverse, candidates=names)
                check(doc, monomers, "Ar", targets, "tv_result" if volume else "tp_result")
        run(path, single.replace("FIX=Ar-1", "FIX=Ar-.999"), error=("Ar2", "interval"))
        run(path, single.replace("Ar,300,6000", "Ar,1300,1800"), error=("Ar", "interval"))
        run(path, single.replace("FIX=Ar-1", "FIX=Ar-1.0001"), error=("FIX exceeds",))
        grid = text.replace("(3.9948%Ar),(96.0052%He)",
                            "(N0%Ar),(N1%He),N0=3.9948,50,3.9948,N1=96.0052,50,96.0052")
        points = run(path, grid)["points"]
        assert [p["status"] for p in points] == ["ok", "ok", "error", "ok", "ok", "ok"]
        assert "Ar2" in points[2]["error"] and "Ar2" in points[3]["candidates"]
        for i in (0, 1, 4, 5):
            assert points[i]["candidates"] == ["He"]
        charged = text.replace("Noion", "Ion").replace("ENDEND",
            "+1*Ar,1300,1800,40,6,0,0,0,0,0,0;\n+1*He,300,6000,30,6,0,0,0,0,0,0;\nENDEND")
        for point in run(path, charged)["points"]:
            assert point["status"] == "ok" and set(point["candidates"]) == {"He", "He+", "e-"}
            amounts = {sp["name"]: sp["amount_mol"] for sp in point["result"]["species"]}
            assert amounts["Ar"] == 1 and "Ar2" not in amounts and "Ar+" not in amounts
            near(amounts["He+"], amounts["e-"])


def check_composition_grid(path):
    mixture = "(N0%Ar),(N1%He),N0=4,50,45,N1=96,50,55,FIX=Ar2-1"
    for thermal, key in (("T=1000,1200", None), ("I=2854.23,3000", "tp_result")):
        text = source("Inbibl", "ENDEND", "P=.1,.2," + thermal, mixture, DIMER)
        points = run(path, text)["points"]
        assert len(points) == 12
        for i, point in enumerate(points):
            if i < 4:
                assert point["status"] == "error" and "FIX exceeds" in point["error"]
                continue
            assert point["status"] == "ok" and set(point["candidates"]) == {"Ar", "He"}
            state = point["result"][key] if key else point["result"]
            n = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
            assert n["Ar2"] == 1
            grams = 500 if i < 8 else 450
            near(n["Ar"] + 2, grams / 39.948)
            near(n["He"], (1000 - grams) / 4.002602)


def check_condensed(path):
    # Incomp adds C2..C5 from NASA. Their concentrations are small, but all
    # candidates must survive even when the initial Jacobian is singular.
    for mode, marker in (("Incomp", "END"), ("Inbibl", "ENDEND")):
        for fixed, n in (("K*C", 1), ("C", C - 1)):
            rows = {**SOLID, "C": (C - n, 40, 1000), "C(c)": (n, 52, 1000)}
            expected = reference(rows, 1000, None)
            for axis, key in (("T", None), ("I", "tp_result"), ("S", "tp_result")):
                val = expected[axis] if axis == "T" else expected[axis] / 1000
                text = source(mode, marker, f"P=.1,{axis}={val:.17g}", f"(50%C),(50%Ar),FIX={fixed}-1", SOLID)
                point, = run(path, text, limits=("300", "3500"))["points"]
                assert point["status"] == "ok", (text, point.get("error"))
                state = point["result"][key] if key else point["result"]
                amounts = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
                near(state["temperature_K"], 1000)
                near(amounts["C"], C - n)
                near(amounts["C(c)"], n)
                near(amounts["Ar"], AR)
                near(state["properties"]["entropy_J_per_K"], expected["S"])
                if mode == "Incomp":
                    for species in ("C2", "C3", "C4", "C5"):
                        assert 0 < amounts[species] < 1e-20, amounts


def check_volume_condensate(path, directive):
    rows = {"Ar": (AR - 1, 50, 0), "Ar(c)": (1, 52, 0), "He": (HE, 45, 0)}
    target = reference(rows, 1000, 1)

    def verify(text, key=None):
        doc = run(path, text)
        check(doc, rows, "Ar(c)", [target], key)
        point, = doc["points"]
        warnings = doc.get("warnings", []) + point.get("warnings", []) + point["result"].get("warnings", [])
        assert any("конденсат" in w.lower() and "объём" in w.lower() for w in warnings), warnings
        return point["result"]

    for token in ("K*Ar", "1*Ar"):
        mixture = f"(50%Ar),(50%He),FIX={token}-1"
        text = source(directive, "ENDEND", "V=1,T=1000", mixture, rows)
        state = verify(text)
        props = state["properties"]
        u = props["enthalpy_J"] - state["pressure_Pa"] * props["ideal_gas_volume_m3"]
        for axis, value in (("U", u), ("S", props["entropy_J_per_K"])):
            verify(text.replace("T=1000", f"{axis}={value/1000:.17g}"), "tv_result")

    # All available Ar is fixed as condensate, so there is no gas to occupy V.
    solid_only = f"(100%Ar),FIX=K*Ar-{1000/39.948:.17g}"
    for conditions in ("V=1,T=1000", "V=1,U=500", "V=1,S=5"):
        run(path, source(directive, "ENDEND", conditions, solid_only, rows), error=("gas",))


def check_fixed_argon(doc, amount, key=None, *, electron=None):
    fixed = doc["fixed_species"]
    expected = {"Ar+": amount}
    if electron:
        expected["e-"] = amount
        assert any(sp["input"] == electron and sp["resolved"] == "e-" for sp in fixed)
    assert len(fixed) == len(expected)
    assert {sp["resolved"]: sp["amount_mol_per_kg"] for sp in fixed} == expected
    point, = doc["points"]
    assert point["status"] == "ok", (doc["input"]["source_text"], point.get("error"))
    assert ("e-" in point["candidates"]) == (electron is None)
    assert "Ar+" not in point["candidates"]
    state = point["result"][key] if key else point["result"]
    n = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
    inventory = doc["input"]["element_moles"]
    assert n["Ar+"] == amount
    near(n.get("Ar", 0) + 2 * n.get("Ar2", 0) + amount, inventory["Ar"], 1e-9)
    near(n.get("He", 0) + n.get("He+", 0), inventory.get("He", 0), 1e-9)
    near(n["e-"], amount + n.get("He+", 0), 1e-9)
    assert abs(state["charge_residual_mol"]) < 1e-10
    near(sum(n.values()) * R * state["temperature_K"],
         state["pressure_Pa"] * state["properties"]["ideal_gas_volume_m3"])
    return state


def check_ion_balance(path):
    text = source("Inbibl", "ENDEND", "P=.1,T=1000", "(50%Ar),(50%He),FIX=Ar2-1", DIMER)
    text = text.replace("Noion", "Ion").replace("ENDEND", (
        "+1*Ar,300,6000,35,5,0,0,0,0,0,10000;\n"
        "ЭЛ.ГAЗ,300,6000,25,5,0,0,0,0,0,0;\nENDEND"))
    for conditions, key in (("T=1000", None), ("I=2974.53", "tp_result")):
        for candidates in (None, "Ar,He,Ar+,e-"):
            point, = run(path, text.replace("T=1000", conditions), candidates=candidates)["points"]
            assert set(point["candidates"]) == {"Ar", "He", "Ar+", "e-"}
            state = point["result"][key] if key else point["result"]
            n = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
            assert n["Ar2"] == 1
            near(n["Ar+"] + n["Ar"] + 2 * n["Ar2"], AR)
            near(n["Ar+"], n["e-"])
            near(n["Ar+"], 1.91675, 2e-4)
            near(state["temperature_K"], 1000, 5e-5)
    check_fixed_argon(run(path, text.replace("Ar2-1", "+1*Ar-.1")), .1)


def check_cold_ions(path):
    table = ("Ar,1,100000,42,5,0,0,0,0,0,0;\n"
             "+1*Ar,1,100000,35,5,0,0,0,0,0,10000;\nENDEND\n")

    def check_traces(point, result, temperature):
        near(result["temperature_K"], temperature)
        assert result["max_kkt_residual"] <= 1e-8
        assert any("следы" in warning for warning in point["warnings"])
        rows = {r["name"]: r for r in result["species"]}
        near(rows["Ar"]["amount_mol"], 1000 / 39.948)
        for name in ("Ar+", "e-"):
            assert rows[name]["trace"] and rows[name]["amount_mol"] is None

    for coord, energy, key in (("P=.1", "I", "tp_result"), ("V=1", "U", "tv_result")):
        def job(axis):
            return f"<Ion<InSI<Inbibl>\n{coord},{axis},(100%Ar);\n{table}"

        one, two, five, nine, upper = run(path, job("T=1,2,5,9,100000"))["points"]
        for point, temperature in ((one, 1), (two, 2)):
            state = point["result"]
            check_traces(point, state, temperature)
            props = state["properties"]
            h = props["enthalpy_J"]
            if energy == "U":
                h -= state["pressure_Pa"] * props["ideal_gas_volume_m3"]
            for axis, target in ((energy, h), ("S", props["entropy_J_per_K"])):
                inv, = run(path, job(f"{axis}={target/1000:.17g}"), limits=("1", "4"))["points"]
                check_traces(inv, inv["result"][key], temperature)
        for point in (five, nine, upper):
            moles = {r["name"]: r["amount_mol"] for r in point["result"]["species"]}
            assert moles["e-"] > 0 and math.isclose(moles["Ar+"], moles["e-"], rel_tol=1e-9)


def check_fixed_pair(path):
    # Once H2 is bound, the only free H carrier is H2O. The first
    # composition has too little oxygen. Swap H2/O2 to test both bounds.
    for coord in ("P=.1", "V=1"):
        for gas, missing, alphas in (("H2", "O", ".5,1,2"), ("O2", "H", "2,1,.5")):
            feed = f"FUEL=(H2),OX=(O2),ALPHA={alphas},FIX={gas}-.1"
            rows = {name: (0, 35, 0) for name in ("H2", "O2", "H2O")}
            def request(table):
                return source("Inbibl", "ENDEND", f"{coord},T=1000", feed, table)
            pts = run(path, request(rows))["points"]
            assert len(pts)==3 and pts[0]["status"]=="error"
            assert f"FIX: не хватает {missing}" in pts[0]["error"]
            assert all(p["status"]=="ok" for p in pts[1:])
            # A gas, a condensate or a charged particle can each make
            # this same inventory possible. DEL removes the added gas.
            for carrier in (gas[0], gas+"(c)", "+1*"+gas[0]):
                text = request({**rows, carrier: (0, 35, 0)})
                if carrier.startswith("+"):
                    text = text.replace("Noion", "Ion")
                pts = run(path, text)["points"]
                assert len(pts)==3 and all(p["status"]=="ok" for p in pts)
                for point in pts:
                    moles = {s["name"]: s["amount_mol"] for s in point["result"]["species"]}
                    near(moles[gas], .1)
                if carrier == gas[0]:
                    excluded = text.replace(feed, feed+",DEL="+carrier)
                    first, *rest = run(path, excluded)["points"]
                    assert f"FIX: не хватает {missing}" in first["error"]
                    assert all(p["status"]=="ok" for p in rest)


def check_full_manual(path, directive, end):
    # All atoms are in the fixed gas. Repeating that gas in a manual
    # product list must not require a second, free inventory of atoms.
    amount = 1000 / (2*1.00794 + 15.9994)
    rows = {"H2O": (amount, 35, 0)}
    for coord, volume, key in (("P=.1", None, "tp_result"), ("V=1", 1, "tv_result")):
        entropy = reference(rows, 1000, volume)["S"]/1000
        for feed in ("[H]=2,[O]=1", "FUEL=(H2),OX=(O2),ALPHA=1"):
            mixture = f"{feed},FIX=H2O-{amount:.17g}"
            for axis in ("T=1000", f"S={entropy:.17g}"):
                text = source(directive, end, f"{coord},{axis}", mixture, rows)
                auto, = run(path, text)["points"]
                manual, = run(path, text, candidates="H2O")["points"]
                assert manual["status"]=="ok" and not manual["candidates"]
                assert manual["result"] == auto["result"]
                state = manual["result"].get(key, manual["result"])
                near(state["temperature_K"], 1000)
                water, = state["species"]
                assert water["name"] == "H2O"
                near(water["amount_mol"], amount)
    run(path, text, candidates="H2O,H2O", error=("Duplicate",))
    run(path, text, candidates="Unknown", error=("Unknown",))


def check_full_intervals(path, directive):
    # All H and O are bound in gaseous water. Neither free H2 nor an
    # alternate condensed phase can participate, even if a fit is present.
    n = 1000 / (2 * 1.00794 + 15.9994)
    rows = {"H2O": (n, 35, 0), "H2": (0, 40, 0), "H2O(c)": (0, 52, 0)}
    for coord, volume, key, energy in (("P=.1", None, "tp_result", "I"), ("V=1", 1, "tv_result", "U")):
        target = reference({"H2O": rows["H2O"]}, 1000, volume)
        for feed, count in (("[H]=2,[O]=1", 1), ("[H]=N0,[O]=N1,N0=2,4,N1=1,2", 2),
                            ("FUEL=(H2),OX=(O2),ALPHA=1", 1)):
            text = source(directive, "ENDEND", f"{coord},T=1000", f"{feed},FIX=H2O-{n:.17g}", rows)
            text = text.replace("H2,300,", "H2,1300,").replace("K*H2O,300,", "K*H2O,1300,")
            for axis in ("T=1000", "T=1500,1000,1500", f"S={target['S']/1000:.17g}", f"{energy}={target[energy]/1000:.17g}"):
                if energy == "I" and "FUEL" in feed and axis.startswith("I="):
                    continue  # This form requires enthalpies on both input feeds.
                job = text.replace("T=1000", axis)
                points = run(path, job)["points"]
                temperatures = ([1500, 1000, 1500] if axis.count(",") else [1000]) * count
                for point, temperature in zip(points, temperatures, strict=True):
                    assert point["status"] == "ok" and not point["candidates"], point
                    state = point["result"].get(key, point["result"])
                    near(state["temperature_K"], temperature)
                    water, = state["species"]
                    assert water["name"] == "H2O" and water["amount_mol"] == n
                    near(state["properties"]["enthalpy_J"], n * 5 * temperature * 4.184)
            if count == 1:
                manual, = run(path, text, candidates="H2O,H2")["points"]
                assert manual["status"] == "ok" and not manual["candidates"]
                run(path, text.replace("H2O,300,", "H2O,1300,"), error=("H2O",))
                run(path, text.replace(f"FIX=H2O-{n:.17g}", "FIX=H2O-1"), error=("H2",))

    # An unneeded charged row must not disqualify a neutral, fixed gas.
    # A fully assigned cation still needs a covered electron fit.
    amount = 1000 / 39.948
    argon = {"Ar": (amount, 40, 0), "+1*Ar": (amount, 35, 0), "ЭЛ.ГAЗ": (amount, 32, 0)}
    for fixed, missing, expected in (("Ar", "+1*Ar", {"Ar"}), ("Ar", "ЭЛ.ГAЗ", {"Ar"}),
                                     ("+1*Ar", "Ar", {"Ar+", "e-"})):
        text = source(directive, "ENDEND", "P=.1,T=1000", f"[Ar]=1,FIX={fixed}-{amount:.17g}", argon)
        text = text.replace("Noion", "Ion").replace(f"\n{missing},300,", f"\n{missing},1300,")
        direct, = run(path, text)["points"]
        assert direct["status"] == "ok", direct
        entropy = direct["result"]["properties"]["entropy_J_per_K"] / 1000
        inverse, = run(path, text.replace("T=1000", f"S={entropy:.17g}"))["points"]
        for state in (direct["result"], inverse["result"]["tp_result"]):
            near(state["temperature_K"], 1000)
            assert {s["name"] for s in state["species"]} == expected
            for row in state["species"]:
                near(row["amount_mol"], amount)
    for field, name in (("+1*Ar", "Ar+"), ("ЭЛ.ГAЗ", "e-")):
        run(path, text.replace(f"\n{field},300,", f"\n{field},1300,"), error=("Inbibl", name))


def check_implicit_electron(path, directive, charge):
    electron = "ЭЛ.ГAЗ,300,6000,17.471,4.9682,0,0.1456,0,0,0,0;\n"
    token = f"+{charge}*Ar"
    ion = "Ar+" if charge == 1 else "Ar+2"
    rows = {"Ar": DIMER["Ar"], token: (0, 35, 10000)}

    def job(conditions, suffix=""):
        return source(directive, "ENDEND", conditions, "(100%Ar)" + suffix, rows).replace("Noion", "Ion")

    def compare(text, temperatures, key=None, fixed=None):
        explicit = run(path, text.replace("ENDEND", electron + "ENDEND"))
        auto = run(path, text)
        assert auto["input"]["ionized"] and explicit["input"]["ionized"]
        assert "implicit_electron" not in explicit["thermodynamic_data"]
        assert auto["thermodynamic_data"]["implicit_electron"]["source"] == "ASTRA.4/pc"
        assert auto["fixed_species"] == explicit["fixed_species"]
        free = {"Ar", ion, "e-"}
        if fixed:
            entry, = auto["fixed_species"]
            assert entry["resolved"] == fixed and entry["amount_mol_per_kg"] == .01
            free.remove(fixed)
        assert len(explicit["points"]) == len(auto["points"]) == len(temperatures)
        for ref, point, t in zip(explicit["points"], auto["points"], temperatures):
            assert ref["status"] == point["status"] == "ok", (text, ref.get("error"), point.get("error"))
            assert set(point["candidates"]) == set(ref["candidates"]) == free
            state = point["result"][key] if key else point["result"]
            other = ref["result"][key] if key else ref["result"]
            n = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
            assert n.keys() == {"Ar", ion, "e-"}
            if fixed:
                assert n[fixed] == .01
            near(n["Ar"] + n[ion], 1000 / 39.948, 1e-9)
            near(n["e-"], charge * n[ion], 1e-9)
            for sp in other["species"]:
                near(n[sp["name"]], sp["amount_mol"], 1e-9)
            near(state["temperature_K"], t)
            near(state["pressure_Pa"], other["pressure_Pa"], 1e-9)
            for prop in ("ideal_gas_volume_m3", "enthalpy_J", "entropy_J_per_K", "frozen_heat_capacity_J_per_K"):
                near(state["properties"][prop], other["properties"][prop], 1e-9)
        return explicit["points"]

    for coord, energy, key in (("P=.1", "I", "tp_result"), ("V=11", "U", "tv_result")):
        direct = compare(job(f"{coord},T=500,1000,2500,5000"), (500, 1000, 2500, 5000))
        state = direct[1]["result"]
        props = state["properties"]
        value = props["enthalpy_J"]
        if energy == "U":
            value -= state["pressure_Pa"] * props["ideal_gas_volume_m3"]
        for axis, target in ((energy, value), ("S", props["entropy_J_per_K"])):
            compare(job(f"{coord},{axis}={target/1000:.17g}"), (1000,), key)
        for name, fixed in ((token, ion), ("e-", "e-")):
            compare(job(f"{coord},T=1000", f",FIX={name}-.01"), (1000,), fixed=fixed)

    text = job("P=.1,T=1000")
    neutral = run(path, text.replace("Ion", "Noion"))
    assert not neutral["input"]["ionized"]
    assert "implicit_electron" not in neutral["thermodynamic_data"]
    point, = neutral["points"]
    assert point["candidates"] == ["Ar"]
    assert [s["name"] for s in point["result"]["species"]] == ["Ar"]

    # Raising the explicit electron entropy must change the equilibrium.
    custom = run(path, text.replace("ENDEND", electron.replace("17.471", "25") + "ENDEND"))
    assert "implicit_electron" not in custom["thermodynamic_data"]

    def electrons(doc):
        return next(s["amount_mol"] for s in doc["points"][0]["result"]["species"] if s["name"] == "e-")

    assert electrons(custom) > electrons(run(path, text))


def check_cation_table(path, directive, end):
    ions = {"+1*Ar": (.01, 35, 10000), "ЭЛ.ГAЗ": (.01, 25, 0)}
    argon = {"Ar": (1000 / 39.948 - .01, 50, 0)}
    helium = {"He": (999.60052 / 4.002602, 45, 0)}
    for exhausted, mixture in ((False, "(100%Ar)"), (True, "(.039948%Ar),(99.960052%He)")):
        # 0.39948 g Ar supplies exactly the fixed 0.01 mol, leaving only He free.
        expected = {**(helium if exhausted else argon), **ions}
        for coord, volume, energy, key in (("P=.1", None, "I", "tp_result"), ("V=11", 11, "U", "tv_result")):
            text = source(directive, end, coord + ",T=1000", mixture + ",FIX=+1*Ar-.01", {**argon, **expected})
            text = text.replace("Noion", "Ion")
            target = reference(expected, 1000, volume)
            direct = check_fixed_argon(run(path, text), .01)
            props = direct["properties"]
            near(direct["pressure_Pa"], target["P"])
            near(props["ideal_gas_volume_m3"], target["V"])
            near(props["enthalpy_J"], target["I"])
            near(props["entropy_J_per_K"], target["S"])
            if exhausted and end == "END":
                # Automatic Incomp may also include trace He+ from NASA.
                check_fixed_argon(run(path, text, candidates="He,e-"), .01)
            for axis in (energy, "S"):
                inverse = text.replace("T=1000", f"{axis}={target[axis]/1000:.17g}")
                state = check_fixed_argon(run(path, inverse, limits=("950", "1050")), .01, key)
                near(state["temperature_K"], 1000)
    control = source(directive, end, "P=.1,T=1000", "(100%Ar),FIX=+1*Ar-.01", {**argon, **ions})
    run(path, control, error=("charged FIX",))
    missing = source(directive, end, "P=.1,T=1000", "(100%Ar),FIX=+1*Ar-.01", argon).replace("Noion", "Ion")
    if end == "ENDEND":
        run(path, missing, error=("charged FIX",))
    else:
        # An END supplement can still obtain missing ions from NASA.
        check_fixed_argon(run(path, missing), .01)
    for electron in ("e-", "эл.газ"):
        text = control.replace("Noion", "Ion").replace("Ar-.01;", f"Ar-.01,{electron}-.01;")
        check_fixed_argon(run(path, text), .01, electron=electron)
        run(path, text.replace(f"{electron}-.01", f"{electron}-.02"), error=("charge",))
        target = reference({**argon, **ions}, 1000, None)
        inverse = text.replace("T=1000", f"I={target['I']/1000:.17g}")
        report = run(path, inverse, candidates="Ar")
        check_fixed_argon(report, .01, "tp_result", electron=electron)

    amount = 1000 / 39.948
    fully_bound = {name: (amount, f1, hf) for name, (_, f1, hf) in ions.items()}
    target = reference(fully_bound, 1000, None)
    text = control.replace("Noion", "Ion").replace("Ar-.01;", f"Ar-{amount:.17g};")
    for conditions, key in (("T=1000", None), (f"I={target['I']/1000:.17g}", "tp_result")):
        report = run(path, text.replace("T=1000", conditions))
        state = check_fixed_argon(report, amount, key)
        near(state["temperature_K"], 1000)
        if end == "END":
            records = report["points"][0]["thermodynamic_data"]["species"]
            assert sorted((r["species"], r["source"]) for r in records) == [("Ar+", "Incomp"), ("e-", "Incomp")]


with tempfile.TemporaryDirectory(prefix="ethermo-private-fix-") as directory:
    job_file = Path(directory) / "job.inp"
    for mode, marker in (("Inbibl", "ENDEND"), ("Incomp", "END"), ("Incomp", "ENDEND")):
        check_dimer(job_file, mode, marker)
        check_dimer_exclusion(job_file, mode, marker)
        check_absent_gas(job_file, mode, marker)
        check_phase_exclusion(job_file, mode, marker)
        check_full_manual(job_file, mode, marker)
    check_unmatched_boundaries(job_file)
    check_ion_exclusion(job_file)
    check_fixed_coverage(job_file)
    check_fixed_pair(job_file)
    check_composition_grid(job_file)
    check_condensed(job_file)
    check_ion_balance(job_file)
    check_cold_ions(job_file)
    for mode in ("Inbibl", "Incomp"):
        check_exhausted_argon(job_file, mode)
        check_volume_condensate(job_file, mode)
        check_full_intervals(job_file, mode)
        for charge in (1, 2):
            check_implicit_electron(job_file, mode, charge)
    for mode, marker in (("Inbibl", "ENDEND"), ("Incomp", "ENDEND"), ("Incomp", "END")):
        check_cation_table(job_file, mode, marker)
    for name in ("k*C", "K*C", "1*C"):
        text = source("Inbibl", "ENDEND", "P=.1,T=1000", f"(50%C),(50%Ar),FIX={name}-1", SOLID)
        check(run(job_file, text), SOLID, "C(c)", [reference(SOLID, 1000, None)],
              dos=(4.41866, 8.40714, 1306.89, 865.005))

print("ASTRA private FIX and DEL checks passed")
