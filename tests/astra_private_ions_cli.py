"""Direct and inverse DOS jobs using explicit synthetic Inbibl ions and electrons."""
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path


EXE = Path(sys.argv[1]).resolve()
R = 8.31446261815324
P0 = 101325
# DOS identifier, charge, f1, H0 (cal/mol). All rows have f2=5 and f3..f7=0.
FITS = {
    "Ar": ("Ar", 0, 42, 0),
    "Ar+": ("+1*Ar", 1, 35, 10000),
    "Ar+2": ("+2*Ar", 2, 24, 25000),
    "Ar-": ("-1*Ar", -1, 55, 4000),
    "e-": ("ЭЛ.ГAЗ", -1, 25, 0),  # Latin A between Cyrillic Г and З.
    "He": ("He", 0, 40, 0),
}


def catalog(helium, gap=None):
    rows = []
    for name, (label, _, f1, h0) in FITS.items():
        if not helium and name == "He":
            continue
        ranges = ((300, 2100), (3000, 6000)) if name == gap else ((300, 6000),)
        for lo, hi in ranges:
            rows.append(f"{label},{lo},{hi},{f1},5,0,0,0,0,0,{h0};")
    return "\n".join(rows + ["ENDEND"])


def run(path, source, encoding, *, candidates=None, invalid=None, failed=False):
    path.write_bytes(source.encode(encoding))
    args = [EXE, "--dos-file", path, "--dos-encoding", encoding, "--t-min", "2000", "--t-max", "3500"]
    if candidates:
        args.extend(["--candidates", candidates])
    proc = subprocess.run(args, capture_output=True, timeout=30)
    if invalid:
        assert proc.returncode == 2 and invalid in proc.stderr and not proc.stdout, (source, proc.stderr)
        return
    assert proc.returncode == 3, (source, proc.returncode, proc.stderr, proc.stdout[:300])
    doc = json.loads(proc.stdout)
    assert doc["status"] == ("failed" if failed else "partial") and doc["input"]["source_text"] == source
    data = doc["thermodynamic_data"]
    assert data["kind"] == "user_supplied_astra_unverified" and data["user_data_verified"] is False
    assert data["source_standard_pressure_Pa"] == P0 and "local_astra_catalog_source" not in data
    point, = doc["points"]
    assert point["status"] == ("error" if failed else "ok"), (source, point.get("error"))
    if failed:
        assert point["error"] and "result" not in point
    return doc["input"], point


def near(actual, expected, tolerance=3e-8):
    assert math.isclose(actual, expected, rel_tol=tolerance, abs_tol=1e-10), (actual, expected)


def check_state(inputs, point, state, ionized, helium, candidates):
    names = {name for name, (_, z, _, _) in FITS.items()
             if (helium or name != "He") and (ionized or z == 0)}
    if candidates:
        names = set(candidates.split(","))
    assert inputs["ionized"] is ionized and set(point["candidates"]) == names
    amounts = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
    assert amounts.keys() == names and len(state["species"]) == len(names)
    for sp in state["species"]:
        assert sp["phase"] == "gas" and sp["amount_mol"] > 0
        assert sp.get("charge", 0) == FITS[sp["name"]][1]
    near(sum(n for name, n in amounts.items() if name.startswith("Ar")), (800 if helium else 1000) / 39.948)
    if helium:
        near(amounts["He"], 200 / 4.002602)
    if ionized:
        near(amounts["Ar+"] + 2 * amounts.get("Ar+2", 0), amounts.get("Ar-", 0) + amounts["e-"])

    t, p = state["temperature_K"], state["pressure_Pa"]
    props = state["properties"]
    near(t, 2500, 3e-7)
    total = sum(amounts.values())
    near(p * props["ideal_gas_volume_m3"], total * R * t)
    # Evaluate the input polynomials at the original 1-atm reference.
    mu = {}
    h = s = 0.0
    for name, n in amounts.items():
        _, _, f1, h0 = FITS[name]
        phi = f1 + 5 * math.log(t / 10000)
        log_activity = math.log(n / total * p / P0)
        mu[name] = (h0 / t - phi) * 4.184 / R + log_activity
        h += n * (h0 + 5 * t) * 4.184
        s += n * ((phi + 5) * 4.184 - R * log_activity)
    near(props["enthalpy_J"], h)
    near(props["entropy_J_per_K"], s)
    if ionized:
        # Ar <=> Ar(z) + z e-, including attachment for z=-1.
        for ion in names & {"Ar+", "Ar+2", "Ar-"}:
            assert abs(mu[ion] + FITS[ion][1] * mu["e-"] - mu["Ar"]) < 1e-8, (ion, mu)
    return amounts, {"I": h, "U": h - total * R * t, "S": s}


def round_trip(path, header, encoding, helium, *, candidates=None, gap=None):
    ionized = "Noion" not in header
    mix = "(20%He),(80%Ar)" if helium else "[Ar]=1"
    rows = catalog(helium, gap)
    if encoding == "cp866":
        rows = rows.replace("ГAЗ", "ГaЗ")

    def solve(coord, condition, key=None):
        source = f"{header}{coord},{condition},{mix};\n{rows}"
        inputs, point = run(path, source, encoding, candidates=candidates)
        state = point["result"][key] if key else point["result"]
        if coord.startswith("P="):
            near(state["pressure_Pa"], P0)
        else:
            near(state["properties"]["ideal_gas_volume_m3"], 5)
        return check_state(inputs, point, state, ionized, helium, candidates)

    for coord, axes, key in (("P=.101325", "IS", "tp_result"), ("V=5", "US", "tv_result")):
        expected, targets = solve(coord, "T=2500")
        for axis in axes:
            actual, values = solve(coord, f"{axis}={targets[axis]/1000:.17g}", key)
            near(values[axis], targets[axis])
            for name, n in expected.items():
                near(actual[name], n, 3e-6)


def check_excluded_neutral(path):
    # The neutral's second spelling denotes another fit for the same gas.
    # Neither fit covers 2500 K. DEL should need only the grouped identity.
    neutral = "Ar,300,1200,35,5,0,0,0,0,0,0;\nAR1,3500,6000,35,5,0,0,0,0,0,0;\n"
    ion = "+1*Ar,300,6000,35,5,0,0,0,0,0,10000;\n"
    electron = "ЭЛ.ГAЗ,300,6000,25,5,0,0,0,0,0,0;\n"
    for directive, carrier in (("Inbibl", ""), ("Incomp", electron)):
        def solve(coord, axis, key=None):
            source = (f"<Ion<{directive}>{coord},{axis},[Ar]=1,DEL=Ar1;\n"
                      + neutral + ion + carrier + "ENDEND")
            states = []
            for names in (None, "Ar+,e-"):
                _, p = run(path, source, "cp866", candidates=names)
                assert set(p["candidates"]) == {"Ar+", "e-"}
                state = p["result"][key] if key else p["result"]
                near(state["temperature_K"], 2500, 3e-7)
                amounts = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
                assert amounts.keys() == {"Ar+", "e-"}
                near(amounts["Ar+"], 1000 / 39.948)
                near(amounts["e-"], amounts["Ar+"])
                states.append(state)
            near(states[0]["pressure_Pa"], states[1]["pressure_Pa"])
            near(states[0]["properties"]["enthalpy_J"], states[1]["properties"]["enthalpy_J"])
            return states[0]

        for coord, energy, key in (("P=.1", "I", "tp_result"), ("V=1", "U", "tv_result")):
            state = solve(coord, "T=2500")
            props = state["properties"]
            target = props["enthalpy_J"]
            if energy == "U":
                target -= state["pressure_Pa"] * props["ideal_gas_volume_m3"]
            solve(coord, f"{energy}={target/1000:.17g}", key)
            solve(coord, f"S={props['entropy_J_per_K']/1000:.17g}", key)

    # A cation in another N row must not hide a missing charge carrier
    # here. Both rows around the error should retain the same inventory.
    source = ("<Ion<Inbibl>V=1,T=2500,[He]=1,[Ar]=N0,N0=1,0,1,DEL=Ar;\n"
              + neutral + ion + "He,300,6000,35,5,0,0,0,0,0,0;\nENDEND")
    path.write_bytes(source.encode("cp866"))
    proc = subprocess.run([EXE, "--dos-file", path], capture_output=True, timeout=30)
    assert proc.returncode == 3, proc.stderr
    doc = json.loads(proc.stdout)
    assert doc["excluded_species"] == [{"input": "Ar", "resolved": "Ar"}]
    first, middle, last = doc["points"]
    assert first["status"] == last["status"] == "ok" and first["result"] == last["result"]
    assert set(first["candidates"]) == {"Ar+", "e-", "He"}
    assert middle["status"] == "error" and "положительного иона" in middle["error"]

    # Deleting an unrelated neutral does not excuse a missing argon row.
    source = ("<Ion<Inbibl>P=.1,T=2500,[Ar]=1,DEL=He;\n"
              + "He,300,6000,35,5,0,0,0,0,0,0;\n" + ion + "ENDEND")
    _, point = run(path, source, "utf8", failed=True)
    assert "neutral carrier for element Ar" in point["error"]


def check_fixed_electron_balance(path):
    # DEL leaves the cation as the only argon carrier. The fixed electron
    # count then repeats the element balance, including its rounding to kg.
    rows = ("\nAr,300,6000,35,5,0,0,0,0,0,0;\nHe,300,6000,35,5,0,0,0,0,0,0;"
            "\n+1*Ar,300,6000,35,5,0,0,0,0,0,10000;\nENDEND")
    for mode, electron in (("Inbibl", "e-"), ("Incomp", "эл.газ")):
        for coord, energy, key in (("P=.1", "I", "tp_result"), ("V=1", "U", "tv_result")):
            def solve(axis, n="1", *, names=None, failed=False):
                source = (f"<Ion<{mode}>{coord},{axis},(3.9948%Ar),(96.0052%He),"
                          f"DEL=Ar,FIX={electron}-{n};" + rows)
                _, point = run(path, source, "cp866", candidates=names, failed=failed)
                if failed:
                    assert "charge" in point["error"].lower(), point
                    return
                state = point["result"] if axis.startswith("T=") else point["result"][key]
                amounts = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
                assert amounts.keys() == {"Ar+", "He", "e-"} and amounts["e-"] == 1
                near(amounts["Ar+"], 1)
                near(amounts["He"], 960.052 / 4.002602)
                near(state["temperature_K"], 2500, 3e-7)
                return state

            state = solve("T=2500")
            props = state["properties"]
            target = props["enthalpy_J"]
            if energy == "U":
                target -= state["pressure_Pa"] * props["ideal_gas_volume_m3"]
            solve(f"{energy}={target/1000:.17g}")
            solve(f"S={props['entropy_J_per_K']/1000:.17g}", names="e-,He,Ar+")
            solve("T=2500", "1.0000000001", failed=True)
            solve("T=2500", ".5", failed=True)

    # Both cations carry one Xe. Matching He + Ar to the electron count
    # cannot compensate for an inconsistent Xe inventory.
    rows = "".join(f"\n{name},300,6000,35,5,0,0,0,0,0,0;"
                   for name in ("Ar", "He", "Xe", "+1*ArXe", "+1*HeXe"))
    for xe, n, invalid in (("2", "6.524506329589965", False),
                           ("2.0000000001", "6.524506329310513", True)):
        source = (f"<Ion<Inbibl>P=.1,T=2500,[Ar]=1,[He]=1,[Xe]={xe},"
                  f"DEL=Ar,He,Xe,FIX=e--{n};" + rows + "\nENDEND")
        _, p = run(path, source, "cp866", failed=invalid)
        if invalid:
            assert "charge" in p["error"].lower()
        else:
            amounts = {sp["name"]: sp["amount_mol"] for sp in p["result"]["species"]}
            near(amounts["ArXe+"], float(n) / 2)
            near(amounts["HeXe+"], float(n) / 2)


def check_composition_gap(path):
    # A missing fit stops the remaining temperatures of this composition.
    # It must not skip the helium-only rows or any later error diagnostics.
    rows = ("\nAr,300,900,35,5,0,0,0,0,0,0;\nHe,300,6000,35,5,0,0,0,0,0,0;"
            "\n+1*Ar,300,900,35,5,0,0,0,0,0,10000;\n+1*He,300,6000,35,5,0,0,0,0,0,15000;\nENDEND")
    for mode in ("Inbibl", "Incomp"):
        for ion, remove, names in (("Ion", ",DEL=Ar", "He,He+,Ar+,e-"), ("Noion", "", "He,Ar")):
            for coord in ("P=.1", "V=1,2"):
                size = 6 if "," in coord else 3
                source = (f"<{ion}<{mode}>{coord},T=800,1000,700,[He]=1,[Ar]=N0,N0=1,0,1,0"
                          + remove + ";" + rows)
                path.write_bytes(source.encode("cp866"))
                for args in ([], ["--candidates", names]):
                    cmd = [EXE, "--dos-file", path] + args
                    proc = subprocess.run(cmd, capture_output=True, timeout=30)
                    assert proc.returncode == 3, (source, proc.stderr)
                    points = json.loads(proc.stdout)["points"]
                    row = ["ok", "error"] + ["skipped"] * (size - 2)
                    assert [p["status"] for p in points] == (row + ["ok"] * size) * 2
                    for i, p in enumerate(points):
                        argon = (i // size) % 2 == 0
                        assert p["index"] == i and p["composition"]["variables"]["N0"] == int(argon)
                        assert ("Ar" in p["element_moles"]) == argon
                        if p["status"] != "ok":
                            assert "result" not in p
                            assert p["candidates"] == (names.split(",") if args and p["status"] == "error" else [])
                            if p["status"] == "error":
                                assert ("Ar+" if ion == "Ion" else "Ar") in p["error"]
                        elif not argon:
                            assert set(p["candidates"]) == ({"He", "He+", "e-"} if ion == "Ion" else {"He"})
                            assert p["result"] == points[size + (i % size)]["result"]


def check_noion_exclusions(path):
    # A disabled ion may occur in multiple fits, even with no fit at T.
    # Its DEL still removes the manual entry and appears once in the report.
    for directive, marker in (("Inbibl","ENDEND"), ("Incomp","ENDEND"), ("Incomp","END")):
        rows = catalog(False, gap="Ar+").replace("ENDEND", marker)
        for condition in ("P=.1,T=2500", "V=5,T=2000,2500", "P=.1,I=1200"):
            header = f"<Noion<{directive}>{condition},[Ar]=1"

            def read(exclusions, names):
                path.write_bytes((header+exclusions+";\n"+rows).encode("cp866"))
                args = [EXE, "--dos-file", path, "--dos-encoding", "cp866"]
                if names:
                    args.extend(["--candidates", names])
                result = subprocess.run(args, capture_output=True, timeout=30)
                assert result.returncode == 3, (exclusions, result.stderr)
                return json.loads(result.stdout)

            for names in ("", "Ar,Ar+,Ar+2,Ar-,e-"):
                base = read("", "Ar" if names else "")
                assert all(p["status"] == "ok" for p in base["points"])
                for electron in ("e-", "эл.газ"):
                    removed = read(",DEL=+1*Ar,+2*Ar,-1*Ar,"+electron, names)
                    assert removed["points"] == base["points"]
                    assert removed["excluded_species"] == [
                        {"input": key, "resolved": name} for key, name in
                        (("+1*Ar","Ar+"), ("+2*Ar","Ar+2"), ("-1*Ar","Ar-"), (electron,"e-"))]

    head = "<Noion<Inbibl>P=.1,T=2500,[Ar]=1,DEL=+1*Ar"
    run(path, head+";\n"+catalog(False), "utf8", candidates="Ar+", invalid=b"DEL excludes all")
    run(path, head+",+1*Ar1;\n"+catalog(False), "utf8", invalid=b"Duplicate resolved DEL")
    run(path, head+";\n"+catalog(False), "utf8", candidates="Ar,Ar-", invalid=b"unavailable species")


def check_shared_chloride(path):
    # A strongly bound potassium chloride can make the initial Li carrier
    # numerically disappear. An inactive phase must not change the result.
    fits = [("Li", 40, 0), ("Cl", 40, 0), ("K", 40, 0), ("LiCl", 80, -100000),
            ("K1Cl", 80, -200000), ("+1*K", 35, 30000), ("ЭЛ.ГAЗ", 25, 0),
            ("K*LiCl", 80, -110000), ("K*K", -20, 0)]
    for cl, k in ((3, 2), (2, 1)):
        header = f"<Ion<Inbibl>P=.1,T=1200,[Li]=2,[Cl]={cl},[K]={k};\n"
        for phases in range(3):
            rows = "".join(f"{name},300,6000,{f1},5,0,0,0,0,0,{hf};\n"
                           for name, f1, hf in fits[:7 + phases])
            _, point = run(path, header + rows + "ENDEND", "utf8")
            state = point["result"]
            n = {s["name"]: s["amount_mol"] for s in state["species"]}
            assert len(n) == 7 + phases and state["max_kkt_residual"] < 1e-8
            assert n["K+"] > 0 and math.isclose(n["K+"], n["e-"], rel_tol=1e-9)
            bound_li = n["LiCl"] + n.get("LiCl(c)", 0)
            unit = (n["Li"] + bound_li) / 2
            near(n["K1Cl"] + n["K"] + n["K+"] + n.get("K(c)", 0), k * unit)
            near(n["Cl"] + bound_li + n["K1Cl"], cl * unit)
            if phases:
                assert n["LiCl(c)"] > 4
            if phases == 1:
                active = n
            if phases == 2:
                assert n["K(c)"] == 0
                for name, amount in active.items():
                    assert math.isclose(amount, n[name], rel_tol=1e-8)


with tempfile.TemporaryDirectory(prefix="ethermo-private-ions-") as directory:
    job = Path(directory) / "job.inp"
    check_shared_chloride(job)
    check_excluded_neutral(job)
    check_fixed_electron_balance(job)
    check_composition_gap(job)
    check_noion_exclusions(job)
    for directive in ("<Ion<Inbibl>", "<Inbibl>", "<Noion<Inbibl>"):
        round_trip(job, directive, "utf8", False)
        round_trip(job, directive, "cp866", True)

    # Noion must discard the ion before checking its temperature coverage.
    round_trip(job, "<Noion<Inbibl>", "utf8", False, gap="Ar+")
    round_trip(job, "<Ion<Inbibl>", "utf8", False, candidates="Ar,Ar+,e-")
    round_trip(job, "<Ion<Incomp>", "utf8", False)  # ENDEND replaces the whole catalog.

    header = "<Ion<Inbibl>P=.101325,T=2500,[Ar]=1;\n"
    valid = header + catalog(False)
    _, missing = run(job, valid, "utf8", candidates="Ar,Ar+", failed=True)
    assert "e-" in missing["error"]
    inverse = header.replace("T=2500", "I=1800")
    _, missing = run(job, inverse + catalog(False), "utf8", candidates="Ar,Ar+", failed=True)
    assert "e-" in missing["error"]
    _, gap = run(job, inverse + catalog(False, gap="e-"), "utf8", failed=True)
    assert "e-" in gap["error"] and "2100 < T < 3000" in gap["error"], gap["error"]
    for name in ("Ar+", "e-"):
        run(job, header + catalog(False, gap=name), "utf8", invalid=name.encode("ascii"))
    for bad in (valid.replace("+2*Ar", "+x*Ar"), valid.replace("-1*Ar", "-1*"),
                valid.replace("ЭЛ.ГAЗ,300,6000,25", "ЭЛ.ГAЗ,300,6000,invalid")):
        run(job, bad, "utf8", invalid=b"Inbibl")

print("ASTRA explicit Inbibl ions and electrons passed")
