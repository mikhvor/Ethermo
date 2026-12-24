"""Exercise the installed chloride catalog using only synthetic BAS records."""
import hashlib
import json
import math
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path


R = 8.31446261815324
ATOMIC = {"Li": 3, "N": 7, "Na": 11, "Mg": 12, "Cl": 17, "Ar": 18, "K": 19, "Ca": 20}
RANGES = {name: count for count, names in (
    (1, "Ar Cl Li2Cl2 Li3Cl3 Na2Cl2 Na3Cl3 KCl K2Cl2 LiNaCl2 LiKCl2 Cl- Li+ Li3+ Na+ K+"),
    (2, "Cl2 Li Li2 Na Na2 K LiCl NaCl LiNa LiK NaK NaKCl2 LiCl(c) NaCl(c) KCl(c) Ar+ Li2+ K2+"),
    (3, "Li(c) Na(c) K(c)"),
    (1, "LiN NaN KN N+"),
    (2, "N N2 N3 N2+"),
    (3, "Li3N(c)"),
    (1, "MgCl MgCl2 CaCl CaCl2 MgN Mg+ CaCl+"),
    (2, "Mg Mg2 Ca Ca2 Mg(c) Ca+ Mg3N2(c) Ca3N2(c)"),
    (3, "Ca(c) MgCl2(c) CaCl2(c)"),
) for name in names.split()}
ATOMS = {name: {s: int(n or 1) for s, n in re.findall(r"([A-Z][a-z]?)(\d*)", name)} for name in RANGES}
REPEATED = {"Li+", "Li2+", "Li3+", "Na+", "K+", "K2+", "Mg+", "Ca+", "CaCl+"}
SALT = "(20%NaCl),(80%Ar)"
MIXED = "(10%LiCl),(10%NaCl),(10%K1Cl),(70%Ar)"
ALKALI_MIX = {"Li", "Na", "K", "Cl", "Ar"}
NITROGEN_SALTS = (
    ("(20%NaCl),(20%N2),(60%Ar)", {"Na", "Cl", "N", "Ar"}),
    ("(20%LiCl),(20%N2),(60%Ar)", {"Li", "Cl", "N", "Ar"}),
    ("(20%K1Cl),(20%N2),(60%Ar)", {"K", "Cl", "N", "Ar"}),
    ("(10%LiCl),(10%NaCl),(10%K1Cl),(20%N2),(50%Ar)", ALKALI_MIX | {"N"}),
)
EARTH_SALTS = (
    ("(20%CaCl2),(80%Ar)", {"Ca", "Cl", "Ar"}),
    ("(20%MgCl2),(80%Ar)", {"Mg", "Cl", "Ar"}),
    ("(10%CaCl2),(10%MgCl2),(80%Ar)", {"Ca", "Mg", "Cl", "Ar"}),
    ("(10%CaCl2),(10%MgCl2),(20%N2),(60%Ar)", {"Ca", "Mg", "N", "Cl", "Ar"}),
)


def offset(index, field):
    return index // 44 * 3520 + index % 44 * 4 + field * 176


def fixture():
    data = bytearray(422400)
    records = {}
    index = 40
    for name, count in RANGES.items():
        atoms = ATOMS[name]
        phase = 1 if name.endswith("(c)") else 3 if name.endswith("+") else 4 if name.endswith("-") else 2
        code = phase * 100000000 + sum(ATOMIC[s] * 100**(3-i) for i, s in enumerate(atoms))
        counts = int(phase > 2) * 100000000 + sum(n * 100**(3-i) for i, n in enumerate(atoms.values()))
        bounds = {1: (300, 6000), 2: (300, 1500, 6000), 3: (300, 1500, 2450, 6000)}[count]
        size = sum(atoms.values())
        records[name] = []
        for fit in range(2 if name in REPEATED else 1):
            for part in range(count):
                # Artificial constant heat capacities. Make the second fit
                # distinguishable by its entropy at every temperature.
                entropy = 34 * size + part + 14 * fit
                if phase == 1:
                    # Exercise both active and absent Li3N(c) in the same grid.
                    entropy += {"NaCl(c)": 12, "Li3N(c)": 30, "CaCl2(c)": 21, "MgCl2(c)": 19}.get(name, -30)
                enthalpy = 1000 * size + (9000 if phase > 2 else 0)
                values = (bounds[part], bounds[part+1], entropy, 5*size, 0, 0, 0, 0, 0, enthalpy)
                for field, value in enumerate(values):
                    struct.pack_into("<f", data, offset(index, field), value)
                struct.pack_into("<I", data, offset(index, 18), code)
                struct.pack_into("<I", data, offset(index, 19), counts)
                records[name].append((index, values))
                index += 1
    return data, records


def invoke(exe, job, *args, expected=3, error_text=b"ASTRA.BAS"):
    source = exe.parent / "job.inp"
    source.write_text(job, encoding="ascii")
    proc = subprocess.run([exe, "--dos-file", source, *args], cwd=exe.parent, capture_output=True, timeout=30)
    assert proc.returncode == expected, (job, proc.returncode, proc.stderr, proc.stdout[:300])
    if expected == 2:
        assert error_text in proc.stderr and not proc.stdout, proc.stderr
        return proc.stderr.decode("utf-8")
    if "--dos-output" in args:
        return proc.stdout.decode("utf-8")
    return json.loads(proc.stdout)


def close(actual, expected):
    assert math.isclose(actual, expected, rel_tol=3e-8, abs_tol=1e-10), (actual, expected)


def check_point(doc, point, t, elements, ionized, records, *, result_key=None):
    assert point["status"] == "ok", point.get("error")
    inventory = point.get("composition", doc["input"])["element_moles"]
    assert {s for s, n in inventory.items() if n} == elements
    expected = {name for name, atoms in ATOMS.items() if set(atoms) <= elements
                and (ionized or not name.endswith(("+", "-")))}
    if ionized:
        expected.add("e-")
        info = point["thermodynamic_data"]
        assert info["kind"] == "local_astra_bas_unverified"
        active = {r["species"]: r for r in info["species"]}
        assert len(info["species"]) == len(expected)
        for name, row in active.items():
            assert row["source"] == ("ASTRA.4/pc" if name == "e-" else "ASTRA.BAS")
        assert (active["e-"]["minimum_K"], active["e-"]["maximum_K"]) == (1, 100000)
    else:
        intervals = point["astra_intervals"] if "astra_intervals" in point else doc["thermodynamic_data"]["astra_intervals"]
        # Inverse solves report just the rows used at the recovered temperature.
        assert len(intervals) == (len(expected) if result_key else sum(RANGES[name] for name in expected))
        active = {row["species"]: row for row in intervals if row["active"]}
        assert sum(row["active"] for row in intervals) == len(expected)
    assert active.keys() == set(point["candidates"]) == expected
    state = point["result"]
    if result_key:
        state = state[result_key]
        assert math.isclose(state["temperature_K"], t, abs_tol=0.0003), (state["temperature_K"], t)
        t = state["temperature_K"]
    else:
        assert state["temperature_K"] == t
    amounts = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
    assert amounts.keys() == expected and len(state["species"]) == len(expected)
    if "Mg" in elements or "Ca" in elements:
        assert "MgCl+" not in amounts  # Absent in BAS even if NASA provides it.
        assert (amounts.get("CaCl+", 0) > 0) == (ionized and "Ca" in elements)
    for sp in state["species"]:
        name = sp["name"]
        assert sp["phase"] == ("condensed" if name.endswith("(c)") else "gas")
        assert sp.get("charge", 0) == (1 if name.endswith("+") else -1 if name.endswith("-") else 0)
    for symbol in elements:
        close(sum(n * ATOMS.get(name, {}).get(symbol, 0) for name, n in amounts.items()), inventory[symbol])
    gas = sum(n for name, n in amounts.items() if not name.endswith("(c)"))
    close(state["pressure_Pa"] * state["properties"]["ideal_gas_volume_m3"], gas * R * t)

    # Reconstruct dimensionless chemical potentials from the first source
    # fit, using the original 1-atm convention for gas activities.
    mu = {}
    entropy = 0.0
    for name in expected - {"e-"}:
        v = next(v for _, v in records[name] if v[0] <= t <= v[1])
        assert (active[name]["minimum_K"], active[name]["maximum_K"]) == v[:2], name
        log_activity = 0 if name.endswith("(c)") else math.log(amounts[name] / gas * state["pressure_Pa"] / 101325)
        mu[name] = (v[9] / t - v[2] - v[3] * math.log(t / 10000)) * 4.184 / R + log_activity
        entropy += amounts[name] * ((v[2] + v[3] * (1 + math.log(t / 10000))) * 4.184 - R * log_activity)
    if ionized:
        # ASTRA.4/pc uses Phi_e = f1 + f2 ln(x) + f4/x, x = T/10000.
        # The last term contributes to Gibbs energy but cancels in entropy.
        assert amounts["e-"] > 0 and amounts["Cl-"] > 0
        log_activity = math.log(amounts["e-"] / gas * state["pressure_Pa"] / 101325)
        x = t / 10000
        mu["e-"] = -(17.471 + 4.9682 * math.log(x) + .1456 / x) * 4.184 / R + log_activity
        entropy += amounts["e-"] * ((17.471 + 4.9682 * (1 + math.log(x))) * 4.184 - R * log_activity)
        assert abs(mu["Cl-"] - mu["Cl"] - mu["e-"]) < 1e-8
    close(state["properties"]["entropy_J_per_K"], entropy)
    if "NaCl(c)" in expected:
        residual = mu["NaCl"] - mu["NaCl(c)"]
        assert residual <= 1e-8 and (amounts["NaCl(c)"] == 0 or abs(residual) < 1e-8)
    for name in expected & {"N2", "N3", "LiN", "NaN", "KN", "Li3N(c)", "MgN", "Mg3N2(c)", "Ca3N2(c)",
                            "Ca2", "CaCl", "CaCl2", "CaCl2(c)", "Mg2", "MgCl", "MgCl2", "MgCl2(c)"}:
        residual = sum(n * mu[s] for s, n in ATOMS[name].items()) - mu[name]
        if name.endswith("(c)") and amounts[name] == 0:
            assert residual <= 1e-8
        else:
            assert abs(residual) < 1e-8, (name, residual)
    if ionized:
        close(sum(n for name, n in amounts.items() if name.endswith("+")), amounts["Cl-"] + amounts["e-"])
        for ion in (REPEATED | {"N+", "N2+"}) & expected:
            # Balance each cation with Cl- to cancel the electron polynomial.
            atoms = sum(n * mu[s] for s, n in ATOMS[ion].items())
            assert abs(mu[ion] + mu["Cl-"] - atoms - mu["Cl"]) < 1e-8, ion
    return amounts


def check_condensed_entropy(exe, records):
    elements = {"Na", "Cl", "Ar"}
    for mode in ("Noion", "Ion"):
        for coord, key in (("P=.3", "tp_result"), ("V=1", "tv_result")):
            prefix = f"<{mode}>{coord},"
            direct = invoke(exe, f"{prefix}T=1300,1600,{SALT};")
            reference = []
            assert len(direct["points"]) == 2
            for point, t in zip(direct["points"], (1300, 1600)):
                amounts = check_point(direct, point, t, elements, mode == "Ion", records)
                assert amounts["NaCl(c)"] > 1 and amounts["Na(c)"] == 0
                reference.append((t, point["result"]["properties"]["entropy_J_per_K"], amounts))

            # First stay within one fit, then find roots on both sides of 1500 K.
            for lo, hi, cases in ((1200, 1400, reference[:1]), (1000, 1800, reference)):
                targets = ",".join(f"{s/1000:.17g}" for _, s, _ in cases)
                inverse = invoke(exe, f"{prefix}S={targets},{SALT};", "--t-min", str(lo), "--t-max", str(hi))
                assert inverse["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
                assert len(inverse["points"]) == len(cases)
                for point, (t, entropy, expected) in zip(inverse["points"], cases):
                    amounts = check_point(inverse, point, t, elements, mode == "Ion", records, result_key=key)
                    result = point["result"]
                    state = result[key]
                    close(result["target_entropy_J_per_K"], entropy)
                    close(state["properties"]["entropy_J_per_K"], entropy)
                    if key == "tp_result":
                        close(state["pressure_Pa"], 300000)
                    else:
                        close(state["properties"]["ideal_gas_volume_m3"], 1)
                    assert amounts["NaCl(c)"] > 1 and amounts["Na(c)"] == 0
                    for name, n in expected.items():
                        assert math.isclose(amounts[name], n, rel_tol=3e-6, abs_tol=1e-12), (name, amounts[name], n)


def check_inverse_chlorides(exe, records):
    mix, elements = EARTH_SALTS[2]
    for mode in ("Noion", "Ion"):
        for coord, energy, key in (("P=.1", "I", "tp_result"), ("V=1", "U", "tv_result")):
            prefix = f"<{mode}>{coord},"
            direct = invoke(exe, f"{prefix}T=1400,{mix};")
            point, = direct["points"]
            ref = check_point(direct, point, 1400, elements, mode == "Ion", records)
            eq = point["result"]
            props = eq["properties"]
            value = props["enthalpy_J"]
            if energy == "U":
                value -= eq["pressure_Pa"] * props["ideal_gas_volume_m3"]
            for name, target in ((energy, value), ("S", props["entropy_J_per_K"])):
                job = f"{prefix}{name}={target/1000:.17g},{mix};"
                inverse = invoke(exe, job, "--t-min", "1300", "--t-max", "1450")
                assert inverse["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
                pt, = inverse["points"]
                actual = check_point(inverse, pt, 1400, elements, mode == "Ion", records, result_key=key)
                for species, amount in ref.items():
                    assert math.isclose(actual[species], amount, rel_tol=3e-6, abs_tol=1e-12), (job, species)


def check_fixed_lithium(exe, data):
    # Li+ exists only in the installed catalog. It contributes to both the
    # elemental and charge balances, but is not a free product.
    free = {"Li", "Li2", "Li(c)", "Li2+", "Li3+", "Ar", "Ar+", "e-"}
    expected = free | {"Li+"}

    def checked_state(doc, key=None):
        info = doc["thermodynamic_data"]
        assert doc["status"] == "partial" and info["local_astra_catalog_source"] == "ASTRA.BAS"
        assert info["kind"] == "local_astra_bas_unverified"
        assert info["source_standard_pressure_Pa"] == 101325
        assert info["implicit_electron"]["source"] == "ASTRA.4/pc"
        if sys.platform == "win32":
            assert info["local_astra_catalog_sha256"] == hashlib.sha256(data).hexdigest()
        fixed, = doc["fixed_species"]
        assert fixed["input"] == "+1*Li" and fixed["resolved"] == "Li+" and fixed["amount_mol_per_kg"] == .01
        point, = doc["points"]
        assert point["status"] == "ok", point.get("error")
        assert set(point["candidates"]) == free and len(point["candidates"]) == len(free)
        fits = point["thermodynamic_data"]["species"]
        assert len(fits) == len(expected)
        assert {r["species"]: r["source"] for r in fits} == {
            name: "ASTRA.4/pc" if name == "e-" else "ASTRA.BAS" for name in expected}
        state = point["result"][key] if key else point["result"]
        assert state["ionized"] and abs(state["temperature_K"] - 2000) < .0003
        amounts = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
        assert amounts.keys() == expected and len(state["species"]) == len(expected)
        assert amounts["Li+"] == .01 and amounts["e-"] > 0
        for sp in state["species"]:
            assert sp["charge"] == (-1 if sp["name"] == "e-" else int(sp["name"].endswith("+")))
        close(sum(n for name, n in amounts.items() if name.endswith("+")), amounts["e-"])
        for atom in ("Li", "Ar"):
            close(sum(n * ATOMS.get(name, {}).get(atom, 0) for name, n in amounts.items()),
                  doc["input"]["element_moles"][atom])
        return state

    for coord, axis, key in (("P=.1", "I", "tp_result"), ("V=1", "U", "tv_result")):
        job = f"<Ion>{coord},T=2000,[Li]=1,[Ar]=5,FIX=+1*Li-.01;"
        state = checked_state(invoke(exe, job))
        target = state["properties"]["enthalpy_J"]
        if axis == "U":
            target -= state["pressure_Pa"] * state["properties"]["ideal_gas_volume_m3"]
        inverse = invoke(exe, job.replace("T=2000", f"{axis}={target/1000:.17g}"),
                         "--t-min", "1800", "--t-max", "2200")
        solved = checked_state(inverse, key)
        if axis == "U":
            close(solved["properties"]["ideal_gas_volume_m3"], 1)
        else:
            close(solved["pressure_Pa"], 100000)
        invoke(exe, job[:-1] + ",DEL=+1*Li;", expected=2, error_text=b"also excluded")


def check_fixed_charge_pair(exe):
    # The catalog has no Cl+. With equal fixed Ar+ and Cl- amounts,
    # the only remaining negative carrier, e-, is exactly zero.
    for coord, param, key in (("P=.1", "I", "tp_result"), ("V=1", "U", "tv_result")):
        job = f"<Ion>{coord},T=2000,[Cl]=1,[Ar]=5,FIX=+1*Ar-.01,-1*Cl-.01;"

        def verify(doc, nested=None):
            assert doc["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
            point, = doc["points"]
            assert point["status"] == "ok" and set(point["candidates"]) == {"Cl", "Cl2", "Ar", "e-"}
            state = point["result"][nested] if nested else point["result"]
            assert state["ionized"] and state["charge_residual_mol"] == 0
            n = {item["name"]: item["amount_mol"] for item in state["species"]}
            assert n["Ar+"] == n["Cl-"] == .01 and n["e-"] == 0
            close(n["Cl"] + 2*n["Cl2"] + .01, doc["input"]["element_moles"]["Cl"])
            close(n["Ar"] + .01, doc["input"]["element_moles"]["Ar"])
            assert abs(state["temperature_K"] - 2000) < .001
            return state

        state = verify(invoke(exe, job))
        props = state["properties"]
        energy = props["enthalpy_J"]
        if param == "U":
            energy -= state["pressure_Pa"] * props["ideal_gas_volume_m3"]
        for axis, value in ((param, energy), ("S", props["entropy_J_per_K"])):
            inverse = job.replace("T=2000", f"{axis}={value/1000:.17g}")
            verify(invoke(exe, inverse, "--t-min", "1800", "--t-max", "2200"), key)

    # Without Ar the installed set cannot balance fixed Cl-. Use one
    # complete NASA catalog for this job, including the missing cation.
    fallback = invoke(exe, "<Ion>P=.1,T=3000,[Cl]=1,FIX=-1*Cl-.01;", expected=0)
    assert "local_astra_catalog_source" not in fallback["thermodynamic_data"]
    assert any("ASTRA.BAS" in w and "NASA" in w for w in fallback["warnings"])
    assert "Cl+" in fallback["points"][0]["candidates"]


def check_nasa_salt(doc):
    assert doc["status"] == "complete" and doc["thermodynamic_data"]["kind"] == "NASA9_pinned"
    assert "local_astra_catalog_source" not in doc["thermodynamic_data"]
    point, = doc["points"]
    assert point["status"] == "ok" and {"NaCl", "Na2Cl2", "NaCl(L)"} <= set(point["candidates"])
    n = {s["name"]: s["amount_mol"] for s in point["result"]["species"]}
    assert n["NaCl"] > 3 and n["Na2Cl2"] > 0
    assert any("NaCl" in w and "NASA" in w and "DOSBox" in w for w in point["warnings"])
    assert not any("неполон" in w for w in point["warnings"])


def check_trace_balance(exe):
    # Stress the atom difference at less than 1e-18 mol free Na and Cl.
    # A test of the total atom amounts alone would accept any trace ratio.
    rows = """Na,300,6000,30,5,0,0,0,0,0,1000;
              Cl,300,6000,30,5,0,0,0,0,0,1000;
              NaCl,300,6000,42,5,0,0,0,0,0,-180000;
              K*NaCl,300,6000,55,5,0,0,0,0,0,-180000;
              Ar,300,6000,50,5,0,0,0,0,0,0;
              ENDEND"""
    for coord in ("P=.1", "V=1"):
        doc = invoke(exe, f"<Noion<Inbibl>{coord},T=1000,(50%NaCl),(50%Ar);\n{rows}")
        point, = doc["points"]
        assert point["status"] == "ok", point
        n = {s["name"]: s["amount_mol"] for s in point["result"]["species"]}
        assert 0 < n["Na"] < 1e-18 and abs(math.log(n["Na"]/n["Cl"])) < 1e-9
        assert n["NaCl(c)"] > 8 and n["NaCl"] > 0
        close(sum(n[k] for k in ("Na", "NaCl", "NaCl(c)")), 500 / (22.98976928 + 35.453))

        # Mg and Ca lie on opposite sides of Cl in the element array.
        # The free atoms must retain a 1:2 ratio even when both trace
        # amounts are too small to affect the bulk salt balance.
        def dichloride(metal):
            return rows.replace("NaCl", metal + "Cl2").replace("Na,", metal + ",").replace("-180000", "-260000")

        for metal in ("Mg", "Ca"):
            salt = metal + "Cl2"
            fits = dichloride(metal)
            doc = invoke(exe, f"<Noion<Inbibl>{coord},T=1000,(50%{salt}),(50%Ar);\n{fits}")
            point, = doc["points"]
            assert point["status"] == "ok", point
            n = {s["name"]: s["amount_mol"] for s in point["result"]["species"]}
            assert 0 < n[metal] < 1e-16 and abs(math.log(2*n[metal] / n["Cl"])) < 1e-9
            assert n[salt + "(c)"] > 4 and n[salt] > 0

        # With both salts present, neither metal by itself balances chlorine.
        mixed = dichloride("Ca").replace("ENDEND", """Mg,300,6000,34,5,0,0,0,0,0,1000;
              MgCl2,300,6000,42,5,0,0,0,0,0,-260000;
              K*MgCl2,300,6000,52,5,0,0,0,0,0,-260000;
              ENDEND""")
        for chlorine, sign in (("4", 0), ("3.999999999999999", -1), ("4.000000000000002", 1)):
            job = f"<Noion<Inbibl>{coord},T=1000,[Ca]=1,[Mg]=1,[Cl]={chlorine},[Ar]=5;\n{mixed}"
            doc = invoke(exe, job)
            point, = doc["points"]
            assert point["status"] == "ok", point
            n = {s["name"]: s["amount_mol"] for s in point["result"]["species"]}
            assert n["CaCl2(c)"] > 2 and n["MgCl2(c)"] > 2
            feed = doc["input"]["element_moles"]
            excess = math.fsum((feed["Cl"], -2*feed["Ca"], -2*feed["Mg"]))
            assert (excess > 0) - (excess < 0) == sign
            left = n["Cl"] + max(0, -excess)
            right = 2*(n["Ca"] + n["Mg"]) + max(0, excess)
            assert 0 < left < 1e-14 and abs(math.log(left / right)) < 1e-9


def check_mx_source(exe, data):
    source = "<Noion>P=.45,T=1300,[K]=1,[Na]=1,MX1=k*K,k*Na;"
    bas = exe.parent / "ASTRA.BAS"
    for content in (None, b"truncated"):
        if content is not None:
            bas.write_bytes(content)
        doc = invoke(exe, source, expected=0)
        assert doc["thermodynamic_data"]["kind"] == "NASA9_pinned"
        assert any("ASTRA.BAS" in w and "NASA" in w for w in doc["warnings"])
        assert "local_astra_catalog_source" not in doc["thermodynamic_data"]
    bas.write_bytes(data)
    for job in (source, source.replace("P=.45", "V=.1"), source.replace("Noion", "Ion")):
        doc = invoke(exe, job)
        info = doc["thermodynamic_data"]
        assert info["local_astra_catalog_source"] == "ASTRA.BAS"
        if sys.platform == "win32":
            assert info["local_astra_catalog_sha256"] == hashlib.sha256(data).hexdigest()
        point, = doc["points"]
        assert point["status"] == "ok" and "NaK" in point["candidates"] and "KNa" not in point["candidates"]
        assert {a["name"] for a in point["result"]["species"] if a.get("solution_group") == "MX1"} == {"K(c)", "Na(c)"}
        if job.startswith("<Ion>"):
            assert info["kind"] == "local_astra_bas_unverified"
            assert info["implicit_electron"]["source"] == "ASTRA.4/pc"
            assert "pinned_nasa" not in info
            entries = point["thermodynamic_data"]["species"]
            assert all(x["source"] == ("ASTRA.4/pc" if x["species"] == "e-" else "ASTRA.BAS") for x in entries)
        else:
            assert info["kind"] == "local_astra_bas_unverified"
            assert {x["species"] for x in point["astra_intervals"]} == set(point["candidates"])
    # Synthetic alkali rows are valid for MX but cannot be used to
    # extrapolate the high-temperature BAS polynomial in NoSol.
    for mode in ("Ion", "Noion"):
        job = f"<{mode}<NoSol>V=1,U=3000,(N0%K),(N9%Na),N0=20,50,N9=80,50;"
        fallback = invoke(exe, job, expected=0)
        assert fallback["thermodynamic_data"]["kind"] == "transformed_NASA9_pinned"
        assert any("ASTRA.BAS" in w and "NASA" in w for w in fallback["warnings"])
        assert "local_astra_catalog_source" not in fallback["thermodynamic_data"]
        for p, expected_t in zip(fallback["points"], (1214.28, 1176.62), strict=True):
            assert p["status"] == "ok" and abs(p["result"]["tv_result"]["temperature_K"]-expected_t) < .02
    # The ambiguous Na phase at the second point must not displace
    # the installed fits or their individual sources at 1300 K.
    for mode in ("Noion", "Ion"):
        job = source.replace("Noion", mode)
        single, = invoke(exe, job)["points"]
        series = invoke(exe, job.replace("1300", "1300,371.01"))
        assert series["thermodynamic_data"]["kind"] == "mixed_pinned_nasa_astra_unverified"
        first, last = series["points"]
        assert first["status"] == "ok" and first["result"] == single["result"]
        assert "Na(c)" in first["candidates"] and "Na(L)" not in first["candidates"]
        assert first["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
        if mode == "Ion":
            assert first["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"
            assert series["thermodynamic_data"]["implicit_electron"]["source"] == "ASTRA.4/pc"
            assert first["thermodynamic_data"]["species"] == single["thermodynamic_data"]["species"]
        else:
            assert first["astra_intervals"] == single["astra_intervals"]
        assert last["thermodynamic_data"]["kind"] == "NASA9_pinned"
        assert any("NASA" in w and "фазу" in w for w in last["warnings"])
        assert last["status"] == "error" and "ambiguous" in last["error"]
    # DEL names retain atom order. K1Na resolves only in the NASA catalog.
    for symbol, installed in (("K1Na", False), ("NaK", True), ("+1*K", True)):
        text = source.replace("MX1=", f"DEL={symbol},MX1=")
        doc = invoke(exe, text, expected=3 if installed else 0)
        assert ("local_astra_catalog_source" in doc["thermodynamic_data"]) == installed
        assert doc["points"][0]["status"] == "ok"
        if not installed:
            assert "KNa" not in doc["points"][0]["candidates"]
            assert any("NASA" in w and "DEL" in w for w in doc["warnings"])
    # K and Na remain liquid on both sides of the synthetic 1500 K
    # table join. Search the installed data without a NASA substitution.
    limits = ("--t-min", "1490", "--t-max", "1510")
    for mode in ("Noion", "Ion"):
        for temperature in (1495, 1500, 1505):
            direct_job = source.replace("Noion", mode).replace("1300", str(temperature))
            direct = invoke(exe, direct_job)["points"][0]["result"]
            target = direct["properties"]["enthalpy_J"]/1000
            inverse = invoke(exe, direct_job.replace(f"T={temperature}", f"I={target:.17g}"), *limits)
            assert inverse["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
            assert not any("Для всего задания" in w for w in inverse["warnings"])
            state = inverse["points"][0]["result"]["tp_result"]
            close(state["temperature_K"], temperature)
            assert {a["name"] for a in state["species"] if a.get("solution_group") == "MX1"} == {"K(c)", "Na(c)"}
    # Without the installed catalog, solutions still use the NASA data.
    bas.unlink()
    direct = invoke(exe, source.replace("1300", "1500"), expected=0)
    target = direct["points"][0]["result"]["properties"]["enthalpy_J"]/1000
    inverse = invoke(exe, source.replace("T=1300", f"I={target:.15g}"), *limits, expected=0)
    assert inverse["thermodynamic_data"]["kind"] == "NASA9_pinned"
    close(inverse["points"][0]["result"]["tp_result"]["temperature_K"], 1500)
    bas.write_bytes(data)
    explicit = invoke(exe, source, "--candidates", "K,Na,K2,Na2,KNa,K(L),Na(L)", expected=0)
    assert explicit["thermodynamic_data"]["kind"] == "NASA9_pinned"
    assert not any("ASTRA.BAS" in w for w in explicit["warnings"])


def check_incomp_inactive_del(exe):
    # The installed NaCl(c) must remain distinct from NASA's phase fits.
    # An unrelated DEL must not switch this row away
    # from BAS when it is run separately from the nitrogen composition.
    table = ";\nAr,300,6000,50,5,0,0,0,0,0,0;\nEND"
    for axis in ("P=.1", "V=1"):
        prefix = f"<Noion<Incomp>{axis},T=1000,"
        grid = invoke(exe, prefix + "(N0%N2),(N1%NaCl),(80%Ar),N0=20,0,N1=0,20,DEL=N2" + table)
        nitrogen, salt = grid["points"]
        assert nitrogen["status"] == "ok" and "N2" not in nitrogen["candidates"]
        single = invoke(exe, prefix + SALT + ",DEL=N2" + table)
        assert single["excluded_species"] == grid["excluded_species"] == [{"input": "N2", "resolved": "N2"}]
        reference, = invoke(exe, prefix + SALT + table)["points"]
        for point in (salt, single["points"][0]):
            assert point["status"] == "ok" and point["incomp_base"] == "ASTRA.BAS"
            assert {"NaCl", "NaCl(c)"} <= set(point["candidates"]) == set(reference["candidates"])
            close(point["result"]["properties"]["enthalpy_J"], reference["result"]["properties"]["enthalpy_J"])
        argon = invoke(exe, prefix + "(100%Ar),DEL=K*NaCl" + table)
        assert argon["excluded_species"] == [{"input": "K*NaCl", "resolved": "NaCl(c)"}]
        assert argon["points"][0]["status"] == "ok" and argon["points"][0]["candidates"] == ["Ar"]


def check_nasa_inverse_warnings(exe):
    mix = "(45%K1Cl),(45%NaCl),(10%Ar)"
    for mode,groups in (("", ""), ("<NoSol", ""), ("", ",MX1=K*K1Cl,K*NaCl")):
        def source(conditions):
            return f"<Noion{mode}>{conditions},{mix}{groups};"
        direct, = invoke(exe,source("P=.1,T=1500"),expected=0)["points"]
        props = direct["result"]["properties"]
        volume = props["ideal_gas_volume_m3"]
        h = props["enthalpy_J"]/1000
        entropy = props["entropy_J_per_K"]/1000
        for condition in (f"P=.1,I={h:.17g}", f"P=.1,S={entropy:.17g}",
                          f"V={volume:.17g},U={h-100*volume:.17g}", f"V={volume:.17g},S={entropy:.17g}"):
            point, = invoke(exe,source(condition),"--t-min","1400","--t-max","1600",expected=0)["points"]
            assert point["status"]=="ok"
            assert sum(all(name in w for name in ("NASA","DOSBox","NaKCl2","Na3Cl3"))
                       for w in point.get("warnings",[]))==1, (condition,point.get("warnings",[]))


def check_install(exe):
    check_trace_balance(exe)
    check_nasa_inverse_warnings(exe)
    bas = exe.parent / "ASTRA.BAS"
    plain = f"<Noion>P=.1,T=2500,{SALT};"
    ion = plain.replace("<Noion>", "<Ion>")
    for job in (plain, ion):
        check_nasa_salt(invoke(exe, job, expected=0))
        report = invoke(exe, job, "--dos-output", expected=0)
        assert any("NaCl" in line and "NASA" in line and "DOSBox" in line for line in report.splitlines())

    for coord in ("P=.1", "V=1"):
        salts = f"<Noion>{coord},T=850,1500,(55%K1Cl),(35%NaCl),(10%Ar),DEL=K,Na,Cl,Cl2;"
        solid, liquid = invoke(exe, salts, expected=0)["points"]
        for point, phase in ((solid, "(cr)"), (liquid, "(L)")):
            assert point["status"] == "ok"
            assert {"KCl", "K2Cl2", "KCl"+phase, "NaCl", "Na2Cl2", "NaCl"+phase} <= set(point["candidates"])
            assert any("NaKCl2" in w and "DOSBox" in w for w in point["warnings"])

    calcium_job = f"<Noion>P=.1,T=1500,{EARTH_SALTS[0][0]};"
    fallback = invoke(exe, calcium_job)
    assert fallback["status"] == "partial" and fallback["thermodynamic_data"]["kind"] == "NASA9_pinned"
    point, = fallback["points"]
    assert point["status"] == "ok" and {"CaCl2", "CaCl"}.isdisjoint(point["candidates"])
    warnings = " ".join(point["warnings"])
    assert "неполон" in warnings and "CaCl2" in warnings and re.search(r"\bCaCl\b", warnings), warnings

    data, records = fixture()
    check_mx_source(exe, data)
    bas.write_bytes(data)
    check_incomp_inactive_del(exe)
    check_fixed_lithium(exe, data)
    check_fixed_charge_pair(exe)
    check_condensed_entropy(exe, records)
    check_inverse_chlorides(exe, records)
    # This BAS subset has chloride but no positive ion of chlorine.
    # A missing carrier must not be interpreted as a stable condensate.
    for axis in ("P=.1", "V=1"):
        chlorine = f"{axis},T=1000,2000,[Cl]=1;"
        for mode in ("<Ion>", ""):
            doc = invoke(exe, mode + chlorine)
            assert doc["status"] == "failed" and len(doc["points"]) == 2
            assert all("нет положительного иона" in p["error"] for p in doc["points"])
        neutral = invoke(exe, "<Noion>" + chlorine)
        assert all(p["status"] == "ok" and set(p["candidates"]) == {"Cl", "Cl2"}
                   for p in neutral["points"])
    for mode in ("Noion", "Ion"):
        ionized = mode == "Ion"
        for coord in ("P=.1", "V=1"):
            for mix, elements in ((SALT, {"Na", "Cl", "Ar"}), (MIXED, ALKALI_MIX), *NITROGEN_SALTS, *EARTH_SALTS):
                temps = (1500, 1501, 2450, 2451, 2500) if elements & {"N", "Ca", "Mg"} else (1500, 1501, 2500)
                doc = invoke(exe, f"<{mode}>{coord},T={','.join(map(str, temps))},{mix};")
                info = doc["thermodynamic_data"]
                assert doc["status"] == "partial" and info.get("local_astra_catalog_source") == "ASTRA.BAS", (
                    mode, coord, mix, info["kind"], doc["warnings"])
                assert info["kind"] == "local_astra_bas_unverified"
                if sys.platform == "win32":
                    assert info["local_astra_catalog_sha256"] == hashlib.sha256(data).hexdigest()
                assert len(doc["points"]) == len(temps)
                for point, t in zip(doc["points"], temps):
                    amounts = check_point(doc, point, t, elements, ionized, records)
                    if coord == "V=1":
                        close(point["result"]["properties"]["ideal_gas_volume_m3"], 1)
                    else:
                        close(point["result"]["pressure_Pa"], 100000)
                    if not ionized and "N" not in elements and "Na" in elements:
                        assert amounts["NaCl(c)"] > 0
                    if not ionized:
                        for metal in elements & {"Ca", "Mg"}:
                            assert amounts[metal + "Cl2(c)"] > 0 and amounts[metal + "(c)"] == 0
                    if "Li3N(c)" in amounts:
                        if ionized and coord == "P=.1":
                            assert amounts["Li3N(c)"] == 0
                        else:
                            assert amounts["Li3N(c)"] > 0.5

    # A missing condensed interval invalidates only mixtures containing Mg and Cl.
    bad = bytearray(data)
    struct.pack_into("<I", bad, offset(records["MgCl2(c)"][-1][0], 18), 0)
    bas.write_bytes(bad)
    mixed = f"<Noion>P=.1,T=1500,{EARTH_SALTS[2][0]};"
    assert "MgCl2(c)" in invoke(exe, mixed, expected=2)
    calcium = invoke(exe, calcium_job)
    assert calcium["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"

    # Even the unused second approximation of CaCl+ must be complete.
    bad = bytearray(data)
    struct.pack_into("<I", bad, offset(records["CaCl+"][-1][0], 18), 0)
    bas.write_bytes(bad)
    fallback = invoke(exe, calcium_job.replace("<Noion>", "<Ion>"))
    assert fallback["thermodynamic_data"]["kind"] == "NASA9_pinned"
    assert any("ASTRA.BAS" in w and "CaCl+" in w for w in fallback["warnings"])
    assert invoke(exe, calcium_job)["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"

    # A missing cross-compound must only invalidate mixtures containing both atoms.
    bad = bytearray(data)
    struct.pack_into("<I", bad, offset(records["NaN"][0][0], 18), 0)
    bas.write_bytes(bad)
    with_n = f"<Noion>P=.1,T=1500,{NITROGEN_SALTS[0][0]};"
    assert "NaN" in invoke(exe, with_n, expected=2)
    assert invoke(exe, plain)["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"
    for mode in ("Noion", "Ion"):
        # Na and N occur in separate points. Neither one needs NaN.
        job = f"<{mode}>P=.1,T=1500,(N0%NaCl),(N1%N2),(10%K1Cl),(70%Ar),N0=20,0,N1=0,20;"
        doc = invoke(exe, job)
        assert len(doc["points"]) == 2
        for point, symbol in zip(doc["points"], ("Na", "N")):
            check_point(doc, point, 1500, {symbol, "K", "Cl", "Ar"}, mode == "Ion", records)

    # A hole after the first condensed interval invalidates even a point below it.
    bad = bytearray(data)
    struct.pack_into("<f", bad, offset(records["Li3N(c)"][1][0], 0), 1501)
    bas.write_bytes(bad)
    assert "Li3N(c)" in invoke(exe, f"<Noion>V=1,T=1400,{NITROGEN_SALTS[1][0]};", expected=2)

    # A missing N2+ row must invalidate the ion catalog alone.
    bad = bytearray(data)
    struct.pack_into("<I", bad, offset(records["N2+"][-1][0], 18), 0)
    bas.write_bytes(bad)
    fallback = invoke(exe, f"<Ion>P=.1,T=2500,{NITROGEN_SALTS[0][0]};", expected=0)
    check_nasa_salt(fallback)
    assert any("ASTRA.BAS" in w and "N2+" in w for w in fallback["warnings"])
    assert invoke(exe, with_n)["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"

    # A joint salt is mandatory only if both metals occur in the same point.
    bad = bytearray(data)
    struct.pack_into("<I", bad, offset(records["NaKCl2"][0][0], 18), 0)
    bas.write_bytes(bad)
    assert "NaKCl2" in invoke(exe, f"<Noion>P=.1,T=2500,{MIXED};", expected=2)
    for mode in ("Noion", "Ion"):
        job = f"<{mode}>P=.1,T=2500,(N0%NaCl),(N1%K1Cl),(80%Ar),N0=20,0,N1=0,20;"
        doc = invoke(exe, job)
        assert len(doc["points"]) == 2
        for point, metal in zip(doc["points"], ("Na", "K")):
            check_point(doc, point, 2500, {metal, "Cl", "Ar"}, mode == "Ion", records)

    bad = bytearray(data)
    struct.pack_into("<I", bad, offset(records["NaCl(c)"][-1][0], 18), 0)
    bas.write_bytes(bad)
    assert "NaCl(c)" in invoke(exe, plain, expected=2)

    # Even though only the first Na+ fit is used, the second is required.
    bad = bytearray(data)
    struct.pack_into("<I", bad, offset(records["Na+"][-1][0], 18), 0)
    bas.write_bytes(bad)
    fallback = invoke(exe, ion, expected=0)
    check_nasa_salt(fallback)
    assert any("ASTRA.BAS" in w and "Na+" in w for w in fallback["warnings"])
    assert invoke(exe, plain)["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"


if sys.platform.startswith(("win", "linux")):
    with tempfile.TemporaryDirectory(prefix="ethermo-salt-") as directory:
        check_install(Path(shutil.copy2(Path(sys.argv[1]).resolve(), directory)))
    print("ASTRA chloride catalog checks passed")
