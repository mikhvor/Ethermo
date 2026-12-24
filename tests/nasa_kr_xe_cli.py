"""Exercise the neutral and single-ion Kr/Xe NASA models through the public CLI."""
import hashlib
import json
import math
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path


exe = sys.argv[1]
R = 8.31446261815324
M = {"He": 4.002602, "Ar": 39.948, "Kr": 83.8, "Xe": 131.293}
chon = ["C", "H", "O", "N"]


def run(*args, expected=0):
    p = subprocess.run([exe, *args], capture_output=True)
    assert p.returncode == expected, (args, p.returncode, p.stdout, p.stderr)
    return json.loads(p.stdout.decode("utf-8"))


def close(actual, expected):
    assert math.isclose(actual, expected, rel_tol=2e-8, abs_tol=1e-10), (actual, expected)


def missing_dimer(point):
    return any("Xe2" in w and "Incomp" in w for w in point.get("warnings", []))


catalog = {s["id"]: s for s in run("--catalog")["species"]}
for symbol in ("Kr", "Xe"):
    for charge, name, minimum in ((0, symbol, 300), (1, symbol+"+", 298.15)):
        record = catalog[name]
        assert record["phase"] == "gas" and record["charge"] == charge
        assert list(record["atoms"]) == [*chon, symbol] and record["atoms"][symbol] == 1
        assert record["intervals_K"] == [[minimum, 1000], [1000, 6000], [6000, 20000]]
        assert record["origin"] == "NASA9_pinned"

with tempfile.TemporaryDirectory() as tmp:
    source = Path(tmp) / "noble.inp"

    def dos(text, *args, expected=0):
        source.write_text(text, encoding="ascii")
        return run("--dos-file", str(source), *args, expected=expected)

    def report(text, *args, expected=0):
        source.write_text(text, encoding="ascii")
        proc = subprocess.run([exe, "--dos-file", str(source), "--dos-output", *args], capture_output=True)
        assert proc.returncode == expected, (proc.returncode, proc.stderr)
        return proc.stdout.decode("utf-8")

    # Original ASTRA reports for pure Kr and the 50/50 He/Kr mixture at 300 and 1000 K.
    # Xe-bearing ASTRA reports include Xe2, which has no record in this NASA catalog.
    dos_kr = {
        100: ({"Kr": 11.9332}, (.459127, 174.09), (.297656, .992199, .148832, .496101)),
        50: ({"He": 124.919, "Kr": 5.96659}, (5.01812, 1909.43), (3.26465, 10.8826, 1.63246, 5.44135)),
    }
    for fractions in ({"Kr": 100}, {"Xe": 100}, {"He": 50, "Kr": 50}, {"Ar": 50, "Xe": 50}):
        # A DOS job uses one kg. A regular CLI request takes the mole inventory directly.
        n = {name: 10*percent/M[name] for name, percent in fractions.items()}
        components = ",".join(f"({percent}%{name})" for name, percent in fractions.items())
        has_xe = "Xe" in fractions
        job = dos(f"<Noion>P=.1,.2,T=300,1000,6000,20000,{components};", expected=3 if has_xe else 0)
        assert job["status"] == ("partial" if has_xe else "complete") and len(job["points"]) == 8
        assert list(job["input"]["element_moles"]) == [*chon, *fractions]
        for i, point in enumerate(job["points"]):
            p = (100000, 200000)[i//4]
            t = (300, 1000, 6000, 20000)[i%4]
            assert point["status"] == "ok" and point["parameters"] == {"P": p/1e6, "T": t}
            assert missing_dimer(point) == has_xe
            assert set(point["candidates"]) == set(fractions)
            state = point["result"]
            direct_args = [arg for name, moles in n.items() for arg in ("--element", f"{name}={moles:.17g}")]
            direct = run("--pressure-pa", str(p), "--temperature", str(t), *direct_args)
            for result in (direct, state):
                assert result["temperature_K"] == t and result["pressure_Pa"] == p
                assert list(result["element_residuals_mol"]) == [*chon, *fractions]
                assert {row["name"] for row in result["species"]} == set(fractions)
                for row in result["species"]:
                    assert row["phase"] == "gas" and "charge" not in row
                    close(row["amount_mol"], n[row["name"]])
                close(result["properties"]["ideal_gas_volume_m3"], sum(n.values())*R*t/p)
            if "Kr" in fractions and t in (300, 1000):
                amounts, enthalpies, volumes = dos_kr[fractions["Kr"]]
                for row in state["species"]:
                    assert abs(row["amount_mol"] - amounts[row["name"]]) < .0005
                assert abs(state["properties"]["enthalpy_J"]/1000 - enthalpies[i%4]) < .05
                assert abs(state["properties"]["ideal_gas_volume_m3"] - volumes[2*(i//4) + i%4]) < .0003

    for symbol in ("Kr", "Xe"):
        has_xe = symbol == "Xe"
        ordinary = f"<Noion>P=.1,T=1000,[{symbol}]=1;"
        explicit = dos(ordinary, "--candidates", symbol)
        assert explicit["status"] == "complete" and not missing_dimer(explicit["points"][0])
        assert "Xe2" not in report(ordinary, "--candidates", symbol)
        automatic = dos(ordinary, expected=3 if has_xe else 0)["points"][0]
        assert automatic["result"] == explicit["points"][0]["result"] and missing_dimer(automatic) == has_xe
        # NoSol changes condensed phases only. Its copied NASA gases still
        # lack Xe2, which DOSBox lists with and without NoSol.
        for mode in ("Noion", "Ion"):
            source_job = f"<{mode}>P=.1,T=1000,1500,3000,[{symbol}]=1;"
            no_sol = source_job.replace(">", "<NoSol>")
            expected = 3 if has_xe else 0
            reference = dos(source_job, expected=expected)
            transformed = dos(no_sol, expected=expected)
            assert transformed["status"] == reference["status"]
            assert len(transformed["points"]) == 3
            for point, original in zip(transformed["points"], reference["points"]):
                assert point["status"] == "ok" and point["candidates"] == original["candidates"]
                assert point["result"] == original["result"]
                warnings = [w for w in point.get("warnings", []) if "Xe2" in w]
                assert len(warnings) == int(has_xe)
                assert all("NoSol" in w and "NASA" in w and "Incomp" not in w for w in warnings)
            assert ("Xe2" in report(no_sol, expected=expected)) == has_xe
        outside = dos(f"<Noion>P=.1,T=299,300,20000,20001,[{symbol}]=1;", expected=3)
        assert [pt["status"] for pt in outside["points"]] == ["error", "ok", "ok", "error"]
        assert all("result" not in outside["points"][i] for i in (0, 3))
        assert not any(missing_dimer(outside["points"][i]) for i in (0, 3))

        # At 1 bar the degree of ionization for X = X+ + e- is
        # sqrt(Kp/(1+Kp)). Kp was computed independently from the pinned
        # three NASA9 Gibbs functions at 10000 K.
        kp = {"Kr": .0028881014387710305, "Xe": .022779969339942845}[symbol]
        alpha = math.sqrt(kp/(1+kp))
        total = 1000/M[symbol]
        job = dos(f"P=.1,T=10000,[{symbol}]=1;", expected=3 if has_xe else 0)
        point = job["points"][0]
        assert job["input"]["ionized"] and set(point["candidates"]) == {symbol, symbol+"+", "e-"}
        assert job["status"] == ("partial" if has_xe else "complete") and point["status"] == "ok"
        assert missing_dimer(point) == has_xe
        state = point["result"]
        species = {s["name"]: s for s in state["species"]}
        assert species[symbol]["charge"] == 0 and species[symbol+"+"]["charge"] == 1 and species["e-"]["charge"] == -1
        close(species[symbol]["amount_mol"], (1-alpha)*total)
        close(species[symbol+"+"]["amount_mol"], alpha*total)
        close(species["e-"]["amount_mol"], alpha*total)
        close(state["properties"]["ideal_gas_volume_m3"], (1+alpha)*total*R*10000/100000)

    varying = "<Noion>P=.1,T=1000,(N0%Kr),(N1%Xe),N0=100,40,100,N1=0,60,0;"
    mixed = dos(varying, expected=3)
    assert mixed["status"] == "partial" and len(mixed["points"]) == 3
    assert [set(p["candidates"]) for p in mixed["points"]] == [{"Kr"}, {"Kr", "Xe"}, {"Kr"}]
    assert all(p["status"] == "ok" and p["result"] for p in mixed["points"])
    assert [missing_dimer(p) for p in mixed["points"]] == [False, True, False]
    text = report(varying, expected=3)
    chunks = text.split("\nТочка ")[1:]
    assert len(chunks) == 3 and ["Xe2" in chunk for chunk in chunks] == [False, True, False]

    custom = ("<Noion<Incomp>P=.1,T=1000,1400,1800,[Xe]=1;\n"
              "Xe2,300,1200,60,7,0,0,0,0,0,2000;\nXe2,1600,2000,60,7,0,0,0,0,0,2000;\nEND")
    overlay = dos(custom, expected=3)
    assert overlay["status"] == "partial" and len(overlay["points"]) == 3
    for i, point in enumerate(overlay["points"]):
        covered = i != 1
        assert point["status"] == "ok" and missing_dimer(point) == (not covered)
        assert ("Xe2" in point["candidates"]) == covered
        assert ("Xe2" in {s["name"] for s in point["result"]["species"]}) == covered
    uppercase = dos(custom.replace("Xe2,", "XE2,"), expected=3)["points"]
    assert ["XE2" in p["candidates"] for p in uppercase] == [True, False, True]
    assert [missing_dimer(p) for p in uppercase] == [False, True, False]

    # A complete Inbibl catalog specifies the user's entire species list.
    full = "<Noion<Inbibl>P=.1,T=1000,[Xe]=1;\nXe,300,6000,40,5,0,0,0,0,0,0;\nENDEND"
    inbibl = dos(full, expected=3)
    assert inbibl["status"] == "partial" and inbibl["points"][0]["status"] == "ok"
    assert inbibl["points"][0]["candidates"] == ["Xe"] and not missing_dimer(inbibl["points"][0])
    assert "Xe2" not in report(full, expected=3)

    # Keep the prior CLI's candidate order, sparse element keys and 1 kg results.
    for components, names, elements, enthalpy in (
        ("(40%He),(60%Ar)", ["Ar", "He"], [*chon, "He", "Ar"], 1677044.325731083),
        ("(100%H2O)", ["O2", "H2", "H2O", "H", "O", "OH", "O3", "H2O2", "HO2"], chon, -11979906.03704446),
    ):
        job = dos(f"<Noion>P=.1,T=1000,{components};")
        point = job["points"][0]
        assert point["candidates"] == names and list(job["input"]["element_moles"]) == elements
        assert list(point["result"]["element_residuals_mol"]) == elements
        close(point["result"]["properties"]["enthalpy_J"], enthalpy)

def check_ion_bas(invoke, gas_row, synthetic, bas, baseline):
    # Artificial coefficients keep this test independent of the user's ASTRA.BAS.
    gas_row(40, 302000000, 101000000, low=700, high=1300, constant_cp=True)
    gas_row(41, 354000000, 101000000, low=300, high=1500, constant_cp=True)
    gas_row(42, 354000000, 101000000, low=1500, high=6000, constant_cp=True)
    struct.pack_into("<f", synthetic, 9 * 176 + 40 * 4, 48000)
    struct.pack_into("<f", synthetic, 9 * 176 + 41 * 4, 42000)
    struct.pack_into("<f", synthetic, 9 * 176 + 42 * 4, 43000)
    bas.write_bytes(synthetic)
    job = "P=.1,T=500,1000,1500,[He]=1;"
    automatic = invoke(job, expected=3)
    explicit = invoke("<Ion>"+job, expected=3)
    assert automatic["points"] == explicit["points"]
    info = automatic["thermodynamic_data"]
    assert info["kind"] == "mixed_pinned_nasa_astra_unverified" and info["local_astra_catalog_source"] == "ASTRA.BAS"
    if sys.platform == "win32":
        assert info["local_astra_catalog_sha256"] == hashlib.sha256(synthetic).hexdigest()
    assert info["pinned_nasa"]["sha256"] == baseline["thermodynamic_data"]["upstream_sha256"]
    assert len(automatic["points"]) == 3
    for i, point in enumerate(automatic["points"]):
        assert point["status"] == "ok" and set(point["candidates"]) == {"He", "He+", "e-"}
        records = {r["species"]: r["source"] for r in point["thermodynamic_data"]["species"]}
        if i != 1:
            assert point["thermodynamic_data"]["kind"] == "NASA9_pinned"
            assert set(records.values()) == {"NASA9_pinned"}
            assert point["result"] == baseline["points"][i]["result"]
            continue
        assert point["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"
        assert records == {"He": "ASTRA.BAS", "He+": "ASTRA.BAS", "e-": "ASTRA.4/pc"}
        amounts = {s["name"]: s["amount_mol"] for s in point["result"]["species"]}
        close(amounts["He+"], amounts["e-"])
        close(amounts["He"]+amounts["He+"], automatic["input"]["element_moles"]["He"])
    outside = invoke("P=.1,T=500,[He]=1;", expected=0)
    assert outside["thermodynamic_data"] == baseline["thermodynamic_data"]
    assert outside["points"][0]["result"] == baseline["points"][0]["result"]
    # Raising the local ion enthalpy must reduce ionization in the actual solution.
    struct.pack_into("<f", synthetic, 9 * 176 + 40 * 4, 51000)
    bas.write_bytes(synthetic)
    changed = invoke("P=.1,T=1000,[He]=1;", expected=3)["points"][0]
    changed_ion = next(s["amount_mol"] for s in changed["result"]["species"] if s["name"]=="He+")
    assert 0 < changed_ion < amounts["He+"]
    xe = invoke("P=.1,T=1500,1500.01,[Xe]=1;", expected=3)
    for i, point in enumerate(xe["points"]):
        assert point["status"] == "ok" and set(point["candidates"]) == {"Xe","Xe2","Xe+","e-"}
        records = {r["species"]: r for r in point["thermodynamic_data"]["species"]}
        for name in ("Xe2","Xe+"):
            assert records[name]["source"] == "ASTRA.BAS"
            assert (records[name]["minimum_K"],records[name]["maximum_K"]) == ((300,1500) if i==0 else (1500,6000))


def check_nasa_overlay(doc, baseline):
    # An incomplete or unreadable BAS changes the diagnostics. In these controls
    # the active user rows and the resulting equilibrium must stay the same.
    assert doc["status"] == baseline["status"] == "partial"
    assert any("ASTRA.BAS" in w for w in doc["warnings"])
    assert any("NASA" in w and "отличаться" in w for w in doc["warnings"])
    info = doc["thermodynamic_data"]
    assert "incomp_bas_sha256" not in info
    assert info["kind"] == "mixed_pinned_nasa_astra_unverified"
    assert info["revision"] and len(info["upstream_sha256"]) == 64
    expected_info = dict(baseline["thermodynamic_data"])
    expected_info.pop("incomp_bas_sha256", None)
    if expected_info["kind"] == "user_supplied_astra_unverified":
        assert expected_info["revision"] is None and expected_info["upstream_sha256"] is None
        expected_info.update({k: info[k] for k in ("kind", "revision", "upstream_sha256")})
    assert info == expected_info
    assert len(doc["points"]) == len(baseline["points"])
    for point, expected in zip(doc["points"], baseline["points"]):
        assert point["incomp_base"] == "NASA9_pinned" and point["status"] == "ok"
        assert point == dict(expected, incomp_base="NASA9_pinned")


def check_mixed_overlay(invoke, local, bas):
    # Each composition must see its standalone source, even if BAS has no rows for F.
    nasa = ("NASA9_pinned", None, None)
    sources = {"Xe": ("local_astra_bas_unverified", "ASTRA.BAS", bas) if bas.exists() else nasa}
    candidates = {"He": {"He"}, "Xe": {"Xe", "Xe2"} if bas.exists() else {"Xe"}, "F": {"F", "F2"}}
    grids = []
    if local.exists():
        sources["He"] = ("user_supplied_astra_unverified" if bas.exists() else "mixed_pinned_nasa_astra_unverified",
                         "data/astra-incomp.txt", local)
        for first, second in (("Xe", "He"), ("He", "Xe")):
            grids.append(((first, second), f"(N0%{first}),(N1%{second}),N0=100,0,N1=0,100;"))
    if bas.exists():
        sources["F"] = nasa
        if local.exists():
            grids.append((("He", "Xe", "F"), "(N0%He),(N1%Xe),(N2%F),N0=100,0,0,N1=0,100,0,N2=0,0,100;"))
        else:
            grids.append((("Xe", "F"), "(N0%Xe),(N1%F),N0=100,0,N1=0,100;"))
    for axis in ("P=.1", "V=.5"):
        prefix = f"<Noion>{axis},T=1000,1600,"
        standalone = {}
        for symbol, (kind, source, _) in sources.items():
            expected = 3 if source or (symbol == "Xe" and axis == "P=.1") else 0
            doc = invoke(prefix + f"(100%{symbol});", expected=expected)
            assert doc["thermodynamic_data"]["kind"] == kind
            standalone[symbol] = doc["points"]
            assert len(standalone[symbol]) == 2
            for point in standalone[symbol]:
                assert point["status"] == "ok"
                assert set(point["candidates"]) == candidates[symbol]
                assert {r["name"] for r in point["result"]["species"]} == candidates[symbol]

        for order, composition in grids:
            grid = invoke(prefix + composition, expected=3)
            assert len(grid["points"]) == 2 * len(order)
            for i, point in enumerate(grid["points"]):
                symbol = order[i // 2]
                reference = standalone[symbol][i % 2]
                kind, source, path = sources[symbol]
                assert point["status"] == "ok", point
                assert point["candidates"] == reference["candidates"], (
                    axis, symbol, source, point["candidates"], reference["candidates"])
                assert point["result"] == reference["result"], (axis, symbol, i)
                if symbol == "He":
                    expected_base = "ASTRA.BAS" if bas.exists() else "NASA9_pinned"
                    assert point["incomp_base"] == reference["incomp_base"] == expected_base, (
                        axis, order, point["incomp_base"], reference["incomp_base"], expected_base)
                else:
                    assert "incomp_base" not in point
                for key in ("astra_overlays", "astra_intervals"):
                    assert point.get(key, []) == reference.get(key, []), (axis, symbol, key)
                info = point["thermodynamic_data"]
                assert info["kind"] == kind
                if source is None:
                    assert "local_astra_catalog_source" not in info and "local_astra_catalog_sha256" not in info
                else:
                    assert info["local_astra_catalog_source"] == source
                    if sys.platform == "win32":
                        assert info["local_astra_catalog_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()


def check_mixed_graphite_report(invoke):
    for mode, unit, value in (("PrP", "МПа", "0.1"), ("PrR", "объёмная доля", "1")):
        job = f"<Noion<{mode}>P=.1,T=1000,(N0%He),(N1%C),(N2%Ar),N0=100,0,N1=0,50,N2=0,50;"
        lines = invoke(job, "--dos-output", expected=3).splitlines()
        for gas in ("He", "Ar"):
            assert f"{gas} [газ, {unit}] = {value}" in lines
        assert "C(gr) [конденсированная, массовая доля] = 0.5" in lines


def check_vt_local_catalog(invoke, local, bas, synthetic, steam_species, xenon_upper_slot):
    original = bytes(synthetic)
    helium_moles = 1000 / M["He"]
    assert not local.exists()

    def provenance(result, source, kind, contents):
        info = result["thermodynamic_data"]
        assert result["status"] == "partial" and info["kind"] == kind
        assert info["local_astra_catalog_source"] == source and info["standard_pressure_Pa"] == 100000
        if source == "ASTRA.BAS":
            assert info["source_standard_pressure_Pa"] == 101325
        if sys.platform == "win32":
            assert info["local_astra_catalog_sha256"] == hashlib.sha256(contents).hexdigest()

    def same_pt(point, volume, temperature, composition, prefix="<Noion>", suffix="", expected=3):
        assert point["status"] == "ok", point
        state = point["result"]
        close(state["temperature_K"], temperature)
        close(state["properties"]["ideal_gas_volume_m3"], volume)
        amounts = {row["name"]: row["amount_mol"] for row in state["species"]}
        close(state["pressure_Pa"], sum(amounts.values()) * R * temperature / volume)
        restored = invoke(f"{prefix}P={state['pressure_Pa']/1e6:.17g},T={temperature:.17g},{composition};"+suffix,
                          expected=expected)
        counterpart = restored["points"][0]
        assert counterpart["status"] == "ok" and counterpart["candidates"] == point["candidates"]
        other = counterpart["result"]
        close(other["pressure_Pa"], state["pressure_Pa"])
        assert set(amounts) == {row["name"] for row in other["species"]}
        for row in other["species"]:
            close(row["amount_mol"], amounts[row["name"]])
        for key in ("enthalpy_J", "entropy_J_per_K", "gibbs_energy_J",
                    "frozen_heat_capacity_J_per_K", "ideal_gas_volume_m3"):
            close(other["properties"][key], state["properties"][key])
        return state

    try:
        # Distinguish the two artificial Xe2 fits; the first source row owns their shared endpoint.
        struct.pack_into("<f", synthetic, 3 * 176 + xenon_upper_slot * 4, 7)
        struct.pack_into("<f", synthetic, 9 * 176 + xenon_upper_slot * 4, 4000)
        bas.write_bytes(synthetic)
        cold = invoke("<Noion>V=.5,T=250,300,1000,[He]=1;", expected=3)
        provenance(cold, "ASTRA.BAS", "local_astra_bas_unverified", synthetic)
        assert cold["input"]["volume_unit"] == "m3/kg" and len(cold["points"]) == 3
        for point, temperature in zip(cold["points"], (250, 300, 1000)):
            state = same_pt(point, .5, temperature, "[He]=1")
            close(state["properties"]["frozen_heat_capacity_J_per_K"], helium_moles * 5 * 4.184)
            close(state["properties"]["enthalpy_J"], helium_moles * (5 * temperature + 3000) * 4.184)
            close(state["properties"]["entropy_J_per_K"],
                  helium_moles * ((64 + 5 * (math.log(temperature / 10000) + 1)) * 4.184 -
                  R * math.log(state["pressure_Pa"] / 101325)))
            interval = point["astra_intervals"][0]
            assert interval["minimum_K"] == 300 and interval["maximum_K"] == 6000 and interval["active"]
            assert interval.get("extrapolated_to_K") == (250 if temperature == 250 else None)
        assert any("экстраполяция" in w for w in cold["points"][0]["warnings"])
        technical = invoke("<Noion<InTE>V=.5,T=1000,[He]=1;", expected=3)
        assert technical["points"][0]["result"] == cold["points"][2]["result"]

        for symbol in ("He", "Xe"):
            grid = invoke(f"<Noion>V=.5,1,T=1499,1500,1501,[{symbol}]=1;", expected=3)
            provenance(grid, "ASTRA.BAS", "local_astra_bas_unverified", synthetic)
            assert len(grid["points"]) == 6
            for i, point in enumerate(grid["points"]):
                volume, temperature = (.5, 1)[i//3], (1499, 1500, 1501)[i%3]
                assert point["parameters"] == {"V": volume, "T": temperature}
                state = same_pt(point, volume, temperature, f"[{symbol}]=1")
                assert set(point["candidates"]) == ({"He"} if symbol == "He" else {"Xe", "Xe2"})
                if symbol == "Xe":
                    selected = [r for r in point["astra_intervals"] if r["species"] == "Xe2" and r["active"]]
                    assert len(selected) == 1 and (selected[0]["minimum_K"], selected[0]["maximum_K"]) == (
                        (300, 1500) if temperature <= 1500 else (1500, 6000))
                    moles = {r["name"]: r["amount_mol"] for r in state["species"]}
                    close(moles["Xe"] + 2 * moles["Xe2"], 1000 / M["Xe"])
                    close(state["properties"]["frozen_heat_capacity_J_per_K"],
                          (5 * moles["Xe"] + (5 if temperature <= 1500 else 7) * moles["Xe2"]) * 4.184)

        steam_pt = invoke("<Noion>P=.1,T=1000,(100%H2O);", expected=3)
        volume = steam_pt["points"][0]["result"]["properties"]["ideal_gas_volume_m3"]
        steam = invoke(f"<Noion>V={volume:.17g},T=1000,(100%H2O);", expected=3)
        provenance(steam, "ASTRA.BAS", "local_astra_bas_unverified", synthetic)
        state = same_pt(steam["points"][0], volume, 1000, "(100%H2O)")
        close(state["pressure_Pa"], 100000)
        assert set(steam["points"][0]["candidates"]) == {row[0] for row in steam_species}
        assert any("Конденсированные" in w for w in steam["warnings"])
        assert {r["species"] for r in steam["thermodynamic_data"]["astra_intervals"] if r["active"]} == {
            row[0] for row in steam_species}
        hot = invoke("<Noion>V=.5,T=6001,[He]=1;", expected=0)
        assert hot["thermodynamic_data"]["kind"] == "NASA9_pinned"
        assert any("ASTRA.BAS" in w and "NASA" in w for w in hot["points"][0]["warnings"])
        same_pt(hot["points"][0], .5, 6001, "[He]=1", expected=0)
        for conditions in ("V=.5,T=250,[Xe]=1", "V=.5,T=250,(100%H2O)"):
            invoke("<Noion>"+conditions+";", expected=2, error_source=b"ASTRA.BAS: temperature outside")

        # The installed TXT replaces the He fits in BAS, including on a shared boundary.
        rows = "He,300,1500,40,7,0,0,0,0,0,1000;\nHe,1500,6000,50,9,0,0,0,0,0,2000;\nEND"
        local.write_text(rows, encoding="ascii")
        text_grid_source = "<Noion>V=.5,1,T=1000,1500,1600,[He]=1;"
        text_grid = invoke(text_grid_source, expected=3)
        provenance(text_grid, "data/astra-incomp.txt", "user_supplied_astra_unverified", local.read_bytes())
        if sys.platform == "win32":
            assert text_grid["thermodynamic_data"]["incomp_bas_sha256"] == hashlib.sha256(synthetic).hexdigest()
        for i, point in enumerate(text_grid["points"]):
            assert point["incomp_base"] == "ASTRA.BAS"
            volume, temperature = (.5, 1)[i//3], (1000, 1500, 1600)[i%3]
            state = same_pt(point, volume, temperature, "[He]=1")
            high = temperature > 1500
            close(state["properties"]["frozen_heat_capacity_J_per_K"], helium_moles * (9 if high else 7) * 4.184)
            close(state["properties"]["enthalpy_J"], helium_moles * ((9 if high else 7) * temperature + (2000 if high else 1000)) * 4.184)
            assert [r["active"] for r in point["astra_overlays"]] == [not high, high]
            assert all(r["source_standard_pressure_Pa"] == 101325 for r in point["astra_overlays"])
        # BAS has no fluorine. The He overlay must survive the change of base.
        fluorine_source = "<Noion>P=.1,T=1000,(50%He),(50%F2);"
        incomplete = invoke(fluorine_source, expected=3)
        assert set(incomplete["points"][0]["candidates"]) == {"He", "F", "F2"}
        # Both rows use the same He addition. A missing F fit must not
        # switch the second row to NASA, whose Ar properties differ.
        argon = invoke("<Noion>P=.1,T=1000,(50%He),(50%Ar);", expected=3)
        grid = invoke("<Noion>P=.1,T=1000,(50%He),(N0%F2),(N1%Ar),N0=50,0,N1=0,50;", expected=3)
        assert [p["incomp_base"] for p in grid["points"]] == ["NASA9_pinned", "ASTRA.BAS"]
        assert any("ASTRA.BAS" in w and "NASA" in w and "отличаться" in w for w in grid["points"][0]["warnings"])
        if sys.platform == "win32":
            assert grid["thermodynamic_data"]["incomp_bas_sha256"] == hashlib.sha256(synthetic).hexdigest()
        for point, standalone in zip(grid["points"], (incomplete, argon)):
            ref, = standalone["points"]
            assert point["candidates"] == ref["candidates"] and point["result"] == ref["result"]
        check_mixed_overlay(invoke, local, bas)
        local.unlink()
        check_mixed_overlay(invoke, local, bas)
        # A damaged Xe2 fit must not suppress the NASA warning or invalidate He.
        damaged_xe = bytearray(synthetic)
        struct.pack_into("<f", damaged_xe, xenon_upper_slot * 4, 0)
        bas.write_bytes(damaged_xe)
        fallback = invoke("<Noion>P=.1,T=1000,(N0%He),(N1%Xe),N0=100,0,N1=0,100;", expected=3)
        he, xe = fallback["points"]
        assert he["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"
        assert xe["thermodynamic_data"]["kind"] == "NASA9_pinned" and missing_dimer(xe)
        local.write_text(rows, encoding="ascii")
        bas.unlink()
        check_nasa_overlay(incomplete, invoke(fluorine_source, expected=3))
        check_mixed_overlay(invoke, local, bas)
        check_mixed_graphite_report(invoke)
        fallback_job = "<Noion>P=.1,T=1000,(N0%He),(N1%Xe),N0=100,0,N1=0,100;"
        without_bas = invoke(fallback_job, expected=3)
        bas.write_bytes(b"not a BAS catalog")
        check_nasa_overlay(invoke(text_grid_source, expected=3), text_grid)
        damaged = invoke(fallback_job, expected=3)
        assert any("ASTRA.BAS" in w and "NASA" in w for w in damaged["warnings"])
        assert len(damaged["points"]) == len(without_bas["points"]) == 2
        for point, reference in zip(damaged["points"], without_bas["points"]):
            for key in ("status", "thermodynamic_data", "candidates", "result"):
                assert point[key] == reference[key], key

        # Explicit Inbibl must bypass both adjacent catalogs and retain its own coefficients.
        suffix = "\nHe,300,6000,46,11,0,0,0,0,0,9000;\nENDEND"
        explicit_source = "<Noion<Inbibl>V=.5,T=1000,[He]=1;" + suffix
        explicit = invoke(explicit_source, expected=3)
        info = explicit["thermodynamic_data"]
        assert info["kind"] == "user_supplied_astra_unverified" and info["source_standard_pressure_Pa"] == 101325
        assert "incomp_bas_sha256" not in info and "incomp_base" not in explicit["points"][0]
        assert "local_astra_catalog_source" not in info and "local_astra_catalog_sha256" not in info
        state = same_pt(explicit["points"][0], .5, 1000, "[He]=1", "<Noion<Inbibl>", suffix)
        close(state["properties"]["frozen_heat_capacity_J_per_K"], helium_moles * 11 * 4.184)
        close(state["properties"]["enthalpy_J"], helium_moles * 20000 * 4.184)
        local.write_text("He,300,broken;\nEND", encoding="ascii")
        assert invoke(explicit_source, expected=3) == explicit
    finally:
        local.unlink(missing_ok=True)
        synthetic[:] = original
        bas.write_bytes(original)


def check_local_catalog(long_install=False):
    # Create a private installation: the executable and working directory can
    # each have a data folder, but only the one beside the executable applies.
    temp_root = Path(tempfile.gettempdir()).resolve()
    fixture_root = str(temp_root)
    if long_install:
        fixture_root = "\\\\?\\UNC\\" + fixture_root[2:] if fixture_root.startswith("\\\\") else "\\\\?\\" + fixture_root
    with tempfile.TemporaryDirectory(dir=fixture_root) as tmp:
        normal_root = temp_root / Path(tmp).name
        # The executable still opens normally, but its adjacent data file crosses MAX_PATH.
        install_name = "portable".ljust(max(8, 243-len(str(normal_root))), "я") if long_install else "portable"
        install = Path(tmp) / install_name
        work = Path(tmp) / "working"
        install.mkdir()
        (work / "data").mkdir(parents=True)
        copied = Path(shutil.copy2(Path(exe).resolve(), install))
        binary = normal_root / install_name / copied.name
        source = work / "job.inp"
        local = install / "data" / "astra-incomp.txt"
        if long_install:
            assert len(str(binary.parent / "data" / local.name)) >= 260
        xe_job = "<Noion>P=.1,T=1000,[Xe]=1;"
        row = "Xe2,300,2000,60,7,0,0,0,0,0,2000;"
        explicit_overlay = xe_job.replace("<Noion>", "<Noion<Incomp>") + "\n" + row + "\nEND"
        explicit_catalog = xe_job.replace("<Noion>", "<Noion<Inbibl>") + "\n" + row + "\nENDEND"

        def invoke(text, *args, expected, error_source=b"data/astra-incomp.txt"):
            source.write_bytes(text.encode("ascii"))
            proc = subprocess.run([binary, "--dos-file", source, *args], cwd=work, capture_output=True)
            assert proc.returncode == expected, (proc.returncode, proc.stderr)
            if expected == 2:
                assert not proc.stdout and error_source in proc.stderr, proc.stderr
                return proc.stderr
            if "--dos-output" in args:
                return proc.stdout.decode("utf-8")
            return json.loads(proc.stdout)

        (work / "data" / local.name).write_text(row + "\nEND", encoding="ascii")
        (work / "ASTRA.BAS").write_bytes(b"not an installation catalog")
        before = invoke(xe_job, expected=3)
        ion_baseline = invoke("P=.1,T=500,1000,1500,[He]=1;", expected=0)
        assert missing_dimer(before["points"][0]) and before["points"][0]["candidates"] == ["Xe"]
        controls = {s: invoke(s, expected=0) for s in ("<Noion>P=.1,T=1000,[Kr]=1;",
                                                        "<Noion>P=.1,T=1000,(100%H2O);")}
        manual = invoke(xe_job, "--candidates", "Xe", expected=0)
        supplied = invoke(explicit_overlay, expected=3)
        replacement = invoke(explicit_catalog, expected=3)
        unsupported = "<Noion>P=.1,T=1000,(N0%He),(N1%F2),N0=100,40,N1=0,60;"
        steam_argon = "<Noion>P=.1,T=1000,(80%H2O),(20%Ar);"
        unsupported_water = "<Noion>P=.1,T=3000,(70%H2O),(30%F2);"
        baseline_unsupported = {s: invoke(s, expected=0) for s in (unsupported, unsupported_water)}

        bas = install / "ASTRA.BAS"
        local.parent.mkdir()
        # The same element counts and letters can hide different token
        # boundaries. Resolve the name before discarding supplement rows.
        fit = ",300,6000,45,5,0,0,0,0,0,0;\n"
        source_del = "<Noion>P=.1,T=3000,[C]=1,[S]=2,[Cs]=2,DEL=Cs02C01S02;"
        rows = "Cs" + fit + "C1S2Cs2" + fit
        local.write_text(rows + "END", encoding="ascii")
        assert b"DEL species is unavailable" in invoke(source_del, expected=2)
        local.write_text(rows + "Cs2C1S2" + fit + "END", encoding="ascii")
        filtered = invoke(source_del, expected=3)
        assert filtered["excluded_species"] == [{"input": "Cs02C01S02", "resolved": "Cs2C1S2"}]
        point, = filtered["points"]
        assert point["status"] == "ok" and "C1S2Cs2" in point["candidates"] and "Cs2C1S2" not in point["candidates"]
        local.write_text(row + "\nEND", encoding="ascii")
        loaded = invoke(xe_job, expected=3)
        assert loaded["input"]["source_text"] == xe_job and loaded["status"] == "partial"
        assert any("data/astra-incomp.txt" in w for w in loaded["warnings"])
        assert loaded["thermodynamic_data"]["kind"] == "mixed_pinned_nasa_astra_unverified"
        assert loaded["thermodynamic_data"]["local_astra_catalog_source"] == "data/astra-incomp.txt"
        if sys.platform == "win32":
            digest = hashlib.sha256(local.read_bytes()).hexdigest()
            assert loaded["thermodynamic_data"]["local_astra_catalog_sha256"] == digest
            assert "local_astra_catalog_sha256" not in supplied["thermodynamic_data"]
        point = loaded["points"][0]
        assert point["status"] == "ok" and set(point["candidates"]) == {"Xe", "Xe2"}
        assert not missing_dimer(point) and point["result"] == supplied["points"][0]["result"]
        for text, baseline in controls.items():
            assert invoke(text, expected=0) == baseline
        # A local dimer fit first becomes relevant in the second N mixture.
        n_job = "<Noion>P=.1,.2,T=1000,1500,(N0%He),(N1%Xe),N0=100,40,N1=0,60;"
        local_grid = invoke(n_job, expected=3)
        assert local_grid["input"]["source_text"] == n_job and len(local_grid["points"]) == 8
        assert any("data/astra-incomp.txt" in w for w in local_grid["warnings"])
        for i, point in enumerate(local_grid["points"]):
            p, t = (.1,.2)[i%4//2], (1000,1500)[i%2]
            mix = "(100%He)" if i < 4 else "(40%He),(60%Xe)"
            fixed = invoke(f"<Noion>P={p},T={t},{mix};", expected=0 if i < 4 else 3)["points"][0]
            assert point["parameters"] == {"P":p, "T":t} and point["status"] == "ok"
            assert point["result"] == fixed["result"] and point["candidates"] == fixed["candidates"]
            assert ("Xe2" in point["candidates"]) == (i >= 4) and not missing_dimer(point)
            assert point["element_moles"] == point["composition"]["element_moles"]
            assert [r["species"] for r in point.get("astra_overlays", [])] == ([] if i < 4 else ["Xe2"])
        unrelated = invoke("<Noion>P=.1,T=1000,(N0%He),(N1%Ar),N0=20,50,N1=80,50;", expected=0)
        assert not any("data/astra-incomp.txt" in w for w in unrelated["warnings"])

        # Synthetic rows exercise the actual executable independently of the locally owned database.
        synthetic = bytearray(422400)
        stride = 44 * 4
        def gas_row(slot, identity, counts, low=300, high=6000, constant_cp=False):
            values = ((low, high, 64, 5, 0, -.5, 0, 0, 0, -2000) if constant_cp else
                      (low, high, 64, 5, .25, -.5, .5, -.25, .125, -2000))
            for field, value in enumerate(values):
                struct.pack_into("<f", synthetic, field * stride + slot * 4, value)
            struct.pack_into("<I", synthetic, 18 * stride + slot * 4, identity)
            struct.pack_into("<I", synthetic, 19 * stride + slot * 4, counts)

        gas_row(0, 202000000, 1000000)
        # Formula, source identity/count words, number of intervals, H/O atom counts.
        steam_species = [
            ("H2O", 201080000, 2010000, 1, 2, 1), ("OH", 208010000, 1010000, 2, 1, 1),
            ("H2", 201000000, 2000000, 2, 2, 0), ("O2", 208000000, 2000000, 2, 0, 2),
            ("H", 201000000, 1000000, 1, 1, 0), ("O", 208000000, 1000000, 1, 0, 1),
            ("HO2", 201080000, 1020000, 1, 1, 2), ("H2O2", 201080000, 2020000, 2, 2, 2),
            ("O3", 208000000, 3000000, 2, 0, 3),
        ]
        slot = 1
        for _, identity, counts, intervals, _, _ in steam_species:
            gas_row(slot, identity, counts, 300, 6000 if intervals == 1 else 1500)
            slot += 1
            if intervals == 2:
                gas_row(slot, identity, counts, 1500, 6000)
                slot += 1
        bas.write_bytes(synthetic)
        helium = "<Noion>P=.1,T=1000,[He]=1;"
        actual = invoke(helium, expected=3)
        reference = invoke(helium.replace("<Noion>", "<Noion<Inbibl>") +
                           "\nHe,300,6000,64,5,.25,-.5,.5,-.25,.125,-2000;\nENDEND", expected=3)
        info = actual["thermodynamic_data"]
        assert info["kind"] == "local_astra_bas_unverified" and info["local_astra_catalog_source"] == "ASTRA.BAS"
        if sys.platform == "win32":
            assert info["local_astra_catalog_sha256"] == hashlib.sha256(synthetic).hexdigest()
        assert actual["points"][0]["candidates"] == ["He"]
        assert actual["points"][0]["result"] == reference["points"][0]["result"]
        assert any("ASTRA.BAS" in w for w in actual["warnings"])
        steam = invoke("<Noion>P=.1,T=1000,(100%H2O);", expected=3)
        point = steam["points"][0]
        assert set(point["candidates"]) == {row[0] for row in steam_species}
        assert "Ho" not in steam["input"]["element_moles"] and "Ho" not in point["result"]["element_residuals_mol"]
        amounts = {s["name"]: s["amount_mol"] for s in point["result"]["species"]}
        assert amounts["OH"] > 0 and amounts["HO2"] > 0
        for symbol, index in (("H", 4), ("O", 5)):
            total = sum(amounts[r[0]] * r[index] for r in steam_species)
            close(total, steam["input"]["element_moles"][symbol])

        # A local monatomic label with temperature-dependent Cp remains strict.
        cold_he = helium.replace("1000", "250")
        invoke(cold_he, expected=2, error_source=b"ASTRA.BAS: temperature outside")
        gas_row(0, 202000000, 1000000, constant_cp=True)
        gas_row(slot, 218000000, 1000000, low=310, constant_cp=True)
        gas_row(slot+1, 210000000, 1000000, constant_cp=True)
        gas_row(slot+2, 236000000, 1000000, constant_cp=True)
        bas.write_bytes(synthetic)
        argon_result = invoke(steam_argon, expected=3)
        assert argon_result["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
        assert set(argon_result["points"][0]["candidates"]) == {row[0] for row in steam_species} | {"Ar"}
        cold = invoke(cold_he, expected=3)
        interval = cold["thermodynamic_data"]["astra_intervals"][0]
        assert interval == {"species":"He", "minimum_K":300, "maximum_K":6000, "active":True, "extrapolated_to_K":250}
        assert any("250 K" in w and "300 K" in w and "газовая фаза" in w for w in cold["points"][0]["warnings"])
        text = invoke(cold_he, "--dos-output", expected=3)
        assert "ASTRA.BAS: He, 300–6000 K" in text and "экстраполяция до 250 K" in text
        series = invoke(helium.replace("1000", "250,300,305,310,320").replace("[He]=1", "[He]=1,[Ar]=1"),
                        expected=3)
        assert len(series["points"]) == 5
        for point, extended in zip(series["points"], ({"He", "Ar"}, {"Ar"}, {"Ar"}, set(), set())):
            assert point["status"] == "ok" and set(point["candidates"]) == {"He","Ar"}
            assert {r["species"] for r in point["astra_intervals"] if "extrapolated_to_K" in r} == extended
        delta_h = (series["points"][1]["result"]["properties"]["enthalpy_J"] -
                   series["points"][0]["result"]["properties"]["enthalpy_J"])
        mole_sum = sum(a["amount_mol"] for a in series["points"][0]["result"]["species"])
        close(delta_h, mole_sum * 5 * 4.184 * 50)
        four = invoke(cold_he.replace("[He]=1", "[He]=1,[Ar]=1,[Ne]=1,[Kr]=1"), expected=3)
        assert {r["species"] for r in four["thermodynamic_data"]["astra_intervals"] if r["extrapolated_to_K"]==250} == {"He","Ar","Ne","Kr"}
        hot = invoke(helium.replace("1000", "6001"), expected=0)
        assert hot["thermodynamic_data"]["kind"] == "NASA9_pinned"
        assert "local_astra_catalog_source" not in hot["thermodynamic_data"]
        assert "source_standard_pressure_Pa" not in hot["thermodynamic_data"]
        assert hot["points"][0]["candidates"] == ["He"]
        assert any("ASTRA.BAS" in w and "NASA" in w for w in hot["points"][0]["warnings"])
        invoke(helium.replace("1000", "6001").replace("<Noion>", "<Noion<Inbibl>") +
               "\nHe,300,6000,64,5,0,-.5,0,0,0,-2000;\nENDEND",
               expected=2, error_source=b"Inbibl: temperature outside")
        invoke(cold_he.replace("[He]=1", "(100%H2O)"), expected=2, error_source=b"ASTRA.BAS: temperature outside")
        invoke(cold_he.replace("<Noion>", "<Noion<Inbibl>") + "\nHe,300,6000,64,5,0,-.5,0,0,0,-2000;\nENDEND",
               expected=2, error_source=b"Inbibl: temperature outside")
        for nonpositive in (0, -5):
            struct.pack_into("<f", synthetic, 3 * stride, nonpositive)
            bas.write_bytes(synthetic)
            invoke(cold_he, expected=2, error_source=b"ASTRA.BAS: temperature outside")
        gas_row(0, 202000000, 1000000, constant_cp=True)
        local.write_text("He,300,6000,64,5,0,-.5,0,0,0,-2000;\nEND", encoding="ascii")
        text_only = invoke(cold_he, expected=3)
        assert text_only["thermodynamic_data"]["local_astra_catalog_source"] == "data/astra-incomp.txt"
        assert "astra_intervals" not in text_only["thermodynamic_data"]
        assert not any("ASTRA.BAS" in w for w in text_only["points"][0].get("warnings", []))
        local.write_text(row + "\nEND", encoding="ascii")
        # One variable-Cp gas blocks extrapolation even when that gas itself has an in-range record.
        gas_row(slot, 218000000, 1000000, low=200)
        bas.write_bytes(synthetic)
        invoke(cold_he.replace("[He]=1", "[He]=1,[Ar]=1"), expected=2, error_source=b"ASTRA.BAS: temperature outside")
        local.unlink()
        gas_row(slot+3, 254000000, 1000000, constant_cp=True)
        gas_row(slot+4, 254000000, 2000000, low=300, high=1500, constant_cp=True)
        gas_row(slot+5, 254000000, 2000000, low=1500, high=6000, constant_cp=True)
        bas.write_bytes(synthetic)
        invoke(cold_he.replace("[He]=1", "[Xe]=1"), expected=2, error_source=b"ASTRA.BAS: temperature outside")
        check_vt_local_catalog(invoke, local, bas, synthetic, steam_species, slot+5)
        check_ion_bas(invoke, gas_row, synthetic, bas, ion_baseline)
        local.write_text(row + "\nEND", encoding="ascii")

        bas.write_bytes(b"truncated binary catalog")
        check_nasa_overlay(invoke(xe_job, expected=3), loaded)
        # A valid TXT with no row for these elements allows the BAS reader to run.
        for text in controls:
            invoke(text, expected=2, error_source=b"ASTRA.BAS")
        invoke(steam_argon, expected=2, error_source=b"ASTRA.BAS")
        unrelated_bas = invoke(unsupported_water, expected=0)
        assert unrelated_bas["points"] == baseline_unsupported[unsupported_water]["points"]
        assert any("ASTRA.BAS" in w and "NASA" in w for w in unrelated_bas["warnings"])

        for content in (row + "\nEND", row + "\nENDEND", "Xe2,300,broken;\nEND"):
            local.write_text(content, encoding="ascii")
            assert invoke(xe_job, "--candidates", "Xe", expected=0) == manual
            check_nasa_overlay(invoke(explicit_overlay, expected=3), supplied)
            assert invoke(explicit_catalog, expected=3) == replacement
            if content.endswith("ENDEND"):
                assert b"ENDEND" in invoke(xe_job, expected=2)
            if "broken" in content:
                invoke(xe_job, expected=2)
        local.unlink()
        assert invoke(xe_job, "--candidates", "Xe", expected=0) == manual
        check_nasa_overlay(invoke(explicit_overlay, expected=3), supplied)
        assert invoke(explicit_catalog, expected=3) == replacement
        invoke(xe_job, expected=2, error_source=b"ASTRA.BAS")
        for text, baseline in baseline_unsupported.items():
            fallback = invoke(text, expected=0)
            assert fallback["points"] == baseline["points"]
            assert fallback["thermodynamic_data"] == baseline["thermodynamic_data"]
            assert any("ASTRA.BAS" in w and "NASA" in w for w in fallback["warnings"])
        bas.unlink()
        after = invoke(xe_job, expected=3)
        assert after == before


if sys.platform.startswith(("win", "linux")):
    check_local_catalog()
if sys.platform == "win32":
    check_local_catalog(long_install=True)

print("Kr/Xe CLI, mass balance, ideal volume, ion equilibrium and local catalog: PASS")
