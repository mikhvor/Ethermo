"""Installed CLI contracts for artificial neutral N/O and C/O ASTRA catalogs."""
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


EXE = Path(sys.argv[1]).resolve()
R = 8.31446261815324
# Names and integer identities describe the format; all floating-point properties below are artificial.
GASES = [
    ("O", 208000000, 1000000, 1), ("O2", 208000000, 2000000, 2), ("O3", 208000000, 3000000, 2),
    ("N", 207000000, 1000000, 2), ("N2", 207000000, 2000000, 2), ("N3", 207000000, 3000000, 2),
    ("NO", 207080000, 1010000, 2), ("NO2", 207080000, 1020000, 2), ("N2O", 207080000, 2010000, 2),
    ("N2O3", 207080000, 2030000, 2), ("N2O4", 207080000, 2040000, 2), ("N2O5", 207080000, 2050000, 2),
    ("C", 206000000, 1000000, 1), ("C2", 206000000, 2000000, 2), ("C3", 206000000, 3000000, 2),
    ("C4", 206000000, 4000000, 1), ("C5", 206000000, 5000000, 1), ("CO", 206080000, 1010000, 2),
    ("CO2", 206080000, 1020000, 2), ("C2O", 206080000, 2010000, 1), ("C3O2", 206080000, 3020000, 2),
    ("He", 202000000, 1000000, 1), ("Ar", 218000000, 1000000, 1),
]
ATOMS = {name: {s: int(n or 1) for s, n in re.findall(r"([A-Z][a-z]?)(\d*)", name)}
         for name, *_ in GASES}
OXYGEN = {"O", "O2", "O3"}
NITROGEN = {"N", "N2", "N3"}
AIR = {name for name, *_ in GASES if set(ATOMS[name]) <= {"N", "O"}}
CARBON = {name for name, *_ in GASES if set(ATOMS[name]) <= {"C", "O"}}
assert len(AIR) == len(CARBON) == 12
assert sum(count for name, _, _, count in GASES if name in AIR) == 23
assert sum(count for name, _, _, count in GASES if name in CARBON) == 19


def offset(index, field):
    return index // 44 * 3520 + index % 44 * 4 + field * 176


def put_row(data, index, identity, counts, values):
    for field, value in enumerate(values):
        struct.pack_into("<f", data, offset(index, field), value)
    struct.pack_into("<I", data, offset(index, 18), identity)
    struct.pack_into("<I", data, offset(index, 19), counts)


def fixture():
    data = bytearray(422400)
    rows = {}
    index = 40  # Deliberately cross the 44-slot block boundary.
    for species_index, (name, identity, counts, intervals) in enumerate(GASES):
        rows[name] = []
        for part in range(intervals):
            low, high = (300, 6000) if intervals == 1 else ((300, 1500) if part == 0 else (1500, 6000))
            f1, cp, hf = 36 + 2 * (species_index % 7), 4 + species_index % 3 + part, 1000 + 100 * species_index + 4000 * part
            values = (low, high, f1, cp, 0, 0, 0, 0, 0, hf)
            put_row(data, index, identity, counts, values)
            rows[name].append((index, values))
            index += 1
    # Neither a condensed carbon record nor a cross-composition CN record is a gas for the tested points.
    put_row(data, 100, 106000000, 1000000, (300, 6000, 40, 5, 0, 0, 0, 0, 0, 2000))
    put_row(data, 101, 206070000, 1010000, (300, 6000, 40, 5, 0, 0, 0, 0, 0, 2000))
    return data, rows


def close(actual, expected):
    assert math.isclose(actual, expected, rel_tol=3e-8, abs_tol=1e-10), (actual, expected)


def same_state(first, second):
    for key in ("temperature_K", "pressure_Pa"):
        close(first[key], second[key])
    a = {row["name"]: row["amount_mol"] for row in first["species"]}
    b = {row["name"]: row["amount_mol"] for row in second["species"]}
    assert a.keys() == b.keys()
    for name in a:
        close(a[name], b[name])
    for key in ("enthalpy_J", "entropy_J_per_K", "gibbs_energy_J", "frozen_heat_capacity_J_per_K", "ideal_gas_volume_m3"):
        close(first["properties"][key], second["properties"][key])


def check_install(long_path=False):
    temp_root = Path(tempfile.gettempdir()).resolve()
    root = str(temp_root)
    if long_path:
        root = "\\\\?\\UNC\\" + root[2:] if root.startswith("\\\\") else "\\\\?\\" + root
    with tempfile.TemporaryDirectory(dir=root, prefix="ethermo-air-") as temporary:
        normal_root = temp_root / Path(temporary).name
        name = "portable".ljust(max(8, 253 - len(str(normal_root))), "я") if long_path else "portable"
        install = Path(temporary) / name
        install.mkdir()
        copied = Path(shutil.copy2(EXE, install))
        binary = copied if long_path else normal_root / name / copied.name
        if long_path:
            assert len(str(binary.parent / "ASTRA.BAS")) > 260
        work = Path(temporary) / "working"
        work.mkdir()
        source = work / "job.inp"
        bas = install / "ASTRA.BAS"
        text = install / "data" / "astra-incomp.txt"

        def invoke(job, *args, expected=3):
            source.write_text(job, encoding="ascii")
            proc = subprocess.run([binary, "--dos-file", source, *args], executable=binary,
                                  cwd=work, capture_output=True)
            assert proc.returncode == expected, (job, args, proc.returncode, proc.stderr, proc.stdout[:300])
            if expected == 2:
                assert not proc.stdout and b"ASTRA.BAS" in proc.stderr, proc.stderr
                return None
            return json.loads(proc.stdout)

        mixed = "<Noion>P=.1,T=3000,(75%N2),(20%O2),(5%C1O2);"
        fallback = invoke(mixed, expected=0)
        manual_source = "<Noion>V=1,T=1000,(100%N2);"
        manual = invoke(manual_source, "--candidates", "N2", expected=0)
        data, rows = fixture()
        bas.write_bytes(data)

        def check_source(result):
            info = result["thermodynamic_data"]
            assert result["status"] == "partial" and info["kind"] == "local_astra_bas_unverified"
            assert info["local_astra_catalog_source"] == "ASTRA.BAS"
            assert info["standard_pressure_Pa"] == 100000 and info["source_standard_pressure_Pa"] == 101325
            if sys.platform == "win32":
                assert info["local_astra_catalog_sha256"] == hashlib.sha256(data).hexdigest()

        def check_point(result, point, expected, temperature, volume=None):
            assert point["status"] == "ok", point
            assert set(point["candidates"]) == expected
            state = point["result"]
            assert state["temperature_K"] == temperature
            amounts = {row["name"]: row["amount_mol"] for row in state["species"]}
            assert amounts.keys() == expected and not {"Co", "No"} & amounts.keys()
            assert all(row["phase"] == "gas" for row in state["species"])
            inventory = point.get("element_moles", result["input"]["element_moles"])
            for element in set().union(*(ATOMS[s] for s in expected)):
                close(sum(n * ATOMS[name].get(element, 0) for name, n in amounts.items()), inventory[element])
            total = sum(amounts.values())
            close(state["pressure_Pa"] * state["properties"]["ideal_gas_volume_m3"], total * R * temperature)
            if volume is not None:
                close(state["properties"]["ideal_gas_volume_m3"], volume)
            h = cp = entropy = 0
            for name, n in amounts.items():
                values = next(v for _, v in rows[name] if v[0] <= temperature <= v[1])
                h += n * (values[3] * temperature + values[9]) * 4.184
                cp += n * values[3] * 4.184
                entropy += n * ((values[2] + values[3] * (math.log(temperature / 10000) + 1)) * 4.184 -
                                R * math.log(n / total * state["pressure_Pa"] / 101325))
            close(state["properties"]["enthalpy_J"], h)
            close(state["properties"]["frozen_heat_capacity_J_per_K"], cp)
            close(state["properties"]["entropy_J_per_K"], entropy)
            intervals = point.get("astra_intervals", result["thermodynamic_data"].get("astra_intervals", []))
            assert len(intervals) == sum(len(rows[name]) for name in expected)
            active = {r["species"]: r for r in intervals if r["active"]}
            assert active.keys() == expected
            for name in expected:
                values = next(v for _, v in rows[name] if v[0] <= temperature <= v[1])
                assert (active[name]["minimum_K"], active[name]["maximum_K"]) == values[:2]
            return state

        cases = [
            ("(100%N2)", NITROGEN), ("(80%N2),(20%O2)", AIR), ("(100%C1O2)", CARBON),
            ("(100%O2)", OXYGEN), ("(75%N2),(20%O2),(5%Ar)", AIR | {"Ar"}),
            ("(90%C1O2),(10%He)", CARBON | {"He"}),
        ]
        for composition, expected in cases:
            for coordinate in ("P=.1", "V=1"):
                result = invoke(f"<Noion>{coordinate},T=1000,1500,1501,{composition};")
                check_source(result)
                assert len(result["points"]) == 3
                for point, temperature in zip(result["points"], (1000, 1500, 1501)):
                    state = check_point(result, point, expected, temperature, 1 if coordinate.startswith("V") else None)
                    if coordinate.startswith("V"):
                        matched = invoke(f"<Noion>P={state['pressure_Pa']/1e6:.17g},T={temperature},{composition};")
                        same_state(state, matched["points"][0]["result"])
        for coordinate in ("P=.1", "V=1"):
            series = invoke(f"<Noion>{coordinate},T=1000,(N0%N2),(N1%C1O2),N0=100,0,N1=0,100;")
            check_source(series)
            assert len(series["points"]) == 2
            for point, composition, expected in zip(series["points"], ("(100%N2)", "(100%C1O2)"), (NITROGEN, CARBON)):
                state = check_point(series, point, expected, 1000, 1 if coordinate.startswith("V") else None)
                scalar = invoke(f"<Noion>{coordinate},T=1000,{composition};")
                assert point["candidates"] == scalar["points"][0]["candidates"]
                same_state(state, scalar["points"][0]["result"])
        # CN in the binary is incompatible with each separate N mixture; same-point C/N must use NASA.
        ignored = invoke(mixed, expected=0)
        assert ignored["points"] == fallback["points"] and ignored["thermodynamic_data"] == fallback["thermodynamic_data"]
        assert any("NASA" in w and "ASTRA.BAS" in w for w in ignored["warnings"])
        assert invoke(manual_source, "--candidates", "N2", expected=0) == manual

        missing = bytearray(data)
        struct.pack_into("<I", missing, offset(rows["N3"][0][0], 18), 0)
        unknown = bytearray(data)
        put_row(unknown, 105, 207000000, 4000000, (300, 6000, 40, 5, 0, 0, 0, 0, 0, 2000))
        duplicate = bytearray(data)
        put_row(duplicate, 106, 206080000, 1020000, rows["CO2"][0][1])
        for damaged, composition in ((missing, "(100%N2)"), (unknown, "(80%N2),(20%O2)"), (duplicate, "(100%C1O2)")):
            bas.write_bytes(damaged)
            invoke(f"<Noion>P=.1,T=1000,{composition};", expected=2)
        bas.write_bytes(b"not a catalog")
        assert invoke(mixed, expected=0)["points"] == fallback["points"]
        bas.write_bytes(data)

        # Compatible installed TXT wins over BAS; manual and explicit data bypass both files.
        text.parent.mkdir()
        row = "N2,300,6000,50,12,0,0,0,0,0,7000;"
        text.write_text(row + "\nEND", encoding="ascii")
        loaded = invoke(manual_source)
        info = loaded["thermodynamic_data"]
        assert info["kind"] == "mixed_pinned_nasa_astra_unverified" and info["local_astra_catalog_source"] == "data/astra-incomp.txt"
        if sys.platform == "win32":
            assert info["local_astra_catalog_sha256"] == hashlib.sha256(text.read_bytes()).hexdigest()
        supplied = invoke(manual_source.replace("<Noion>", "<Noion<Incomp>") + row + "END")
        assert loaded["points"][0]["result"] == supplied["points"][0]["result"]
        explicit_source = manual_source.replace("<Noion>", "<Noion<Inbibl>") + row + "ENDEND"
        explicit = invoke(explicit_source)
        assert explicit["points"][0]["candidates"] == ["N2"]
        assert "local_astra_catalog_source" not in explicit["thermodynamic_data"]
        bas.write_bytes(b"not a catalog")
        assert invoke(manual_source) == loaded
        text.write_text("N2,broken;\nEND", encoding="ascii")
        assert invoke(explicit_source) == explicit
        assert invoke(manual_source, "--candidates", "N2", expected=0) == manual


if sys.platform.startswith(("win", "linux")):
    check_install()
    if sys.platform == "win32":
        check_install(long_path=True)
print("ASTRA N/O and C/O installed catalogs: PASS")
