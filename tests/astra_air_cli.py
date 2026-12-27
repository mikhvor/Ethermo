"""Installed CLI contracts for ASTRA gases, ions and condensed carbon with artificial properties."""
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
    ("CN", 206070000, 1010000, 2), ("CN2", 206070000, 1020000, 1), ("C2N", 206070000, 2010000, 2),
    ("C2N2", 206070000, 2020000, 2), ("NCO", 207060800, 1010100, 1), ("N2C", 207060000, 2010000, 2),
    ("He", 202000000, 1000000, 1), ("Ar", 218000000, 1000000, 1),
    ("H2O", 201080000, 2010000, 1), ("OH", 208010000, 1010000, 2),
    ("H2", 201000000, 2000000, 2), ("H", 201000000, 1000000, 1),
    ("HO2", 201080000, 1020000, 1), ("H2O2", 201080000, 2020000, 2),
    ("NH", 207010000, 1010000, 2), ("NH2", 207010000, 1020000, 1),
    ("NH3", 207010000, 1030000, 2), ("N2H2", 207010000, 2020000, 2),
    ("N2H4", 207010000, 2040000, 2), ("HN3", 201070000, 1030000, 1),
    ("HNO", 201070800, 1010100, 1), ("HNO2", 201070800, 1010200, 2),
    ("HNO3", 201070800, 1010300, 2), ("NH3O", 207010800, 1030100, 2),
    ("N2H2O2", 207010800, 2020200, 2),
    ("Ne", 210000000, 1000000, 1), ("Kr", 236000000, 1000000, 1),
    ("Xe", 254000000, 1000000, 1), ("Xe2", 254000000, 2000000, 2),
    ("XeO3", 254080000, 1030000, 1), ("XeO4", 254080000, 1040000, 1),
]
# Construct the two decimal words independently from the displayed formulas.
for count, formulas in (
    (1, "CH2 CH3 C2H HCN HNC C2HN"),
    (2, "CH CH4 C2H2 C2H3 C2H4 C2H5 C2H6 C3H C3H8 C4H C4H2 C4H8 C4H10 "
        "C5H8 C5H12 C6H14 CHO CHO2 CH2O CH2O2 CH4O C2H4O2 C2H6O C4H8O C2H4O C3HN C5HN C7HN C9HN"),
    (3, "C3H4 C3H6 C4H4 C4H6 C5H6 C5H10 C6H6 C6H8 C6H10 C6H12 C3H6O"),
    (4, "CH3O"),
):
    for gas in formulas.split():
        pairs = re.findall(r"([CHON])(\d*)", gas)
        codes = {"C": 6, "H": 1, "O": 8, "N": 7}
        identity = 200000000 + sum(codes[s] * 100**(3-i) for i, (s, n) in enumerate(pairs))
        counts = sum(int(n or 1) * 100**(3-i) for i, (s, n) in enumerate(pairs))
        GASES.append((gas, identity, counts, count))
ATOMS = {name: {s: int(n or 1) for s, n in re.findall(r"([A-Z][a-z]?)(\d*)", name)}
         for name, *_ in GASES}
OXYGEN = {"O", "O2", "O3"}
HYDROGEN = {"H", "H2"}
XENON = {"Xe", "Xe2"}
XENON_WITH_OXYGEN = XENON | {"XeO3", "XeO4"}
NITROGEN = {"N", "N2", "N3"}
AIR = {name for name, *_ in GASES if set(ATOMS[name]) <= {"N", "O"}}
CARBON = {name for name, *_ in GASES if set(ATOMS[name]) <= {"C", "O"}}
JOINT = {name for name, *_ in GASES if set(ATOMS[name]) <= {"C", "N", "O"}}
CARBON_NITROGEN = {"CN", "CN2", "C2N", "C2N2", "NCO", "N2C"}
STEAM = {name for name, *_ in GASES if set(ATOMS[name]) <= {"H", "O"}}
HYDROGEN_NITROGEN = {name for name, *_ in GASES if set(ATOMS[name]) <= {"H", "N"}}
HNO = {name for name, *_ in GASES if set(ATOMS[name]) <= {"H", "N", "O"}}
CHO = {name for name, *_ in GASES if set(ATOMS[name]) <= {"C", "H", "O"}}
CHON = {name for name, *_ in GASES if set(ATOMS[name]) <= {"C", "H", "O", "N"}}
assert len(CHO) == 58 and sum(count for name, _, _, count in GASES if name in CHO) == 118
assert len(CHON) == 91 and sum(count for name, _, _, count in GASES if name in CHON) == 176
assert ATOMS["HCN"] == ATOMS["HNC"] and len(ATOMS) == len(GASES) == 99
assert len(AIR) == len(CARBON) == 12
assert sum(count for name, _, _, count in GASES if name in AIR) == 23
assert sum(count for name, _, _, count in GASES if name in CARBON) == 19
assert len(JOINT) == 27 and JOINT == AIR | CARBON | CARBON_NITROGEN
assert sum(count for name, _, _, count in GASES if name in JOINT) == 47
assert ATOMS["CN2"] == ATOMS["N2C"]
assert len(STEAM) == 9 and len(HYDROGEN_NITROGEN) == 11 and len(HNO) == 29
assert sum(count for name, _, _, count in GASES if name in HNO) == 51
ATOMS["C(c)"] = {"C": 1}
CARBON = CARBON | {"C(c)"}
JOINT = JOINT | {"C(c)"}
CHO = CHO | {"C(c)"}
CHON = CHON | {"C(c)"}
CN = {name for name, atoms in ATOMS.items() if set(atoms) <= {"C", "N"}}
CH = {name for name, atoms in ATOMS.items() if set(atoms) <= {"C", "H"}}
CARBON_ARGON = {"C", "C2", "C3", "C4", "C5", "C(c)", "Ar"}
ION_RANGES = {
    name: count for count, names in (
        (1, "O+ O- O2- H+ H- H3+ OH- HO2- H2O+ H3O+ He+ Ne+ Kr+ N+ NO2+ N2O+ NH+"),
        (2, "O2+ H2+ OH+ Ar+ Xe+ N2+ NO+ NO2- NO3- NH4+"),
        (1, "C+ C- C2+ C2- CO2+ CHO+ CN-"),
        (2, "CO+ CH+ CN+"),
    ) for name in names.split()
}
ION_ATOMS = {name: {s: int(n or 1) for s, n in re.findall(r"([A-Z][a-z]?)(\d*)", name)}
             for name in ION_RANGES}
assert len(ION_ATOMS) == 37 and sum(ION_RANGES.values()) == 50


def offset(index, field):
    return index // 44 * 3520 + index % 44 * 4 + field * 176


def put_row(data, index, identity, counts, values):
    for field, value in enumerate(values):
        struct.pack_into("<f", data, offset(index, field), value)
    struct.pack_into("<I", data, offset(index, 18), identity)
    struct.pack_into("<I", data, offset(index, 19), counts)


def add_ions(neutral_data, rows):
    data = bytearray(neutral_data)
    codes = {"H": 1, "He": 2, "C": 6, "N": 7, "O": 8, "Ne": 10, "Ar": 18, "Kr": 36, "Xe": 54}
    slots = {}
    index = 350
    for name, count in ION_RANGES.items():
        atoms = ION_ATOMS[name]
        identity = (300000000 if name.endswith("+") else 400000000)
        identity += sum(codes[s] * 100**(3-i) for i, s in enumerate(atoms))
        counts = 100000000 + sum(n * 100**(3-i) for i, n in enumerate(atoms.values()))
        slots[name] = index
        rows[name] = []
        bounds = (300, 6000) if count == 1 else (300, 1500, 6000)
        for part in range(count):
            # Artificial values make ionization and changes to individual fits observable.
            f1 = 36 * sum(atoms.values()) + 12 + part
            values = (bounds[part], bounds[part+1], f1, 5, 0, 0, 0, 0, 0, 30000 + 400 * part)
            put_row(data, index, identity, counts, values)
            rows[name].append((index, values))
            index += 1
    return data, slots


def fixture():
    data = bytearray(422400)
    rows = {}
    index = 40  # Deliberately cross the 44-slot block boundary.
    for species_index, (name, identity, counts, intervals) in enumerate(GASES):
        rows[name] = []
        for part in range(intervals):
            if index == 200:
                index = 212  # Reserve slots 200..211 for extra and damaged records.
            if intervals == 1 or name == "C2N":
                low, high = 300, 6000
            elif intervals == 3:
                low, high = ((300, 1500), (1500, 2500), (2500, 6000))[part]
            else:
                low, high = ((300, 1500), (1500, 6000))[part % 2]
            f1, cp, hf = 36 + 2 * (species_index % 7), 4 + species_index % 3 + part, 1000 + 100 * species_index + 4000 * part
            # Keep the new isomers measurable, so incorrect source selection changes bulk properties.
            f1 = {"CN2": 110, "N2C": 108, "C2N": 110}.get(name, f1)
            values = (low, high, f1, cp, 0, 0, 0, 0, 0, hf)
            put_row(data, index, identity, counts, values)
            rows[name].append((index, values))
            index += 1
    # Keep both the gas and condensed carbon measurable in the C + Ar tests.
    rows["C(c)"] = []
    for part, (low, high) in enumerate(((300, 1500), (1500, 2500), (2500, 6000))):
        values = (low, high, 54 + part, 4 + part, 0, 0, 0, 0, 0, 2200 + 500 * part)
        put_row(data, 200 + part, 106000000, 1000000, values)
        rows["C(c)"].append((200 + part, values))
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


def check_ion_source(doc, ions):
    info = doc["thermodynamic_data"]
    assert doc["status"] == "partial" and info["kind"] == "local_astra_bas_unverified"
    assert info["local_astra_catalog_source"] == "ASTRA.BAS"
    assert "pinned_nasa" not in info and info["upstream_sha256"] is None
    assert info["source_standard_pressure_Pa"] == 101325
    assert info["implicit_electron"] == {
        "source": "ASTRA.4/pc", "minimum_K": 1, "maximum_K": 100000, "source_standard_pressure_Pa": 101325}
    if sys.platform == "win32":
        assert info["local_astra_catalog_sha256"] == hashlib.sha256(ions).hexdigest()


def check_ion_point(doc, point, temperature, volume=None, *, state=None):
    assert point["status"] == "ok", point
    inventory = point.get("composition", doc["input"])["element_moles"]
    elements = {key for key, amount in inventory.items() if amount > 0}
    atoms = {**ATOMS, **ION_ATOMS, "e-": {}}
    expected = {name for name, formula in atoms.items() if set(formula) <= elements}
    assert set(point["candidates"]) == expected, (point["candidates"], expected)
    info = point["thermodynamic_data"]
    assert info["kind"] == "local_astra_bas_unverified"
    records = {row["species"]: row for row in info["species"]}
    assert len(info["species"]) == len(expected) and records.keys() == expected
    for name, row in records.items():
        assert row["source"] == ("ASTRA.4/pc" if name == "e-" else "ASTRA.BAS")
        assert row["minimum_K"] <= temperature <= row["maximum_K"]
    assert (records["e-"]["minimum_K"], records["e-"]["maximum_K"]) == (1, 100000)
    if state is None:
        state = point["result"]
    assert state["temperature_K"] == temperature
    amounts = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
    assert amounts.keys() == expected
    for row in state["species"]:
        name = row["name"]
        charge = 1 if name.endswith("+") else -1 if name.endswith("-") else 0
        assert row["charge"] == charge and row["phase"] == ("condensed" if name == "C(c)" else "gas"), row
    positive = sum(n for name, n in amounts.items() if name.endswith("+"))
    negative = sum(n for name, n in amounts.items() if name.endswith("-"))
    assert positive > 0 and amounts["e-"] > 0
    close(positive, negative)
    for element in elements:
        close(sum(n * atoms[name].get(element, 0) for name, n in amounts.items()), inventory[element])
    gas_volume = state["properties"]["ideal_gas_volume_m3"]
    gas_moles = sum(n for name, n in amounts.items() if name != "C(c)")
    close(state["pressure_Pa"] * gas_volume, gas_moles * R * temperature)
    if volume is not None:
        close(gas_volume, volume)
    return amounts


def check_carbon_fits(doc, point, t, volume, rows):
    amounts = check_ion_point(doc, point, t, volume)
    records = {row["species"]: row for row in point["thermodynamic_data"]["species"]}
    g_rt = {}
    for name in amounts.keys() - {"e-"}:
        # First applicable source row, including alternate C2N and CH3O fits.
        v = next(v for _, v in rows[name] if v[0] <= t <= v[1])
        assert (records[name]["minimum_K"], records[name]["maximum_K"]) == v[:2], name
        g_rt[name] = (v[9] / t - v[2] - v[3] * math.log(t / 10000)) * 4.184 / R
    gas = sum(n for name, n in amounts.items() if name != "C(c)")
    p_c = point["result"]["pressure_Pa"] * amounts["C"] / gas
    residual = g_rt["C"] + math.log(p_c / 101325) - g_rt["C(c)"]
    assert residual <= 1e-8 and (amounts["C(c)"] == 0 or abs(residual) < 1e-8)
    if "Ar" in amounts:
        assert amounts["C(c)"] > 0
        return

    # Equal gas mole counts on both sides cancel the common pressure term.
    def mu(name):
        return g_rt[name] + math.log(amounts[name])

    assert abs(mu("C2N") + mu("N") - 2 * mu("CN")) < 1e-8
    assert abs(mu("CH3O") + mu("H") - mu("CH2O") - mu("H2")) < 1e-8
    for ion in ION_RANGES:
        if ion.startswith("C"):
            # X± + O <=> X + O± tests each charged fit independently of e-.
            assert abs(mu(ion) + mu("O") - mu(ion[:-1]) - mu("O" + ion[-1])) < 1e-8, ion


def check_carbon_output(invoke, coord, state):
    amounts = {s["name"]: s["amount_mol"] for s in state["species"]}
    condensed = amounts.pop("C(c)")
    assert condensed > 0
    total = sum(amounts.values())
    for mode, unit, scale in (("PrP", "МПа", state["pressure_Pa"] / 1e6), ("PrR", "объёмная доля", 1)):
        text = invoke(f"<Ion<{mode}<PrFull>{coord},T=1000,(50%C),(50%Ar);", "--dos-output")
        gases = dict(re.findall(rf"^(\S+) \[газ, {unit}\] = (\S+)", text, re.M))
        assert gases.keys() == amounts.keys()
        for name, n in amounts.items():
            assert math.isclose(float(gases[name]), n / total * scale, rel_tol=1e-8), name
        solid = re.search(r"^C\(c\) \[конденсированная, массовая доля\] = (\S+)", text, re.M)
        assert solid
        close(float(solid.group(1)), condensed * 0.0120107)


def check_installed_ions(invoke, bas, data, neutral_rows, nasa):
    rows = dict(neutral_rows)
    ions, slots = add_ions(data, rows)
    bas.write_bytes(ions)
    # This supplement contains no cation. Its inactive Ar fit must leave
    # the electron of the selected base unchanged at each temperature.
    plain = "<Ion>P=.1,T=3000,9000,[Ar]=1;"
    supplement = plain.replace("<Ion>", "<Ion<Incomp>") + "\nAr,800,1500,50,5,0,0,0,0,0,-20000;\n"
    original = invoke(plain)["points"]
    overlay = invoke(supplement + "END")
    assert len(overlay["points"]) == len(original) == 2
    for point, control, base, electron in zip(overlay["points"], original,
                                              ("ASTRA.BAS", "NASA9_pinned"), ("ASTRA.4/pc", "NASA9_pinned")):
        assert point["status"] == "ok" and point["incomp_base"] == base
        info = point["thermodynamic_data"]
        if base == "ASTRA.BAS":
            assert info["kind"] == "user_supplied_astra_unverified"
        assert {r["species"]: r["source"] for r in info["species"]} == {
            "Ar": base, "Ar+": base, "e-": electron}
        same_state(point["result"], control["result"])
    explicit = invoke(supplement + "ЭЛ.ГAЗ,1,100000,15,4.9682,0,.1456,0,0,0,0;\nEND")
    for point, control in zip(explicit["points"], original, strict=True):
        assert point["status"] == "ok"
        fits = point["thermodynamic_data"]["species"]
        assert next(row for row in fits if row["species"] == "e-")["source"] == "Incomp"
        amounts = {sp["name"]: sp["amount_mol"] for sp in point["result"]["species"]}
        baseline = {sp["name"]: sp["amount_mol"] for sp in control["result"]["species"]}
        assert 0 < amounts["e-"] < baseline["e-"]
        close(amounts["Ar+"], amounts["e-"])

    hno = "(50%N2),(50%H2O)"
    for coord, volume in (("P=.1", None), ("V=1", 1)):
        source = f"<Ion>{coord},T=3000,{hno};"
        doc = invoke(source)
        check_ion_source(doc, ions)
        amounts = check_ion_point(doc, doc["points"][0], 3000, volume)
        assert doc["points"] == invoke(source.replace("<Ion>", ""))["points"]
        for name in ("H3+", "NO2+", "NH4+"):
            # At fixed T, increasing the ion's formation enthalpy lowers its amount.
            slot = slots[name] + ION_RANGES[name] - 1
            changed = bytearray(ions)
            struct.pack_into("<f", changed, offset(slot, 9), 48000)
            bas.write_bytes(changed)
            trial = invoke(source)
            after = check_ion_point(trial, trial["points"][0], 3000, volume)
            assert 0 < after[name] < amounts[name], (name, amounts[name], after[name])
        bas.write_bytes(ions)
        noble = invoke(f"<Ion>{coord},T=3000,(20%He),(20%Ne),(20%Ar),(20%Kr),(20%Xe);")
        check_ion_point(noble, noble["points"][0], 3000, volume)

        # A previous cold point must not seed the next ion balance. Compare
        # both directions, including a return to the same hot temperature.
        hot = invoke(f"<Ion>{coord},T=9000,(20%He),(80%Ar);", expected=0)["points"][0]
        assert hot["status"] == "ok" and hot["thermodynamic_data"]["kind"] == "NASA9_pinned"
        for temperatures in ("2000,9000", "6000,9000", "9000,2000,9000"):
            result = invoke(f"<Ion>{coord},T={temperatures},(20%He),(80%Ar);")
            assert len(result["points"]) == len(temperatures.split(","))
            info = result["thermodynamic_data"]
            assert info["kind"] == "mixed_pinned_nasa_astra_unverified"
            assert info["pinned_nasa"]["sha256"] == nasa[source]["thermodynamic_data"]["upstream_sha256"]
            for point in result["points"]:
                if point["value"] == 9000:
                    assert point["candidates"] == hot["candidates"]
                    assert point["result"] == hot["result"]
                else:
                    check_ion_point(result, point, point["value"], volume)

        for mix in ("(75%N2),(20%H2O),(5%C1O2)", "(50%C),(50%Ar)"):
            grid = invoke(f"<Ion>{coord},T=1000,1500,1501,3000,{mix};")
            assert len(grid["points"]) == 4
            for point, t in zip(grid["points"], (1000, 1500, 1501, 3000)):
                check_carbon_fits(grid, point, t, volume, rows)
            if "Ar" in mix:
                check_carbon_output(invoke, coord, grid["points"][0]["result"])

        # CN- is mandatory only where C and N occur in the same inventory.
        disjoint = f"<Ion>{coord},T=3000,(N0%N2),(N1%C1O2),N0=100,0,N1=0,100;"
        grid = invoke(disjoint)
        assert len(grid["points"]) == 2
        for point, mix in zip(grid["points"], ("(100%N2)", "(100%C1O2)")):
            check_ion_point(grid, point, 3000, volume)
            scalar = invoke(f"<Ion>{coord},T=3000,{mix};")
            same_state(point["result"], scalar["points"][0]["result"])
        damaged = bytearray(ions)
        struct.pack_into("<I", damaged, offset(slots["CN-"], 18), 0)
        bas.write_bytes(damaged)
        assert invoke(disjoint)["points"] == grid["points"]
        joint = f"<Ion>{coord},T=3000,(50%N2),(50%C1O2);"
        fallback = invoke(joint, expected=0)
        assert fallback["points"] == nasa[joint]["points"]
        assert any("CN-" in w and "NASA" in w for w in fallback["warnings"])

        # Invalid ion coefficients and broken gas or solid intervals invalidate the local set.
        carbon = f"<Ion>{coord},T=3000,(90%C1O2),(10%He);"
        for index, field, value in ((slots["C+"], 9, math.nan), (slots["CO+"] + 1, 0, 1490),
                                    (rows["C(c)"][1][0], 0, 1510)):
            damaged = bytearray(ions)
            struct.pack_into("<f", damaged, offset(index, field), value)
            bas.write_bytes(damaged)
            fallback = invoke(carbon, expected=0)
            assert fallback["points"] == nasa[carbon]["points"]
            assert any("NASA" in w and "ASTRA.BAS" in w for w in fallback["warnings"])

        # A missing NO2+ interval affects only mixtures containing both N and O.
        limited = bytearray(ions)
        struct.pack_into("<f", limited, offset(slots["NO2+"], 1), 3200)
        bas.write_bytes(limited)
        series = invoke(f"<Ion>{coord},T=3000,3500,(N0%N2),(N1%H2O),N0=100,50,N1=0,50;")
        assert len(series["points"]) == 4
        for point, temperature in zip(series["points"][:3], (3000, 3500, 3000)):
            check_ion_point(series, point, temperature, volume)
        last = series["points"][3]
        assert last["status"] == "ok" and last["thermodynamic_data"]["kind"] == "NASA9_pinned"
        assert {s["source"] for s in last["thermodynamic_data"]["species"]} == {"NASA9_pinned"}
        assert any("NO2+" in w and "NASA" in w for w in last["warnings"])
        baseline = nasa[source.replace("3000", "3500")]["points"][0]
        assert last["candidates"] == baseline["candidates"]
        same_state(last["result"], baseline["result"])
        bas.write_bytes(ions)
    bas.write_bytes(data)


def check_inverse_bas(invoke, bas, data, rows, check_source):
    args = ("--t-min", "1000", "--t-max", "4000")
    mix = "(20%He),(80%Ar)"
    controls = {}
    ion_rows = dict(rows)
    ions, slots = add_ions(data, ion_rows)
    # Preserve the intentionally discontinuous Ar+ control. Use identical H/S
    # polynomials on both sides of 1500 K for the successful inverse runs.
    discontinuous = bytearray(ions)
    for field in (2, 9):
        struct.pack_into("<f", ions, offset(slots["Ar+"] + 1, field), ion_rows["Ar+"][0][1][field])

    def target(axis, state):
        props = state["properties"]
        value = {"I": props["enthalpy_J"], "S": props["entropy_J_per_K"],
                 "U": props["enthalpy_J"] - state["pressure_Pa"] * props["ideal_gas_volume_m3"]}[axis]
        return value / 1000

    def recovered(point, key):
        assert point["status"] == "ok", point
        assert "temperature_candidates" not in point
        result = point["result"]
        lo, hi = result["temperature_bracket_K"]
        assert 1000 <= lo <= result[key]["temperature_K"] <= hi <= 4000
        return result[key]

    def check_neutral_intervals(point):
        records = point["astra_intervals"]
        assert len(records) == len(point["candidates"])
        assert {r["species"] for r in records} == set(point["candidates"])
        for r in records:
            assert r["active"] and (r["minimum_K"], r["maximum_K"]) == rows[r["species"]][0][1][:2]

    def check_ion_intervals(doc, point, solved, coord):
        t = solved["temperature_K"]
        check_ion_point(doc, point, t, 1 if coord == "V=1" else None, state=solved)
        for item in point["thermodynamic_data"]["species"]:
            name = item["species"]
            bounds = (1, 100000) if name == "e-" else next(
                v[:2] for _, v in ion_rows[name] if v[0] <= t <= v[1])
            assert (item["minimum_K"], item["maximum_K"]) == bounds, item

    # Derive independent targets from each source. The two solved temperatures
    # must report different Ar+ intervals even though they share a bracket.
    cases = (("P=.1", "IS", "tp_result"), ("V=1", "US", "tv_result"))
    for mode, catalog in (("Noion", None), ("Ion", None), ("Ion", ions), ("Noion", data)):
        installed = catalog is not None
        if installed:
            bas.write_bytes(catalog)
        candidates = "He,Ar,He+,Ar+,e-" if mode == "Ion" else "He,Ar"
        for coord, axes, key in cases:
            direct = invoke(f"<{mode}>{coord},T=1375,2500,{mix};", expected=3 if installed else 0)
            states = [p["result"] for p in direct["points"]]
            assert [s["temperature_K"] for s in states] == [1375, 2500]
            for axis in axes:
                values = ",".join(f"{target(axis, state):.17g}" for state in states)
                job = f"<{mode}>{coord},{axis}={values},{mix};"
                doc = invoke(job, *args, expected=3 if installed else 0)
                assert len(doc["points"]) == 2
                for point, state in zip(doc["points"], states):
                    assert set(point["candidates"]) == set(candidates.split(","))
                    solved = recovered(point, key)
                    same_state(solved, state)
                    if installed and mode == "Ion":
                        check_ion_intervals(doc, point, solved, coord)
                    elif installed:
                        check_neutral_intervals(point)
                if not installed:
                    assert doc["status"] == "complete" and doc["thermodynamic_data"]["kind"] == "NASA9_pinned"
                    controls[mode, coord, axis] = (job, doc)
                    continue
                control_job, control = controls[mode, coord, axis]
                if mode == "Ion":
                    check_ion_source(doc, ions)
                else:
                    check_source(doc)
                assert job != control_job
                manual = invoke(control_job, *args, "--candidates", candidates, expected=0)
                assert manual["thermodynamic_data"] == control["thermodynamic_data"]
                assert len(manual["points"]) == 2
                for actual, expected in zip(manual["points"], control["points"]):
                    same_state(recovered(actual, key), recovered(expected, key))

    # Pure carbon stays condensed in this fixture. Invert two targets in
    # different BAS intervals without prescribing the products.
    bas.write_bytes(data)
    carbon = invoke("<Noion>P=.1,T=1200,2400,[C]=1;")
    values = ",".join(f"{target('S', p['result']):.17g}" for p in carbon["points"])
    job = f"<Noion<PrM>P=.1,S={values},[C]=1;"
    inverse = invoke(job, *args)
    check_source(inverse)
    warning = "собственный объём конденсата неизвестен"
    assert sum(warning in w for w in inverse["warnings"]) == 1
    assert len(inverse["points"]) == 2
    for point, temperature in zip(inverse["points"], (1200, 2400)):
        state = recovered(point, "tp_result")
        assert abs(state["temperature_K"] - temperature) < .001
        assert state["properties"]["ideal_gas_volume_m3"] == 0
        assert set(point["candidates"]) == CARBON_ARGON - {"Ar"}
        positive = {s["name"]: s["amount_mol"] for s in state["species"] if s["amount_mol"] > 0}
        assert set(positive) == {"C(c)"}
        close(positive["C(c)"] * 0.0120107, 1)
    report = invoke(job, *args, "--dos-output")
    assert report.count(warning) == 1 and report.count("C(c) [конденсированная] =") == 2

    # Ions remain candidates even when the stable gas amount is exactly zero.
    bas.write_bytes(ions)
    for axis in ("I", "S"):
        values = ",".join(f"{target(axis, p['result']):.17g}" for p in carbon["points"])
        job = f"<Ion<PrM>P=.1,{axis}={values},[C]=1;"
        inverse = invoke(job, *args)
        assert inverse["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
        assert len(inverse["points"]) == 2
        for point, temperature in zip(inverse["points"], (1200, 2400)):
            state = recovered(point, "tp_result")
            assert abs(state["temperature_K"] - temperature) < .001
            assert state["ionized"] and state["charge_residual_mol"] == 0
            assert {"C(c)", "C+", "e-"} <= set(point["candidates"])
            assert state["properties"]["ideal_gas_volume_m3"] == 0
            assert [s["name"] for s in state["species"] if s["amount_mol"]] == ["C(c)"]
        assert invoke(job, *args, "--dos-output").count(warning) == 1
    bas.write_bytes(data)

    # The mixture enthalpy changes with N. Both targets must return the same
    # temperature, and the second inventory must not retain the first one's He.
    pure = [invoke(f"<Noion>P=.1,T=2500,(100%{gas});")["points"][0]["result"] for gas in ("He", "Ar")]
    he, ar = (state["properties"]["enthalpy_J"] / 1000 for state in pure)
    series = invoke(f"<Noion>P=.1,I=0,(N0%He[{he:.17g}]),(N1%Ar[{ar:.17g}]),N0=20,0,N1=80,100;", *args)
    check_source(series)
    first, second = series["points"]
    assert set(first["candidates"]) == {"He", "Ar"} and second["candidates"] == ["Ar"]
    check_neutral_intervals(first)
    check_neutral_intervals(second)
    mixed = invoke(f"<Noion>P=.1,T=2500,{mix};")
    same_state(recovered(first, "tp_result"), mixed["points"][0]["result"])
    same_state(recovered(second, "tp_result"), pure[1])

    # The target lies within the He fit, but the upper search bound does not.
    limited = bytearray(ions)
    struct.pack_into("<f", limited, offset(rows["He"][0][0], 1), 3500)
    bas.write_bytes(limited)
    for job, baseline in controls.values():
        fallback = invoke(job, *args, expected=0)
        assert fallback["thermodynamic_data"] == baseline["thermodynamic_data"]
        assert fallback["points"] == baseline["points"]
        assert any("NASA" in warning and "ASTRA.BAS" in warning for warning in fallback["warnings"])

    # A jump in Ar+ at 1500 K leaves either a gap or an overlap in the
    # attainable targets. Never interpolate through it or pick one of two roots.
    for overlap in (False, True):
        if overlap:
            struct.pack_into("<f", discontinuous, offset(slots["Ar+"] + 1, 2), 46)
        bas.write_bytes(discontinuous)
        for coord, axes, key in cases:
            direct = invoke(f"<Ion>{coord},T=1250,1500,1500.001,2750,{mix};")
            states = [p["result"] for p in direct["points"]]
            for axis in axes:
                low, left, right, high = (target(axis, state) for state in states)
                assert (right < left) == overlap and right != left
                # The node does not meet the right-hand target. Two matching
                # neighbours on that same fit still describe one solution.
                a = math.nextafter(1500, math.inf)
                b = math.nextafter(a, math.inf)
                ref = invoke(f"<Ion>{coord},T={a:.17g},{mix};")["points"][0]["result"]
                edge_job = f"<Ion>{coord},{axis}={target(axis,ref):.17g},{mix};"
                point, = invoke(edge_job, "--t-min", "1500", "--t-max", repr(b))["points"]
                solved = recovered(point, key)
                assert solved["temperature_K"] == a
                same_state(solved, ref)
                if not overlap and axis == "I":
                    # The final open segment can contain zero or one binary64
                    # temperatures. The earlier, verified root must survive.
                    top = 1500.0
                    for _ in range(2):
                        top = math.nextafter(top, math.inf)
                        short = invoke(f"<Ion>{coord},I={low:.17g},{mix};",
                                       "--t-min", "1000", "--t-max", repr(top))
                        same_state(recovered(short["points"][0], key), states[0])
                between = (left + right) / 2
                job = f"<Ion>{coord},{axis}={low:.17g},{left:.17g},{between:.17g},{high:.17g},{mix};"
                doc = invoke(job, *args)
                check_ion_source(doc, discontinuous)
                assert len(doc["points"]) == 4
                report = invoke(job, *args, "--dos-output")
                assert report.count("Найденные варианты") == (2 if overlap else 0)
                for point in doc["points"]:
                    for root in point.get("temperature_candidates", []):
                        heading = f"T = {root['temperature_K']:.17g} К, P = "
                        assert heading in report
                        lines = report.split(heading, 1)[1].splitlines()
                        assert any("  Ar=" in line for line in lines[1:3])
                for i, point in enumerate(doc["points"]):
                    if i == 2 or (overlap and i == 1):
                        assert point["status"] == "error" and "result" not in point
                        assert "ASTRA.BAS" in point["error"]
                        assert ("несколько решений" if overlap else "не подтверждено") in point["error"]
                        if not overlap:
                            assert "temperature_candidates" not in point
                            continue
                        # The active Ar+ jump gives distinct solutions. Replay
                        # each reported state as an independent direct job.
                        roots = point["temperature_candidates"]
                        t1, t2 = (root["temperature_K"] for root in roots)
                        assert (t1 == 1500 if i == 1 else t1 < 1500) and 1500 < t2, (coord, axis, t1, t2)
                        replay = invoke(f"<Ion>{coord},T={t1:.17g},{t2:.17g},{mix};")
                        assert len(replay["points"]) == 2
                        for root, ref in zip(roots, replay["points"]):
                            close(target(axis, root), left if i == 1 else between)
                            check_ion_point(replay, ref, root["temperature_K"], 1 if coord == "V=1" else None,
                                            state=root)
                            same_state(root, ref["result"])
                        continue
                    solved = recovered(point, key)
                    same_state(solved, states[i])
                    check_ion_intervals(doc, point, solved, coord)
                    if i == 1:
                        assert solved["temperature_K"] == 1500

    # A positive trace crosses a discontinuous fit, while the bulk target
    # matches at the node and its immediate floating-point neighbours.
    # Keep the exact table entry and its own trace concentration.
    trace_fit = bytearray(ions)
    for part in (0, 1):
        struct.pack_into("<f", trace_fit, offset(slots["Ar+"] + part, 2), -440 - 20*part)
    bas.write_bytes(trace_fit)
    upper = math.nextafter(1500, math.inf)
    for coord, axes, key in cases:
        direct = invoke(f"<Ion>{coord},T=1500,{upper:.17g},{mix};")
        node, right = [p["result"] for p in direct["points"]]
        def trace_amount(state):
            return next(s["amount_mol"] for s in state["species"] if s["name"]=="Ar+")
        assert 0 < trace_amount(right) < trace_amount(node) < 1e-12
        for axis in axes:
            job = f"<Ion>{coord},{axis}={target(axis,node):.17g},{mix};"
            step = math.ulp(1500.)
            windows = [(1, 1), (2, 1), (1, 2), (2, 2), (0, 2), (2, 0), (5, 5)]
            for bounds in [args] + [("--t-min", repr(1500-a*step), "--t-max", repr(1500+b*step))
                                    for a, b in windows]:
                point, = invoke(job,*bounds)["points"]
                solved = recovered(point,key)
                assert solved["temperature_K"] == 1500
                assert point["result"]["temperature_bracket_K"] == [1500,1500]
                assert trace_amount(solved) == trace_amount(node)
                assert "temperature_candidates" not in point
                assert not point.get("warnings"), (axis, bounds, point["warnings"])

    # At 2500 K only C(c) changes fits. Keep it strictly absent on both
    # sides, so the adjacent gas states describe the same boundary root.
    inactive = bytearray(data)
    for slot, _ in rows["C(c)"]:
        struct.pack_into("<f", inactive, offset(slot, 2), 12)
    bas.write_bytes(inactive)
    temperatures = (2350, math.nextafter(2500, 0), 2500, math.nextafter(2500, math.inf))
    values = ",".join(f"{t:.17g}" for t in temperatures)
    errors = []
    for coord, axes, key in cases:
        direct = invoke(f"<Noion>{coord},T={values},(10%C),(90%Ar);")
        check_source(direct, inactive)
        states = [p["result"] for p in direct["points"]]
        assert [s["temperature_K"] for s in states] == list(temperatures)
        for point, state in zip(direct["points"], states):
            solid, = (s for s in state["species"] if s["name"] == "C(c)")
            assert solid["phase"] == "condensed" and solid["amount_mol"] == 0
            fit, = (r for r in point["astra_intervals"] if r["active"] and r["species"] == "C(c)")
            assert fit["minimum_K"] == (1500 if state["temperature_K"] <= 2500 else 2500)
        same_state(states[1], states[2])
        same_state(states[2], states[3])
        for axis in axes:
            targets = ",".join(f"{target(axis, s):.17g}" for s in (states[0], states[2]))
            doc = invoke(f"<Noion>{coord},{axis}={targets},(10%C),(90%Ar);",
                         "--t-min", "2200", "--t-max", "2700")
            check_source(doc, inactive)
            control, boundary = doc["points"]
            same_state(recovered(control, key), states[0])
            if boundary["status"] != "ok":
                errors.append((coord, axis, boundary.get("error")))
                continue
            solved = recovered(boundary, key)
            same_state(solved, states[2])
            assert solved["temperature_K"] == 2500 and boundary["result"]["temperature_bracket_K"] == [2500, 2500]
            fit, = (r for r in boundary["astra_intervals"] if r["active"] and r["species"] == "C(c)")
            assert (fit["minimum_K"], fit["maximum_K"]) == (1500, 2500)

            # Only three representable temperatures fit inside this bracket.
            # The inactive condensate must not turn them into three roots.
            narrow = invoke(f"<Noion>{coord},{axis}={target(axis, states[2]):.17g},(10%C),(90%Ar);",
                            "--t-min", repr(temperatures[1]), "--t-max", repr(temperatures[3]))
            check_source(narrow, inactive)
            node, = narrow["points"]
            exact = recovered(node, key)
            assert exact["temperature_K"] == 2500 and node["result"]["temperature_bracket_K"] == [2500, 2500]
            same_state(exact, states[2])
    assert not errors, errors


def check_uv_composition_ranges(invoke, bas, data, rows, check_source):
    # He needs a hotter search than Ar permits. Ar needs a colder search
    # than He permits. Ne solves in the default range and keeps its index.
    catalog = bytearray(data)
    bounds = {"He": [700, 6000], "Ar": [300, 4500]}
    for gas, (lo, hi) in bounds.items():
        slot = rows[gas][0][0]
        struct.pack_into("<f", catalog, offset(slot, 0), lo)
        struct.pack_into("<f", catalog, offset(slot, 1), hi)
    bas.write_bytes(catalog)
    # Only NASA covers Ar at 250 K here. Keep the primary BAS error,
    # verify the entire retry and identify the different source.
    for pair in ("P=.1,I=-25", "V=1,S=3.92", "V=1,U=-77.0869403"):
        source = f"<Noion>{pair},(100%Ar);"
        initial = invoke(source)
        assert initial["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
        point, = initial["points"]
        hint = point["temperature_hint"]
        assert point["status"] == "error" and hint["nasa_fallback"] and hint["range_K"] == [200, 300]
        assert any("вместо ASTRA.BAS используется NASA" in w for w in point["warnings"])
        retry = invoke(source, "--t-min", "200", "--t-max", "300", expected=0)
        assert retry["thermodynamic_data"]["kind"] == "NASA9_pinned"
        kind = "tp_result" if pair.startswith("P") else "tv_result"
        assert retry["points"][0]["result"][kind]["temperature_K"] == hint["temperature_K"]
    temperatures = {"He": 5200, "Ne": 2200, "Ar": 550}
    components = []
    for index, (gas, t) in enumerate(temperatures.items()):
        direct = invoke(f"<Noion>V=1,T={t},(100%{gas});")
        check_source(direct, catalog)
        state = direct["points"][0]["result"]
        u = (state["properties"]["enthalpy_J"] - state["pressure_Pa"]) / 1000  # V = 1
        components.append(f"(N{index}%{gas}[{u:.17g}])")

    for first, last in (("He", "Ar"), ("Ar", "He")):
        start, end = ("100,0,0", "0,0,100") if first == "He" else ("0,0,100", "100,0,0")
        job = "<Noion>V=1,U=0," + ",".join(components) + f",N0={start},N1=0,100,0,N2={end};"
        manual = invoke(job, "--t-min", "1000", "--t-max", "4000")
        assert "segment_analysis" not in manual
        doc = invoke(job)
        # A manual replay of the whole grid above 4500 K cannot use BAS for
        # all compositions. The hint is separate from the local BAS roots.
        hot = 0 if first == "He" else 2
        for i, (actual, original) in enumerate(zip(doc["points"], manual["points"], strict=True)):
            primary = dict(actual)
            if i == hot:
                hint = primary.pop("temperature_hint")
                assert hint["nasa_fallback"] and hint["temperature_K"] > 4500
                warning, = primary.pop("warnings")
                assert "вместо ASTRA.BAS используется NASA" in warning and "отличаться" in warning
                lo, hi = hint["range_K"]
                retry = invoke(job, "--t-min", str(lo), "--t-max", str(hi))
                assert retry["thermodynamic_data"]["kind"] == "NASA9_pinned"
                state = retry["points"][i]["result"]["tv_result"]
                close(state["temperature_K"], hint["temperature_K"])
            assert primary == original
        assert [p["status"] for p in doc["points"]] == ["error", "ok", "error"]
        close(doc["points"][1]["result"]["tv_result"]["temperature_K"], temperatures["Ne"])
        assert doc["segment_analysis_range_origin"] == "catalog"
        analysis = doc["segment_analysis"]
        assert analysis["roots"] == 2, (first, last, analysis["roots"], analysis["requested_temperature_K"])
        assert analysis["requested_temperature_K"] == [300, 6000]
        assert [p["index"] for p in analysis["points"]] == [0, 2]
        for point, gas in zip(analysis["points"], (first, last)):
            assert point["requested_temperature_K"] == bounds[gas]
            segment, = point["segments"]
            assert segment["open_interval_K"] == bounds[gas] and segment["status"] == "root"
            state = segment["result"]["state"]
            assert [a["name"] for a in state["amounts"]] == [gas]
            assert abs(state["temperature_K"] - temperatures[gas]) < .001
            close(state["ideal_gas_volume_m3"], 1)
        check_source(doc, catalog)

    # 256 invalid FIX points must not exhaust the planner's point limit.
    # All Xe belongs to fixed Xe2, whose fit still constrains the search.
    struct.pack_into("<f", catalog, offset(rows["Xe2"][-1][0], 1), 5600)
    bas.write_bytes(catalog)
    mix = "(73.7414%He),(26.2586%Xe),FIX=Xe2-1"
    state = invoke(f"<Noion>V=1,T=5000,{mix};")["points"][0]["result"]
    u = (state["properties"]["enthalpy_J"] - state["pressure_Pa"]) / 1000
    axis = ",".join(f"{u + i:.17g}" for i in range(4))
    job = (f"<Noion>V=1,2,3,4,U={axis},(N0%He),(N1%Xe),N0=" + "100," * 16 +
           "73.7414,N1=" + "0," * 16 + "26.2586,FIX=Xe2-1;")
    doc = invoke(job)
    check_source(doc, catalog)
    assert len(doc["points"]) == 272
    assert all("FIX" in p["error"] for p in doc["points"][:256])
    analysis = doc["segment_analysis"]
    assert [p["index"] for p in analysis["points"]] == list(range(256, 272))
    assert 0 < analysis["roots"] <= 16 and analysis["probes"] <= 512
    first = analysis["points"][0]
    assert first["requested_temperature_K"] == [700, 5600]
    root, = (s["result"]["state"] for s in first["segments"] if s["status"] == "root")
    assert abs(root["temperature_K"] - 5000) < .001


def check_bas_constraints(invoke, bas, data, rows, check_source):
    # Both excluded species exist in BAS but have no usable fit at 1000 K.
    clipped = bytearray(data)
    for name in ("Xe2", "C(c)"):
        struct.pack_into("<f", clipped, offset(rows[name][0][0], 0), 1300)
    enthalpy = {}
    for name, records in rows.items():
        _, fit = records[0]
        enthalpy[name] = (fit[3] * 1000 + fit[9]) * 4.184
    xenon = "(50%Xe),(50%Ar)"
    for constraint, mix, free in (
        ("DEL=Xe2", xenon, {"Xe", "Ar"}),
        ("DEL=K*C", "(10%C),(90%Ar)", CARBON_ARGON - {"C(c)"}),
        ("FIX=Xe2-1", xenon, {"Xe", "Ar"}),
        # 262.586 g of Xe gives exactly one mol of Xe2. Only Ar remains free.
        ("FIX=Xe2-1", "(26.2586%Xe),(73.7414%Ar)", {"Ar"}),
    ):
        fixed = constraint.startswith("FIX")
        catalog = data if fixed else clipped
        bas.write_bytes(catalog)
        expected = free | ({"Xe2"} if fixed else set())
        for coord, volume in (("P=.1", None), ("V=1", 1)):
            if not fixed:
                invoke(f"<Noion>{coord},T=1000,{mix};", expected=2)
            job = f"<Noion>{coord},T=1000,{mix},{constraint};"
            doc = invoke(job)
            check_source(doc, catalog)
            point, = doc["points"]
            assert point["status"] == "ok" and set(point["candidates"]) == free, point
            state = point["result"]
            amounts = {sp["name"]: sp["amount_mol"] for sp in state["species"]}
            assert amounts.keys() == expected and len(state["species"]) == len(expected)
            intervals = point.get("astra_intervals", doc["thermodynamic_data"].get("astra_intervals", []))
            active = {r["species"] for r in intervals if r["active"]}
            if fixed:
                entry, = doc["fixed_species"]
                assert entry["resolved"] == "Xe2" and entry["amount_mol_per_kg"] == amounts["Xe2"] == 1
                assert "Xe2" in active
            else:
                entry, = doc["excluded_species"]
                assert entry["resolved"] == ("Xe2" if mix == xenon else "C(c)")
                assert entry["resolved"] not in active
            for element, total in doc["input"]["element_moles"].items():
                close(sum(n * ATOMS[name].get(element, 0) for name, n in amounts.items()), total)
            props = state["properties"]
            close(state["temperature_K"], 1000)
            if volume is None:
                close(state["pressure_Pa"], 100000)
            else:
                close(props["ideal_gas_volume_m3"], volume)
            close(state["pressure_Pa"] * props["ideal_gas_volume_m3"], sum(amounts.values()) * R * 1000)
            h = sum(n * enthalpy[name] for name, n in amounts.items())
            close(props["enthalpy_J"], h)
            if coord == "P=.1" and mix == xenon:
                inverse = invoke(job.replace("T=1000", f"I={h/1000:.17g}"), "--t-min", "800", "--t-max", "1200")
                check_source(inverse, catalog)
                solved, = inverse["points"]
                assert solved["status"] == "ok" and set(solved["candidates"]) == free, solved
                same_state(solved["result"]["tp_result"], state)

    # Unsigned phase markers preserve the input spelling in the report.
    bas.write_bytes(data)
    for operation, suffix, field in (("FIX", "-.25", "fixed_species"), ("DEL", "", "excluded_species")):
        job = f"<Noion>P=.1,T=1000,(10%C),(90%Ar),{operation}=K*C{suffix};"
        ref = invoke(job)
        assert ref["points"][0]["status"] == "ok"
        for marker in ("0", "1", "12", "01"):
            doc = invoke(job.replace("K*", marker + "*"))
            check_source(doc, data)
            entry, = doc[field]
            assert entry["input"] == marker + "*C" and entry["resolved"] == "C(c)"
            assert doc["points"] == ref["points"]

    # A missing fixed fit in the installed catalog affects only that point.
    bas.write_bytes(clipped)
    for axis in ("P=.1", "V=1"):
        job = f"<Noion>{axis},T=1000,1500,{xenon},FIX=Xe2-1;"
        grid = invoke(job)
        check_source(grid, clipped)
        bad, valid = grid["points"]
        assert bad["status"] == "error" and "Xe2" in bad["error"] and "result" not in bad
        assert valid["status"] == "ok" and set(valid["candidates"]) == {"Xe", "Ar"}, valid
        fit, = (r for r in valid["astra_intervals"] if r["active"] and r["species"] == "Xe2")
        assert (fit["minimum_K"], fit["maximum_K"]) == (1300, 1500)
        assert {s["name"]: s["amount_mol"] for s in valid["result"]["species"]}["Xe2"] == 1
        same_state(valid["result"], invoke(job.replace("1000,1500", "1500"))["points"][0]["result"])


def check_bas_temperature_limits(invoke, bas, data, rows, check_source):
    # Shorten just the O2 fit. O, O3 and Ar would still allow a spurious
    # partial BAS calculation. Compare the whole point with a clean install.
    axes = ("P=.1", "V=1")
    oxygen = "(80%O2),(20%Ar)"
    limits = ",DEL=O3,FIX=O2-1"
    nasa = {(axis, suffix): invoke(f"<Noion>{axis},T=3501,{oxygen}{suffix};", expected=0)["points"][0]
            for axis in axes for suffix in ("", limits)}
    clipped = bytearray(data)
    for name in ("O2", "Xe2", "C(c)"):
        struct.pack_into("<f", clipped, offset(rows[name][-1][0], 1), 3500)
    struct.pack_into("<f", clipped, offset(rows["N2"][0][0], 0), 1100)
    bas.write_bytes(clipped)
    for axis in axes:
        for suffix in ("", limits):
            mix = oxygen + suffix if suffix else "(N0%O2),(N1%Ar),N0=80,0,N1=20,100"
            doc = invoke(f"<Noion>{axis},T=3500,3501,3500,{mix};")
            assert doc["thermodynamic_data"]["kind"] == "mixed_pinned_nasa_astra_unverified", (axis, mix)
            first, hot, last, *argon = doc["points"]
            assert all(p["status"] == "ok" for p in doc["points"])
            for point in (first, last, *argon):
                assert point["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"
            same_state(first["result"], last["result"])
            assert hot["thermodynamic_data"]["kind"] == "NASA9_pinned" and not hot.get("astra_intervals")
            assert any("ASTRA.BAS" in w and "NASA" in w for w in hot["warnings"])
            ref = nasa[axis, suffix]
            assert hot["candidates"] == ref["candidates"]
            same_state(hot["result"], ref["result"])
            if suffix:
                amounts = {sp["name"]: sp["amount_mol"] for sp in hot["result"]["species"]}
                assert amounts["O2"] == 1 and "O3" not in amounts
            else:
                assert len(argon) == 3 and all(p["candidates"] == ["Ar"] for p in argon)

        # An excluded gas needs no fit. An unavailable FIX, an expired
        # non-nickel condensate or a lower bound fails only its own point.
        excluded = invoke(f"<Noion>{axis},T=3501,{oxygen},DEL=O2;")
        check_source(excluded, clipped)
        assert set(excluded["points"][0]["candidates"]) == {"O", "O3", "Ar"}

        # Xe2 is known only to BAS. At 9000 K the NASA fallback needs its
        # identity for the xenon row, but neither pure argon row can form it.
        prefix = f"<Noion>{axis},T=9000,"
        single = invoke(prefix + "(0%Xe),(50%Ar),DEL=Xe2;", expected=0)
        grid = invoke(prefix + "(N0%Xe),(50%Ar),N0=0,50,0,DEL=Xe2;", expected=0)
        assert grid["excluded_species"] == [{"input": "Xe2", "resolved": "Xe2"}]
        first, xenon, last = grid["points"]
        assert xenon["status"] == "ok" and "Xe2" not in xenon["candidates"]
        assert sum("DEL=Xe2" in w and "NASA" in w for w in xenon["warnings"]) == 1
        for argon in (first, last):
            assert argon["thermodynamic_data"]["kind"] == "NASA9_pinned"
            assert argon["status"] == "ok" and argon["candidates"] == ["Ar"]
            same_state(argon["result"], single["points"][0]["result"])

        # A neutral exclusion stays inactive even when the remaining
        # gases can ionize. The other row must still validate Xe2.
        bas.write_bytes(add_ions(clipped, dict(rows))[0])
        prefix = f"<Ion>{axis},T=9000,"
        single, = invoke(prefix + "(100%Ar),DEL=Xe2;", expected=0)["points"]
        grid = invoke(prefix + "(N0%Xe),(50%Ar),N0=50,0,DEL=Xe2;", expected=0)
        xenon, argon = grid["points"]
        assert xenon["status"] == "ok" and "Xe2" not in xenon["candidates"]
        assert sum("DEL=Xe2" in w and "NASA" in w for w in xenon["warnings"]) == 1
        assert argon["status"] == "ok" and argon["candidates"] == single["candidates"], argon
        assert set(argon["candidates"]) == {"Ar", "Ar+", "e-"}
        same_state(argon["result"], single["result"])
        bas.write_bytes(clipped)

        mixed = invoke(f"<Noion>{axis},T=1000,9000,1000,(100%Xe),DEL=Xe2;")
        assert all(p["status"] == "ok" and "Xe2" not in p["candidates"] for p in mixed["points"])
        assert [any("DEL=Xe2" in w for w in p.get("warnings", [])) for p in mixed["points"]] == [False, True, False]
        table = ";\nAr,300,6000,50,5,0,0,0,0,0,0;\nEND"
        for t, base in ((1000, "ASTRA.BAS"), (9000, "NASA9_pinned")):
            prefix = f"<Noion<Incomp>{axis},T={t},"
            grid = invoke(prefix + "(N0%Xe),(50%Ar),N0=50,0,DEL=Xe2" + table)
            xenon, argon = grid["points"]
            if t == 1000:
                assert xenon["status"] == "ok" and "Xe2" not in xenon["candidates"]
            else:
                assert xenon["status"] == "ok" and "Xe2" not in xenon["candidates"]
                assert any("DEL=Xe2" in w and "NASA" in w for w in xenon["warnings"])
            single = invoke(prefix + "(100%Ar),DEL=Xe2" + table)
            assert single["excluded_species"] == grid["excluded_species"] == [{"input": "Xe2", "resolved": "Xe2"}]
            reference, = invoke(prefix + "(100%Ar)" + table)["points"]
            for point in (argon, single["points"][0]):
                assert point["status"] == "ok" and point["incomp_base"] == base
                same_state(point["result"], reference["result"])
            # Xe9 is missing in every source. Xe2 must still be resolved
            # against BAS, even if this composition has no xenon.
            unknown = invoke(prefix + "(100%Ar),DEL=Xe9" + table)
            same_state(unknown["points"][0]["result"], reference["result"])
            combined = invoke(prefix + "(N0%Xe),(50%Ar),N0=50,0,DEL=Xe9,Xe2" + table)
            assert combined["points"]==grid["points"]
            assert combined["excluded_species"]==grid["excluded_species"]
            for doc in (unknown,combined):
                assert sum("DEL=Xe9" in w and "пропущено" in w for w in doc["warnings"])==1

        for temps, mix, name in (
            ("3500,3501,3500", "(80%Xe),(20%Ar),FIX=Xe2-1", "Xe2"),
            ("3500,3501,3500", "(10%C),(90%Ar)", "C(c)"),
            ("1100,1000,1100", "(100%N2)", "N2"),
        ):
            first, bad, last = invoke(f"<Noion>{axis},T={temps},{mix};")["points"]
            assert bad["status"] == "error" and name in bad["error"] and "result" not in bad, bad
            assert first["status"] == last["status"] == "ok", last
            same_state(first["result"], last["result"])

    # An invalid first composition never selected a catalog. Both valid
    # compositions use NASA even though the job started with an installed BAS.
    doc = invoke("<Noion>P=.1,T=3501,(N0%O2),(N1%Ar),N0=0,100,80,N1=0,0,20;")
    assert doc["thermodynamic_data"]["kind"] == "NASA9_pinned"
    bad, *valid = doc["points"]
    assert bad["status"] == "error" and "thermodynamic_data" not in bad
    assert len(valid) == 2 and all(p["status"] == "ok" for p in valid)
    assert all(p["thermodynamic_data"]["kind"] == "NASA9_pinned" for p in valid)

    # The supplement matches nitrogen. Only the oxygen composition needs
    # a fallback, and its actual source is NASA, so no BAS phase warning.
    supplement = bas.parent / "data" / "astra-incomp.txt"
    supplement.parent.mkdir()
    supplement.write_text("N2,300,6000,50,12,0,0,0,0,0,7000;\nEND", encoding="ascii")
    doc = invoke("<Noion>P=.1,T=3501,(N0%N2),(N1%O2),N0=100,0,N1=0,100;")
    assert [p["thermodynamic_data"]["kind"] for p in doc["points"]] == [
        "user_supplied_astra_unverified", "NASA9_pinned"]
    assert doc["points"][0]["incomp_base"] == "ASTRA.BAS"
    assert doc["thermodynamic_data"]["kind"] == "mixed_pinned_nasa_astra_unverified"
    assert all(p["status"] == "ok" for p in doc["points"])
    assert not any("выбрана локальная ASTRA.BAS" in w or "фазы из ASTRA.BAS" in w for w in doc["warnings"])
    supplement.unlink()
    supplement.parent.rmdir()

    # An internal discontinuity remains a malformed catalog.
    struct.pack_into("<f", clipped, offset(rows["O3"][1][0], 0), 1600)
    bas.write_bytes(clipped)
    invoke("<Noion>P=.1,T=1300,1550,1600,(100%O2);", expected=2, error_source=b"discontinuous gas intervals")
    bas.unlink()


def check_inactive_phases(invoke, bas, data, rows):
    # These two directory entries have no usable coefficients. They can
    # identify a DEL but must never contribute an interval to equilibrium.
    prefix = "P=.1,T=1000,(90%H2O),(10%N2)"
    bas.write_bytes(data)
    invoke(f"<Noion>{prefix},DEL=K*H2O2;", expected=2, error_source=b"DEL species is unavailable")
    overlay = ";\nAr,300,6000,50,5,0,0,0,0,0,0;\nEND"
    invoke(f"<Noion<Incomp>{prefix},DEL=K*H2O2" + overlay, expected=2, error_source=b"DEL species is unavailable")
    for mode, catalog in (("Noion", bytearray(data)), ("Ion", add_ions(data, dict(rows))[0])):
        put_row(catalog, 203, 101080000, 2020000, ())
        put_row(catalog, 204, 107010800, 2040300, ())
        bas.write_bytes(catalog)
        job = f"<{mode}>{prefix}"
        invoke(job + ",DEL=K*H2O;", expected=2, error_source=b"DEL species is unavailable")
        controls = [invoke(job + suffix)["points"][0] for suffix in (";", ",DEL=H2O2;")]
        table_job = f"<{mode}<Incomp>{prefix}"
        baseline = invoke(table_job + overlay)["points"][0]
        assert baseline["incomp_base"] == "ASTRA.BAS"
        for clause, name in (("K*H2O2", "H2O2(c)"), ("K*N2H4O3", "N2H4O3(c)")):
            for table in (overlay, overlay.replace("Ar,", clause + ",")):
                doc = invoke(table_job + ",DEL=" + clause + table)
                assert doc["excluded_species"] == [{"input": clause, "resolved": name}]
                point, = doc["points"]
                assert point["incomp_base"] == "ASTRA.BAS"
                assert point["candidates"] == baseline["candidates"] and "H2O2" in point["candidates"]
                same_state(point["result"], baseline["result"])
        for clause, names in (
            ("K*H2O2", ["H2O2(c)"]),
            ("12*H2O2", ["H2O2(c)"]),
            ("K*N2H4O3", ["N2H4O3(c)"]),
            ("K*H2O2,H2O2", ["H2O2(c)", "H2O2"]),
            ("H2O2,K*H2O2", ["H2O2", "H2O2(c)"]),
        ):
            source = job + ",DEL=" + clause + ";"
            direct = invoke(source)
            point, = direct["points"]
            ref = controls["H2O2" in names]
            assert point["status"] == "ok" and point["candidates"] == ref["candidates"]
            assert ("H2O2" in point["candidates"]) == ("H2O2" not in names)
            assert not {"H2O2(c)", "N2H4O3(c)"}.intersection(point["candidates"])
            same_state(point["result"], ref["result"])
            h = point["result"]["properties"]["enthalpy_J"] / 1000
            inverse = invoke(source.replace("T=1000", f"I={h:.17g}"), "--t-min", "800", "--t-max", "1200")
            for doc in (direct, inverse):
                assert doc["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
                assert [e["resolved"] for e in doc["excluded_species"]] == names
            solved, = inverse["points"]
            assert solved["status"] == "ok" and set(solved["candidates"]) == set(ref["candidates"]), solved
            same_state(solved["result"]["tp_result"], point["result"])


def check_ion_bas_constraints(invoke, bas, data, rows):
    ionized, slots = add_ions(data, dict(rows))
    # Only a verified BAS ion may be absent from an ordinary NASA fallback.
    for coord in ("P=.1", "V=.1"):
        start=f"<Ion>{coord},T=3000,9000,2000,(80%N2),(20%O2),DEL="
        bas.write_bytes(data)
        invoke(start+"+1*N1O2;", expected=2, error_source=b"+1*N1O2")
        bas.write_bytes(ionized)
        warning="DEL=+1*N1O2 пропущено при переходе на NASA"
        series=invoke(start+"+1*N1O2,O3;")
        assert [x["resolved"] for x in series["excluded_species"]]==["NO2+","O3"]
        for i,point in enumerate(series["points"]):
            assert point["status"]=="ok" and not {"O3","NO2+"}.intersection(point["candidates"]), point
            assert any(warning in w for w in point.get("warnings", [])) == (i == 1)
        assert len(series["points"])==3
        assert warning in invoke(start+"+1*N1O2,O3;","--dos-output")
        invoke(start+"+2*N1O2;",expected=2,error_source=b"+2*N1O2")
        invoke(start+"+1*O2N;",expected=2,error_source=b"+1*O2N")
        required=invoke(start.replace("DEL=","FIX=")+"+1*N1O2-.1;")
        assert "FIX species is unavailable" in required["points"][1]["error"]
    # Noion must resolve the excluded ion by identity without loading it as
    # a candidate. The original, neutral-only directory requires NASA.
    neutral = "<Noion>P=.1,.2,T=1000,1500,(N0%He),(80%Ar),N0=20,50"
    bas.write_bytes(data)
    fallback = invoke(neutral + ",DEL=+1*Ar;", expected=0)
    assert len(fallback["points"]) == 8
    assert any("NASA" in w and "DEL" in w for w in fallback["warnings"])
    assert "local_astra_catalog_source" not in fallback["thermodynamic_data"]
    bas.write_bytes(ionized)
    control = invoke(neutral+";")
    excluded = invoke(neutral+",DEL=+1*Ar;")
    assert excluded["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
    assert excluded["excluded_species"] == [{"input":"+1*Ar","resolved":"Ar+"}]
    assert len(excluded["points"]) == 8
    for unlisted in ("+2*Ar", "-1*Ar99"):
        skipped = invoke(neutral+",DEL="+unlisted+";")
        assert skipped["points"] == control["points"] and skipped["warnings"] == control["warnings"]
        assert skipped["excluded_species"] == []
        assert skipped["thermodynamic_data"] == control["thermodynamic_data"]
        combined = invoke(neutral+",DEL="+unlisted+",+1*Ar;")
        assert combined["excluded_species"] == excluded["excluded_species"]
        assert combined["points"] == excluded["points"]
    # The existing NASA extension for inactive electrons also applies on
    # N grids. A second exclusion must not switch the mixture back to BAS.
    for alias in ("e-", "ЭЛ.ГАЗ"):
        for suffix in ("", ",+1*Ar"):
            no_e = invoke(neutral+",DEL="+alias+suffix+";", expected=0)
            assert "local_astra_catalog_source" not in no_e["thermodynamic_data"]
            assert [s["resolved"] for s in no_e["excluded_species"]] == (["e-", "Ar+"] if suffix else ["e-"])
            assert no_e["points"] == fallback["points"]
    # NO2+ is known only to the installed catalog. Keep it in the
    # exclusion list even if another DEL entry selects NASA.
    for nasa_name, resolved in (("e-", "e-"), ("+1*MgCl", "MgCl+")):
        for clause, names in ((f"+1*N1O2,+2*Ar,{nasa_name}", ["NO2+", resolved]),
                              (f"{nasa_name},+1*N1O2", [resolved, "NO2+"])):
            mixed = invoke(neutral+",DEL="+clause+";", expected=0)
            assert [r["resolved"] for r in mixed["excluded_species"]] == names
            assert mixed["points"] == fallback["points"]
            assert "local_astra_catalog_source" not in mixed["thermodynamic_data"]
    for pt, ref in zip(excluded["points"], control["points"]):
        assert pt["status"] == "ok" and set(pt["candidates"]) == {"Ar","He"}
        same_state(pt["result"],ref["result"])
    for coordinate, energy in (("P=.1","I"),("V=1","U")):
        job = f"<Noion>{coordinate},T=1500,[Ar]=1,[He]=1,DEL=+1*Ar;"
        direct = invoke(job)
        ref = direct["points"][0]["result"]
        prop = ref["properties"]
        for axis in (energy, "S"):
            target = prop["entropy_J_per_K"] if axis == "S" else prop["enthalpy_J"]
            if axis == "U":
                target -= ref["pressure_Pa"] * prop["ideal_gas_volume_m3"]
            recovered = invoke(job.replace("T=1500", f"{axis}={target/1000:.17g}"),
                               "--t-min", "1400", "--t-max", "1600")
            assert recovered["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
            assert recovered["excluded_species"] == excluded["excluded_species"]
            solved, = recovered["points"]
            assert set(solved["candidates"]) == {"Ar","He"}
            same_state(solved["result"]["tp_result" if energy=="I" else "tv_result"],ref)
    # Removing the last neutral carrier is deliberate, not a missing BAS fit.
    argon = invoke("<Ion>P=.1,T=3000,[Ar]=1,DEL=Ar;")
    point, = argon["points"]
    assert point["status"] == "ok" and "error" not in point, point
    assert set(point["candidates"]) == {"Ar+", "e-"}
    info = point["thermodynamic_data"]
    assert info["kind"] == "local_astra_bas_unverified"
    assert {r["species"]: r["source"] for r in info["species"]} == {"Ar+": "ASTRA.BAS", "e-": "ASTRA.4/pc"}
    n = {s["name"]: s["amount_mol"] for s in point["result"]["species"]}
    assert n.keys() == {"Ar+", "e-"}
    close(n["Ar+"], argon["input"]["element_moles"]["Ar"])
    close(n["e-"], n["Ar+"])

    # C+ runs out of coverage at the second point. Switching to NASA must
    # not reintroduce the excluded C(c) under its graphite alias C(gr).
    limited = bytearray(ionized)
    struct.pack_into("<f", limited, offset(slots["C+"], 1), 2600)
    bas.write_bytes(limited)
    grid = invoke("<Ion>P=.1,T=2500,3000,(10%C),(90%Ar),DEL=K*C;")
    assert grid["excluded_species"][0]["resolved"] == "C(c)"
    first, second = grid["points"]
    assert first["status"] == "ok" and "C+" in first["candidates"]
    assert second["status"] == "ok" and second["thermodynamic_data"]["kind"] == "NASA9_pinned", second
    assert any("C+" in w and "NASA" in w for w in second["warnings"])
    for point in (first, second):
        assert not {"C(c)", "C(gr)"}.intersection(point["candidates"])
    # The excluded graphite would bind most of the carbon at this point.
    bas.unlink()
    with_graphite = invoke("<Ion>P=.1,T=3000,(10%C),(90%Ar);", expected=0)
    assert any(row["name"] == "C(gr)" and row["amount_mol"] > 8
               for row in with_graphite["points"][0]["result"]["species"])
    reference = invoke("<Ion>P=.1,T=3000,(10%C),(90%Ar),DEL=K*C;", expected=0)
    same_state(second["result"], reference["points"][0]["result"])
    bas.write_bytes(ionized)
    mix = "(50%Xe),(50%Ar)"
    for constraint, excluded, fixed in (
        ("DEL=Xe2", {"Xe2"}, {}),
        ("DEL=+1*Xe", {"Xe+"}, {}),
        ("FIX=Xe2-.5", set(), {"Xe2": .5}),
        ("FIX=Xe2-.5,DEL=+1*Xe", {"Xe+"}, {"Xe2": .5}),
        ("FIX=+1*Ar-.01", set(), {"Ar+": .01}),
        ("FIX=+1*Ar-.01,e--.01", set(), {"Ar+": .01, "e-": .01}),
        ("FIX=+1*Xe-.01,e--.01,DEL=+1*Ar", {"Ar+"}, {"Xe+": .01, "e-": .01}),
    ):
        for axis in ("P=.1", "V=1"):
            source = f"{axis},T=1000,{mix},{constraint};"
            direct = invoke(source)
            point, = direct["points"]
            assert point["status"] == "ok" and point == invoke("<Ion>" + source)["points"][0]
            free = {"Xe", "Xe2", "Ar", "Xe+", "Ar+", "e-"} - excluded - fixed.keys()
            assert set(point["candidates"]) == free
            sources = {r["species"]: r["source"] for r in point["thermodynamic_data"]["species"]}
            assert sources == {s: "ASTRA.4/pc" if s == "e-" else "ASTRA.BAS" for s in free | fixed.keys()}
            n = {s["name"]: s["amount_mol"] for s in point["result"]["species"]}
            assert n.keys() == sources.keys() and all(n[s] == v for s, v in fixed.items())
            if "Ar+" in fixed and "e-" in fixed:
                assert n["Xe+"] == 0
            close(n["Ar"] + n.get("Ar+", 0), 500 / 39.948)
            close(n["Xe"] + n.get("Xe+", 0) + 2*n.get("Xe2", 0), 500 / 131.293)
            close(n["e-"], n.get("Ar+", 0) + n.get("Xe+", 0))
            if axis == "P=.1":
                h = point["result"]["properties"]["enthalpy_J"]/1000
                inverse = invoke(source.replace("T=1000", f"I={h:.17g}"), "--t-min", "800", "--t-max", "1200")
                solved, = inverse["points"]
                assert solved["status"] == "ok" and set(solved["candidates"]) == free
                assert {r["species"] for r in solved["thermodynamic_data"]["species"]} == sources.keys()
                same_state(solved["result"]["tp_result"], point["result"])
    # FIX consumes both moles of Xe. With Ar+ excluded, Xe+ is
    # the only positive carrier even though only Ar atoms remain free.
    def depleted_state(doc, free, key=None):
        point, = doc["points"]
        assert point["status"] == "ok" and set(point["candidates"]) == free, point
        sources = point["thermodynamic_data"]["species"]
        assert {r["species"]: r["source"] for r in sources} == {
            "Ar": "ASTRA.BAS", "Xe+": "ASTRA.BAS", "e-": "ASTRA.4/pc"}
        state = point["result"][key] if key else point["result"]
        assert state["ionized"] and abs(state["charge_residual_mol"]) < 1e-9
        amounts = {s["name"]: s["amount_mol"] for s in state["species"]}
        assert len(state["species"]) == 3 and amounts.keys() == {"Ar", "Xe+", "e-"}
        assert amounts["Xe+"] == doc["input"]["element_moles"]["Xe"] == 2
        close(amounts["Ar"], doc["input"]["element_moles"]["Ar"])
        close(amounts["e-"], 2)
        return state

    for electron, free in (("", {"Ar", "e-"}), (",e--2", {"Ar"})):
        for coord, param, key in (("P=.1", "I", "tp_result"), ("V=1", "U", "tv_result")):
            job = f"<Ion>{coord},T=1000,(26.2586%Xe),(73.7414%Ar),FIX=+1*Xe-2{electron},DEL=+1*Ar;"
            state = depleted_state(invoke(job), free)
            props = state["properties"]
            energy = props["enthalpy_J"]
            if param == "U":
                energy -= state["pressure_Pa"] * props["ideal_gas_volume_m3"]
            # The ASTRA electron has no 1000 K join. Exercise both an
            # exact midpoint and a bracket crossing the Xe+ join at 1500 K.
            for axis, target, upper in ((param, energy, "1200"), ("S", props["entropy_J_per_K"], "1200"),
                                        ("S", props["entropy_J_per_K"], "1700")):
                inverse = job.replace("T=1000", f"{axis}={target/1000:.17g}")
                solved = invoke(inverse, "--t-min", "800", "--t-max", upper)
                recovered = depleted_state(solved, free, key)
                if upper == "1200":
                    same_state(recovered, state)
                else:
                    # The inverse solver stops on its scaled entropy residual.
                    result = solved["points"][0]["result"]
                    assert abs(result["entropy_residual_J_per_K"]) <= 1.00001e-8 * result["entropy_scale_J_per_K"]
                    close(recovered["properties"]["entropy_J_per_K"], target)
                    t = recovered["temperature_K"]
                    assert abs(t-1000) < .001
                    reference = invoke(job.replace("T=1000", f"T={t:.17g}"))
                    same_state(recovered, depleted_state(reference, free))

    # No free charge carrier remains to offset even a one-ULP imbalance.
    unbalanced = invoke(f"<Ion>V=1,T=1000,{mix},FIX=+1*Xe-.01,e--.010000000000000002,DEL=+1*Ar;")
    bad, = unbalanced["points"]
    assert bad["status"] == "error" and "result" not in bad and "do not balance" in bad["error"]
    # Excluding an ion with a missing interval must not trigger NASA fallback.
    struct.pack_into("<f", ionized, offset(slots["Xe+"], 0), 1300)
    bas.write_bytes(ionized)
    no_ion = invoke(f"<Ion>P=.1,T=1000,{mix},DEL=+1*Xe;")
    assert no_ion["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
    assert set(no_ion["points"][0]["candidates"]) == {"Xe", "Xe2", "Ar", "Ar+", "e-"}
    # A bad first composition cannot poison the following inventories.
    bas.write_bytes(add_ions(data, dict(rows))[0])
    for mode in ("<Noion>", "<Ion>"):
        series = invoke(mode + "P=.1,T=1000,(N0%Xe),(N1%Ar),N0=20,26.2586,50,N1=80,73.7414,50,FIX=Xe2-1;")
        bad, depleted, valid = series["points"]
        assert bad["status"] == "error" and "FIX" in bad["error"]
        assert depleted["status"] == valid["status"] == "ok"
        assert "Xe" not in depleted["candidates"] and "Xe+" not in depleted["candidates"]
        assert "Xe" in valid["candidates"]
        for pt in (depleted, valid):
            assert "Xe2" not in pt["candidates"]
            assert {s["name"]: s["amount_mol"] for s in pt["result"]["species"]}["Xe2"] == 1


def check_overlay_chamber_compositions(invoke, bas, data, rows):
    # This file covers Ar but not Ni. Reuse an identical chamber on either
    # side of a failed NASA fallback, including ionized, inverse and V cases.
    for mode in ("Noion", "Ion"):
        bas.write_bytes(add_ions(data, dict(rows))[0] if mode == "Ion" else data)
        for axis in ("P=.2", "V=2"):
            def run(condition, feed="(100%Ar)"):
                return invoke(f"<{mode}<Incomp>{axis},{condition},PA=.06,{feed};\n"
                              "Ar2,200,6000,45,5,0,0,0,0,0,-20000;\nEND")["points"]

            direct = run("T=1300")[0]
            state = direct["result"]
            entropy = state["properties"]["entropy_J_per_K"] / 1000
            h = state["properties"]["enthalpy_J"] / 1000
            energy = f"I={h:.17g}" if axis.startswith("P") else f"U={h - 2*state['pressure_Pa']/1000:.17g}"
            for condition in ("T=1300", f"S={entropy:.17g}", energy):
                scalar = direct if condition == "T=1300" else run(condition)[0]
                assert scalar["status"] in ("ok", "partial") and len(scalar["nozzle"]["sections"]) == 1
                first, missing, last = run(condition, "(99%Ar),(N0%Ni),N0=0,1,0")
                assert missing["incomp_base"] == "NASA9_pinned" and missing["status"] == "error"
                for point in (first, last):
                    assert point["incomp_base"] == "ASTRA.BAS" and point["status"] == scalar["status"]
                    for key in ("candidates", "result", "nozzle"):
                        assert point[key] == scalar[key], (mode, axis, condition, key)

    # A bad Xe+ fit must switch only the Xe composition to NASA. All
    # chambers, including the fallback, should match their scalar runs.
    damaged, slots = add_ions(data, dict(rows))
    struct.pack_into("<f", damaged, offset(slots["Xe+"], 3), math.nan)
    bas.write_bytes(damaged)
    for pair in ("P=.2,I=900", "P=.2,S=4.7", "V=2,U=600", "V=2,S=4.7"):
        def ionized(feed):
            return invoke(f"<Ion<Incomp>{pair},PA=.06,{feed};\n"
                          "Ar2,200,6000,45,5,0,0,0,0,0,-20000;\nEND")["points"]

        argon, = ionized("(100%Ar)")
        xenon, = ionized("(99%Ar),(1%Xe)")
        grid = ionized("(99%Ar),(N0%Xe),N0=0,1,0")
        assert [p["incomp_base"] for p in grid] == ["ASTRA.BAS", "NASA9_pinned", "ASTRA.BAS"]
        assert any("NASA" in w for w in grid[1]["warnings"])
        for point, scalar in zip(grid, (argon, xenon, argon)):
            assert point["status"] in ("ok", "partial") and len(point["nozzle"]["sections"]) == 1
            for key in ("status", "candidates", "result", "nozzle"):
                assert point[key] == scalar[key], (pair, key)


def check_overlay_shock_compositions(invoke, bas, data, rows):
    # Damage just one Xe fit. Verify that only the Xe composition uses
    # NASA in the initial pressure probes and in any segmented WS search.
    for mode in ("Noion", "Ion"):
        damaged, slots = add_ions(data, dict(rows))
        slot = slots["Xe+"] if mode == "Ion" else rows["Xe"][0][0]
        struct.pack_into("<f", damaged, offset(slot, 3), math.nan)
        bas.write_bytes(damaged)
        for target, flags in (("PS=.3", ()), ("WS=500", ()),
                              ("WS=500", ("--t-min", "1000", "--t-max", "5000"))):
            def run(feed):
                return invoke(f"<{mode}<Shock<Incomp>P=.1,I=600,V=2.5,{target},{feed};\n"
                              "Ar2,200,6000,45,5,0,0,0,0,0,-20000;\nEND", *flags)["points"]

            argon, = run("(100%Ar)")
            xenon, = run("(99%Ar),(1%Xe)")
            grid = run("(99%Ar),(N0%Xe),N0=0,1,0")
            assert [p["incomp_base"] for p in grid] == ["ASTRA.BAS", "NASA9_pinned", "ASTRA.BAS"]
            assert any("NASA" in w for w in grid[1]["warnings"])
            for point, scalar in zip(grid, (argon, xenon, argon)):
                assert point["status"] in ("ok", "partial") and point["result"]["tp_result"]
                for key in ("status", "candidates", "result", "shock_segment_search", "thermodynamic_data"):
                    assert point.get(key) == scalar.get(key), (mode, target, flags, key)

    # FIX consumes every Ne atom. Neither the wider Ne2 table nor the
    # electron fit may extend the pressure search past the data for Ne.
    # A bad Ar fit in a different composition must not change this result.
    for mode in ("Ion", "Noion"):
        for target in ("PS=.3", "WS=500"):
            def fixed(feed):
                return invoke(f"<{mode}<Shock<Incomp>P=.1,I=2200,V=2.5,{target},{feed},"
                              "FIX=Ne-49.55475056616302;\nNe2,200,6000,45,5,0,0,0,0,0,-20000;\nEND")["points"]

            bas.write_bytes(add_ions(data, dict(rows))[0])
            solo, = fixed("(100%Ne)")
            assert solo["incomp_base"] == "ASTRA.BAS" and solo["status"] == "ok"
            state = solo["result"]["tp_result"]
            close(state["temperature_K"], 1433.167873 if target == "PS=.3" else 1597.797964)
            assert not solo["candidates"] and [s["name"] for s in state["species"]] == ["Ne"]
            assert state["species"][0]["amount_mol"] == 49.55475056616302
            damaged = bytearray(bas.read_bytes())
            struct.pack_into("<f", damaged, offset(rows["Ar"][0][0], 3), math.nan)
            bas.write_bytes(damaged)
            first, bad, last = fixed("(N0%Ne),(N1%Ar),N0=100,0,100,N1=0,100,0")
            assert bad["status"] == "error" and "FIX" in bad["error"]
            for point in (first, last):
                assert point["incomp_base"] == "ASTRA.BAS" and point["result"] == solo["result"]


def check_partial_bas_compositions(invoke, bas, data, rows):
    bas.write_bytes(add_ions(data, dict(rows))[0])
    mix = "(N0%Xe),(N1%Ar),N0=0,50,0,50,N1=0,50,0,50"
    for mode in ("Noion", "Ion"):
        expected = {"Xe", "Xe2", "Ar"}
        if mode == "Ion":
            expected.update({"Xe+", "Ar+", "e-"})
        for fix in ("", ",FIX=Xe2-.5"):
            free = expected - {"Xe2"} if fix else expected
            scalar = invoke(f"<{mode}>P=.1,T=1000,(50%Xe),(50%Ar){fix};")
            reference = scalar["points"][0]["result"]
            h = reference["properties"]["enthalpy_J"] / 1000
            for axis, args in (("T=1000", ()), (f"I={h:.17g}", ("--t-min", "800", "--t-max", "1200"))):
                grid = invoke(f"<{mode}>P=.1,{axis},{mix}{fix};", *args)
                assert grid["status"] == "partial" and len(grid["points"]) == 4
                info = grid["thermodynamic_data"]
                assert info.get("local_astra_catalog_source") == "ASTRA.BAS", (mode, axis, fix, info["kind"])
                for index, point in enumerate(grid["points"]):
                    assert point["index"] == index
                    if index in (0, 2):
                        assert point["status"] == "error" and "zero percentage sum" in point["error"]
                        assert point["composition"]["element_moles"] is None and "result" not in point
                        continue
                    assert point["status"] == "ok" and set(point["candidates"]) == free, point
                    if mode == "Ion":
                        sources = {r["species"]: r["source"] for r in point["thermodynamic_data"]["species"]}
                        assert sources == {s: "ASTRA.4/pc" if s == "e-" else "ASTRA.BAS" for s in expected}
                    else:
                        assert {r["species"] for r in point["astra_intervals"] if r["active"]} == expected
                    state = point["result"]["tp_result"] if axis.startswith("I=") else point["result"]
                    same_state(state, reference)
                    n = {s["name"]: s["amount_mol"] for s in state["species"]}
                    assert n.keys() == expected and n["Xe2"] > 0
                    if fix:
                        assert n["Xe2"] == .5
                    close(n["Xe"] + 2*n["Xe2"] + n.get("Xe+", 0), 500 / 131.293)
                    close(n["Ar"] + n.get("Ar+", 0), 500 / 39.948)
                    if mode == "Ion":
                        close(n["e-"], n["Xe+"] + n["Ar+"])


def check_bas_grids(invoke, bas, data, rows):
    bas.write_bytes(add_ions(data, dict(rows))[0])
    for mode, axes, repeated, constraint, order in (
        ("Noion", "P=.1,.12,T=1000,1200", "P=.1,.12,T=1000,T=1200", "FIX=Xe2-.5",
         [(p, t) for p in (.1, .12) for t in (1000, 1200)]),
        ("Ion", "T=1000,1200,P=.1,.12", "T=1000,1200,P=.1,P=.12", "DEL=Xe2",
         [(p, t) for t in (1000, 1200) for p in (.1, .12)]),
    ):
        grid = invoke(f"<{mode}>{axes},(N0%Xe),(N1%Ar),N0=50,52,N1=50,48,{constraint};")
        alternate = invoke(f"<{mode}>{repeated},(N0%Xe),(N1%Ar),N0=50,N1=50,N0=52,N1=48,{constraint};")
        for doc in (grid, alternate):
            assert doc["status"] == "partial" and len(doc["points"]) == 8
            assert doc["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
        assert grid["points"] == alternate["points"]
        for index, point in enumerate(grid["points"]):
            xe = 50 if index < 4 else 52
            p, t = order[index % 4]
            assert point["index"] == index and point["status"] == "ok", point
            assert point["composition"]["variables"] == {"N0": xe, "N1": 100-xe}
            assert point["parameters"] == {"P": p, "T": t}
            one = invoke(f"<{mode}>P={p},T={t},({xe}%Xe),({100-xe}%Ar),{constraint};")
            same_state(point["result"], one["points"][0]["result"])
            amounts = {s["name"]: s["amount_mol"] for s in point["result"]["species"]}
            if mode == "Noion":
                assert set(point["candidates"]) == {"Xe", "Ar"} and amounts["Xe2"] == .5
            else:
                assert set(point["candidates"]) == amounts.keys() == {"Xe", "Ar", "Xe+", "Ar+", "e-"}

    # Ar exists in the installed catalog, though it cannot form in pure He.
    helium = invoke("<Noion>P=.1,T=1000,[He]=1,DEL=Ar;")
    assert helium["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
    assert helium["excluded_species"][0]["resolved"] == "Ar"
    point, = helium["points"]
    assert point["status"] == "ok" and point["candidates"] == ["He"]
    same_state(point["result"], invoke("<Noion>P=.1,T=1000,[He]=1;")["points"][0]["result"])
    # Validate the name from the directory without using the Ar fit.
    damaged = bytearray(bas.read_bytes())
    struct.pack_into("<f", damaged, offset(rows["Ar"][0][0], 0), float("nan"))
    bas.write_bytes(damaged)
    repeat = invoke("<Noion>P=.1,T=1000,[He]=1,DEL=Ar;")
    assert repeat["points"] == helium["points"]
    ignored = invoke("<Noion>P=.1,T=1000,[He]=1,DEL=Ar9,Ar;")
    assert ignored["points"] == helium["points"]
    assert ignored["excluded_species"] == helium["excluded_species"]
    assert sum("DEL=Ar9" in w for w in ignored["warnings"]) == 1


def check_mx_carbon_join(invoke, bas, data, rows):
    # Shorten just the argon fit. The middle point requires NASA graphite,
    # while the two surrounding points must still compute with BAS carbon.
    limited = bytearray(data)
    struct.pack_into("<f", limited, offset(rows["Ar"][0][0], 1), 1800)
    bas.write_bytes(limited)
    for axis in ("P=.1", "V=.01"):
        job = f"<Noion>{axis},T={{}},[C]=1,[Ar]=2,MX2=K*C;"
        cold = invoke(job.format("1200"))["points"][0]
        hot = invoke(job.format("2000"), expected=0)["points"][0]
        mixed = invoke(job.format("1200,2000,1200"))
        assert mixed["status"] == "partial" and len(mixed["points"]) == 3
        assert mixed["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
        for i, point in enumerate(mixed["points"]):
            nasa = i == 1
            expected = hot if nasa else cold
            assert point["status"] == "ok" and point["candidates"] == expected["candidates"]
            assert point["thermodynamic_data"]["kind"] == ("NASA9_pinned" if nasa else "local_astra_bas_unverified")
            assert any("NASA" in warning for warning in point.get("warnings", [])) == nasa
            assert bool(point.get("astra_intervals")) != nasa
            same_state(point["result"], expected["result"])
            solution = [s["name"] for s in point["result"]["species"] if s.get("solution_group") == "MX2"]
            assert solution == ["C(gr)" if nasa else "C(c)"]
        # A BAS-only name pins the manual list to BAS even if the
        # automatic calculation could use NASA for one temperature.
        manual = ("--candidates", ",".join(cold["candidates"]))
        assert "C(c)" in cold["candidates"]
        replay = invoke(job.format("1200,2000,1200"), *manual)
        assert replay["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"
        first, gap, last = replay["points"]
        assert gap["status"] == "error" and "result" not in gap and "ASTRA.BAS" in gap["error"]
        for point in (first, last):
            assert point["candidates"] == cold["candidates"]
            same_state(point["result"], cold["result"])
        builtin = invoke(job.format("1200"), "--candidates", ",".join(hot["candidates"]), expected=0)
        assert builtin["thermodynamic_data"]["kind"] == "NASA9_pinned"
        assert "C(gr)" in builtin["points"][0]["candidates"]
        invoke(job.format("1200"), "--candidates", manual[1]+",C(gr)", expected=2, error_source=b"C(gr)")

    # Only the carbon condensate changes polynomial at 1200 K. The BAS
    # row below the join owns the endpoint, even for an active MX group.
    split, _ = add_ions(bytearray(data), dict(rows))
    for index, field in ((200, 1), (201, 0)):
        struct.pack_into("<f", split, offset(index, field), 1200)
    bas.write_bytes(split)
    for prefix in ("<Noion>P=.1", "<Ion>P=.1", "<Noion>V=.01"):
        volume = "V=" in prefix
        for group in ("MX2=K*C", "DEL=K*C,MX1=K*SiO2,K*FeO"):
            source = f"{prefix},T=1200,[C]=1,[Ar]=2,{group};"
            state = invoke(source)["points"][0]["result"]
            carbon = [x for x in state["species"] if x["name"] == "C(c)"]
            excluded = group.startswith("DEL")
            if excluded:
                assert not carbon
            else:
                assert carbon[0]["solution_group"] == "MX2" and carbon[0]["amount_mol"] > 0
            h = state["properties"]["enthalpy_J"]
            energy = ("U", h - state["pressure_Pa"] * .01) if volume else ("I", h)
            for axis, target in (energy, ("S", state["properties"]["entropy_J_per_K"])):
                job = source.replace("T=1200", f"{axis}={target / 1000:.17g}")
                for lower, upper in (("1199.9", "1200"), ("1200", "1200.1"), ("1199.9", "1200.1")):
                    doc = invoke(job, "--t-min", lower, "--t-max", upper)
                    assert doc["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
                    solved = doc["points"][0]["result"]["tv_result" if volume else "tp_result"]
                    same_state(state, solved)
                    if not excluded:
                        assert solved["temperature_K"] == 1200
                        assert next(x for x in solved["species"] if x["name"] == "C(c)")["solution_group"] == "MX2"

    # A downward entropy step admits two independent roots. The jump
    # in enthalpy in the same data must not be used for interpolation.
    limits = ("--t-min", "1100", "--t-max", "1300")
    for prefix, target in (("P=.1", 5.025), ("V=.01", 4.048)):
        source = f"<Noion>{prefix},S={target},[C]=1,[Ar]=2,MX2=K*C;"
        point = invoke(source, *limits)["points"][0]
        assert "несколько решений" in point["error"] and "result" not in point
        left, right = point["temperature_candidates"]
        assert left["temperature_K"] < 1200 < right["temperature_K"]
        for candidate in (left, right):
            close(candidate["properties"]["entropy_J_per_K"], target * 1000)
            direct = source.replace(f"S={target}", f"T={candidate['temperature_K']:.17g}")
            same_state(candidate, invoke(direct)["points"][0]["result"])
    missing = invoke("<Noion>P=.1,I=1250,[C]=1,[Ar]=2,MX2=K*C;", *limits)["points"][0]
    assert "решение не найдено" in missing["error"] and "result" not in missing

    # Two temperatures below the join and the first above it all satisfy
    # this target when the two carbon fits are identical.
    for field in (2, 3, 9):
        struct.pack_into("<f", split, offset(201, field), rows["C(c)"][0][1][field])
    bas.write_bytes(split)
    source = "<Noion>P=.1,T=1200,[C]=1,[Ar]=2,MX2=K*C;"
    h = invoke(source)["points"][0]["result"]["properties"]["enthalpy_J"]
    for lower, upper in (("1199.9999999999995", "1200.0000000000002"),
                         (repr(1200 - 128 * math.ulp(1200.)), repr(1200 + 128 * math.ulp(1200.)))):
        narrow = invoke(source.replace("T=1200", f"I={h / 1000:.17g}"),
                        "--t-min", lower, "--t-max", upper)
        assert narrow["points"][0]["result"]["tp_result"]["temperature_K"] == 1200
    bas.write_bytes(data)


def check_cold_overlay(invoke, text):
    # Outside the replacement the original BAS gas must match a plain
    # run. Repeating the cold point catches mutation of the next fit.
    he = "He,300,6000,45,5,0,0,0,0,0,1000;\n"
    jobs = [f"<Noion>{axis},T=250,300,250,[He]=N0,[Ar]=1,N0=1,0,2;" for axis in ("P=.1", "V=1")]
    controls = [invoke(job)["points"] for job in jobs]
    text.write_text(he+"END", encoding="ascii")
    for job, reference in zip(jobs, controls, strict=True):
        inline = job.replace("<Noion>", "<Noion<Incomp>") + he + "END"
        for source in (job, inline):
            points = invoke(source)["points"]
            assert len(points) == 9
            for i, (p, ref) in enumerate(zip(points, reference, strict=True)):
                assert p["status"] == "ok" and p["candidates"] == ref["candidates"]
                if "He" in p["candidates"] or source == inline:
                    assert p["incomp_base"] == "ASTRA.BAS"
                if i % 3 == 1 and "He" in p["candidates"]:
                    assert p["result"]["properties"]["enthalpy_J"] != ref["result"]["properties"]["enthalpy_J"]
                else:
                    same_state(p["result"], ref["result"])
                extended = [w for w in p.get("warnings", []) if "экстраполяция ниже" in w]
                assert len(extended) == (0 if i % 3 == 1 else len(p["candidates"]))

        single = inline.replace("250,300,250,[He]=N0,[Ar]=1,N0=1,0,2", "250,[He]=1,[Ar]=1")
        point, = invoke(single, "--candidates", "Ar,He")["points"]
        assert point["incomp_base"] == "ASTRA.BAS"
        same_state(point["result"], reference[0]["result"])
        active, = invoke(single.replace("He,300,", "He,200,"))["points"]
        assert active["incomp_base"] == "ASTRA.BAS"
        extended, = [w for w in active["warnings"] if "экстраполяция ниже" in w]
        assert "Ar" in extended and "He" not in extended
        assert active["result"]["properties"]["enthalpy_J"] != point["result"]["properties"]["enthalpy_J"]

        fixed = single.replace("[He]=1,[Ar]=1", "(3.9948%Ar),(96.0052%He),FIX=Ar-1")
        point, = invoke(fixed)["points"]
        assert point["incomp_base"] == "ASTRA.BAS"
        assert {a["name"]: a["amount_mol"] for a in point["result"]["species"]}["Ar"] == 1
        assert len([w for w in point["warnings"] if "экстраполяция ниже" in w]) == 2

        for unsupported_job in (single.replace("[Ar]", "[Xe]"), single.replace("[Ar]", "[N]"),
                                single.replace("<Noion", "<NoSol<Noion")):
            unsupported, valid = invoke(unsupported_job.replace("T=250,", "T=250,300,"))["points"]
            assert unsupported["status"] == "error" and valid["status"] == "ok"
            assert unsupported["incomp_base"] == "NASA9_pinned"
            assert not any("экстраполяция ниже" in w for w in unsupported["warnings"])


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

        def invoke(job, *args, expected=3, error_source=b"ASTRA.BAS"):
            source.write_text(job, encoding="utf-8")
            proc = subprocess.run([binary, "--dos-file", source, *args], executable=binary,
                                  cwd=work, capture_output=True)
            assert proc.returncode == expected, (job, args, proc.returncode, proc.stderr, proc.stdout[:300])
            if expected == 2:
                assert not proc.stdout and error_source in proc.stderr, proc.stderr
                return None
            if "--dos-output" in args:
                return proc.stdout.decode("utf-8")
            return json.loads(proc.stdout)

        # Without BAS the default catalog includes graphite. In these mixtures
        # it stays inactive. Compare even the smallest gas amounts without
        # the absolute tolerance used for the bulk thermodynamic properties.
        for mix in ("(70%N2),(20%H2O),(5%C1O2),(5%Ar)", "(75%N2),(20%H2O),(5%C1O2)", "(50%C1O2),(50%H2O)"):
            grid = invoke(f"<Noion>V=1,T=750,1000,1500,3000,{mix};", expected=0)
            assert grid["status"] == "complete" and len(grid["points"]) == 4
            for point, temperature in zip(grid["points"], (750, 1000, 1500, 3000)):
                vt = point["result"]
                assert vt["temperature_K"] == temperature and vt["max_kkt_residual"] < 1e-8
                close(vt["properties"]["ideal_gas_volume_m3"], 1)
                pressure = vt["pressure_Pa"] / 1e6
                pt = invoke(f"<Noion>P={pressure:.17g},T={temperature},{mix};", expected=0)["points"][0]["result"]
                same_state(vt, pt)
                amounts = {row["name"]: row["amount_mol"] for row in vt["species"]}
                assert amounts["C(gr)"] == 0
                for row in pt["species"]:
                    assert math.isclose(row["amount_mol"], amounts[row["name"]], rel_tol=1e-8), (mix, temperature, row)

        unsupported = "<Noion>P=.1,T=3000,(100%F2);"
        fallback = invoke(unsupported, expected=0)
        ion_sources = ["<Ion>P=.1,T=3000,(90%N2),(10%He);"]
        ion_sources += [f"<Ion>{coord},T=3000,{mix};" for coord in ("P=.1", "V=1")
                        for mix in ("(90%C1O2),(10%He)", "(50%N2),(50%C1O2)")]
        ion_sources += [f"<Ion>{coord},T={t},(50%N2),(50%H2O);"
                        for coord in ("P=.1", "V=1") for t in (3000, 3500)]
        ion_baselines = {job: invoke(job, expected=0) for job in ion_sources}

        def check_ion_fallback():
            for job, baseline in ion_baselines.items():
                ignored = invoke(job, expected=0)
                assert ignored["points"] == baseline["points"]
                assert ignored["thermodynamic_data"] == baseline["thermodynamic_data"]
                if "(50%H2O)" in job or "C1O2" in job:
                    assert any("NASA" in w and "ASTRA.BAS" in w for w in ignored["warnings"])

        manual_source = "<Noion>V=1,T=1000,(100%N2);"
        manual = invoke(manual_source, "--candidates", "N2", expected=0)
        hno_source = "<Noion>V=1,T=1000,(50%N2),(50%H2O);"
        hno_manual = invoke(hno_source, "--candidates", "H2O,N2", expected=0)
        data, rows = fixture()

        def check_source(result, catalog=data):
            info = result["thermodynamic_data"]
            assert result["status"] == "partial" and info["kind"] == "local_astra_bas_unverified", (
                result["status"], info["kind"], result["input"]["source_text"],
                [(p["status"], p.get("error")) for p in result["points"]])
            assert info["local_astra_catalog_source"] == "ASTRA.BAS"
            assert info["standard_pressure_Pa"] == 100000 and info["source_standard_pressure_Pa"] == 101325
            if sys.platform == "win32":
                assert info["local_astra_catalog_sha256"] == hashlib.sha256(catalog).hexdigest()

        if not long_path:
            check_bas_temperature_limits(invoke, bas, data, rows, check_source)
        check_inverse_bas(invoke, bas, data, rows, check_source)
        if not long_path:
            check_uv_composition_ranges(invoke, bas, data, rows, check_source)
            check_bas_constraints(invoke, bas, data, rows, check_source)
            check_inactive_phases(invoke, bas, data, rows)
            check_ion_bas_constraints(invoke, bas, data, rows)
            check_overlay_chamber_compositions(invoke, bas, data, rows)
            check_overlay_shock_compositions(invoke, bas, data, rows)
            check_partial_bas_compositions(invoke, bas, data, rows)
            check_bas_grids(invoke, bas, data, rows)
        bas.write_bytes(data)

        def check_point(result, point, expected, temperature, volume=None):
            assert point["status"] == "ok", point
            assert set(point["candidates"]) == expected
            state = point["result"]
            assert state["temperature_K"] == temperature
            amounts = {row["name"]: row["amount_mol"] for row in state["species"]}
            assert amounts.keys() == expected and not {"Co", "No"} & amounts.keys()
            for row in state["species"]:
                assert row["phase"] == ("condensed" if row["name"] == "C(c)" else "gas"), row
            inventory = point.get("element_moles", result["input"]["element_moles"])
            for element in set().union(*(ATOMS[s] for s in expected)):
                close(sum(n * ATOMS[name].get(element, 0) for name, n in amounts.items()), inventory[element])
            total = sum(n for name, n in amounts.items() if name != "C(c)")
            close(state["pressure_Pa"] * state["properties"]["ideal_gas_volume_m3"], total * R * temperature)
            if volume is not None:
                close(state["properties"]["ideal_gas_volume_m3"], volume)
            h = cp = entropy = 0
            gibbs_rt = {}
            for name, n in amounts.items():
                values = next(v for _, v in rows[name] if v[0] <= temperature <= v[1])
                standard_entropy = (values[2] + values[3] * (math.log(temperature / 10000) + 1)) * 4.184
                gibbs_rt[name] = ((values[3] * temperature + values[9]) * 4.184 / temperature - standard_entropy) / R
                h += n * (values[3] * temperature + values[9]) * 4.184
                cp += n * values[3] * 4.184
                # Only gases have a partial-pressure term relative to the source atmosphere.
                if name != "C(c)":
                    standard_entropy -= R * math.log(n / total * state["pressure_Pa"] / 101325)
                entropy += n * standard_entropy
            close(state["properties"]["enthalpy_J"], h)
            close(state["properties"]["frozen_heat_capacity_J_per_K"], cp)
            close(state["properties"]["entropy_J_per_K"], entropy)
            if "C(c)" in expected:
                # The synthetic carbon is favorable even for the CO2 input.
                # A gas-only starting estimate must still activate this phase.
                if expected in (CARBON, CARBON_ARGON):
                    assert amounts["C(c)"] > 0
                log_q = math.log(amounts["C"] / total * state["pressure_Pa"] / 101325)
                log_k = gibbs_rt["C(c)"] - gibbs_rt["C"]
                if amounts["C(c)"] > 0:
                    assert abs(log_q - log_k) < 1e-8, ("C(c)", log_q, log_k)
                else:
                    assert log_q <= log_k + 1e-8, ("unstable gas", log_q, log_k)
            if HYDROGEN <= expected:
                # H2 <=> 2 H
                log_q = (2 * math.log(amounts["H"]) - math.log(amounts["H2"]) +
                         math.log(state["pressure_Pa"] / (total * 101325)))
                log_k = gibbs_rt["H2"] - 2 * gibbs_rt["H"]
                assert abs(log_q - log_k) < 1e-8, ("H2", log_q, log_k)
            if {"XeO3", "XeO4", "O2"} <= expected:
                # 2 XeO3 + O2 <=> 2 XeO4
                log_q = (2 * math.log(amounts["XeO4"]) - 2 * math.log(amounts["XeO3"]) -
                         math.log(amounts["O2"]) - math.log(state["pressure_Pa"] / (total * 101325)))
                log_k = 2 * gibbs_rt["XeO3"] + gibbs_rt["O2"] - 2 * gibbs_rt["XeO4"]
                assert abs(log_q - log_k) < 1e-8, ("XeO4", log_q, log_k)
            if {"CO2", "C3O2", "O2"} <= expected:
                # C3O2 + 2 O2 <=> 3 CO2 has zero net gas stoichiometry,
                # so its equilibrium quotient is independent of total pressure.
                log_q = 3 * math.log(amounts["CO2"]) - math.log(amounts["C3O2"]) - 2 * math.log(amounts["O2"])
                log_k = gibbs_rt["C3O2"] + 2 * gibbs_rt["O2"] - 3 * gibbs_rt["CO2"]
                assert abs(log_q - log_k) < 1e-8, (log_q, log_k)
            if {"NH3", "N2", "H2"} <= expected:
                # 2 NH3 <=> N2 + 3 H2: delta-n=2 requires the source pressure convention.
                log_q = (math.log(amounts["N2"]) + 3 * math.log(amounts["H2"]) -
                         2 * math.log(amounts["NH3"]) +
                         2 * math.log(state["pressure_Pa"] / (total * 101325)))
                log_k = 2 * gibbs_rt["NH3"] - gibbs_rt["N2"] - 3 * gibbs_rt["H2"]
                assert abs(log_q - log_k) < 1e-8, ("NH3", log_q, log_k)
            if {"HNO", "H2", "NH", "H2O"} <= expected:
                # HNO + H2 <=> NH + H2O: the H/N/O-specific standard potentials must agree.
                log_q = (math.log(amounts["NH"]) + math.log(amounts["H2O"]) -
                         math.log(amounts["HNO"]) - math.log(amounts["H2"]))
                log_k = gibbs_rt["HNO"] + gibbs_rt["H2"] - gibbs_rt["NH"] - gibbs_rt["H2O"]
                assert abs(log_q - log_k) < 1e-8, ("HNO", log_q, log_k)
            intervals = point.get("astra_intervals", result["thermodynamic_data"].get("astra_intervals", []))
            assert len(intervals) == sum(len(rows[name]) for name in expected)
            active = {r["species"]: r for r in intervals if r["active"]}
            assert active.keys() == expected
            assert sum(r["active"] for r in intervals) == len(expected)
            for name in expected:
                values = next(v for _, v in rows[name] if v[0] <= temperature <= v[1])
                assert (active[name]["minimum_K"], active[name]["maximum_K"]) == values[:2]
            if "C2N" in expected:
                assert [r["active"] for r in intervals if r["species"] == "C2N"] == [True, False]
            if "CH3O" in expected:
                assert [r["active"] for r in intervals if r["species"] == "CH3O"] == [
                    temperature <= 1500, temperature > 1500, False, False]
                # CH3O + H <=> CH2O + H2
                log_q = (math.log(amounts["CH2O"]) + math.log(amounts["H2"]) -
                         math.log(amounts["CH3O"]) - math.log(amounts["H"]))
                log_k = gibbs_rt["CH3O"] + gibbs_rt["H"] - gibbs_rt["CH2O"] - gibbs_rt["H2"]
                assert abs(log_q - log_k) < 1e-8, ("CH3O", log_q, log_k)
            if {"HCN", "HNC"} <= expected:
                log_q = math.log(amounts["HNC"]) - math.log(amounts["HCN"])
                assert abs(log_q - (gibbs_rt["HCN"] - gibbs_rt["HNC"])) < 1e-8
            return state

        cases = [
            ("(50%C1O2),(50%H2O)", CHO),
            ("(75%N2),(20%H2O),(5%C1O2)", CHON),
            ("(70%N2),(20%H2O),(5%C1O2),(5%Ar)", CHON | {"Ar"}),
            ("(30%N2),(30%H2O),(15%C1O2),(5%He),(5%Ne),(5%Ar),(5%Kr),(5%Xe)", set(ATOMS)),
            ("(10%C),(90%N2)", CN),
            ("(20%C1O),(80%N2)", JOINT),
            ("(10%C),(90%H2)", CH),
            ("(20%C),(80%H2O)", CHO),
            ("(50%C),(50%H2O)", CHO),
            ("(20%C),(50%H2O),(30%N2)", CHON),
            ("(50%C),(50%Ar)", CARBON_ARGON),
            ("(100%C1O)", CARBON),
            ("(100%H2)", HYDROGEN),
            ("(80%H2O),(20%Ar)", STEAM | {"Ar"}),
            ("(60%H2O),(40%O2)", STEAM),
            ("(90%H2O),(10%H2)", STEAM),
            ("(60%H2O),(20%Ne),(20%Kr)", STEAM | {"Ne", "Kr"}),
            ("(50%N2),(25%O2),(15%Ne),(10%Kr)", AIR | {"Ne", "Kr"}),
            ("(80%Xe),(20%O2)", OXYGEN | XENON_WITH_OXYGEN),
            ("(80%H2O),(20%Xe)", STEAM | XENON_WITH_OXYGEN),
            ("(80%H2),(20%Xe)", HYDROGEN | XENON),
            ("(40%N2),(40%H2O),(20%Xe)", HNO | XENON_WITH_OXYGEN),
            ("(40%N2),(40%C1O2),(20%Xe)", JOINT | XENON_WITH_OXYGEN),
            ("(100%N2)", NITROGEN), ("(80%N2),(20%O2)", AIR), ("(100%C1O2)", CARBON),
            ("(100%O2)", OXYGEN), ("(75%N2),(20%O2),(5%Ar)", AIR | {"Ar"}),
            ("(90%C1O2),(10%He)", CARBON | {"He"}),
            ("(75%N2),(20%O2),(5%C1O2)", JOINT),
            ("(50%N2),(50%C1O2)", JOINT),
            ("(70%N2),(20%O2),(5%C1O2),(5%He)", JOINT | {"He"}),
            ("(70%N2),(20%O2),(5%C1O2),(5%Ar)", JOINT | {"Ar"}),
            ("(40%N2),(40%C1O2),(20%He)", JOINT | {"He"}),
            ("(30%N2),(30%C1O2),(20%He),(20%Ar)", JOINT | {"He", "Ar"}),
            ("(50%N2),(50%H2O)", HNO),
            ("(45%N2),(45%H2O),(10%He)", HNO | {"He"}),
            ("(45%N2),(45%H2O),(10%Ar)", HNO | {"Ar"}),
            ("(40%N2),(40%H2O),(10%He),(10%Ar)", HNO | {"He", "Ar"}),
            ("(80%N2),(20%H2)", HYDROGEN_NITROGEN),
            ("(60%N2),(20%H2),(10%He),(10%Ar)", HYDROGEN_NITROGEN | {"He", "Ar"}),
        ]
        temperatures = (1000, 1500, 1501, 3000)
        for composition, expected in cases:
            for coordinate in ("P=.1", "V=1"):
                result = invoke(f"<Noion>{coordinate},T=1000,1500,1501,3000,{composition};")
                check_source(result)
                assert len(result["points"]) == len(temperatures)
                if expected == CN:
                    active = [next(s["amount_mol"] for s in pt["result"]["species"] if s["name"] == "C(c)") > 0
                              for pt in result["points"]]
                    assert active == [True, True, False, True]
                for point, temperature in zip(result["points"], temperatures):
                    state = check_point(result, point, expected, temperature, 1 if coordinate.startswith("V") else None)
                    if coordinate.startswith("V"):
                        matched = invoke(f"<Noion>P={state['pressure_Pa']/1e6:.17g},T={temperature},{composition};")
                        same_state(state, matched["points"][0]["result"])
        for coordinate in ("P=.1", "V=1"):
            disjoint_carbon = f"<Noion>{coordinate},T=1000,(N0%C),(N1%Ar),N0=50,0,N1=50,100;"
            series = invoke(disjoint_carbon)
            check_source(series)
            assert len(series["points"]) == 2
            for point, mix, products in zip(series["points"], ("(50%C),(50%Ar)", "(100%Ar)"),
                                            (CARBON_ARGON, {"Ar"})):
                state = check_point(series, point, products, 1000, 1 if coordinate.startswith("V") else None)
                scalar = invoke(f"<Noion>{coordinate},T=1000,{mix};")
                same_state(state, scalar["points"][0]["result"])
            # The two inventories have the same elements but different O/C.
            series = invoke(f"<Noion>{coordinate},T=1000,(N0%C1O),(N1%C1O2),N0=100,0,N1=0,100;")
            check_source(series)
            assert len(series["points"]) == 2
            for point, mix in zip(series["points"], ("(100%C1O)", "(100%C1O2)")):
                state = check_point(series, point, CARBON, 1000, 1 if coordinate.startswith("V") else None)
                scalar = invoke(f"<Noion>{coordinate},T=1000,{mix};")
                same_state(state, scalar["points"][0]["result"])
            disjoint = f"<Noion>{coordinate},T=1000,(N0%Xe),(N1%O2),N0=100,0,N1=0,100;"
            series = invoke(disjoint)
            check_source(series)
            assert len(series["points"]) == 2
            for point, gas, expected in zip(series["points"], ("Xe", "O2"), (XENON, OXYGEN)):
                state = check_point(series, point, expected, 1000, 1 if coordinate.startswith("V") else None)
                scalar = invoke(f"<Noion>{coordinate},T=1000,(100%{gas});")
                same_state(state, scalar["points"][0]["result"])
            missing_oxide = bytearray(data)
            struct.pack_into("<I", missing_oxide, offset(rows["XeO4"][0][0], 18), 0)
            bas.write_bytes(missing_oxide)
            assert invoke(disjoint)["points"] == series["points"]
            invoke(f"<Noion>{coordinate},T=1000,(80%Xe),(20%O2);", expected=2)
            bas.write_bytes(data)
            for other, products in (("C1O2", CARBON), ("H2O", STEAM)):
                job = f"<Noion>{coordinate},T=1000,(N0%N2),(N1%{other}),N0=100,0,N1=0,100;"
                series = invoke(job)
                check_source(series)
                assert len(series["points"]) == 2
                for point, composition, expected in zip(series["points"], ("(100%N2)", f"(100%{other})"), (NITROGEN, products)):
                    state = check_point(series, point, expected, 1000, 1 if coordinate.startswith("V") else None)
                    scalar = invoke(f"<Noion>{coordinate},T=1000,{composition};")
                    assert point["candidates"] == scalar["points"][0]["candidates"]
                    same_state(state, scalar["points"][0]["result"])
                if other == "H2O":
                    # A compatible-with-the-union unknown NH4 must not be read for disjoint H/O and N.
                    masked_data = bytearray(data)
                    put_row(masked_data, 210, 207010000, 1040000, (300, 6000, 40, 5, 0, 0, 0, 0, 0, 2000))
                    bas.write_bytes(masked_data)
                    masked = invoke(job)
                    assert masked["points"] == series["points"]
                    assert masked["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"
                    if sys.platform == "win32":
                        assert masked["thermodynamic_data"]["local_astra_catalog_sha256"] == hashlib.sha256(masked_data).hexdigest()
                    bas.write_bytes(data)
        # A change in the input elements affects every point of the V,T grid.
        grid = invoke("<Noion>V=1,2,T=1500,1501,(N0%Xe),(N1%O2),N0=100,80,N1=0,20;")
        check_source(grid)
        assert len(grid["points"]) == 8
        for i, point in enumerate(grid["points"]):
            volume, temperature = 1 + i % 4 // 2, (1500, 1501)[i % 2]
            expected = XENON if i < 4 else XENON_WITH_OXYGEN | OXYGEN
            mixture = "(100%Xe)" if i < 4 else "(80%Xe),(20%O2)"
            state = check_point(grid, point, expected, temperature, volume)
            scalar = invoke(f"<Noion>V={volume},T={temperature},{mixture};")
            same_state(state, scalar["points"][0]["result"])

        # A series of disjoint inputs must not require C/H compounds.
        missing_ch = bytearray(data)
        struct.pack_into("<I", missing_ch, offset(rows["CH3O"][0][0], 18), 0)
        bas.write_bytes(missing_ch)
        for coordinate in ("P=.1", "V=1"):
            disjoint = f"<Noion>{coordinate},T=1000,(N0%C1O2),(N1%H2O),N0=100,0,N1=0,100;"
            series = invoke(disjoint)
            assert [set(p["candidates"]) for p in series["points"]] == [CARBON, STEAM]
            invoke(f"<Noion>{coordinate},T=1000,(50%C1O2),(50%H2O);", expected=2)
        bas.write_bytes(data)
        # Fluorine is unsupported. Neutral-only BAS records cannot supply the ion model.
        ignored = invoke(unsupported, expected=0)
        assert ignored["points"] == fallback["points"] and ignored["thermodynamic_data"] == fallback["thermodynamic_data"]
        assert any("NASA" in w and "ASTRA.BAS" in w for w in ignored["warnings"])
        check_ion_fallback()
        check_mx_carbon_join(invoke, bas, data, rows)
        check_installed_ions(invoke, bas, data, rows, ion_baselines)
        assert invoke(manual_source, "--candidates", "N2", expected=0) == manual
        assert invoke(hno_source, "--candidates", "H2O,N2", expected=0) == hno_manual

        # C2N's two equally bounded records are alternatives: the first source row wins.
        joint_composition = "(75%N2),(20%O2),(5%C1O2)"
        original_data, original_c2n = bytes(data), rows["C2N"][:]
        before_swap = {}
        for coordinate in ("P=.1", "V=1"):
            result = invoke(f"<Noion>{coordinate},T=1000,{joint_composition};")
            before_swap[coordinate] = check_point(result, result["points"][0], JOINT, 1000)
        rows["C2N"] = [(original_c2n[0][0], original_c2n[1][1]),
                       (original_c2n[1][0], original_c2n[0][1])]
        for index, values in rows["C2N"]:
            put_row(data, index, 206070000, 2010000, values)
        bas.write_bytes(data)
        for coordinate in ("P=.1", "V=1"):
            swapped = invoke(f"<Noion>{coordinate},T=1000,{joint_composition};")
            check_source(swapped)
            state = check_point(swapped, swapped["points"][0], JOINT, 1000,
                                1 if coordinate.startswith("V") else None)
            assert any(not math.isclose(state["properties"][key], before_swap[coordinate]["properties"][key], rel_tol=1e-8)
                       for key in ("enthalpy_J", "frozen_heat_capacity_J_per_K")), (
                           coordinate, before_swap[coordinate]["properties"], state["properties"],
                           next(row for row in state["species"] if row["name"] == "C2N"))
        data[:] = original_data
        rows["C2N"] = original_c2n
        bas.write_bytes(data)

        missing = bytearray(data)
        struct.pack_into("<I", missing, offset(rows["N3"][0][0], 18), 0)
        unknown = bytearray(data)
        put_row(unknown, 205, 207000000, 4000000, (300, 6000, 40, 5, 0, 0, 0, 0, 0, 2000))
        duplicate = bytearray(data)
        put_row(duplicate, 206, 206080000, 1020000, rows["CO2"][0][1])
        for damaged, composition in ((missing, "(100%N2)"), (unknown, "(80%N2),(20%O2)"), (duplicate, "(100%C1O2)")):
            bas.write_bytes(damaged)
            invoke(f"<Noion>P=.1,T=1000,{composition};", expected=2)
        missing_c2n = bytearray(data)
        struct.pack_into("<I", missing_c2n, offset(rows["C2N"][1][0], 18), 0)
        bad_pair = bytearray(data)
        struct.pack_into("<f", bad_pair, offset(rows["C2N"][1][0], 0), 301)
        bad_second = bytearray(data)
        struct.pack_into("<f", bad_second, offset(rows["C2N"][1][0], 3), math.nan)
        third_c2n = bytearray(data)
        put_row(third_c2n, 207, 206070000, 2010000, rows["C2N"][0][1])
        missing_cn = bytearray(data)
        struct.pack_into("<I", missing_cn, offset(rows["CN"][0][0], 18), 0)
        unknown_cn = bytearray(data)
        put_row(unknown_cn, 208, 206070000, 1030000, (300, 6000, 40, 5, 0, 0, 0, 0, 0, 2000))
        duplicate_n2c = bytearray(data)
        put_row(duplicate_n2c, 209, 207060000, 2010000, rows["N2C"][0][1])
        for damaged in (missing_c2n, bad_pair, bad_second, third_c2n, missing_cn, unknown_cn, duplicate_n2c):
            bas.write_bytes(damaged)
            for coordinate in ("P=.1", "V=1"):
                invoke(f"<Noion>{coordinate},T=1000,{joint_composition};", expected=2)
        missing_hno = bytearray(data)
        struct.pack_into("<I", missing_hno, offset(rows["HNO"][0][0], 18), 0)
        unknown_hn = bytearray(data)
        put_row(unknown_hn, 210, 207010000, 1040000, (300, 6000, 40, 5, 0, 0, 0, 0, 0, 2000))
        duplicate_nh3 = bytearray(data)
        put_row(duplicate_nh3, 211, 207010000, 1030000, rows["NH3"][0][1])
        unordered_nh3 = bytearray(data)
        struct.pack_into("<f", unordered_nh3, offset(rows["NH3"][1][0], 0), 1501)
        bad_hno_upper = bytearray(data)
        struct.pack_into("<f", bad_hno_upper, offset(rows["HNO2"][1][0], 2), math.nan)
        for damaged in (missing_hno, unknown_hn, duplicate_nh3, unordered_nh3, bad_hno_upper):
            bas.write_bytes(damaged)
            for coordinate in ("P=.1", "V=1"):
                invoke(f"<Noion>{coordinate},T=1000,(50%N2),(50%H2O);", expected=2)
        bas.write_bytes(b"not a catalog")
        assert invoke(unsupported, expected=0)["points"] == fallback["points"]
        check_ion_fallback()
        bas.write_bytes(b"")
        check_ion_fallback()
        bas.write_bytes(data)

        # Installed and inline additions share the same base. Only the TXT
        # variant carries a separate file hash for the user's replacement.
        text.parent.mkdir()
        check_cold_overlay(invoke, text)
        row = "N2,300,6000,50,12,0,0,0,0,0,7000;"
        text.write_text(row + "\nEND", encoding="ascii")
        nitrogen = manual_source.replace("<Noion>", "<Noion<Incomp>") + row
        inline = nitrogen + "END"
        loaded = invoke(manual_source)
        skipped = invoke(manual_source.replace(";", ",DEL=+2*Ar;"))
        assert skipped["points"] == loaded["points"] and skipped["warnings"] == loaded["warnings"]
        assert skipped["thermodynamic_data"] == loaded["thermodynamic_data"]
        assert skipped["excluded_species"] == []
        info = loaded["thermodynamic_data"]
        assert info["kind"] == "user_supplied_astra_unverified" and info["local_astra_catalog_source"] == "data/astra-incomp.txt"
        assert info["revision"] is None and info["upstream_sha256"] is None
        if sys.platform == "win32":
            assert info["local_astra_catalog_sha256"] == hashlib.sha256(text.read_bytes()).hexdigest()
        supplied = invoke(inline)
        assert "local_astra_catalog_sha256" not in supplied["thermodynamic_data"]
        for doc in (loaded, supplied):
            point, = doc["points"]
            assert point["incomp_base"] == "ASTRA.BAS" and set(point["candidates"]) == NITROGEN
            if sys.platform == "win32":
                assert doc["thermodynamic_data"]["incomp_bas_sha256"] == hashlib.sha256(data).hexdigest()
        assert loaded["points"][0]["result"] == supplied["points"][0]["result"]

        # A skipped DEL must leave selection of the supplement and of a
        # different base for each composition exactly as in the original job.
        for source_job in (manual_source, "<Noion>P=.1,T=1000,1500,(N0%N2),(N1%Ar),N0=50,0,N1=50,100;"):
            control = invoke(source_job)
            ignored = invoke(source_job.replace(";", ",DEL=Ar2,+2*Ar,He2,Ar99;"))
            assert ignored["points"] == control["points"]
            assert ignored["thermodynamic_data"] == control["thermodynamic_data"]
            assert ignored["excluded_species"] == []
            warnings = [w for w in ignored["warnings"] if w.startswith("DEL=")]
            assert [w.split()[0] for w in warnings] == ["DEL=Ar2", "DEL=He2", "DEL=Ar99"]
            assert all("пропущено" in w for w in warnings)
        retained = invoke("<Noion>V=1,T=1000,(50%N2),(50%He),DEL=He2,N2;")
        assert retained["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
        assert retained["excluded_species"] == [{"input": "N2", "resolved": "N2"}]
        assert "N2" not in retained["points"][0]["candidates"]

        # A partial catalog can use slots reserved for control words in
        # the full layout. He is in such a slot here and must still match.
        inactive = invoke(manual_source.replace(";", ",DEL=He;"))
        assert inactive["thermodynamic_data"]["local_astra_catalog_source"] == "data/astra-incomp.txt"
        assert inactive["excluded_species"] == [{"input": "He", "resolved": "He"}]
        assert inactive["points"][0]["incomp_base"] == "ASTRA.BAS"
        assert inactive["points"][0]["result"] == supplied["points"][0]["result"]
        bas.write_bytes(add_ions(data, dict(rows))[0])
        helium = invoke("<Ion>P=.1,T=3000,[He]=1,DEL=He;")
        assert helium["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
        assert set(helium["points"][0]["candidates"]) == {"He+", "e-"}
        bas.write_bytes(data)

        # A nonempty mixture can fail FIX before choosing any point data.
        # Keep the original inventory without assigning a source to that row.
        for coord in ("P=.1", "V=1"):
            for column in ("0,1", "1,.001"):
                for explicit in (False, True):
                    job = f"<Noion>{coord},T=9000,[H]=N0,[Ar]=1,N0={column},FIX=H2-.1;"
                    if explicit:
                        job = job.replace("<Noion>", "<Noion<Incomp>") + "\nAr,300,6000,35,5,0,0,0,0,0,0;\nEND"
                    report = invoke(job)
                    active, failed = sorted(report["points"], key=lambda p: p["status"] != "ok")
                    assert failed["status"] == "error" and "FIX exceeds" in failed["error"]
                    assert failed["element_moles"]["Ar"] > 0 and not failed["candidates"]
                    assert "incomp_base" not in failed and "thermodynamic_data" not in failed
                    assert active["status"] == "ok" and "H" in active["candidates"]
                    fix_info = report["thermodynamic_data"]
                    assert "incomp_bas_sha256" not in fix_info and "local_astra_catalog_source" not in fix_info
                    if explicit:
                        assert active["incomp_base"] == "NASA9_pinned"
                    else:
                        assert fix_info["kind"] == active["thermodynamic_data"]["kind"] == "NASA9_pinned"
                    rendered = invoke(job, "--dos-output")
                    assert "Основа Incomp — ASTRA.BAS" not in rendered and "Термоданные точки — ASTRA.BAS" not in rendered

        # A gas supplied only by the text supplement is an effective
        # exclusion. Remove both of its fits and leave the He fit intact.
        he = "He,300,6000,45,5,0,0,0,0,0,1000;\n"
        dimer = "Ar2,300,1300,60,7,0,0,0,0,0,1000;\nAr2,1300,6000,60,7,0,0,0,0,0,2000;\n"
        # A zero N row has no composition and must not contribute a
        # spurious BAS hash or a NASA fallback to the other row.
        text.write_text(he+"END", encoding="ascii")
        for temperature, base in ((1000, "ASTRA.BAS"), (9000, "NASA9_pinned")):
            for column in ("0,1", "1,0"):
                for explicit in (False, True):
                    job = f"<Noion>P=.1,T={temperature},[He]=N0,N0={column};"
                    if explicit:
                        job = job.replace("<Noion>", "<Noion<Incomp>") + "\n" + he + "END"
                    zero_row_report = invoke(job)
                    active, empty = sorted(zero_row_report["points"], key=lambda p: p["status"] != "ok")
                    assert active["status"] == "ok" and active["incomp_base"] == base
                    assert empty["status"] == "error" and not empty["candidates"]
                    assert "incomp_base" not in empty and "thermodynamic_data" not in empty
                    zero_row_info = zero_row_report["thermodynamic_data"]
                    if sys.platform == "win32":
                        assert ("incomp_bas_sha256" in zero_row_info) == (base == "ASTRA.BAS")
                    assert (zero_row_info["kind"] == "user_supplied_astra_unverified") == (base == "ASTRA.BAS")
                    rendered = invoke(job, "--dos-output")
                    assert rendered.count("Основа Incomp — ") == 1
                    assert "Основа Incomp — " + base in rendered
                    assert ("основа дополнения — газы и конденсаты ASTRA.BAS" in rendered) == (base == "ASTRA.BAS")

        for source_job in ("<Noion>P=.1,T=1000,1500,[Ar]=1,[He]=1;",
                           "<Noion>V=1,T=1000,1500,(N0%He),(80%Ar),N0=20,0;"):
            text.write_text(he+"END", encoding="ascii")
            control = invoke(source_job)
            text.write_text(dimer+he+"END", encoding="ascii")
            assert "Ar2" in invoke(source_job)["points"][0]["candidates"]
            filtered = invoke(source_job.replace(";", ",DEL=Ar99,Ar2;"))
            assert filtered["thermodynamic_data"]["local_astra_catalog_source"] == "data/astra-incomp.txt"
            assert filtered["excluded_species"] == [{"input": "Ar2", "resolved": "Ar2"}]
            assert len(filtered["points"]) == len(control["points"])
            for p, ref in zip(filtered["points"], control["points"]):
                assert p["status"] == "ok" and p["candidates"] == ref["candidates"]
                assert p["result"] == ref["result"]
                assert p.get("incomp_base") == ref.get("incomp_base")
            applied, = [w for w in filtered["warnings"] if w.startswith("DEL=Ar2 ")]
            assert "применено" in applied and "data/astra-incomp.txt" in applied
            assert any("DEL=Ar99" in w and "пропущено" in w for w in filtered["warnings"])
        # A DEL spanning the supplement and the base must retain the He
        # replacement, even across mixtures and a single hot NASA point.
        original_text = text.read_bytes()
        for source_job in ("<Noion>P=.1,T=1000,[He]=1,[Ar]=1,[Xe]=1,",
                           "<Noion>V=1,T=1000,1500,9000,1200,(N0%He),(80%Ar),(N1%Xe),"
                           "N0=20,0,20,N1=10,20,0,"):
            reference = invoke(source_job.replace("<Noion>", "<Noion<Incomp>") + "DEL=Xe2;\n" + he + "END")
            for names in ("Ar2,Xe2", "Xe2,Ar2,Ar99", "Ar02,Xe2"):
                mixed = invoke(source_job + "DEL=" + names + ";")
                assert mixed["thermodynamic_data"]["local_astra_catalog_source"] == "data/astra-incomp.txt"
                assert [e["input"] for e in mixed["excluded_species"]] == [
                    n for n in names.split(",") if n != "Ar99"]
                assert {e["resolved"] for e in mixed["excluded_species"]} == {"Ar2", "Xe2"}
                assert len(mixed["points"]) == len(reference["points"])
                for point, expected in zip(mixed["points"], reference["points"]):
                    assert point["status"] == "ok" and not {"Ar2", "Xe2"}.intersection(point["candidates"])
                    assert point["result"] == expected["result"]
                    if "He" in point["candidates"]:
                        assert point["incomp_base"] == expected["incomp_base"]
                    else:
                        assert "incomp_base" not in point
                        expected_kind = ("local_astra_bas_unverified"
                                         if expected["incomp_base"] == "ASTRA.BAS" else "NASA9_pinned")
                        assert point["thermodynamic_data"]["kind"] == expected_kind
                        assert sum("DEL=Xe2" in w and "NASA" in w for w in point.get("warnings", [])) == int(
                            expected["incomp_base"] == "NASA9_pinned")
                assert sum("DEL=Ar99" in w for w in mixed["warnings"]) == int("Ar99" in names)
        assert text.read_bytes() == original_text
        bas.write_bytes(add_ions(data, dict(rows))[0])
        # A DEL which does not name any text-only gas must still use all
        # surviving rows. Noion already suppresses charged species.
        for axis in ("P=.1", "V=1"):
            header = f"<Noion>{axis},T=1000,1500,[He]=1,[Ar]=1,[Xe]=1,"
            for excluded in ("", "Xe2", "Ar2,Xe2"):
                inline_header = header.replace("<Noion>", "<Noion<Incomp>")
                reference = invoke(inline_header + ("DEL="+excluded if excluded else "") +
                                   ";\n" + original_text.decode("ascii"))
                for ion in ("", "+1*Ar", "+2*Ar"):
                    names = ",".join(s for s in (excluded, ion) if s)
                    if not names:
                        continue
                    mixed = invoke(header + "DEL=" + names + ";")
                    assert mixed["thermodynamic_data"]["local_astra_catalog_source"] == "data/astra-incomp.txt"
                    assert len(mixed["points"]) == len(reference["points"]) == 2
                    for point, expected in zip(mixed["points"], reference["points"]):
                        assert point["incomp_base"] == expected["incomp_base"]
                        assert point["candidates"] == expected["candidates"]
                        same_state(point["result"], expected["result"])
            for name in ("K2", "e-"):
                forced = invoke(header + f"DEL=Ar2,{name};")
                for point in forced["points"]:
                    assert point["incomp_base"] == "NASA9_pinned"
                    assert "Ar2" not in point["candidates"] and "He" in point["candidates"]
        assert text.read_bytes() == original_text
        bas.write_bytes(data)
        # At 250 K the ordinary BAS path extends the monatomic fits. A
        # mixed DEL must not route a composition without He through NASA.
        cold_he = he.replace("He,300,", "He,200,")
        for axis in ("P=.1", "V=1"):
            prefix = f"<Noion>{axis},T=250,"
            text.write_text(cold_he+"END", encoding="ascii")
            controls = {gas: invoke(prefix+f"(100%{gas});")["points"][0]
                        for gas in ("He", "Ne", "Kr", "Ar")}
            text.write_text(dimer+cold_he+"END", encoding="ascii")
            for gas in ("Ne", "Kr", "Ar"):
                single = invoke(prefix+f"(100%{gas}),DEL=Ar2,Xe2;")
                point, = single["points"]
                assert point["status"] == "ok" and point["candidates"] == [gas]
                origin = point.get("thermodynamic_data", single["thermodynamic_data"])
                assert origin["kind"] == "local_astra_bas_unverified"
                assert not any("Дополнение data/astra-incomp.txt не применяется" in w for w in single["warnings"])
                same_state(point["result"], controls[gas]["result"])
            plain = invoke(prefix+"[Ne]=N0,[Kr]=N1,N0=1,0,N1=0,1,DEL=Xe2,Ar02;")
            check_source(plain)
            assert [e["resolved"] for e in plain["excluded_species"]] == ["Xe2", "Ar2"]
            for point, gas in zip(plain["points"], ("Ne", "Kr"), strict=True):
                same_state(point["result"], controls[gas]["result"])
            grid = invoke(prefix+"(N0%He),(N1%Ne),N0=100,0,N1=0,100,DEL=Ar2,Xe2;")
            assert [e["resolved"] for e in grid["excluded_species"]] == ["Ar2", "Xe2"]
            helium, neon = grid["points"]
            assert helium["incomp_base"] == controls["He"]["incomp_base"]
            assert neon["thermodynamic_data"]["kind"] == "local_astra_bas_unverified"
            for point, gas in ((helium, "He"), (neon, "Ne")):
                assert point["status"] == "ok" and point["candidates"] == [gas]
                same_state(point["result"], controls[gas]["result"])
        # K is unavailable in the partial fixture. The remaining feeds
        # can use plain BAS, a supplement over NASA, or just NASA.
        for other in ("Ne", "Xe", "He1K"):
            for first, second in ((other, "K"), ("K", other)):
                header = "<Noion>P=.1,T=1000,9000,1200,"
                series = invoke(header + f"(N0%{first}),(N1%{second}),N0=100,0,N1=0,100,DEL=Ar2,Xe2;")
                assert len(series["points"]) == 6
                for index, gas in enumerate((first, second)):
                    ref = invoke(header+f"(100%{gas}),DEL=Ar2,Xe2;")
                    for temperature_index, expected in enumerate(ref["points"]):
                        point = series["points"][3*index+temperature_index]
                        assert point["status"] == "ok" and point["result"] == expected["result"]
                        assert not {"Ar2", "Xe2"}.intersection(point["candidates"])
        text.write_bytes(original_text)
        # K requires NASA in this fixture. Xe2 has no active BAS row if
        # only that composition contains Xe. Retain its directory name.
        for values in ("0,1", "1,0"):
            prefix = f"<Noion>P=.1,T=1000,[He]=1,[Ar]=1,[Xe]=N0,[K]=N0,N0={values},"
            for explicit_table in (False, True):
                job = prefix + "DEL=Ar2,Xe2;"
                if explicit_table:
                    job = job.replace("<Noion>", "<Noion<Incomp>") + "\n" + dimer + he + "END"
                partial = invoke(job)
                assert [e["resolved"] for e in partial["excluded_species"]] == ["Ar2", "Xe2"]
                assert len(partial["points"]) == 2
                for flag, pt in zip(values.split(","), partial["points"]):
                    assert pt["status"] == "ok" and not {"Ar2", "Xe2"}.intersection(pt["candidates"])
                    assert (pt["incomp_base"] == "ASTRA.BAS") == (flag == "0")
                    assert sum("DEL=Xe2" in w and "NASA" in w for w in pt.get("warnings", [])) == int(flag)
        # The same DEL can resolve to Xe2 in BAS and Xe02 in the
        # supplement over NASA. Neither spelling may reappear at 9000 K.
        text.write_text(dimer+he+"Xe02,300,6000,60,7,0,0,0,0,0,1000;\nEND", encoding="ascii")
        alias = invoke("<Noion>P=.1,T=1000,9000,1200,[He]=1,[Ar]=1,[Xe]=1,DEL=Ar2,Xe2;")
        assert [x["resolved"] for x in alias["excluded_species"]] == ["Ar2", "Xe2"]
        assert len(alias["points"]) == 3
        assert all(p["status"] == "ok" and not {"Ar2", "Xe2", "Xe02"}.intersection(p["candidates"])
                   for p in alias["points"])
        text.write_bytes(original_text)
        mixed_repeat = invoke("<Noion>P=.1,T=1000,[He]=1,[Ar]=1,[Xe]=1,DEL=Ar2,Xe2,Ar02;")
        assert [x["resolved"] for x in mixed_repeat["excluded_species"]] == ["Ar2", "Xe2"]
        assert any("Повтор DEL=Ar02" in w for w in mixed_repeat["warnings"])
        # Resolve against the full supplement before removing any intervals.
        for pair in ("Ar2,Ar02", "Ar02,Ar2"):
            repeated = invoke(f"<Noion>P=.1,T=1000,[He]=1,[Ar]=1,DEL={pair};")
            assert repeated["excluded_species"] == [{"input":pair.split(",")[0], "resolved":"Ar2"}]
            assert "Ar2" not in repeated["points"][0]["candidates"]
            assert any("Повтор DEL=" in w for w in repeated["warnings"])
        text.write_text(he+"ArHe,300,6000,60,7,0,0,0,0,0,1000;\nEND", encoding="ascii")
        for names in ("HeAr", "ArHe,HeAr", "HeAr,ArHe"):
            invoke(f"<Noion>P=.1,T=1000,[He]=1,[Ar]=1,DEL={names};",
                   expected=2, error_source=b"DEL species is unavailable: HeAr")
        exact = invoke("<Noion>P=.1,T=1000,[He]=1,[Ar]=1,DEL=ArHe;")
        assert exact["excluded_species"] == [{"input": "ArHe", "resolved": "ArHe"}]
        assert "ArHe" not in exact["points"][0]["candidates"]
        text.write_text(dimer+"END", encoding="ascii")
        removed = invoke("<Noion>P=.1,T=1000,[Ar]=1,DEL=Ar2;")
        assert removed["thermodynamic_data"]["local_astra_catalog_source"] == "ASTRA.BAS"
        assert removed["excluded_species"] == [{"input": "Ar2", "resolved": "Ar2"}]
        assert removed["points"][0]["candidates"] == ["Ar"]
        text.write_text(row + "\nEND", encoding="ascii")

        # K2 is in NASA but missing in this BAS. Xe2 is the opposite.
        # All N compositions must switch together and retain both names.
        for mode in ("Ion", "Noion"):
            for coord, energy in (("P=.1", "I"), ("V=1", "U")):
                direct = f"<{mode}>{coord},T=2500,[K]=1,[Xe]=1,DEL=K2,Xe2;"
                nasa_doc = invoke(direct, expected=0)
                state = nasa_doc["points"][0]["result"]
                grid = invoke(f"<{mode}>{coord},T=2500,(N0%K),(N1%Xe),N0=50,0,N1=50,100,"
                              "DEL=Ar99,Xe2,K2;", expected=0)
                assert [e["resolved"] for e in grid["excluded_species"]] == ["Xe2", "K2"]
                assert all(p["status"] == "ok" and not {"K2", "Xe2"}.intersection(p["candidates"])
                           for p in grid["points"])
                assert ("K2+" in grid["points"][0]["candidates"]) == (mode == "Ion")
                assert "K" not in grid["points"][1]["candidates"]
                props = state["properties"]
                for axis in (energy, "S"):
                    target = props["entropy_J_per_K"] if axis == "S" else props["enthalpy_J"]
                    if axis == "U":
                        target -= state["pressure_Pa"] * props["ideal_gas_volume_m3"]
                    inverse = invoke(direct.replace("T=2500", f"{axis}={target / 1000:.17g}"),
                                     "--t-min", "2400", "--t-max", "2600", expected=0)
                    assert [e["resolved"] for e in inverse["excluded_species"]] == ["K2", "Xe2"]
                    same_state(inverse["points"][0]["result"]["tp_result" if energy == "I" else "tv_result"], state)
                    for document in (grid, nasa_doc, inverse):
                        assert document["thermodynamic_data"]["kind"] == "NASA9_pinned"
                        assert any("NASA" in w and "K2" in w and "DEL" in w for w in document["warnings"])
                        assert any("NASA" in w and "Xe2" in w for w in document["warnings"])

        # A later switch to NASA (during catalog loading, after DEL was
        # checked) must retain the BAS identity even without a NASA-only DEL.
        for coord, energy in (("P=.1", "I"), ("V=1", "U")):
            direct = f"<Ion>{coord},T=2500,[K]=1,[Xe]=1,FIX=-1*K-.001,DEL=Xe2;"
            doc = invoke(direct, expected=0)
            state = doc["points"][0]["result"]
            props = state["properties"]
            target = props["enthalpy_J"]
            if energy == "U":
                target -= state["pressure_Pa"] * props["ideal_gas_volume_m3"]
            inv = invoke(direct.replace("T=2500", f"{energy}={target / 1000:.17g}"),
                         "--t-min", "2400", "--t-max", "2600", expected=0)
            for report in (doc, inv):
                assert report["excluded_species"] == [{"input": "Xe2", "resolved": "Xe2"}]
                assert sum("DEL=Xe2" in w and "NASA" in w for w in report["warnings"]) == 1
                assert "Xe2" not in report["points"][0]["candidates"]
            same_state(inv["points"][0]["result"]["tp_result" if energy == "I" else "tv_result"], state)

        # Independently reproduce the active 1000 K fits as a private table.
        # The N2 row is supplied by the user, N and N3 come from BAS.
        def first_fit(name):
            return name + "," + ",".join(map(str, rows[name][0][1])) + ";"

        private_source = nitrogen + first_fit("N") + first_fit("N3") + "ENDEND"
        private = invoke(private_source)
        assert private["thermodynamic_data"]["kind"] == "user_supplied_astra_unverified"
        assert "incomp_base" not in private["points"][0]
        same_state(loaded["points"][0]["result"], private["points"][0]["result"])

        # Replacing Ar by its own fit must preserve the whole equilibrium,
        # including the condensed carbon supplied only by the base.
        carbon_source = "<Noion>P=.1,T=1000,(50%C),(50%Ar);"
        carbon = invoke(carbon_source)["points"][0]
        carbon_inline = carbon_source.replace("<Noion>", "<Noion<Incomp>") + first_fit("Ar") + "END"
        overlay = invoke(carbon_inline)
        point, = overlay["points"]
        assert point["incomp_base"] == "ASTRA.BAS" and set(point["candidates"]) == CARBON_ARGON
        assert any(s["name"] == "C(c)" and s["amount_mol"] > 0 for s in point["result"]["species"])
        same_state(point["result"], carbon["result"])
        # A partial FIX of the only argon carrier cannot conserve atoms.
        # Catch this before starting equilibrium iterations.
        blocked = invoke(carbon_inline.replace(";", ",FIX=Ar-.1;", 1))
        invalid, = blocked["points"]
        assert invalid["status"] == "error" and invalid["incomp_base"] == "ASTRA.BAS"
        assert "после DEL или FIX нет свободного вещества с элементом Ar" in invalid["error"]

        # A copied product list must keep the original Incomp base, including
        # N3 and C(c) which cannot be resolved by their names in NASA.
        for job, automatic in ((inline, supplied), (carbon_inline, overlay)):
            reference, = automatic["points"]
            replay = invoke(job, "--candidates", ",".join(reference["candidates"]))
            chosen, = replay["points"]
            assert chosen["status"] == "ok" and chosen["candidates"] == reference["candidates"]
            assert chosen["incomp_base"] == reference["incomp_base"] == "ASTRA.BAS"
            if sys.platform == "win32":
                assert replay["thermodynamic_data"]["incomp_bas_sha256"] == hashlib.sha256(data).hexdigest()
            same_state(chosen["result"], reference["result"])
        invoke(inline, "--candidates", "N2,MissingGas", expected=2, error_source=b"MissingGas")

        # A user gas can replace Xe2 in BAS but keep its input name over NASA.
        xenon = ("<Noion<Incomp>P=.1,T=1000,9000,1100,[Xe]=1,[Ar]=1;\n"
                 "Xe02,800,9500,50,5,0,0,0,0,0,-20000;\nEND")
        bases = ["ASTRA.BAS", "NASA9_pinned", "ASTRA.BAS"]
        fixed = invoke(xenon.replace(";", ",FIX=Xe2-.1;", 1))["points"]
        assert [p["incomp_base"] for p in fixed] == bases
        assert fixed[1]["fixed_species"] == [{"input": "Xe2", "resolved": "Xe02", "amount_mol_per_kg": .1}]
        for point, name in zip(fixed, ("Xe2", "Xe02", "Xe2")):
            assert point["status"] == "ok" and not {"Xe2", "Xe02"}.intersection(point["candidates"])
            dimer, = [s for s in point["result"]["species"] if s["name"] in ("Xe2", "Xe02")]
            assert dimer["name"] == name and dimer["amount_mol"] == .1
        automatic = invoke(xenon)["points"]
        assert [p["incomp_base"] for p in automatic] == bases
        for names in ("Ar,Xe,Xe2", "Ar,Xe,Xe02"):
            replay = invoke(xenon, "--candidates", names)["points"]
            assert [p["incomp_base"] for p in replay] == bases
            for point, ref in zip(replay, automatic):
                assert point["status"] == ref["status"] == "ok"
                same_state(point["result"], ref["result"])

        # Replaying either verified name in P,S must keep the same base
        # and fit as the direct calculation, even when FIX binds the dimer.
        for constraint, refs in (("", automatic), (",FIX=Xe2-.1", fixed)):
            for ref in refs[:2]:
                t = int(ref["value"])
                target = ref["result"]["properties"]["entropy_J_per_K"] / 1000
                inverse = xenon.replace("T=1000,9000,1100", f"S={target:.17g}").replace(";", constraint + ";", 1)
                bounds = ("--t-min", str(t - 10), "--t-max", str(t + 10))
                for names in ("Ar,Xe,Xe2", "Ar,Xe,Xe02"):
                    point, = invoke(inverse, *bounds, "--candidates", names)["points"]
                    assert point["incomp_base"] == ref["incomp_base"], point
                    same_state(point["result"]["tp_result"], ref["result"])
                invoke(inverse, *bounds, "--candidates", "Ar,Xe,Xe2,Xe02",
                       expected=2, error_source=b"Duplicate candidate")

        # A cold replacement must not force a hot NASA fallback to use a
        # graphite fit outside its domain. Explicitly required phases still fail.
        hot = "<Noion<Incomp>P=.1,T=6500,9000,[C]=1,[O]=1;\nK*C,800,1500,50,5,0,0,0,0,0,-20000;\nEND"
        hot_points = invoke(hot)["points"]
        assert len(hot_points) == 2
        for p in hot_points:
            assert p["status"] == "ok" and p["incomp_base"] == "NASA9_pinned", p.get("error")
            assert not any("(" in name for name in p["candidates"])
            assert p["astra_overlays"][0]["kind"] == "omitted"
            assert any("C(c)" in w and "пропущен" in w for w in p["warnings"])
            single = hot.replace("6500,9000", str(int(p["value"])))
            chosen, = invoke(single, "--candidates", ",".join(p["candidates"]))["points"]
            same_state(p["result"], chosen["result"])
            t = int(p["value"])
            target = p["result"]["properties"]["entropy_J_per_K"] / 1000
            inverse = single.replace(f"T={t}", f"S={target:.17g}")
            bounds = ("--t-min", str(t - 10), "--t-max", str(t + 10))
            for args in ((), ("--candidates", ",".join(p["candidates"]))):
                point, = invoke(inverse, *bounds, *args)["points"]
                assert point["status"] == "ok" and point["incomp_base"] == "NASA9_pinned", point
                assert point["astra_overlays"][0]["kind"] == "omitted"
                assert any("C(c)" in w and "пропущен" in w for w in point["warnings"])
                same_state(point["result"]["tp_result"], p["result"])
            for job, args in ((inverse, ("--candidates", "C(c),CO,O2")),
                              (inverse.replace(";", ",FIX=K*C-.1;", 1), ())):
                failed, = invoke(job, *bounds, *args)["points"]
                assert failed["status"] == "error", failed
        for blocked in (invoke(hot, "--candidates", "C(c),CO,O2"),
                        invoke(hot.replace(";", ",FIX=K*C-.1;", 1))):
            assert all(p["status"] == "error" and "C(c)" in p["error"] for p in blocked["points"])

        # A zero phase on the last Incomp fit does not distinguish an
        # exact node from its gas-only neighbour one binary64 step away.
        boundary = ("<Noion<Incomp>P=.1,T=8500,[C]=1,[O]=1,[Ar]=1;\n"
                    "K*C,800,8500,50,5,0,0,0,0,0,2000000;\nEND")
        ref, = invoke(boundary)["points"]
        assert [s["amount_mol"] for s in ref["result"]["species"] if s["name"] == "C(c)"] == [0]
        target = ref["result"]["properties"]["entropy_J_per_K"] / 1000
        below = math.nextafter(math.nextafter(8500., 0.), 0.)
        above = math.nextafter(8500., math.inf)
        for lo, hi in (("8000", "9500"), (repr(below), repr(above))):
            node, = invoke(boundary.replace("T=8500", f"S={target:.17g}"),
                           "--t-min", lo, "--t-max", hi)["points"]
            assert node["status"] == "ok" and node["astra_overlays"][0]["active"], node
            assert node["result"]["tp_result"]["temperature_K"] == 8500
            same_state(node["result"]["tp_result"], ref["result"])

        explicit_source = manual_source.replace("<Noion>", "<Noion<Inbibl>") + row + "ENDEND"
        explicit = invoke(explicit_source)
        assert explicit["points"][0]["candidates"] == ["N2"]
        assert "local_astra_catalog_source" not in explicit["thermodynamic_data"]
        bas.unlink()
        nasa = invoke(inline)
        bas.write_bytes(b"not a catalog")

        def check_unreadable_bas(doc):
            assert "incomp_bas_sha256" not in doc["thermodynamic_data"]
            assert any("ASTRA.BAS" in w for w in doc["warnings"])
            assert any("NASA" in w and "отличаться" in w for w in doc["warnings"])
            point, = doc["points"]
            assert point["status"] == "ok" and point["incomp_base"] == "NASA9_pinned"

        fallback = invoke(manual_source)
        if sys.platform == "win32":
            assert fallback["thermodynamic_data"]["local_astra_catalog_sha256"] == info["local_astra_catalog_sha256"]
        for doc in (fallback, invoke(inline)):
            check_unreadable_bas(doc)
            assert set(doc["points"][0]["candidates"]) == {"N", "N2"}
            assert doc["points"][0]["result"] == nasa["points"][0]["result"]
        text.write_text("N2,broken;\nEND", encoding="ascii")
        assert invoke(private_source) == private
        assert invoke(explicit_source) == explicit
        assert invoke(manual_source, "--candidates", "N2", expected=0) == manual
        # H/N/O obeys the same precedence even when the binary has been corrupted.
        hno_row = "H2O,300,6000,60,8,0,0,0,0,0,8000;"
        text.write_text(hno_row + "\nEND", encoding="ascii")
        hno_txt = invoke(hno_source)
        assert hno_txt["thermodynamic_data"]["kind"] == "mixed_pinned_nasa_astra_unverified"
        assert hno_txt["thermodynamic_data"]["local_astra_catalog_source"] == "data/astra-incomp.txt"
        if sys.platform == "win32":
            assert hno_txt["thermodynamic_data"]["local_astra_catalog_sha256"] == hashlib.sha256(text.read_bytes()).hexdigest()
        hno_incomp = invoke(hno_source.replace("<Noion>", "<Noion<Incomp>") + hno_row + "END")
        check_unreadable_bas(hno_txt)
        check_unreadable_bas(hno_incomp)
        same_state(hno_txt["points"][0]["result"], hno_incomp["points"][0]["result"])
        hno_inbibl_source = hno_source.replace("<Noion>", "<Noion<Inbibl>") + hno_row + row + "ENDEND"
        hno_inbibl = invoke(hno_inbibl_source)
        assert set(hno_inbibl["points"][0]["candidates"]) == {"H2O", "N2"}
        assert "local_astra_catalog_source" not in hno_inbibl["thermodynamic_data"]
        text.write_text("H2O,broken;\nEND", encoding="ascii")
        assert invoke(hno_inbibl_source) == hno_inbibl
        assert invoke(hno_source, "--candidates", "H2O,N2", expected=0) == hno_manual


if sys.platform.startswith(("win", "linux")):
    check_install()
    if sys.platform == "win32":
        check_install(long_path=True)
print("ASTRA C/H/N/O and noble gas installed catalogs: PASS")
