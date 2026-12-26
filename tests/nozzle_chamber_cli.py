"""DOS nozzle sections must agree for equivalent argon chambers."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
pairs = ("V=2,T=2000", "V=2,U=469.253", "P=.208137,S=4.71394", "V=2,S=4.71394")


def run(pair, request, mode="", expected="complete"):
    source = f"<Noion{mode}>{pair},{request},[Ar]=1;"
    path.write_text(source, encoding="utf-8")
    result = subprocess.run([exe, "--dos-file", path], capture_output=True, cwd=path.parent)
    assert result.returncode == (0 if expected == "complete" else 3), (source, result.stderr, result.stdout)
    doc = json.loads(result.stdout)
    assert doc["status"] == expected, (source, doc["status"])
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


with tempfile.TemporaryDirectory() as directory:
    path = Path(directory) / "nozzle.inp"
    for pair in pairs:
        for mode, freeze in (("", ""), ("<Frex", ""), ("<Frex", "Tfr=1700,")):
            for condition in ("PA=.1", "PA=KP", "FOTH=1.2", "DOTH=1.1"):
                check_sections(pair, mode, freeze, condition)

    for mode in ("", "<Frex"):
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
