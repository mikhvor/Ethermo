"""Equivalent argon chambers and a saturated liquid with its own vapor."""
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


def saturation(control, mode="", expected=None, feed="Na", volume=2, t=1000, ion="Noion"):
    source = f"<{ion}{mode}>V={volume},T={t},{control},(100%{feed});"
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
    chamber = point["result"]
    sections = point["nozzle"]["sections"]
    assert len(sections) == len(expected)
    def amounts(state):
        return {s["name"]: s["amount_mol"] for s in state["species"]}
    initial = amounts(chamber)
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
    # A P,T re-solve loses the liquid fraction at saturation. Compare
    # equilibrium, freezing at the throat, in the chamber and at Tfr.
    for ion in ("Ion", "Noion"):
        saturation("PA=KP", expected=[961.0627], ion=ion)
        saturation("FOTH=2", expected=[868.2183], ion=ion)
        throat, frozen = saturation("FOTH=2", "<Frex", [961.0627, 915.5900], ion=ion)
        assert frozen == throat
        tf, exit_state = saturation("Tfr=980,DOTH=1.5", "<Frex", [972.0257, 922.5842], ion=ion)
        assert exit_state == tf and exit_state != frozen
    saturation("PA=.015,.01,.003", expected=[978.7363, 947.6728, 866.2046])
    one, two = saturation("PA=.015,.01", "<Frex", [991.5692, 978.6956])
    assert one == two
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
