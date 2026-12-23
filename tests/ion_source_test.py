"""Check pinned NASA ions and selected neutrals against the generated catalog."""
import ast
import hashlib
import re
from pathlib import Path

root = Path(__file__).resolve().parents[1]
script = ast.parse((root / "data/extract_nasa.py").read_text(encoding="utf-8"))
ions = next(ast.literal_eval(n.value) for n in script.body
            if isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "ions" for t in n.targets))
aliases = next(ast.literal_eval(n.value) for n in script.body
               if isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "ion_aliases" for t in n.targets))
expected_ions = ["AL+", "AL-", "ALCL+", "ALO+", "ALO-", "ALO2-", "AL2O+", "AL2O2+",
    "Ar+", "C+", "C-", "CH+", "CH2OH+", "CN+", "CN-", "CO+", "CO2+",
    "C2+", "C2-", "CL+", "CL-", "H+", "H-", "HCO+", "HO2-",
    "H2+", "H2-", "H2O+", "H3O+", "N+", "N-", "NH+", "NH4+",
    "NO+", "NO2-", "NO3-", "N2+", "N2-", "N2O+", "O+", "O-",
    "OH+", "OH-", "O2+", "O2-", "e-", "Zr+", "Zr-", "ZrO+", "Mg+", "MgCL+", "K+", "Na+", "K-", "K2+", "Na-", "He+", "Ne+", "F+", "F-", "S+", "S-", "Kr+", "Xe+"]
assert ions == expected_ions and len(ions) == len(set(ions)) == 64
assert aliases == {"AL+":"Al+", "AL-":"Al-", "ALCL+":"AlCl+", "ALO+":"AlO+",
    "ALO-":"AlO-", "ALO2-":"AlO2-", "AL2O+":"Al2O+", "AL2O2+":"Al2O2+",
    "CL+":"Cl+", "CL-":"Cl-", "MgCL+":"MgCl+"}
registry = (root / "src/elements.hpp").read_text(encoding="utf-8").split("element_symbols{", 1)[1].split("};", 1)[0]
elements = [s.upper() for s in re.findall(r'"([A-Za-z]+)"', registry)]
assert len(elements) == len(set(elements)) == 118
lines = (root / "data/thermo-subset.inp").read_text(encoding="utf-8").splitlines()
generated = (root / "src/nasa_data.inc").read_text(encoding="utf-8").splitlines()
records = []
zr_records = []
mg_records = []
alkali_records = []
noble_records = []
sf_records = []
kr_xe_ions = []
kr_xe_neutrals = []
chlorides = {"KCL":"0", "K2CL2":"0", "NaCL":"0", "Na2CL2":"0",
             "KCL(cr)":"1", "KCL(L)":"2", "NaCL(cr)":"1", "NaCL(L)":"2"}
chloride_records = []
for name in [*ions, "Kr", "Xe", *chlorides]:
    hits = [i for i, line in enumerate(lines) if line[:18].strip() == name]
    assert len(hits) == 1, (name, "duplicate or missing record")
    i = hits[0]
    metadata = lines[i+1]
    count = int(metadata[:2])
    assert count > 0 and metadata[51:52] == chlorides.get(name, "0"), name
    record = lines[i:i+2+3*count]
    if name in chlorides:
        chloride_records.extend(record)
    elif name in {"Kr", "Xe"}:
        kr_xe_neutrals.extend(record)
    elif name in {"Kr+", "Xe+"}:
        kr_xe_ions.extend(record)
    else:
        (zr_records if name in {"Zr+", "Zr-", "ZrO+"} else mg_records if name in {"Mg+", "MgCL+"} else alkali_records if name in {"K+", "Na+", "K-", "K2+", "Na-"} else noble_records if name in {"He+", "Ne+"} else sf_records if name in {"F+", "F-", "S+", "S-"} else records).extend(record)
    atoms = {}
    electron = None
    for pos in range(10, 50, 8):
        element, amount = metadata[pos:pos+2].strip(), float(metadata[pos+2:pos+8])
        if not element:
            assert amount == 0
        elif element == "E":
            assert electron is None and amount in (-1, 1)
            electron = amount
        else:
            assert element in elements and element not in atoms and amount > 0
            atoms[element] = amount
    if name == "Mg+": assert atoms == {"MG": 1}
    if name == "MgCL+": assert atoms == {"MG": 1, "CL": 1}
    if name in {"K+", "K-", "Na+", "Na-"}: assert atoms == {name[:-1].upper(): 1}
    if name == "K2+": assert atoms == {"K": 2}
    if name in {"He+", "Ne+"}: assert atoms == {name[:-1].upper(): 1}
    if name in {"F+", "F-", "S+", "S-"}:
        assert atoms == {name[0]: 1} and count == 3
        assert [(float(record[2+3*k][:11]), float(record[2+3*k][11:22])) for k in range(count)] == \
            [(298.15, 1000.0), (1000.0, 6000.0), (6000.0, 20000.0)]
    if name in {"Kr", "Xe", "Kr+", "Xe+"}:
        assert atoms == {name.rstrip("+").upper(): 1}
    if name in {"Kr", "Xe"} or name in chlorides:
        assert electron is None
        charge = 0
    else:
        charge = -int(electron)
        assert charge == (1 if name.endswith("+") else -1)
    assert (not atoms) == (name == "e-")
    ident = name.replace("CL", "Cl") if name in chlorides else aliases.get(name, name)
    prefix = '"' + ident + '", {'
    matches = [line for line in generated if line.startswith("{" + prefix)]
    assert len(matches) == 1, (name, "generated ID")
    line = matches[0]
    atom_text = line.split("{", 2)[2].split("}", 1)[0]
    values = [float(v) for v in atom_text.split(",")]
    assert len(values) == len(elements)
    assert values == [atoms.get(e, 0) for e in elements], (name, "generated atoms")
    if charge:
        assert line.endswith(", " + str(charge) + "},") or line.endswith(", " + str(charge) + "}"), (name, "charge")
    matches = re.findall(r'\{([0-9.]+),([0-9.]+),\{([^}]*)\}\}', line)
    assert len(matches) == count
    for k, (low, high, coefficients) in enumerate(matches):
        source = record[2+3*k:5+3*k]
        assert float(low) == float(source[0][:11]) and float(high) == float(source[0][11:22])
        coeff = re.findall(r"[+-]?\d\.\d+D[+-]\d+", source[1] + source[2])
        expected = [float(v.replace("D", "E")) for v in coeff[:7] + coeff[-2:]]
        assert [float(v) for v in coefficients.split(",")] == expected, (name, "coefficients")

assert hashlib.sha256(("\n".join(records)+"\n").encode("utf-8")).hexdigest() == \
    "8d6dc076d9b6adef72cd8cc4df15c6a354ce899dbaec62343e54b8672328b2e7"
assert hashlib.sha256(("\n".join(zr_records)+"\n").encode("utf-8")).hexdigest() == \
    "297e5b8387916f16eb5a138befe237ce0895f068ebf84f2a53a9ea41ce2281a0"
# Digest of exact Mg+/MgCL+ records extracted independently from pinned
# full thermo.inp SHA-256 fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363.
assert hashlib.sha256(("\n".join(mg_records)+"\n").encode("utf-8")).hexdigest() == \
    "8f2961ab21e9a9a030fc6bf4e4c634f7c465c7dd2376880462d6a4dc6de832e7"
assert hashlib.sha256(("\n".join(alkali_records)+"\n").encode("utf-8")).hexdigest() == \
    "9627d1c3de0861344b57f134f48ffac6591f5ef4b614b75e27a70d3c85708c06"
# Digest of He+/Ne+ records from the independently pinned full NASA source.
assert hashlib.sha256(("\n".join(noble_records)+"\n").encode("utf-8")).hexdigest() == \
    "bd9589d03562934a80e5cae306e0c0974723e697360a5d890bdbf22b7dedc0ae"
# Digests of the neutral and ionized Kr/Xe pairs in the same full NASA source.
assert hashlib.sha256(("\n".join(kr_xe_neutrals)+"\n").encode()).hexdigest() == \
    "8d3880136f0a14fc7405adf0d8938737aa7f8fb0fafa3210ad68d7a118c2a18c"
assert hashlib.sha256(("\n".join(kr_xe_ions)+"\n").encode()).hexdigest() == \
    "670f014962f00f86c2a2a21474cce5528307b45020655a452b301746d635f0c0"
# Digest extracted from the four uniquely identified records in the pinned
# full NASA source, not from the generated subset.
assert hashlib.sha256(("\n".join(sf_records)+"\n").encode("utf-8")).hexdigest() == \
    "125923ce591cf519ffb0c34560ae21fd544e22e6518c65022d2babebea05ae16"
noble_neutral_records = []
for name in ("He", "Ne"):
    hits = [i for i, line in enumerate(lines) if line[:18].strip() == name]
    assert len(hits) == 1, name
    i = hits[0]
    noble_neutral_records.extend(lines[i:i+2+3*int(lines[i+1][:2])])
assert hashlib.sha256(("\n".join(noble_neutral_records)+"\n").encode("utf-8")).hexdigest() == \
    "4d4bf7858ea714c5e7b42c5bafd2bbe2ae5168e73624bbe50b3192a03552fafa"
alkali_neutral_records = []
for name in ["K", "K2", "Na", "Na2", "KNa", "K(cr)", "K(L)", "Na(cr)", "Na(L)"]:
    hits = [i for i, line in enumerate(lines) if line[:18].strip() == name]
    assert len(hits) == 1, name
    i = hits[0]
    alkali_neutral_records.extend(lines[i:i+2+3*int(lines[i+1][:2])])
assert hashlib.sha256(("\n".join(alkali_neutral_records)+"\n").encode("utf-8")).hexdigest() == \
    "06f806622b559cda45353361f1a263e3547922722625cfd9f76c0ff4f27098f4"
# Eight exact records in the order above from the pinned full thermo.inp.
assert hashlib.sha256(("\n".join(chloride_records)+"\n").encode()).hexdigest() == \
    "4053fb73b6ae789e9067417234a4a45bc585f9cc14b1e715a98a8320f2ffc9e5"
print("NASA9 ions, electron, charge and coefficients: PASS")
