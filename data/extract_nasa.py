"""Extract the pinned NASA CEA NASA9 entries into the embedded C++ table.

Usage: python data/extract_nasa.py <path-to-pinned-thermo.inp>
"""
import json
import hashlib
import re
import sys
from pathlib import Path

source = Path(sys.argv[1]).read_bytes()
expected = "fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363"
if hashlib.sha256(source).hexdigest() != expected:
    raise ValueError("Input does not match the pinned NASA thermo.inp SHA-256")
lines = source.decode("utf-8").splitlines()
names = ["O2", "H2", "H2O", "H", "O", "OH", "CO", "CO2", "CH4",
         "N2", "N", "NO", "NO2", "NH3", "N2O", "HNO3", "N2O4",
         "C2H5OH", "C(gr)", "C", "C2", "C3", "O3", "H2O2", "HO2",
         "CH", "CH2", "CH3", "C2H4", "C2H6", "HCO", "CH3OH",
         "HCN", "CN", "NH", "NH2", "N2H4", "C2H5",
         "HNO", "HNO2", "N2H2", "NO3", "N2O3", "N2O5",
         "C2H", "CH3O", "HCCO", "HNCO", "HNC", "NCO", "CH3CN",
         "C2O"]
# NASA uses uppercase two-letter element identifiers; expose conventional
# chemical spelling while keeping the original records unchanged in the subset.
aliases = {"Ar":"Ar", "CL":"Cl", "CL2":"Cl2", "HCL":"HCl",
           "AL":"Al", "ALCL":"AlCl", "ALCL2":"AlCl2", "ALCL3":"AlCl3",
           "ALO":"AlO", "ALO2":"AlO2", "AL2O":"Al2O", "AL2O2":"Al2O2",
           "AL2O3":"Al2O3", "ALOH":"AlOH", "CLO":"ClO", "CLO2":"ClO2",
           "CL2O":"Cl2O", "HOCL":"HOCl", "AL2O3(a)":"Al2O3(a)",
           "AL2O3(L)":"Al2O3(L)"}
names.extend(aliases)
# NASA EXAMPLE7 related gas species. Isomers retain independent source IDs;
# in particular HALO is not interchangeable with the existing ALOH record.
example7_extra = {"AL2":"Al2", "ALH":"AlH", "ALH2":"AlH2", "ALH3":"AlH3",
    "HALO":"HAlO", "HALO2":"HAlO2", "AL(OH)2":"AlO2H2", "AL(OH)3":"AlO3H3",
    "ALOCL":"AlOCl", "ALOCL2":"AlOCl2", "ALHCL":"AlHCl", "ALH2CL":"AlH2Cl",
    "ALHCL2":"AlHCl2", "ALOHCL":"AlOHCl", "AL(OH)2CL":"AlO2H2Cl",
    "ALOHCL2":"AlOHCl2", "ALN":"AlN", "ALC":"AlC"}
example7_expected = {
    "AL2":{"AL":2}, "ALH":{"AL":1,"H":1}, "ALH2":{"AL":1,"H":2}, "ALH3":{"AL":1,"H":3},
    "HALO":{"H":1,"AL":1,"O":1}, "HALO2":{"H":1,"AL":1,"O":2},
    "AL(OH)2":{"AL":1,"O":2,"H":2}, "AL(OH)3":{"AL":1,"O":3,"H":3},
    "ALOCL":{"AL":1,"O":1,"CL":1}, "ALOCL2":{"AL":1,"O":1,"CL":2},
    "ALHCL":{"AL":1,"H":1,"CL":1}, "ALH2CL":{"AL":1,"H":2,"CL":1},
    "ALHCL2":{"AL":1,"H":1,"CL":2}, "ALOHCL":{"AL":1,"O":1,"H":1,"CL":1},
    "AL(OH)2CL":{"AL":1,"O":2,"H":2,"CL":1}, "ALOHCL2":{"AL":1,"O":1,"H":1,"CL":2},
    "ALN":{"AL":1,"N":1}, "ALC":{"AL":1,"C":1}}
aliases.update(example7_extra)
names.extend(example7_extra)
# Neutral NASA species relevant to the seven-element ASTRA EXAMPLE2.  Keep
# source names as IDs; raw records, coefficients and metadata remain unchanged.
example2_gases = ["Ca", "CaO", "Ca2", "Fe", "FeO", "Nb", "NbO", "NbO2",
                  "P", "PO", "PO2", "P2", "P2O3", "P2O4", "P2O5", "P3",
                  "P3O6", "P4", "P4O6", "P4O7", "P4O8", "P4O9", "P4O10",
                  "Si", "SiO", "SiO2", "Si2", "Si3"]
example2_phases = {"Ca(L)":"3", "CaO(cr)":"1", "Fe(L)":"5",
                   "Fe.947O(L)":"2", "Fe2O3(cr)":"2", "Fe3O4(L)":"3",
                   "Nb(L)":"2", "NbO(L)":"2", "NbO2(L)":"3", "Nb2O5(L)":"2",
                   "P(L)":"2", "P4O10(L)":"3", "Si(L)":"2", "SiO2(L)":"4"}
names.extend(example2_gases)
names.extend(example2_phases)
# Explicit Zr/O records relevant to ASTRA EXAMPLE5. Distinct NASA phase
# identifiers and their temperature intervals are preserved verbatim.
example5_gases = ["Zr", "ZrO", "ZrO2"]
example5_phases = {"Zr(a)":"1", "Zr(b)":"2", "Zr(L)":"3",
                   "ZrO2(III)":"1", "ZrO2(II)":"2", "ZrO2(I)":"3", "ZrO2(L)":"4"}
names.extend(example5_gases)
names.extend(example5_phases)
# Pure Na and K records needed for alkali calculations. Solutions remain unsupported.
alkali_phases = {"K(cr)":"1", "K(L)":"2", "Na(cr)":"1", "Na(L)":"2"}
names.extend(["K", "K2", "Na", "Na2", "KNa"])
names.extend(["He", "Ne"])
names.extend(alkali_phases)
# NASA pure substances involving Na/K and H/O; phases remain distinct.
alkali_ho_gases = ["KH", "KO", "KOH", "K2O", "K2O2", "K2O2H2",
                   "NaH", "NaO", "NaOH", "Na2O", "Na2O2", "Na2O2H2"]
alkali_ho_phases = {"KH(cr)":"1", "KH(L)":"2", "KOH(b)":"2", "KOH(c)":"3", "KOH(L)":"4",
    "KO2(b)":"1", "KO2(a)":"2", "KO2(L)":"3", "K2O(c)":"1", "K2O(b)":"2",
    "K2O(a)":"3", "K2O(L)":"4", "K2O2(cr)":"1", "K2O2(L)":"2",
    "NaH(cr)":"1", "NaH(L)":"2", "NaOH(a)":"1", "NaOH(b)":"2", "NaOH(c)":"3", "NaOH(L)":"4",
    "NaO2(cr)":"1", "NaO2(L)":"2", "Na2O(c)":"1", "Na2O(b)":"2", "Na2O(a)":"3", "Na2O(L)":"4",
    "Na2O2(b)":"1", "Na2O2(a)":"2", "Na2O2(L)":"3"}
names.extend(alkali_ho_gases)
names.extend(alkali_ho_phases)
# Neutral NASA species relevant to ASTRA EXAMPLE4. Preserve each distinct
# pure phase and its original interval; do not infer missing carbides.
example4_gases = {"C4":"C4", "C5":"C5", "CCL":"CCl", "CCL2":"CCl2", "CCL3":"CCl3", "CCL4":"CCl4",
                  "C2CL":"C2Cl", "C2CL2":"C2Cl2", "C2CL3":"C2Cl3", "C2CL4":"C2Cl4", "C2CL6":"C2Cl6",
                  "Mg":"Mg", "Mg2":"Mg2", "MgCL":"MgCl", "MgCL2":"MgCl2"}
example4_phases = {"Mg(cr)":"1", "Mg(L)":"2", "MgCL2(cr)":"1", "MgCL2(L)":"3"}
aliases.update(example4_gases)
aliases.update({"MgCL2(cr)":"MgCl2(cr)","MgCL2(L)":"MgCl2(L)"})
names.extend(example4_gases)
names.extend(example4_phases)
# Explicit neutral S/F records. Ambiguous source IDs and invalid intervals are
# deliberately omitted; do not infer missing fits or extrapolate these records.
sf_gases = """ALF ALF2 ALF3 ALFCL ALFCL2 ALF2CL ALS ALS2 AL2F6 AL2S AL2S2
CF CF2 CF3 CF4 CHF CHF2 CHF3 CH2F CH2F2 CH3F COF2 COS CS CS2 C2F2 C2F4 C2F6
CLF CLF3 CLF5 F F2 FO F2O F2O2 HF HOF H2F2 H2S H2SO4
KF K2F2 K2SO4 MgF MgF2 MgS Mg2F4 NF NF2 NF3 NHF NHF2 NH2F NOF NOF3 NO2F
N2F2 N2F4 NaF Na2F2 Na2SO4 Na3F3 S SCL SCL2 SF SF2 SF3 SF4 SF5 SF6 SH SN
SO SO2 SO3 S2 S2CL2 S2F2 S2O S3 S4 S5 S6 S7 S8 SiF SiF2 SiF3 SiF4 SiS SiS2 Si2F6""".split()
sf_phases = {"ALF3(II)":"1", "ALF3(I)":"2", "AL2S3(a)":"1", "AL2S3(b)":"3", "AL2S3(L)":"4",
             "KF(cr)":"1", "KF(L)":"2", "K2S(L)":"3", "K2SO4(II)":"1", "K2SO4(I)":"2", "K2SO4(L)":"3",
             "MgF2(cr)":"1", "MgF2(L)":"3", "MgS(cr)":"1", "MgS(L)":"3",
             "NaF(cr)":"1", "NaF(L)":"2", "Na2S(L)":"3", "Na2SO4(V)":"1", "Na2SO4(IV)":"2", "Na2SO4(I)":"3", "Na2SO4(L)":"4",
             "S(a)":"1", "S(b)":"2", "S(L)":"3", "SiS(cr)":"1", "SiS(L)":"2", "SiS2(cr)":"1", "SiS2(L)":"2"}
names.extend(sf_gases)
names.extend(sf_phases)
for source_name in sf_gases + list(sf_phases):
    # NASA uses uppercase AL and CL, unlike the usual element spelling.
    aliases[source_name] = source_name.replace("AL", "Al").replace("CL", "Cl")
example4_expected = {"C4":{"C":4},"C5":{"C":5},
    **{f"CCL{n if n>1 else ''}":{"C":1,"CL":n} for n in range(1,5)},
    **{f"C2CL{n if n>1 else ''}":{"C":2,"CL":n} for n in (1,2,3,4,6)},
    "Mg":{"MG":1},"Mg2":{"MG":2},"MgCL":{"MG":1,"CL":1},"MgCL2":{"MG":1,"CL":2},
    "Mg(cr)":{"MG":1},"Mg(L)":{"MG":1},"MgCL2(cr)":{"MG":1,"CL":2},"MgCL2(L)":{"MG":1,"CL":2},
    "Mg+":{"MG":1},"MgCL+":{"MG":1,"CL":1}}
# Keep the separate solid and liquid phases for Ca/Ti/O, Ca/Cl and Co.
# The two beta-cobalt records share one phase name across the lambda transition.
metal_records = {
    "Ti":"0", "TiO":"0", "TiO2":"0", "Ti+":"0", "Ti-":"0", "TiO+":"0", "Ca+":"0", "CaO+":"0",
    "Ca(a)":"1", "Ca(b)":"2", "CaO(L)":"3", "Ti(a)":"1", "Ti(b)":"2", "Ti(L)":"3",
    "TiO(a)":"1", "TiO(b)":"2", "TiO(c)":"3", "TiO(L)":"4", "TiO2(cr)":"1", "TiO2(L)":"2",
    "Ti2O3(I)":"1", "Ti2O3(I')":"2", "Ti2O3(L)":"3", "Ti3O5(a)":"1", "Ti3O5(b)":"2",
    "Ti3O5(L)":"3", "Ti4O7(cr)":"1", "Ti4O7(L)":"2",
    "CaCL":"0", "CaCL+":"0", "CaCL2":"0", "CaCL2(cr)":"1", "CaCL2(L)":"2",
    "Co":"0", "Co+":"0", "Co-":"0", "Co(a)":"1", "Co(b)":"2", "Co(L)":"4"}
# Explicit NASA identifiers: the E pseudo-element denotes electron balance,
# and the physical electric charge in elementary-charge units is minus E.
# No isotope or multi-charge inference is performed from the name.
ions = ["AL+", "AL-", "ALCL+", "ALO+", "ALO-", "ALO2-", "AL2O+", "AL2O2+",
        "Ar+", "C+", "C-", "CH+", "CH2OH+", "CN+", "CN-", "CO+", "CO2+",
        "C2+", "C2-", "CL+", "CL-", "H+", "H-", "HCO+", "HO2-",
        "H2+", "H2-", "H2O+", "H3O+", "N+", "N-", "NH+", "NH4+",
        "NO+", "NO2-", "NO3-", "N2+", "N2-", "N2O+", "O+", "O-",
        "OH+", "OH-", "O2+", "O2-", "e-", "Zr+", "Zr-", "ZrO+", "Mg+", "MgCL+", "K+", "Na+", "K-", "K2+", "Na-", "He+", "Ne+", "F+", "F-", "S+", "S-", "Kr+", "Xe+",
        "Ti+", "Ti-", "TiO+", "Ca+", "CaO+", "CaCL+", "Co+", "Co-"]
ion_aliases = {"AL+":"Al+", "AL-":"Al-", "ALCL+":"AlCl+", "ALO+":"AlO+",
               "ALO-":"AlO-", "ALO2-":"AlO2-", "AL2O+":"Al2O+",
               "AL2O2+":"Al2O2+", "CL+":"Cl+", "CL-":"Cl-", "MgCL+":"MgCl+", "CaCL+":"CaCl+"}
names.extend(name for name in ions if name not in metal_records)
# Append these neutral records to preserve all previous catalog positions.
names.extend(["Kr", "Xe"])
# Keep gaseous monomers and dimers separate from each pure crystal and liquid.
alkali_chlorides = {"KCL":"0", "K2CL2":"0", "NaCL":"0", "Na2CL2":"0",
                    "KCL(cr)":"1", "KCL(L)":"2", "NaCL(cr)":"1", "NaCL(L)":"2"}
names.extend(alkali_chlorides)
aliases.update({name: name.replace("CL", "Cl") for name in alkali_chlorides})
# Append the new IDs together so all existing catalog indices stay stable.
names.extend(metal_records)
aliases.update({name: name.replace("CL", "Cl") for name in metal_records if "CL" in name})
# Only the DOS equilibrium fallback with DEL=N2 uses these extra gases.
# Keep the raw NASA spelling N3H in the source subset and HN3 in reports.
del_n2_gases = ["N3", "N3H"]
names.extend(del_n2_gases)
aliases["N3H"] = "HN3"
if len(set(names)) != len(names):
    raise ValueError("Duplicate source species identifier")
# The embedded C++ vector order is the canonical element registry.
registry = Path("src/elements.hpp").read_text(encoding="utf-8").split("element_symbols{", 1)[1].split("};", 1)[0]
element_order = tuple(s.upper() for s in re.findall(r'"([A-Za-z]+)"', registry))
if len(element_order) != 118 or len(set(element_order)) != 118:
    raise ValueError("Invalid element registry")
selected = []
objects = []
output_names = set()
for name in names:
    hits = [i for i, line in enumerate(lines) if line[:18].strip() == name]
    # NASA has two hematite records with identical IDs on either side of the
    # Curie point. Keep the high-temperature record under its original ID.
    if name == "Fe2O3(cr)":
        hits = [i for i in hits if "above Curie pt." in lines[i]]
    if name == "Co(b)":
        if len(hits) != 2 or [lines[i + 1][51:52] for i in hits] != ["2", "3"]:
            raise ValueError("Expected both beta cobalt records")
        beta_above = hits.pop()
    if len(hits) != 1:
        raise ValueError(f"{name}: expected one entry, found {len(hits)}")
    i = hits[0]
    header, metadata = lines[i:i + 2]
    count = int(metadata[:2])
    if count <= 0:
        raise ValueError(f"{name}: no temperature intervals")
    if "," in name or (name not in ions and ("+" in name or "-" in name)):
        raise ValueError(f"{name}: unsupported identifier or charged species")
    phase = metadata[51:52]
    expected_phase = {"C(gr)":"1", "AL2O3(a)":"1", "AL2O3(L)":"3", **example2_phases, **example5_phases, **example4_phases, **alkali_phases, **alkali_ho_phases, **sf_phases, **alkali_chlorides, **metal_records}.get(name,"0")
    if phase != expected_phase:
        raise ValueError(f"{name}: unexpected phase {phase!r}")
    atoms = {}
    electron_count = None
    for offset in range(10, 50, 8):
        symbol = metadata[offset:offset + 2].strip()
        value = float(metadata[offset + 2:offset + 8])
        if not symbol and value == 0:
            continue
        if symbol == "E":
            if name not in ions or electron_count is not None or value not in (-1.0,1.0):
                raise ValueError(f"{name}: unexpected electron balance {value}")
            electron_count = value
            continue
        if symbol not in element_order or value <= 0 or symbol in atoms:
            raise ValueError(f"{name}: unsupported or invalid element {symbol!r} {value}")
        atoms[symbol] = value
    if name in metal_records:
        formula = name.split("(")[0].rstrip("+-")
        parts = re.findall(r"(Ca|Ti|Co|CL|O)([0-9]*)", formula)
        expected_atoms = {element.upper(): int(digits or 1) for element, digits in parts}
        if "".join(element + digits for element, digits in parts) != formula or atoms != expected_atoms:
            raise ValueError(f"{name}: unexpected elemental composition {atoms}")
    if name in example4_expected and atoms != example4_expected[name]:
        raise ValueError(f"{name}: unexpected elemental composition {atoms}")
    if name in example7_expected and atoms != example7_expected[name]:
        raise ValueError(f"{name}: unexpected elemental composition {atoms}")
    if name in sf_gases or name in sf_phases:
        formula = aliases[name].split('(')[0]
        tokens = re.findall(r'(Al|Cl|Mg|Na|Si|[CFHKNOS])(\d*)', formula)
        if not tokens or ''.join(element + digits for element, digits in tokens) != formula:
            raise ValueError(f"{name}: invalid S/F formula")
        expected_atoms = {}
        for element, digits in tokens:
            expected_atoms[element.upper()] = expected_atoms.get(element.upper(), 0) + int(digits or 1)
        if atoms != expected_atoms:
            raise ValueError(f"{name}: unexpected elemental composition {atoms}")
    if name in alkali_ho_gases or name in alkali_ho_phases or name in alkali_chlorides:
        formula = name.split('(')[0]
        parts = re.findall(r'(Na|K|H|O|CL)(\d*)', formula)
        if ''.join(element + count for element, count in parts) != formula:
            raise ValueError(f"{name}: invalid alkali formula")
        expected_atoms = {element.upper(): float(count or 1) for element, count in parts}
        if atoms != expected_atoms:
            raise ValueError(f"{name}: unexpected elemental composition {atoms}")
    hydrocarbon_expected = {"C2H5": {"C": 2.0, "H": 5.0}}
    if name in hydrocarbon_expected and atoms != hydrocarbon_expected[name]:
        raise ValueError(f"{name}: unexpected elemental composition {atoms}")
    nitrogen_expected = {"N3": {"N": 3.0}, "N3H": {"N": 3.0, "H": 1.0},
                         "HNO": {"H": 1.0, "N": 1.0, "O": 1.0},
                         "HNO2": {"H": 1.0, "N": 1.0, "O": 2.0},
                         "N2H2": {"N": 2.0, "H": 2.0},
                         "NO3": {"N": 1.0, "O": 3.0},
                         "N2O3": {"N": 2.0, "O": 3.0},
                         "N2O5": {"N": 2.0, "O": 5.0}}
    nitrogen_expected.update({"C2H": {"C": 2.0, "H": 1.0},
                              "C2O": {"C": 2.0, "O": 1.0},
                              "CH3O": {"C": 1.0, "H": 3.0, "O": 1.0},
                              "HCCO": {"H": 1.0, "C": 2.0, "O": 1.0},
                              "HNCO": {"H": 1.0, "N": 1.0, "C": 1.0, "O": 1.0},
                              "HNC": {"H": 1.0, "N": 1.0, "C": 1.0},
                              "NCO": {"N": 1.0, "C": 1.0, "O": 1.0},
                              "CH3CN": {"C": 2.0, "H": 3.0, "N": 1.0}})
    if name in nitrogen_expected and atoms != nitrogen_expected[name]:
        raise ValueError(f"{name}: unexpected elemental composition {atoms}")
    charge = -int(electron_count) if electron_count is not None else 0
    if name in ions:
        if electron_count is None or charge != (1 if name.endswith('+') else -1):
            raise ValueError(f"{name}: identifier and charge disagree")
        if name == "e-" and (atoms or charge != -1):
            raise ValueError("Electron must have charge -1 and no chemical atoms")
        if name != "e-" and (not atoms or not set(atoms).issubset({"C","H","O","N","AR","CL","AL","ZR","MG","K","NA","HE","NE","KR","XE","S","F","CA","TI","CO"})):
            raise ValueError(f"{name}: unsupported ion composition")
        if name in ("F+", "F-", "S+", "S-") and atoms != {name[0]: 1}:
            raise ValueError(f"{name}: invalid atomic ion composition")
    elif electron_count is not None:
        raise ValueError(f"{name}: unexpected electron balance")
    if name in ("He", "He+", "Ne", "Ne+", "Kr", "Kr+", "Xe", "Xe+") and (phase != "0" or atoms != {name[:2].upper(): 1.0}):
        raise ValueError(f"{name}: invalid noble-gas composition or phase")
    if not atoms and name != "e-":
        raise ValueError(f"{name}: no elemental composition")
    output_name = ion_aliases.get(name, aliases.get(name, name))
    if output_name in output_names:
        raise ValueError(f"{name}: duplicate output ID {output_name}")
    output_names.add(output_name)
    record = lines[i:i + 2 + count * 3]
    selected.extend(record)
    reference = header[18:].strip()
    if name == "Co(b)":
        # Preserve both original records in the subset. Only the numerical
        # table joins the two lists of fits for this single beta phase.
        extra_count = int(lines[beta_above + 1][:2])
        extra = lines[beta_above:beta_above + 2 + 3 * extra_count]
        if (extra_count <= 0 or extra[1][10:50] != metadata[10:50] or
                float(record[-3][11:22]) != 1394. or float(extra[2][:11]) != 1394.):
            raise ValueError("Beta cobalt records must meet at 1394 K")
        selected.extend(extra)
        record += extra[2:]
        reference += " / " + extra[0][18:].strip()
        count += extra_count
    intervals = []
    for j in range(count):
        row = record[2 + j * 3]
        low, high = float(row[:11]), float(row[11:22])
        if name in metal_records:
            # The next valid fit already covers 298.15 to 300 K. Retain the
            # reversed source row in the raw subset only.
            if (name in ("Ca(a)", "Ti3O5(a)") and j == 0 and count > 1 and
                    (low, high) == (300., 298.15) and float(record[5][:11]) == high):
                continue
            if not 0 < low < high or (j and low != float(record[2 + 3*(j-1)][11:22])):
                raise ValueError(f"{name}: invalid or noncontiguous interval {low}..{high}")
        if (name in sf_gases or name in sf_phases or name in alkali_chlorides or name in ("F+", "F-", "S+", "S-")) and not 0 < low < high:
            raise ValueError(f"{name}: invalid temperature interval {low}..{high}")
        coeff = re.findall(r"[+-]?\d\.\d+D[+-]\d+",
                           record[3 + j * 3] + record[4 + j * 3])
        if len(coeff) not in (9, 10):
            raise ValueError(f"{name}, interval {j}: {len(coeff)} coefficients")
        # Some NASA records explicitly print the unused eighth coefficient.
        coeff = coeff[:7] + coeff[-2:]
        intervals.append("{" + str(low) + "," + str(high) + ",{"
                         + ",".join(v.replace("D", "E") for v in coeff) + "}}")
    elements = ",".join(str(atoms.get(e, 0)) for e in element_order)
    objects.append("{" + json.dumps(output_name) + ", {" + elements + "}, "
                   + ("true" if phase != "0" else "false") + ", {"
                   + ",".join(intervals) + "}, false, 0.0, "
                   + json.dumps(reference) + (", " + str(charge) if charge else "") + "}")
Path("data/thermo-subset.inp").write_text("\n".join(selected) + "\n", encoding="utf-8")
# Each initializer list lives on the stack on MSVC. Keep the peak
# independent of catalog growth by filling the vector in small batches.
assert names[-len(del_n2_gases):] == del_n2_gases
extra = objects[-len(del_n2_gases):]
common = objects[:-len(del_n2_gases)]
batch_size = 24
batches = [
    "[](std::vector<Species>& table) { table.insert(table.end(), {\n"
    + ",\n".join(common[i:i+batch_size]) + "\n}); }"
    for i in range(0, len(common), batch_size)
]
Path("src/nasa_data.inc").write_text(
    "// Generated from data/thermo-subset.inp; NASA CEA revision "
    "2f79a647e85737742fb08a127da00d1ea1d069da.\n"
    + f"constexpr std::size_t species_count = {len(common)};\n"
    + "constexpr void (*append[])(std::vector<Species>&) = {\n"
    + ",\n".join(batches) + "\n};\n"
    + "constexpr auto append_del_n2 = [](std::vector<Species>& table) { table.insert(table.end(), {\n"
    + ",\n".join(extra) + "\n}); };\n", encoding="utf-8")


# Some elements have no embedded condensate, or only a liquid record.
# Their complete solid/liquid ranges identify a BAS solution component.
# No NASA coefficients or extra species enter the equilibrium catalog.
def elemental_phase_ranges():
    symbols = ("Ag AL B Ba Be Ca Cd Co Cr Cs Cu Fe Ga Ge Hg In Li Mn Mo Nb "
               "Ni P Pb Rb Sc Si Sn Sr Ta Th Ti U V W Zn").split()
    records = {symbol: [] for symbol in symbols}
    for i, line in enumerate(lines):
        match = re.fullmatch(r"([A-Za-z]{1,2})\((cr|a|b|c|d|L)\)", line[:18].strip())
        if not match or match[1] not in records:
            continue
        symbol, kind = match.groups()
        meta = lines[i + 1]
        fields = [(meta[j:j + 2].strip(), float(meta[j + 2:j + 8])) for j in range(10, 50, 8)]
        if (fields != [(symbol.upper(), 1.)] + [("", 0.)] * 4 or
                int(meta[51]) <= 0 or int(meta[:2]) <= 0):
            raise ValueError(f"{line[:18]}: expected a one-atom condensed phase")
        for j in range(int(meta[:2])):
            row = lines[i + 2 + 3*j]
            lo, hi = float(row[:11]), float(row[11:22])
            if (lo, hi) == (300., 298.15) and symbol in ("Ca", "Li", "Si"):
                continue  # Reversed first interval. The next valid fit starts at 298.15 K.
            if not 0 < lo < hi:
                raise ValueError(f"{symbol}: invalid phase interval {lo}..{hi}")
            records[symbol].append((lo, hi, kind == "L"))
    for symbol, ranges in records.items():
        if symbol.upper() not in element_order:
            raise ValueError(f"{symbol}: missing element")
        if not ranges or ranges[0][2] or not ranges[-1][2]:
            raise ValueError(f"{symbol}: missing solid or liquid phase")
        for previous, current in zip(ranges, ranges[1:]):
            if previous[1] != current[0] or (previous[2] and not current[2]):
                raise ValueError(f"{symbol}: discontinuous or unordered phase ranges")
        melting = next(lo for lo, _, liquid in ranges if liquid)
        yield (f'    {{"{symbol.upper()}", "{symbol.title()}", '
               f'{ranges[0][0]}, {melting}, {ranges[-1][1]}}},')


phase_ranges = list(elemental_phase_ranges())
Path("src/nasa_element_phases.inc").write_text(
    "// Generated by data/extract_nasa.py from the pinned NASA CEA thermo.inp.\n"
    "// DOS spelling, element, minimum, melting, maximum (K).\n"
    + "\n".join(phase_ranges) + "\n", encoding="utf-8")


# Condensates in the ASTRA index with a missing or incomplete phase
# reference in the embedded NASA subset. Use conventional element case
# to distinguish Co from C + O, Cs from C + S, etc.
mx_compounds = """
AlBr3 AlCl3 AlH3 AlI3 AlN Al4C3 BN B2O3 B2S3 B4C BaBr2 BaCO3 BaCl2 BaF2 BaH2
BaI2 BaO BaS BaSO4 BeBr2 BeCO3 BeCl2 BeF2 BeI2 BeO BeS BeSO4 Be2C Be3N2
CaBr2 CaCO3 CaCl2 CaF2 CaH2 CaI2 CaO CaS CaSO4 CrN Cr2N Cr2O3 CsBO2 CsBr
CsCl CsF CsH CsI CsNO2 CsNO3 CsOH CsO2 Cs2CO3 Cs2O Cs2O2 Cs2SO4 CuCl CuCl2
CuF CuF2 CuO CuS Cu2O Cu2S FeCl2 FeCl3 FeOCl FeS FeS2 Fe2O3 Fe3O4 GaCl3
GaF3 Ga2O3 GeO2 GeS GeS2 HBO2 H2O2 H3BO3 H3PO4 HgBr2 HgO InCl InCl3 InF3
In2O3 KAlO2 KBO2 KBr KI KNO2 KNO3 K2CO3 K2S K2SiO3 K2Si2O5 K3AlF6 LiBO2
LiBr LiCl LiF LiH LiI LiNO2 LiNO3 LiOH Li2CO3 Li2O Li2O2 Li2SO4 Li3AlF6 Li3N
MgAl2O4 MgBr2 MgCO3 MgH2 MgI2 MgO MgSO4 MgSiO3 MgTiO3 MgTi2O5 Mg2SiO4
Mg2TiO4 Mg3N2 MoO2 MoO3 NH4F NaAlO2 NaBO2 NaBr NaI NaNO2 NaNO3 Na2CO3
Na2S Na3AlF6 Na5Al3F14 NbO NbO2 Nb2O5 NiS NiS2 Ni3S2 P4O10 PbCl2 PbF2
PbI2 PbO PbO2 PbS Pb2O3 Pb3O4 RbBO2 RbBr RbCl RbF RbH RbI RbNO2 RbNO3 RbOH
RbO2 Rb2CO3 Rb2O Rb2O2 Sc2O3 SiC SiO2 Si3N4 SnCl2 SnCl4 SnF2 SnO SnO2 SnS
SnS2 SrBr2 SrCO3 SrCl2 SrF2 SrH2 SrI2 SrO SrS SrSO4 TaC Ta2O5 TiB TiB2 TiC
TiCl2 TiCl3 TiCl4 TiN TiO TiO2 Ti2O3 Ti3O5 Ti4O7 UF3 UF4 UF5 UF6 UO2 UO2F2
UO3 U3O8 U4O9 VCl2 VCl3 VN VO V2O3 V2O4 V2O5 WC WCl6 WOCl4 WO2 WO2Cl2 WO3
ZrC ZrN
""".split()


def compound_phase_ranges():
    symbols = {formula.upper(): formula for formula in mx_compounds}
    if len(symbols) != len(mx_compounds):
        raise ValueError("Duplicate compound spelling")
    solids = {"cr", "a", "b", "c", "I", "II", "III", "IV", "V", "I'", "crI", "crII",
              "II-r", "I-y", "a-qz", "b-qz", "b-crt", "III,II"}
    records = {formula: ([], []) for formula in mx_compounds}
    compositions = {}
    for formula in mx_compounds:
        parts = re.findall(r"([A-Z][a-z]?)([0-9]*)", formula)
        if any(s.upper() not in element_order for s, _ in parts) or not 2 <= len(parts) <= 3 or "".join(s + n for s, n in parts) != formula:
            raise ValueError(f"{formula}: invalid compound formula")
        compositions[formula] = [(s, int(n or 1)) for s, n in parts]
    for i, line in enumerate(lines):
        match = re.fullmatch(r"([A-Za-z0-9.]+)\(([^()]*)\)", line[:18].strip())
        if not match or match[1].upper() not in symbols:
            continue
        formula, kind = symbols[match[1].upper()], match[2]
        meta = lines[i + 1]
        fields = [(meta[j:j + 2].strip(), float(meta[j + 2:j + 8])) for j in range(10, 50, 8)]
        expected_atoms = sorted((s.upper(), n) for s, n in compositions[formula])
        if (sorted(f for f in fields if f != ("", 0.)) != expected_atoms or int(meta[51]) <= 0 or
                int(meta[:2]) <= 0 or (kind != "L" and kind not in solids)):
            raise ValueError(f"{line[:18]}: unexpected condensate identity")
        for j in range(int(meta[:2])):
            row = lines[i + 2 + 3*j]
            lo, hi = float(row[:11]), float(row[11:22])
            if not 0 < lo < hi:
                continue  # Exclude reversed and zero-width source intervals.
            records[formula][kind == "L"].append((lo, hi))

    def bounds(intervals):
        if not intervals:
            return 0., 0.
        intervals = sorted(intervals)
        lo, hi = intervals[0]
        for start, end in intervals[1:]:
            if start > hi:
                raise ValueError("Gap inside a phase reference")
            hi = max(hi, end)
        return lo, hi

    for key, formula in sorted(symbols.items()):
        solid, liquid = records[formula]
        if not (solid or liquid):
            raise ValueError(f"{formula}: missing phase reference")
        limits = (*bounds(solid), *bounds(liquid))
        atoms = ",".join(f'{{"{s}",{n}}}' for s, n in compositions[formula])
        yield '    {"' + key + '",{' + atoms + '},' + ','.join(map(str, limits)) + '},'


compound_ranges = list(compound_phase_ranges())
Path("src/nasa_compound_phases.inc").write_text(
    "// Generated by data/extract_nasa.py from the pinned NASA CEA thermo.inp.\n"
    "// DOS spelling, atoms, solid min/max, liquid min/max (K). Zero pair means absent.\n"
    + "\n".join(compound_ranges) + "\n", encoding="utf-8")
print(f"Extracted {len(objects)} species")
