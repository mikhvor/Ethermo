"""Optional independent EXAMPLE4 verification: py -3.12 tests/nasa_expanded_cantera.py <ethermo.exe>.

Requires Cantera 3.2 and the checked-in NASA9 subset. The pure phase molar
volumes are near zero to match Ethermo's model; no physical volume is implied.
"""
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import cantera as ct

aliases = {"CL":"Cl", "CL2":"Cl2", "CL+":"Cl+", "CL-":"Cl-",
           "CCL":"CCl", "CCL2":"CCl2", "CCL3":"CCl3", "CCL4":"CCl4",
           "C2CL":"C2Cl", "C2CL2":"C2Cl2", "C2CL3":"C2Cl3", "C2CL4":"C2Cl4", "C2CL6":"C2Cl6",
           "MgCL":"MgCl", "MgCL2":"MgCl2", "MgCL+":"MgCl+", "MgCL2(L)":"MgCl2(L)"}
lines = Path("data/thermo-subset.inp").read_text(encoding="utf-8").splitlines()

def selected(names, explicit_charge):
    gases, condensed = [], []
    i = 0
    while i < len(lines):
        raw, meta = lines[i][:18].strip(), lines[i+1]
        name, count = aliases.get(raw, raw), int(meta[:2])
        composition = {}
        for k in range(10, 50, 8):
            el, value = meta[k:k+2].strip(), float(meta[k+2:k+8])
            if el and value: composition[el.capitalize()] = value
        coeff = [count]
        for k in range(count):
            row = lines[i+2+k*3]
            nums = re.findall(r"[+-]?\d\.\d+D[+-]\d+", lines[i+3+k*3]+lines[i+4+k*3])
            coeff.extend([float(row[:11]),float(row[11:22])] + [float(v.replace("D","E")) for v in nums[:7]+nums[-2:]])
        if name in names:
            charge = -composition.get("E", 0) if explicit_charge else 0
            sp = ct.Species(name, composition, charge=charge)
            sp.thermo = ct.Nasa9PolyMultiTempRegion(coeff[1], coeff[-10], 100000, coeff)
            (gases if meta[51] == "0" else condensed).append(sp)
        i += 2+3*count
    return gases, condensed

exe = str(Path(sys.argv[1]).resolve())
for pressure, low in ((10,2400),(30,2800)):
    with tempfile.TemporaryDirectory() as d:
        inp = Path(d)/"input.txt"
        inp.write_text(f"<Ion>I=-322,P={pressure},[Mg]=5,[C]=6,[Cl]=6;",encoding="utf-8")
        run = subprocess.run([exe,"--dos-file",str(inp),"--t-min",str(low),"--t-max","3200"],capture_output=True,encoding="utf-8",check=True)
    job = json.loads(run.stdout)
    point = job["points"][0]
    result = point["result"]["tp_result"]
    actual = {sp["name"]:sp["amount_mol"] for sp in result["species"]}
    atoms, temperature = job["input"]["element_moles"], result["temperature_K"]
    alternatives = []
    for explicit_charge in (False, True):
        gases, condensed = selected(point["candidates"], explicit_charge)
        gas = ct.Solution(name="gas",thermo="ideal-gas",species=gases)
        if explicit_charge:
            assert gas.charges[gas.species_index("Mg+")] == 1
            assert gas.charges[gas.species_index("Cl-")] == -1
            assert gas.charges[gas.species_index("e-")] == -1
        initial = {"Mg":atoms["Mg"]-1,"C":atoms["C"]/2,"Cl2":atoms["Cl"]/2-1}
        gas.TPX = temperature, pressure*1e6, initial
        phases = [(gas,sum(initial.values()))]
        for sp in condensed:
            source = dict(sp.input_data)
            source["equation-of-state"] = {"model":"constant-volume","molar-volume":"1e-20 m^3/kmol"}
            phase = ct.Solution(name=sp.name,thermo="fixed-stoichiometry",species=[ct.Species.from_dict(source)])
            phase.TP = temperature, pressure*1e6
            phases.append((phase,atoms["C"]/2 if sp.name=="C(gr)" else 1 if sp.name=="MgCl2(L)" else 0))
        mixture = ct.Mixture(phases)
        mixture.T, mixture.P = temperature, pressure*1e6
        mixture.equilibrate("TP",solver="vcs",max_steps=10000,rtol=1e-10)
        reference = {mixture.species_name(i):mixture.species_moles[i] for i in range(mixture.n_species)}
        # NASA's pseudo-element E is the negative of charge, even for species
        # instantiated without the optional Cantera charge metadata.
        charge = sum(-sp.composition.get("E",0)*reference[sp.name] for sp in gases)
        balances = {symbol:mixture.element_moles(mixture.element_index(symbol))-atoms[symbol] for symbol in ("Mg","C","Cl")}
        e_balance = mixture.element_moles(mixture.element_index("E"))
        error = max(abs(n-actual.get(name,0)) for name,n in reference.items())
        enthalpy = sum(mixture.phase_moles(i)*phase.enthalpy_mole for i,(phase,_) in enumerate(phases))/1000
        if error > 1e-6 or abs(enthalpy+322000)>1 or abs(charge)>1e-8 or abs(e_balance)>1e-8 or max(map(abs,balances.values()))>1e-8:
            raise AssertionError(f"P={pressure}, charge={charge}, E={e_balance}, balances={balances}, amount error={error}, H={enthalpy}")
        alternatives.append(reference)
        print(f"P={pressure} MPa, explicit charge={explicit_charge}, T={temperature:.6f} K, max amount error={error:.3g} mol, charge={charge:.3g} mol, H={enthalpy:.6f} J")
    difference = max(abs(n-alternatives[1][name]) for name,n in alternatives[0].items())
    if difference > 1e-8:
        raise AssertionError(f"charge metadata changed equilibrium by {difference} mol")
