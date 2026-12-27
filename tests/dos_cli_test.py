"""End-user DOS CLI contract; fixtures are not a physical validation dataset."""
import json
import math
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile

exe = str(Path(sys.argv[1]).resolve())


def invoke(path, *args, cwd=None):
    return subprocess.run([exe, "--dos-file", str(path), *args], capture_output=True, cwd=cwd)


def parsed(result, expected):
    assert result.returncode == expected, (result.returncode, result.stdout, result.stderr)
    return json.loads(result.stdout.decode("utf-8"))


def check_table_del_order(job):
    # Noion resolves ions before removing charged rows. DEL output still
    # follows the first spelling in the job, including repeated DEL clauses.
    rows = "".join(f"{name},300,6000,40,5,0,0,0,0,0,0;\n" for name in ("Ar", "Ar2", "+1*Ar"))
    for table, end in (("Inbibl", "ENDEND"), ("Incomp", "ENDEND"), ("Incomp", "END")):
        head = f"<Noion<{table}>P=.1,T=1000,[Ar]=1,"
        source = head + "DEL=+1*Ar,Ar9,Ar02,DEL=+1*Ar01,Ar2;\n" + rows + end
        report = parsed(job(source), 3)
        assert report["excluded_species"] == [{"input": "+1*Ar", "resolved": "Ar+"},
                                               {"input": "Ar02", "resolved": "Ar2"}]
        for omitted in ("Ar9", "+1*Ar01", "Ar2"):
            assert any(f"DEL={omitted} " in w for w in report["warnings"])
        control = parsed(job(head + "DEL=Ar2;\n" + rows + end), 3)
        assert report["points"][0]["result"] == control["points"][0]["result"]
        text = job(source, "--dos-output")
        assert text.returncode == 3 and "Исключённые вещества: +1*Ar (Ar+) Ar02 (Ar2)" in text.stdout.decode("utf-8")


def check_private_flow_del(job):
    # A private flow table may contain a compatible condensate only if DEL removes it.
    gas = "Ar,300,6000,50,5,0,0,0,0,0,0;\n"
    solid = "K*Ar,300,6000,52,5,0,0,0,0,0,0;\n"
    for table in ("Inbibl", "Incomp"):
        for mode, conditions, count in (
                ("", "P=.2,T=2000,PA=.1", 1),
                ("", "P=.2,.3,T=2000,PA=.1", 2),
                ("<Frex", "P=.2,T=2000,PA=.1", 1),
                ("<Shock", "P=.1,I=600,V=2.5,PS=.3", 1),
                ("<Shock", "P=.1,I=600,V=2.5,WS=500", 1)):
            head = f"<Noion{mode}<{table}>{conditions},[Ar]=1"
            phases = ";\n" + gas + solid + "ENDEND"
            rejected = job(head + phases)
            if count == 1:
                assert rejected.returncode == 2 and b"Ar(c)" in rejected.stderr and not rejected.stdout
            else:
                failed = parsed(rejected, 3)["points"]
                assert len(failed) == count
                assert all(p["status"] == "error" and "Ar(c)" in p["error"] for p in failed)
            reference = parsed(job(head + ";\n" + gas + "ENDEND"), 3)["points"]
            actual = parsed(job(head + ",DEL=K*Ar" + phases), 3)
            assert actual["excluded_species"] == [{"input": "K*Ar", "resolved": "Ar(c)"}]
            assert len(reference) == count and actual["points"] == reference
            for point in actual["points"]:
                assert point["status"] == "ok" and point["candidates"] == ["Ar"] and point["result"]
                if mode != "<Shock":
                    section, = point["nozzle"]["sections"]
                    assert (section.get("model") == "frozen") == (mode == "<Frex")


def check_graphite_throat(job):
    for gas,expected in (("Ar",1776.8675),("N2",1819.763)):
        def solve(section):
            source=f"<Noion>P=.2,T=2000,{section},(80%{gas}),(20%C);"
            point,=parsed(job(source),3)["points"]
            assert point["status"]=="partial" and not point.get("error")
            return point["nozzle"]["sections"]
        throat,warm,cold=solve("PA=KP,.15,.02")
        ordered=solve("PA=.15,.02,KP")
        assert ordered==[warm,cold,throat]
        area,=solve("FOTH=KP")
        assert throat["critical"] and not warm.get("critical") and not cold.get("critical")
        assert abs(throat["exit_state"]["temperature_K"]-expected)<.003
        assert throat["exit_state"]==area["exit_state"]
        for section in (throat,warm,cold):
            state=section["exit_state"]
            assert any(row["name"]=="C(gr)" and row["amount_mol"]>0 for row in state["species"])
        if gas=="Ar":
            first,exit_state,again=solve("PA=KP,.02,KP")
            assert first==again==throat and exit_state==cold


def check_segmented_nozzle_chamber(job):
    # For P,I select the chamber on the temperature bands it can use.
    # An unavailable liquid above the chamber does not invalidate a colder exit.
    hp_na = "<Noion>P=.2,I=961.55,PA=KP,.15,.02,(90%Ar),(10%Na);"
    point, = parsed(job(hp_na),3)["points"]
    assert point["status"]=="partial" and not point.get("error")
    assert any("Сопло P,I" in w and "на каждом участке" in w for w in point["warnings"])
    chamber_hp = point["result"]
    assert abs(chamber_hp["tp_result"]["temperature_K"]-1200)<.002
    assert chamber_hp["requested_temperature_bracket_K"]==[1000,4000]
    assert "Na(L)" in point["candidates"]
    throat, hot, cold = point["nozzle"]["sections"]
    for entry, t in zip((throat,hot,cold), (991.4704,1080.2721,821.2888)):
        assert abs(entry["exit_state"]["temperature_K"]-t)<.003
    assert any("начало конденсации Na(L)" in w for w in cold["warnings"])
    hp_area = hp_na.replace("PA=KP,.15,.02","FOTH=2")
    point, = parsed(job(hp_area,"--t-min","300","--t-max","4000"),3)["points"]
    assert point["result"]["requested_temperature_bracket_K"]==[300,4000]
    assert abs(point["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-842.0483)<.003
    hp_high = hp_area.replace("961.55","1586.38").replace("FOTH=2","DOTH=1.05,2")
    point, = parsed(job(hp_high),3)["points"]
    assert "Na(L)" not in point["candidates"]
    warm, cold = point["nozzle"]["sections"]
    assert abs(cold["exit_state"]["temperature_K"]-782.5472)<.003
    assert any(a["name"]=="Na(L)" and a["amount_mol"]>1 for a in cold["exit_state"]["species"])
    # The upper and lower bounds supplied for P,I still apply at their own stages.
    point, = parsed(job(hp_high,"--t-min","1000","--t-max","2490"),3)["points"]
    assert point["chamber"]["requested_temperature_bracket_K"]==[1000,2490]
    assert [s["status"] for s in point["nozzle_condition_results"]]==["ok","error"]
    valid, = point["nozzle"]["sections"]
    assert abs(valid["exit_state"]["temperature_K"]-1386.9608)<.003
    point, = parsed(job(hp_high,"--t-min","500","--t-max","2250"),3)["points"]
    assert point["status"]=="error" and "Сопло P,I" in point["error"] and "Frex" not in point["error"]
    assert not point.get("nozzle")
    hp_graphite = "<Noion>P=.2,I=1299.907,PA=KP,.15,.02,(80%Ar),(20%C);"
    point, = parsed(job(hp_graphite),3)["points"]
    assert not point.get("error")
    throat, hot, cold = point["nozzle"]["sections"]
    assert abs(throat["exit_state"]["temperature_K"]-1776.868)<.004
    assert abs(cold["exit_state"]["temperature_K"]-1251.381)<.004
    hp_salt = "<Noion>P=.2,I=597.216,DOTH=1.05,2,(90%Ar),(10%NaCl);"
    point, = parsed(job(hp_salt),3)["points"]
    first, blocked = point["nozzle_condition_results"]
    assert first["section_index"]==0 and "1074 К" in blocked["error"] and "NaCl(L)" in blocked["error"]

    # A failed middle enthalpy must not affect another chamber or composition.
    grid = "<Noion>P=.2,I=961.55,3500,1586.38,PA=.15,(90%Ar),(N0%Na),N0=10,0;"
    points = parsed(job(grid),3)["points"]
    assert [p["status"] for p in points]==["partial","error","partial","ok","error","ok"]
    assert "Na(L)" in points[0]["candidates"] and "Na(L)" not in points[2]["candidates"]
    assert points[5]["candidates"]==["Ar"]


def check_frex_hydrogen_series():
    # The five chambers share one deadline. This also exercises automatic
    # selection of charged products on both sides of the freeze point.
    frex_example=Path(__file__).resolve().parents[1]/"examples"/"frex-hydrogen.inp"
    series=parsed(invoke(frex_example),0)
    assert series["status"]=="complete" and series["input"]["ionized"]
    assert [p["value"] for p in series["points"]]==[20,19,18,17,16]
    for point in series["points"]:
        chamber=point["result"]["tp_result"]
        hot,cold=point["nozzle"]["sections"]
        assert chamber["pressure_Pa"]==point["value"]*1e6
        assert [s["exit_state"]["pressure_Pa"] for s in (hot,cold)]==[100000,50000]
        assert hot.get("model")!="frozen" and hot["exit_state"]["temperature_K"]>1500
        frozen=point["value"]>=19
        assert (cold.get("model")=="frozen")==frozen
        assert (cold["exit_state"]["temperature_K"]<1500)==frozen
        freeze=point["nozzle"]["freeze_temperature"]
        if frozen:
            assert 50000<freeze["pressure_Pa"]<100000 and abs(freeze["temperature_K"]-1500)<.001
        else:
            assert freeze["pressure_Pa"] is None
        for state in (chamber,hot["exit_state"],cold["exit_state"]):
            ions={x["name"]:x["charge"]*x["amount_mol"] for x in state["species"] if x["charge"]}
            assert ions["e-"]<0 and ions["H3O+"]>0
            assert abs(sum(ions.values()))<1e-8*sum(map(abs,ions.values()))
    first,second=series["points"][0]["nozzle"]["sections"]
    assert abs(first["velocity_m_s"]-4057.93)<.1 and abs(second["velocity_m_s"]-4213.02)<.1


check_frex_hydrogen_series()

with tempfile.TemporaryDirectory(prefix="ethermo-dos-") as temp:
    path = Path(temp) / "задание.txt"

    def job(text, *args):
        path.write_text(text, encoding="utf-8")
        return invoke(path, *args)

    water_text = "<Noion>VAR=Вода,P=.1,T=1000,[H]=2,[O]=1;\r\n"
    bom = b"\xef\xbb\xbf"
    auto_modes = ((), ("--dos-encoding", "auto"))
    baseline = parsed(job(water_text.rstrip(), "--dos-encoding", "utf8"), 0)
    assert 'astra_atomic_masses_g_mol' not in baseline['input']
    # Missing product data in shipped examples should point to the local
    # catalog. An incomplete private table must keep its own diagnostics.
    examples = Path(__file__).resolve().parents[1]/"examples"
    for filename,species in (("xenon-fixed-dimer","Xe2"), ("xenon-compositions","Xe2"),
                             ("xenon-energy-fix","Xe2"), ("copper-ion-fix","+1*Cu")):
        unresolved = invoke(examples/(filename+".inp"))
        assert unresolved.returncode==2 and not unresolved.stdout
        assert all(w in unresolved.stderr.decode("utf8") for w in ("FIX",species,"NASA","ASTRA.BAS"))
    for name,count,expected in (("ca-mg-chlorides",7,("хлоридов кальция","NASA","DOSBox")),
                                ("calcium-titanium-oxygen",5,("CaTiO3","Ca3Ti2O7","NASA"))):
        metals = parsed(invoke(examples/(name+".inp")),0)
        assert len(metals["points"])==count
        assert all(any(all(word in w for word in expected) for w in p["warnings"]) for p in metals["points"])
    cobalt = parsed(invoke(examples/"cobalt-carbon-dioxide.inp"),3)
    assert cobalt["status"]=="failed" and len(cobalt["points"])==3
    for mode in ("Ion","Noion"):
        mixed = parsed(job(f"<{mode}>P=.1,T=1500,[Co]=1,[O]=N0,[Ar]=10,N0=0,1,0;"),3)
        assert [p["status"] for p in mixed["points"]]==["ok","error","ok"]
        assert all(word in mixed["points"][1]["error"] for word in ("ASTRA.BAS","NASA","оксидов кобальта"))
        for p in mixed["points"][::2]:
            assert "Co" in p["candidates"] and ("Co+" in p["candidates"])==(mode=="Ion")
    private = parsed(job("<Noion<Inbibl>P=.1,T=1500,[Co]=1,[O]=1;\nCoO,300,6000,40,5,0,0,0,0,0,0;\nENDEND"),3)
    assert private["points"][0]["candidates"]==["CoO"]
    private_fix = job("<Noion<Inbibl>P=.1,T=1000,[Xe]=1,FIX=Xe2-.5;\nXe,300,6000,40,5,0,0,0,0,0,0;\nENDEND")
    assert private_fix.returncode==2 and b"Xe2" in private_fix.stderr and b"ASTRA.BAS" not in private_fix.stderr
    # The standalone build has the masses but lacks thermodynamic records
    # for Se. Neither argon nor the electron should mask the missing carrier.
    for conditions in ('<Noion>P=.1,T=3000,[Se]=1', '<Ion>V=1,T=3000,(90%Se),(10%Ar)',
                       '<Noion>P=.1,I=1500,(90%Se),(10%Ar)', '<Noion>V=1,U=800,[Se]=1'):
        missing = parsed(job(conditions+';'),3)
        assert missing['status']=='failed' and len(missing['points'])==1
        assert all(item in missing['points'][0]['error'] for item in ('Se','NASA','ASTRA.BAS','Inbibl'))
        assert missing['input']['astra_atomic_masses_g_mol']=={'Se':78.95999908447266}
    series = parsed(job('<Noion>P=.1,T=3000,(N0%Se),(100%Ar),N0=0,10;'),3)
    assert [p['status'] for p in series['points']]==['ok','error']
    assert 'ASTRA.BAS' in series['points'][1]['error']
    assert set(series['input']['astra_atomic_masses_g_mol'])=={'Se'}
    # The original mass table includes both metals. The built-in product
    # catalog contains neither. Only positive entries matter in each row.
    metals = parsed(job('<Noion>P=.1,T=3000,(N0%Cu),(N1%Ni),(100%Ar),N0=0,0,10,N1=10,0,10;'),3)
    one, argon, both = metals["points"]
    assert [p["status"] for p in (one, argon, both)] == ["error", "ok", "error"]
    assert "Ni" in one["error"] and "Cu" not in one["error"]
    assert argon["candidates"] == ["Ar"]
    assert all(s in both["error"] for s in ("Ni", "Cu", "NASA", "ASTRA.BAS", "Inbibl"))
    mx_missing = parsed(job("<Noion>V=.01,T=1100,1200,1300,[Cu]=1,[Ni]=1,[Ar]=1,MX1=K*SiO2,K*FeO;"),3)
    assert len(mx_missing["points"]) == 3 and all(p["error"] == both["error"] for p in mx_missing["points"])
    # NASA can lack some of the input elements while an Incomp supplement
    # supplies others. Check each feed against the actual merged table.
    for axis in ("P=.1", "V=1"):
        for mode in ("Ion", "Noion"):
            source = (f"<{mode}<Incomp>{axis},T=1000,(N0%Se),(80%Ar),N0=20,0;\n"
                      "Ar,300,6000,45,5,0,0,0,0,0,1000;\nEND")
            missing, valid = parsed(job(source), 3)["points"]
            assert missing["status"] == "error" and valid["status"] == "ok"
            assert all(s in missing["error"] for s in ("Incomp", "NASA", "Se"))
            assert missing["error"] in job(source, "--dos-output").stdout.decode("utf8")
        source = (f"<Noion<Incomp>{axis},T=1000,(N0%Se),(N1%Ni),(80%Ar),N0=20,0,20,N1=10,0,0;\n"
                  "Se,300,6000,40,5,0,0,0,0,0,0;\nEND")
        first, pure, last = parsed(job(source), 3)["points"]
        assert "Ni" in first["error"] and "Se" not in first["error"]
        assert pure["status"] == last["status"] == "ok" and "Se" in last["candidates"]
    # A remaining element must have a free carrier. A closed table never
    # borrows NASA products, even when the next N row can be solved.
    for directive, end in (("Inbibl","END"), ("Incomp","ENDEND"), ("Incomp","END")):
        for axis in ("P=.1","V=1"):
            for extra in ("", "DEL=Ar,", "FIX=Ar-.1,"):
                if not extra and directive=="Incomp" and end=="END":
                    continue  # the base supplies Ar
                rows = "He,300,6000,40,5,0,0,0,0,0,0;\n"
                if extra:
                    rows += "Ar,300,6000,40,5,0,0,0,0,0,0;\n"
                source = (f"<Noion<{directive}>{axis},T=1000,1500,(N0%Ar),(96.0052%He),"
                          f"{extra}N0=3.9948,0;\n{rows}{end}")
                points = parsed(job(source), 3)["points"]
                rendered = job(source, "--dos-output").stdout.decode("utf8")
                for p in points[:2]:
                    assert p["status"]=="error" and "result" not in p
                    msg = p["error"]
                    assert "с элементом Ar" in msg and f"{p['value']} К" in msg
                    assert ("NASA" in msg) == (directive=="Incomp" and end=="END")
                    amount = float(re.search(r"Остаток ([\d.e+-]+) моль/кг", msg)[1])
                    assert amount == (.9 if extra.startswith("FIX") else 1.) and msg in rendered
                if not extra.startswith("FIX"):
                    assert [p["status"] for p in points[2:]] == ["ok","ok"]
                else:
                    assert all("FIX exceeds" in p["error"] for p in points[2:])
    selenium = '<Noion<Inbibl>P=.101325,T=1000,[Se]=1;\nSe,300,6000,40,5,0,0,0,0,0,0;\nENDEND'
    assert parsed(job(selenium),3)['points'][0]['status']=='ok'
    assert 'Атомные массы ASTRA.4/pc' in job(selenium,'--dos-output').stdout.decode('utf-8')
    path.write_text(water_text.rstrip(), encoding="utf-8")
    # Original ASTRA writes 76 source columns to disk but echoes just 75 in a .RES.
    # Two distinct inputs (T=300 and T=3000) can have exactly the same printed frame.
    border = "┌" + "─"*29 + " Исходные данные " + "─"*30 + "┐"
    bottom = "└" + "─"*76 + "┘"
    def frame(rows, output=""):
        return "\r\n".join([border, *("    "+row.ljust(75) for row in rows), bottom, output])

    # A full ASTRA results table may be larger than its source input limit.
    # Check automatic and explicit report detection with the same source.
    large_rows = ["<Noion>P=.1,.2,.3,.4,.5,.6,.7,.8,.9,1,",
                  "T=1000,1200,1400,1600,1800,2000,2200,2400,2600,2800,",
                  "(N0%He),(80%Ar),N0=1,2,3,4,5,6,7,8,9,10,",
                  "N0=11,12,13,14,15,16,17,18,19,20;"]
    path.write_bytes(frame(large_rows,"   P=0.1     T=1000\r\n"*56000).encode("cp866"))
    assert path.stat().st_size>1024*1024
    for mode in ((), ("--dos-report-input",)):
        large=parsed(invoke(path,*mode),0)
        assert len(large["points"])==2000
        for i,p in enumerate(large["points"]):
            assert p["status"]=="ok" and p["composition"]["variables"]["N0"]==1+i//100
            assert p["result"]["temperature_K"]==1000+200*(i%10)
            assert abs(p["result"]["pressure_Pa"]-100000*(1+(i//10)%10))<1e-5
        del large

    variant = "<Noion>VAR=Гелий,P=.1,T="
    clipped = variant.ljust(72)+"300"
    frame_path = Path(temp)/"frame.res"
    for encoding in ("cp866", "utf8"):
        for original_temperature in (300, 3000):
            report = frame([clipped, ",[He]=1;"], f"      P=0.1          T={original_temperature}")
            frame_path.write_bytes(report.encode(encoding))
            for mode in ((), ("--dos-report-input",)):
                p = invoke(frame_path, *mode)
                assert p.returncode == 2 and not p.stdout and b".INP" in p.stderr, (p.returncode, p.stderr)
        # A visible semicolon at column 75 is complete; count Cyrillic as DOS positions.
        ended = (variant+"300,[He]=1").ljust(74)+";"
        frame_path.write_bytes(frame([ended], "    "+"X"*75).encode(encoding))
        assert parsed(invoke(frame_path),0)["points"][0]["result"]["temperature_K"] == 300
        frame_path.write_bytes(frame([clipped], "result;").encode(encoding))
        p = invoke(frame_path)
        assert p.returncode == 2 and not p.stdout and b".INP" in p.stderr
        short = variant.ljust(71)+"300"
        frame_path.write_bytes(frame([short, ",[He]=1;"]).encode(encoding))
        p = invoke(frame_path)
        assert p.returncode==2 and b".INP" in p.stderr and b"76" in p.stderr

        # Inbibl and Incomp echo only 75 columns in the main frame too.
        for directive, marker in (("Inbibl","ENDEND"), ("Incomp","END")):
            header = "<Noion<InSI<PrSI<PrM<PrFull<"+directive+">"
            records = "     Ar,300,6000,35,5,0,0,0,0,0,0;\r\n     "+marker+"\r\n"
            for width in (72,71):
                rows = [header, "P=.1,T=".ljust(width)+"300", ",[Ar]=1;"]
                frame_path.write_bytes(frame(rows, records).encode(encoding))
                for mode in ((), ("--dos-report-input",)):
                    p = invoke(frame_path,*mode)
                    assert p.returncode==2 and not p.stdout and b".INP" in p.stderr and b"76" in p.stderr

        # These DOSBox jobs produced identical printed input frames and
        # different series. The lost comma follows a space in column 75.
        nrow = "P=.1, T=1000,1500,2000,2500,3000,3500,4000,4500,5000, (N0%He),(80%Ar),N0=2 "
        assert len(nrow)==75
        for hidden, values in ((",", [2,5]), (" ", [25]), ("0", [205])):
            raw = "\r\n".join(["<Noion>", nrow+hidden, "5;"])
            path.write_bytes(raw.encode(encoding))
            points = parsed(invoke(path),0)["points"]
            assert [p["composition"]["variables"]["N0"] for p in points]==[v for v in values for _ in range(9)]
        # A clipped digit or decimal point changes the coefficient of He.
        formula_row = "P=.1,T=1000,".ljust(66)+"(100%He2 "
        assert len(formula_row)==75
        for hidden, coefficient in ((" ",20), (".",2), ("1",210)):
            raw = "\r\n".join(["<Noion>", formula_row+hidden, "0Ar);"])
            path.write_bytes(raw.encode(encoding))
            moles = parsed(invoke(path),0)["input"]["element_moles"]
            assert abs(moles["He"]/moles["Ar"]-coefficient)<1e-10
        split = frame(["<Noion>", nrow, "5;"])
        for report in (split, frame([variant+"30","0,[He]=1;"]),
                       frame(["<Noion>", formula_row, "0Ar);"]),
                       frame(["<Noion>", formula_row, ".0Ar);"]),
                       frame(["<Noion>", formula_row, "e1Ar);"]),
                       frame(["<Noion>", "P=.1,T=1000,(100%He2e", "1Ar);"]),
                       frame(["<Noion>P=.1,T=1000,FUEL=(H2.", "0),OX=(O2),ALPHA=1;"])):
            frame_path.write_bytes(report.encode(encoding))
            for mode in ((), ("--dos-report-input",)):
                p = invoke(frame_path,*mode)
                assert p.returncode==2 and not p.stdout and b".INP" in p.stderr and b"76" in p.stderr
        # A complete-looking coefficient or ALPHA value can still lose
        # a digit in column 76. The original INPs have distinct meanings.
        fuel_header = "<Noion<PrFull>"
        alpha_prefix = "P=.1,T=3000,FUEL=(C1H4),OX=(O2),ALPHA=.5,"
        for header,row,tail,hidden,expected in (
                ("<Noion<InSI<PrSI<PrM<PrFull>", formula_row, "Ar);", "0", ("He2Ar","He20Ar")),
                (fuel_header, "P=.1,T=3000,FUEL=(C1H2", "),OX=(O2),ALPHA=.5,1;", "0", ("C1H2","C1H20")),
                (fuel_header, alpha_prefix, "2;", ".", (2,.2)),
                (fuel_header, alpha_prefix+"1", ";", "0", (1,10))):
            printed = frame([header, row, tail])
            for lost,value in zip((" ",hidden),expected):
                source = [header, row.ljust(75)+lost, tail]
                assert frame([line[:75] for line in source])==printed
                path.write_bytes("\r\n".join(source).encode(encoding))
                original = parsed(invoke(path),0)
                if "ALPHA" in row:
                    assert [pt["value"] for pt in original["points"]]==[.5,value]
                elif "FUEL" in row:
                    assert original["input"]["fuel"]["formula"]==value
                else:
                    assert original["input"]["components"][0]["formula"]==value
                compact = "".join(source).replace(" ","")
                path.write_bytes(compact.encode(encoding))
                assert parsed(invoke(path),0)["points"]==original["points"]
                frame_path.write_bytes(frame([compact]).encode(encoding))
                assert parsed(invoke(frame_path),0)["points"]==original["points"]
            frame_path.write_bytes(printed.encode(encoding))
            for mode in ((), ("--dos-report-input",)):
                p = invoke(frame_path,*mode)
                assert p.returncode==2 and not p.stdout and b".INP" in p.stderr and b"76" in p.stderr
        for head,tail in (("P=.1,T=1000,(100%He","2Ar);"),
                          ("P=.1,T=3000,FU=(H2),OX=(O2","),AL=.5;"),
                          ("P=.1,T=3000,FU=(H2),OX=(O2),ALP=",".5;"),
                          ("P=.1,T=3000,FU=(H2),OX=(O2),AL=.5,ALPH=1",",2;"),
                          ("P=.1,T=1000,[H]=1,DEL=H2",";"),
                          ("P=.1,T=1000,[H]=1,FIX=H2","-.1;")):
            frame_path.write_bytes(frame(["<Noion>", head, tail]).encode(encoding))
            p = invoke(frame_path)
            assert p.returncode==2 and b".INP" in p.stderr and b"76" in p.stderr, (head, p.stderr)
        # No digit need remain visible. HeAr and He2Ar can have the same
        # printed frame, including a blank intervening source row.
        for gap in ([], [""]):
            first_row = "P=.1,T=2500,(100%He"
            for hidden, ratio in ((" ",1), ("2",2), ("3",3)):
                raw = ["<Noion>", first_row.ljust(75)+hidden, *gap, "Ar);"]
                path.write_bytes("\r\n".join(raw).encode(encoding))
                moles=parsed(invoke(path),0)["input"]["element_moles"]
                assert math.isclose(moles["He"]/moles["Ar"],ratio)
            frame_path.write_bytes(frame(["<Noion>",first_row,*gap,"Ar);"]).encode(encoding))
            for mode in ((), ("--dos-report-input",)):
                p=invoke(frame_path,*mode)
                assert p.returncode==2 and b".INP" in p.stderr and b"76" in p.stderr
        for head,tail in (("P=.1,T=2500,(100%He",");"),
                          ("P=.1,T=2500,(100%H","e2Ar);"),
                          ("P=.1,T=2500,(100%C","o2);"),
                          ("P=.1,T=2500,(100%He","[500]);"),
                          ("P=.1,T=2500,(100%Xe),DEL=Xe",";"),
                          ("P=.1,T=2500,(100%H2),FIX=H","-.1;"),
                          ("P=.1,T=2500,FUEL=(C1H","),OX=(O2),ALPHA=1;"),
                          ("P=.1,T=1200,[Ar]=1,[Na]=1,MX1=K*Na",";")):
            frame_path.write_bytes(frame(["<Noion>",head,tail]).encode(encoding))
            p=invoke(frame_path)
            assert p.returncode==2 and b".INP" in p.stderr and b"76" in p.stderr,(head,p.stderr)
        # A2r and H2e are not formulas. A newline within these symbols is safe.
        for left,right in (("A","r"),("H","e"),("CaT","i")):
            frame_path.write_bytes(frame(["<Noion>P=.1,T=2500,(100%"+left,right+");"]).encode(encoding))
            assert parsed(invoke(frame_path),0)["input"]["components"][0]["formula"]==left+right
        # A new parameter after a comma does not extend the ALPHA list.
        safe = frame(["<Noion>FUEL=(H2),OX=(O2),ALPHA=.5,", "P=.1,T=2000,2500;"])
        frame_path.write_bytes(safe.encode(encoding))
        assert len(parsed(invoke(frame_path),0)["points"])==2
        # After a comma, a hidden 1 in column 76 changes 500 to 1500.
        # Only the complete table may confirm the visible temperature grid.
        def state(t,p="0.1",v="1",units="СИ"):
            return "\r\n".join([
                " "*18+"Характеристики равновесия - "+units,
                f"      P={p:<13}T={t:<13}V={v:<13}S=4.6007       I=469.265  ",
                '      U=219.5        M=25.0325     Cp=0.520328     k=1.6667     Cp"=0.520328 ',
                '     k"=1.6667       A=645.19      Mu=0.0000587   Lt=0.0458724  Lt"=0.0458724',
                '     MM=39.948    Cp.г=0.520328   k.г=1.6667    MM.г=39.948     R.г=208.137  ',
                '      Z=0           Пл=0           Bm=0        ', ""])
        rows=["<Noion<PrFull>", "P=.1,T=1200,", "500,[Ar]=1;"]
        first,second=state(1200),state(500)
        frame_path.write_bytes(frame(rows,first+second).encode(encoding))
        for mode in ((), ("--dos-report-input",)):
            points=parsed(invoke(frame_path,*mode),0)["points"]
            assert [pt["result"]["temperature_K"] for pt in points]==[1200,500]
            assert points[1]["result"]["properties"]["enthalpy_J"]!=469265
        for pressure,code in ((".1",0),(".2",2)):
            body=(first+second).replace("P=0.1","P=\x00"+pressure)
            frame_path.write_bytes(frame(rows,body).encode(encoding))
            p=invoke(frame_path)
            assert p.returncode==code and (not code or b".INP" in p.stderr)
        # A blank echoed line between comma and value cannot confirm 500 K.
        blank = [*rows[:2], "", rows[2]]
        frame_path.write_bytes(frame(blank,first+second).encode(encoding))
        assert len(parsed(invoke(frame_path),0)["points"])==2
        for tail in ("", first+state(1500)):
            frame_path.write_bytes(frame(blank,tail).encode(encoding))
            for mode in ((), ("--dos-report-input",)):
                p=invoke(frame_path,*mode)
                assert p.returncode==2 and b".INP" in p.stderr and b"76" in p.stderr
        for tail in ("", first, second, first+state(1500), second+first, first+second+second,
                     state(1200,"0.2")+second, first+second.split("MM=")[0],
                     first+second.split("Пл=")[0], first+second.replace("Bm=0","Bm= "),
                     first+second.replace("M=25.0325","M=       "),
                     first+second.replace("Mu=0.0000587","Mu=         "),
                     first+second.replace("R.г=208.137","R.г=       ")):
            frame_path.write_bytes(frame(rows,tail).encode(encoding))
            p=invoke(frame_path)
            assert p.returncode==2 and not p.stdout and b".INP" in p.stderr and b"76" in p.stderr
        # MX and nozzle reports have their own final row of properties.
        z="      Z=0           Пл=0           Bm=0        "
        mx=["<Noion>", "V=1,T=1300,", "1500,(40%K),(60%Na),MX1=K*Na,K*K;"]
        mx_table=(state(1300)+state(1500)).replace(z,"      Z=0           Z1=0           Z2=0        ")
        nozzle=["<Noion>", "P=.2,T=2000,", "2100,PA=KP,(100%Ar);"]
        nozzle_table="".join(state(t,"0.2")+state(t*.75)
                             .replace("- СИ","- СИ       (кp.ceчeниe)")
                             .replace(z,z+"    n=1.66666      W=721.342  ") for t in (2000,2100))
        for grid_rows,table,last in ((mx,mx_table,"Z2=0"),(nozzle,nozzle_table,"W=721.342")):
            frame_path.write_bytes(frame(grid_rows,table).encode(encoding))
            assert len(parsed(invoke(frame_path),0)["points"])==2
            frame_path.write_bytes(frame(grid_rows,table.rsplit(last,1)[0]).encode(encoding))
            p=invoke(frame_path)
            assert p.returncode==2 and b".INP" in p.stderr and b"76" in p.stderr
        chamber1=state(2000,"0.2")
        chamber2=state(2100,"0.2")
        section=nozzle_table.split(chamber2)[1]
        exit_section=section.replace("(кp.ceчeниe)","(выx.ceчeниe)")
        for bad in (chamber1+chamber2, nozzle_table[:-len(section)], section+nozzle_table,
                    chamber1+chamber2+section*2, nozzle_table+section):
            frame_path.write_bytes(frame(nozzle,bad).encode(encoding))
            p=invoke(frame_path)
            assert p.returncode==2 and b".INP" in p.stderr and b"76" in p.stderr
        for request in ("PA=KP,.1","FOTH=2","FOTH=1,2","DOTH=KP,1.5"):
            ratio_rows=[s.replace("PA=KP",request) for s in nozzle]
            full=nozzle_table.replace(chamber2,exit_section+chamber2)+exit_section
            frame_path.write_bytes(frame(ratio_rows,full).encode(encoding))
            assert len(parsed(invoke(frame_path),0)["points"])==2
            frame_path.write_bytes(frame(ratio_rows,nozzle_table).encode(encoding))
            p=invoke(frame_path)
            assert p.returncode==2 and b".INP" in p.stderr and b"76" in p.stderr
        # Old and current ASTRA headings. The report's rounded conversions
        # through physical atmospheres must not affect the recalculated input.
        heading="Характеристики равновесия"
        legacy="Xapaктepиcтики paвновесия"
        for grid_rows,table in ((mx,mx_table),(nozzle,nozzle_table)):
            frame_path.write_bytes(frame(grid_rows,table.replace(heading,legacy)).encode(encoding))
            assert len(parsed(invoke(frame_path),0)["points"])==2
        te_rows=["<Noion<InSI<PrTE>",*nozzle[1:]]
        te_table=(nozzle_table.replace("P=0.2    ","P=2.03944")
                  .replace("СИ       (","техн     (").replace("СИ","техн"))
        frame_path.write_bytes(frame(te_rows,te_table).encode(encoding))
        assert len(parsed(invoke(frame_path),0)["points"])==2
        for bad in (te_table.replace("техн     (","СИ       ("),
                    te_table.replace("техн     (","техн    ("),
                    te_table.replace("2.03944","2.03945")):
            frame_path.write_bytes(frame(te_rows,bad).encode(encoding))
            p=invoke(frame_path)
            assert p.returncode==2 and b".INP" in p.stderr and b"76" in p.stderr
        for output,units,p_text in (("PrSI","СИ","0.0490331"),("PrTE","техн","0.500001")):
            te_rows=[f"<Noion<InTE<{output}>","P=.5,T=2000,","2100,(100%Ar);"]
            te_table="".join(state(t,p_text,units=units) for t in (2000,2100))
            frame_path.write_bytes(frame(te_rows,te_table.replace(heading,legacy)).encode(encoding))
            points=parsed(invoke(frame_path),0)["points"]
            assert len(points)==2 and all(abs(pt["result"]["pressure_Pa"]-49033.25)<1e-8 for pt in points)
        # The second axis and print units matter. Retain the source precision.
        grid=["<Noion<PrTE>", "P=.1,.2,T=1200,", "500.0001,[Ar]=1;"]
        table="".join(state(t,p,units="техн") for p in ("1.01972","2.03943") for t in (1200,500))
        frame_path.write_bytes(frame(grid,table).encode(encoding))
        assert [pt["result"]["temperature_K"] for pt in parsed(invoke(frame_path),0)["points"]]==[1200,500.0001]*2
        volume=["<Noion>", "V=1,T=1200,", "500,[Ar]=1;"]
        frame_path.write_bytes(frame(volume,first+second).encode(encoding))
        assert len(parsed(invoke(frame_path),0)["points"])==2
        frame_path.write_bytes(frame(volume,first+state(500,v="2")).encode(encoding))
        p=invoke(frame_path)
        assert p.returncode==2 and b".INP" in p.stderr
        # A line break after the charge sign is valid in archived DOS jobs.
        for sign in ("-","+"):
            for tail in (["1*O;"], ["1 *", "O;"]):
                charged = frame(["<Ion>", "P=.1,T=4000,5000,[O]=2,DEL="+sign, *tail])
                frame_path.write_bytes(charged.encode(encoding))
                d = parsed(invoke(frame_path),0)
                assert d["excluded_species"][0]["resolved"]=="O"+sign
        # A blank final visible column does not preserve the decimal
        # point before a number, nor the last digit before a delimiter.
        for head,tail,hidden in (("P=","1,T=1000,[Ar]=1;","."),
                                 ("P=.1,T=","500,[Ar]=1;","1"),
                                 ("P=.1,T=300",",[Ar]=1;","0"),
                                 ("P=.1,T=1000,[Ar]=","1,[He]=1;","."),
                                 ("P=.1,T=1000,[Ar]=1",",[He]=1;","0"),
                                 ("P=.1,T=1000,(10","%He),(80%Ar);","0"),
                                 ("P=.1,T=3000,[H]=1,FIX=H2-","5;",".")):
            printed = frame(["<Noion>",head,tail])
            originals = []
            for mark in (" ",hidden):
                raw_rows = ["<Noion>",head.ljust(75)+mark,tail]
                assert frame([s[:75] for s in raw_rows])==printed
                path.write_bytes("\r\n".join(raw_rows).encode(encoding))
                originals.append(parsed(invoke(path),0)["points"])
            assert originals[0]!=originals[1]
            frame_path.write_bytes(printed.encode(encoding))
            for mode in ((),("--dos-report-input",)):
                p = invoke(frame_path,*mode)
                assert p.returncode==2 and not p.stdout and b"76" in p.stderr and b".INP" in p.stderr
        for directive in ("Inbibl","Incomp"):
            records = "".join("     "+name+",300,6000,35,5,0,0,0,0,0,10000;\r\n"
                              for name in ("Ar","Ar2"))+"     ENDEND\r\n"
            job_rows = ["<Noion<"+directive+">","P=.1,T=1000,[Ar]=1,FIX=Ar-","5;"]
            frame_path.write_bytes(frame(job_rows,records).encode(encoding))
            p = invoke(frame_path)
            assert p.returncode==2 and b"76" in p.stderr and b".INP" in p.stderr
        # A clipped decimal point can move a constraint from Ar2 to Ar20.
        table = "".join("     "+name+",300,6000,35,5,0,0,0,0,0,10000;\r\n"
                        for name in ("Ar","Ar2","Ar20"))+"     ENDEND\r\n"
        for key,tail in (("FIX","0-.1;"), ("DEL","0;")):
            row = ("P=.1,T=1000,[Ar]=1,"+key+"=").ljust(71)+"Ar2 "
            for hidden,product in ((".","Ar2"), (" ","Ar20")):
                path.write_bytes("\r\n".join(["<Noion<Inbibl>",row+hidden,tail,table]).encode(encoding))
                result = parsed(invoke(path),3)["points"][0]["result"]
                amounts = {a["name"]:a["amount_mol"] for a in result["species"]}
                if key=="FIX":
                    assert amounts[product]==.1
                else:
                    assert product not in amounts
            frame_path.write_bytes(frame(["<Noion<Inbibl>",row,tail],table).encode(encoding))
            p = invoke(frame_path)
            assert p.returncode==2 and b".INP" in p.stderr and b"76" in p.stderr
        mixed = frame(["<Noion>P=.1,T=850,[Al]=2,[O]=3,[Mg]=1,[Ar]=1,MX1=k*Al2O3 ", "0,k*Mg;"])
        frame_path.write_bytes(mixed.encode(encoding))
        p = invoke(frame_path)
        assert p.returncode==2 and b".INP" in p.stderr and b"76" in p.stderr
        frame_path.write_bytes(frame(["<Noion>VAR=Гелий 1", "2,P=.1,T=300,[He]=1;"]).encode(encoding))
        assert len(parsed(invoke(frame_path),0)["points"])==1
        tagged="<Noion>DatUm=май,P=.1,variable=Гелий,T=300,[He]=1;"
        frame_path.write_bytes(frame([tagged]).encode(encoding))
        labels=parsed(invoke(frame_path),0)
        assert labels["points"]==parsed(job("<Noion>P=.1,T=300,[He]=1;"),0)["points"]
        text=invoke(frame_path,"--dos-output").stdout.decode("utf8")
        for pair in ("DATUM прочитано как DATA","VARIABLE прочитано как VARIANT"):
            assert any(pair in w for w in labels["warnings"]) and pair in text
        intact = frame(["<Noion>P=.1,T=300,[He]=1;"])
        frame_path.write_bytes((intact+"\r\n"+split+"\r\n"+intact).encode(encoding))
        assert len(parsed(invoke(frame_path,"--dos-report-job","3"),0)["points"])==1
        p=invoke(frame_path,"--dos-report-job","2")
        assert p.returncode==2 and not p.stdout and "строка отчёта 7" in p.stderr.decode("utf8")

    variants = ["<Noion>VAR=Гелий,P=.1,T=1000,[He]=1;", "<Noion>P=.1,T=2000,(100%H2O);"]
    expected_variants = [parsed(job(text),0)["points"] for text in variants]
    archive = frame([variants[0]], "      P=\x00.1          T=1000")+"\r\n"+frame([variants[1]])
    for encoding in ("utf8", "cp866"):
        frame_path.write_bytes(archive.encode(encoding))
        refused = invoke(frame_path)
        assert refused.returncode==2 and not refused.stdout and b"--dos-report-job" in refused.stderr
        for index, expected in enumerate(expected_variants, 1):
            selected = parsed(invoke(frame_path, "--dos-report-job", str(index)),0)
            assert selected["points"]==expected
            assert selected["input"]["report_input_index"]==index and selected["input"]["report_input_count"]==2
        for invalid in ("0", "-1", "+1", "3", "1.5", "1 ", "184467440737095516160", ""):
            p=invoke(frame_path,"--dos-report-job",invalid)
            assert p.returncode==2 and not p.stdout, (invalid,p.stderr)
        p=invoke(frame_path,"--dos-report-job","1","--dos-report-job","2")
        assert p.returncode==2 and not p.stdout

    # INSTR.DOC, sections 5.4 and 6. The printed frame has 60 columns.
    book_top = "_"*21 + " Исходные данные " + "_"*22
    book_bottom = "_"*60
    def manual_frame(source, close=book_bottom):
        return "\r\n".join([book_top, source, close, "Характеристики равновесия - СИ", ""])

    for encoding in ("utf8", "cp866"):
        for options in ((), ("--dos-report-input",)):
            frame_path.write_bytes(manual_frame(variants[0]).encode(encoding))
            doc=parsed(invoke(frame_path,*options),0)
            assert doc["points"]==expected_variants[0] and doc["input"]["source_text"]==variants[0]
            assert any("extracted from ASTRA report" in w for w in doc["warnings"])
            for ending in ("",book_bottom[:-1],bottom):
                frame_path.write_bytes(manual_frame(variants[0],ending).encode(encoding))
                assert invoke(frame_path,*options).returncode==2
        combo=manual_frame(variants[0])+manual_frame(variants[1])+frame([variants[0]])
        frame_path.write_bytes(combo.encode(encoding))
        p=invoke(frame_path)
        assert p.returncode==2 and b"--dos-report-job" in p.stderr
        for n in range(1,4):
            doc=parsed(invoke(frame_path,"--dos-report-job",str(n)),0)
            assert doc["points"]==expected_variants[(n-1)%2] and doc["input"]["report_input_count"]==3
        for damaged in (manual_frame(variants[0],bottom),frame([variants[0]]).replace(bottom,book_bottom)):
            frame_path.write_bytes((damaged+manual_frame(variants[1])).encode(encoding))
            assert invoke(frame_path,"--dos-report-job","1").returncode==2
            assert parsed(invoke(frame_path,"--dos-report-job","2"),0)["points"]==expected_variants[1]
        frame_path.write_bytes(manual_frame(variants[0][:-1]).encode(encoding)+b"extra;")
        assert invoke(frame_path).returncode==2
        frame_path.write_bytes(manual_frame(variants[0]+"\0").encode(encoding))
        assert invoke(frame_path).returncode==2
    frame_path.write_bytes(bom+manual_frame(selenium.split("\n")[0]).replace("Характеристики равновесия - СИ",selenium.split("\n",1)[1]).encode("utf8"))
    assert parsed(invoke(frame_path),3)["points"][0]["status"]=="ok"

    # Keep one-based numbering and allow an intact entry after a damaged frame.
    damaged = frame([clipped, ",[He]=1;"])
    frame_path.write_bytes((damaged+"\r\n"+frame([variants[1]])).encode("utf8"))
    p=invoke(frame_path,"--dos-report-job","1")
    assert p.returncode==2 and not p.stdout and b".INP" in p.stderr
    recovered=parsed(invoke(frame_path,"--dos-report-job","2"),0)
    assert recovered["points"]==expected_variants[1] and recovered["input"]["report_input_count"]==2
    # On a rejected input ASTRA echoes the failing line a second time
    # inside the frame. It can leave out the start of the job or its table.
    for codec in ("cp866", "utf8"):
        for rows in (["P,.1,(100%N2);"], ["<Ion<Inbibl>", "P=.1,T=1000,[Ar]=1,FIX=e--1;"]):
            rejected = frame([*rows, " Ошибка:  недопустимый символ", "   " + rows[-1]])
            frame_path.write_bytes(rejected.encode(codec))
            for options in ((), ("--dos-report-input",)):
                p = invoke(frame_path, *options)
                assert p.returncode == 2 and not p.stdout and b".INP" in p.stderr and b"ASTRA" in p.stderr
            frame_path.write_bytes((rejected + "\r\n" + frame([variants[1]])).encode(codec))
            p = invoke(frame_path, "--dos-report-job", "1")
            assert p.returncode == 2 and b".INP" in p.stderr
            assert parsed(invoke(frame_path, "--dos-report-job", "2"), 0)["points"] == expected_variants[1]
        # A diagnostic outside the closed input frame is output text.
        frame_path.write_bytes(frame([variants[1]], "     Ошибка:  недопустимый символ").encode(codec))
        assert parsed(invoke(frame_path), 0)["points"] == expected_variants[1]
        # If ASTRA also clipped a source number, preserve the line-specific warning.
        frame_path.write_bytes(frame([clipped, "[Ar]=1;", " Ошибка:  недопустимый символ", "   [Ar]=1;"]).encode(codec))
        p = invoke(frame_path)
        assert p.returncode == 2 and b"76" in p.stderr and b".INP" in p.stderr
    for broken in (border+"\r\n", frame(["<Noion>P=.1,T=1000,[He]=1"]), frame(["P=\x00.1,T=1000,[He]=1;"])):
        frame_path.write_bytes((frame([variants[0]])+"\r\n"+broken).encode("utf8"))
        assert parsed(invoke(frame_path,"--dos-report-job","1"),0)["points"]==expected_variants[0]
        p=invoke(frame_path,"--dos-report-job","2")
        assert p.returncode==2 and not p.stdout
    # A title inside the VAR value belongs to the source, including physical newlines.
    named_rows=["<Noion>VAR=", "Исходные данные", ",P=.1,T=1000,[He]=1;"]
    frame_path.write_bytes((frame(named_rows)+"\r\n"+frame([variants[1]])).encode("utf8"))
    named=parsed(invoke(frame_path,"--dos-report-job","1"),0)
    assert named["points"]==expected_variants[0] and named["input"]["report_input_count"]==2
    title="Исходные данные\n"
    first_flat=title+variants[0]+"\n"
    last_flat=title+variants[1]+"\n"
    bad_flat=title+"<Noion>P=.1,T=500,[He]=1\n"
    unclosed_frame=border+"\n    <Noion>P=.1,T=500,[He]=1;\n"
    for middle in (bad_flat,unclosed_frame):
        frame_path.write_bytes((first_flat+middle+last_flat).encode("utf8"))
        for index,expected in ((1,expected_variants[0]),(3,expected_variants[1])):
            selected=parsed(invoke(frame_path,"--dos-report-job",str(index)),0)
            assert selected["points"]==expected and selected["input"]["report_input_count"]==3
        p=invoke(frame_path,"--dos-report-job","2")
        assert p.returncode==2 and not p.stdout
    for named_source in ("\n".join(named_rows),"<Noion>P=.1,T=1000,[He]=1,VAR=\nИсходные данные\n;"):
        frame_path.write_bytes((title+named_source+"\n"+last_flat).encode("utf8"))
        named=parsed(invoke(frame_path,"--dos-report-job","1"),0)
        assert named["points"]==expected_variants[0] and named["input"]["report_input_count"]==2
    # A missing semicolon before the next plain heading must not merge two
    # jobs just because the first one requested a thermodynamic table.
    for codec in ("cp866", "utf8"):
        for directives, label in (("Inbibl","VAR"),("Inc","DATA"),("Incomp<Inbibl","DATE")):
            prefix=title+"<Noion<"+directives+">"
            conditions="P=.1,T=500,[He]=1"
            frame_path.write_bytes((first_flat+prefix+conditions+"\n"+last_flat).encode(codec))
            p=invoke(frame_path,"--dos-report-job","2")
            assert p.returncode==2 and not p.stdout and b"semicolon" in p.stderr
            selected=parsed(invoke(frame_path,"--dos-report-job","3"),0)
            assert selected["points"]==expected_variants[1] and selected["input"]["report_input_count"]==3
            # A matching title inside a valid header is part of the metadata.
            table=prefix+label+"=\n"+title+","+conditions+";\nHe,300,6000,45,5,0,0,0,0,0,1000;\nENDEND\n"
            frame_path.write_bytes((first_flat+table+last_flat).encode(codec))
            named=parsed(invoke(frame_path,"--dos-report-job","2"),3)
            assert named["input"]["report_input_count"]==3 and named["points"][0]["status"]=="ok"
            assert named["points"][0]["candidates"]==["He"]
    p=job(variants[0],"--dos-report-job","1")
    assert p.returncode==2 and not p.stdout
    job(water_text.rstrip(), "--dos-encoding", "utf8")  # Restore the common input fixture.
    if os.name == "nt":
        # Create and clean up the fixture with verbatim paths even on systems
        # whose Python installation has the legacy Windows path limit.
        root = str(Path(temp).resolve())
        extended_root = "\\\\?\\UNC\\" + root[2:] if root.startswith("\\\\") else "\\\\?\\" + root
        with tempfile.TemporaryDirectory(dir=extended_root) as long_temp:
            relative = Path(Path(long_temp).name, *(f"Длинное имя каталога {n:02}" for n in range(12)), "Вода.inp")
            extended = Path(extended_root) / relative
            extended.parent.mkdir(parents=True)
            extended.write_bytes(path.read_bytes())
            absolute = Path(root) / relative
            assert len(str(relative)) > 260
            for name in (absolute, relative, extended):
                result = parsed(invoke(name, cwd=root), 0)
                assert result["points"] == baseline["points"]
    for source, encoding, prefix, suffix in (
        (water_text.replace("Вода", "Water"), "utf8", b"", b""),
        (water_text, "utf8", b"", b""),
        (water_text, "utf8", bom, b"\x1a"),
        (water_text, "cp866", b"", b""),
        (water_text, "cp866", b"", b"\x1a"),
    ):
        path.write_bytes(prefix + source.encode(encoding) + suffix)
        for mode in (*auto_modes, ("--dos-encoding", encoding)):
            decoded = parsed(invoke(path, *mode), 0)
            assert decoded["input"]["encoding"] == encoding
            assert decoded["input"]["source_text"] == source
            assert decoded["points"] == baseline["points"]
            assert not any("Ctrl+Z" in w for w in decoded["warnings"])

    # Explicit CP866 has a literal meaning even when every byte is valid UTF-8.
    payload = water_text.encode("utf8")
    path.write_bytes(payload)
    literal = parsed(invoke(path, "--dos-encoding", "cp866"), 0)
    assert literal["input"]["encoding"] == "cp866"
    assert literal["input"]["source_text"] == payload.decode("cp866")
    assert literal["points"] == baseline["points"]

    # All high bytes in the IBM866 table are printable, including box-drawing
    # glyphs found in .RES files. Check the conversion against Python's codec.
    all_glyphs = bytes(range(128, 256)).decode("cp866")
    glyph_job = water_text.replace("Вода", all_glyphs)
    path.write_bytes(glyph_job.encode("cp866"))
    decoded = parsed(invoke(path), 0)
    assert decoded["input"]["encoding"] == "cp866" and decoded["input"]["source_text"] == glyph_job

    # DOS reads the complete ordinary job before Ctrl+Z. Its physical trailer
    # may have another encoding, another job or arbitrary bytes.
    for encoding, prefix in (("cp866", b""), ("utf8", b""), ("utf8", bom)):
        for trailer in (b"<Noion>P=.2,T=1500,[He]=1;", b"\x1a", b"\0\xff\xfe\xff"):
            path.write_bytes(prefix + water_text.encode(encoding) + b"\x1a" + trailer)
            for mode in (*auto_modes, ("--dos-encoding", encoding)):
                result = parsed(invoke(path, *mode), 0)
                assert result["input"]["encoding"] == encoding
                assert result["input"]["source_text"] == water_text
                assert result["points"] == baseline["points"]
                assert any("Ctrl+Z" in w for w in result["warnings"])
            report = invoke(path, "--dos-output")
            assert report.returncode == 0 and b"Ctrl+Z" in report.stdout

    head = water_text.encode("cp866") + b"\x1a"
    path.write_bytes(head + bytes(1024 * 1024 - len(head)))
    assert parsed(invoke(path), 0)["points"] == baseline["points"]
    helium = b"P=.1,T=3000,[He]=1;"
    path.write_bytes(helium)
    helium_control = parsed(invoke(path), 0)
    path.write_bytes(helium + b"\x1aP=.2,T=1000,[He]=2;")
    helium_eof = parsed(invoke(path), 0)
    assert helium_eof["points"] == helium_control["points"] and any("Ctrl+Z" in w for w in helium_eof["warnings"])
    # Text-format compatibility applies to jobs; a report with a misplaced
    # marker must still fail through both the automatic and strict readers.
    path.write_bytes(("Исходные данные\n" + water_text).encode("cp866") + b"\x1aextra")
    for mode in ((), ("--dos-report-input",)):
        invalid = invoke(path, *mode)
        assert invalid.returncode == 2 and not invalid.stdout
    for payload in (
        b"<Noion>P=.1,T=1000,[He]=1\x1a;",
        b"<Noion>P=.1,T=1000,\x1a[He]=1;",
        b"\x1a<Noion>P=.1,T=1000,[He]=1;",
        b"<Noion<Incomp>P=.1,T=1000,[He]=1;\x1a\nHe,300,2000,40,5,0,0,0,0,0,0;\nEND",
        b"<Noion<Incomp>P=.1,T=1000,[He]=1;\nHe,300,2000,40,5,0,0,0,0,0,0;\nEND\x1aextra",
        b"<Ion>V=1,T=1000,[He]=1,DEL=Ar;\x1aextra",
        b"P=.1,I=300,[He]=1,FIX=He-.1;\x1aextra",
        b"<Noion>V=1,T=1000,[He]=1,DEL=Ar;\x1aextra",
        b"<Noion>P=.1,T=1000,[He]=1,FIX=He-.1;\x1aextra",
        b"<Noion>P=.1,T=1000,[He]=1;\x1a" + bytes(1024 * 1024),
    ):
        path.write_bytes(payload)
        invalid = invoke(path)
        assert invalid.returncode == 2 and not invalid.stdout and invalid.stderr, payload[:50]
    path.write_bytes(bom + b"<Noion>VAR=\xf0, P=.1,T=1000,[He]=1;\x1aextra")
    invalid = invoke(path)
    assert invalid.returncode == 2 and not invalid.stdout and b"UTF-8" in invalid.stderr
    path.write_bytes(water_text.encode("cp866") + b"\0extra")
    for mode in (*auto_modes, ("--dos-encoding", "utf8"), ("--dos-encoding", "cp866")):
        invalid = invoke(path, *mode)
        assert invalid.returncode == 2 and not invalid.stdout and b"NUL" in invalid.stderr
    for invalid_bytes, error in (
        (b"", b"empty"),
        (bom + b"\x1a", b"empty"),
        (bom[:1], b"BOM"),
        (bom[:2], b"BOM"),
        (bom + bom + water_text.encode(), b"BOM"),
        (bom + b"\xc2\x1a", b"UTF-8"),
        (bom + water_text.encode("cp866"), b"UTF-8"),
        (b"\xff\xfe" + water_text.encode("utf-16le"), b"UTF-16"),
        (b"\xfe\xff" + water_text.encode("utf-16be"), b"UTF-16"),
    ):
        path.write_bytes(invalid_bytes)
        for mode in auto_modes:
            invalid = invoke(path, *mode)
            assert invalid.returncode == 2 and not invalid.stdout and error in invalid.stderr

    # Force a subnormal H2 fraction with a synthetic thermodynamic table.
    # Its resolved atomic carrier bounds both the element and energy errors.
    for axis in ("P=.101325","V=1"):
        def trace_job(condition, directive="PrM"):
            return (f"<Noion<Inbibl<{directive}>{axis},{condition},[H]=2;\n"
                    "H,300,6000,40,5,0,0,0,0,0,0;\n"
                    "H2,300,6000,-9000,7,0,0,0,0,0,0;\nENDEND")
        def check_trace(point,state):
            assert point["status"]=="ok" and set(point["candidates"])=={"H","H2"}
            assert any("H2" in w and "следы" in w for w in point["warnings"])
            gas={s["name"]:s for s in state["species"]}
            assert gas["H2"]["amount_mol"] is None and gas["H2"]["trace"] is True
            assert gas["H"]["amount_mol"]>0 and "trace" not in gas["H"]
            assert abs(state["element_residuals_mol"]["H"])<1e-8
        point=parsed(job(trace_job("T=1000")),3)["points"][0]
        state=point["result"]
        check_trace(point,state)
        for directive in ("PrM","PrDom","PrFull","PrC","PrR","PrP"):
            response=job(trace_job("T=1000",directive),"--dos-output")
            text=response.stdout.decode("utf8")
            assert response.returncode==3 and "ПРЕДУПРЕЖДЕНИЕ: Для H2" in text
            assert "H2 [газ] = следы" in text and "H2 [газ] = 0" not in text
        props=state["properties"]
        energy=props["enthalpy_J"]-(state["pressure_Pa"] if axis=="V=1" else 0)
        for key,target in (("S",props["entropy_J_per_K"]),("U" if axis=="V=1" else "I",energy)):
            inverse=trace_job(f"{key}={target/1000:.15g}")
            pt=parsed(job(inverse,"--t-min","950","--t-max","1050"),3)["points"][0]
            solved=pt["result"]["tv_result" if axis=="V=1" else "tp_result"]
            check_trace(pt,solved)
            assert abs(solved["temperature_K"]-1000)<.001

    # Inbibl replaces the built-in catalog with the complete supplied snapshot.
    inbibl=("<Noion<Inbibl>P=.101325,T=1000,[H]=2;\n"
            "H,300,6000,40,5,0,0,0,0,0,0;\n"
            "H2,300,6000,60,7,0,0,0,0,0,0;\nENDEND")
    path.write_bytes(inbibl.encode('utf-8'))
    custom=parsed(invoke(path),3)
    assert custom['status']=='partial' and custom['points'][0]['status']=='ok'
    assert custom['thermodynamic_data']['kind']=='user_supplied_astra_unverified'
    assert custom['thermodynamic_data']['source_standard_pressure_Pa']==101325
    assert custom['thermodynamic_data']['user_data_verified'] is False
    assert custom['input']['source_text']==inbibl
    inbibl_crlf=inbibl.replace('\n','\r\n')
    path.write_bytes(inbibl_crlf.encode('utf-8'))
    crlf=parsed(invoke(path),3)
    assert crlf['input']['source_text']==inbibl_crlf and crlf['points'][0]['result']==custom['points'][0]['result']
    # Inspect the bytes before Python can normalize newlines. The input
    # quoted in a Windows text report must still be a usable INP file.
    printed=invoke(path,'--dos-output')
    assert printed.returncode==3 and b'\r\r\n' not in printed.stdout
    assert inbibl_crlf.encode('utf-8') in printed.stdout
    assert set(custom['points'][0]['candidates'])=={'H','H2'}
    manual=parsed(job(inbibl,'--candidates','H,H2'),3)
    assert manual['points'][0]['result']==custom['points'][0]['result']
    assert job(inbibl,'--candidates','H2O').returncode==2
    assert job(inbibl.replace('[H]=2','[O]=2')).returncode in (2,3)
    for header in ['<Inbibl>', '<Ion<Inbibl>', '<Inbibl<Ion>']:
        neutral = parsed(job(inbibl.replace('<Noion<Inbibl>', header)), 3)
        assert neutral['input']['ionized'] is False
        assert neutral['points'] == custom['points'] and neutral['thermodynamic_data'] == custom['thermodynamic_data']
        assert any('ENDEND' in w and 'Ion' in w for w in neutral['warnings'])
    short_private=parsed(job(inbibl.replace('ENDEND','END')),3)
    assert short_private['points']==custom['points'] and short_private['thermodynamic_data']==custom['thermodynamic_data']
    hydrogen_only=parsed(job(inbibl.split('\nH2,')[0]+'\nEND'),3)
    assert hydrogen_only['points'][0]['candidates']==['H']
    assert job(inbibl,'--dos-report-input').returncode==2
    extracted=parsed(job('Исходные данные\n'+inbibl,'--dos-report-input'),3)
    assert extracted['points'] == custom['points'] and extracted['thermodynamic_data'] == custom['thermodynamic_data']
    report=job(inbibl,'--dos-output')
    assert report.returncode==3 and 'user_supplied_astra_unverified' in report.stdout.decode('utf-8')
    inbibl_cp=inbibl.replace('P=.101325','VAR=Проверка, P=.101325')
    path.write_bytes(inbibl_cp.encode('cp866'))
    cp=parsed(invoke(path,'--dos-encoding','cp866'),3)
    assert cp['input']['source_text']==inbibl_cp and 'Проверка' in cp['input']['source_text']
    assert cp['points'][0]['result']==custom['points'][0]['result']

    # In a closed H2O/H2 table, 2 H per O leaves exactly zero H2.
    # An explicit candidate list keeps its own strict solver contract.
    for table in ("Inbibl","Incomp"):
        for axis in ("P=.1","V=1"):
            source=(f"<Noion<{table}>\n{axis},T=1000,[H]=2,[O]=1;\n"
                    "H2O,300,6000,35,5,0,0,0,0,0,0;\n"
                    "H2,300,6000,35,5,0,0,0,0,0,0;\nENDEND")
            direct=parsed(job(source),3)["points"][0]
            assert direct["status"]=="ok"
            expected=parsed(job(source,"--candidates","H2O"),3)["points"][0]["result"]
            assert direct["result"]["properties"]==expected["properties"]
            manual=parsed(job(source,"--candidates","H2O,H2"),3)["points"][0]
            assert manual["status"]=="error"
            props=expected["properties"]
            targets={"S":props["entropy_J_per_K"]}
            if axis.startswith("P"):
                targets["I"]=props["enthalpy_J"]
            else:
                targets["U"]=props["enthalpy_J"]-expected["pressure_Pa"]*props["ideal_gas_volume_m3"]
            for key,target in targets.items():
                inverse=source.replace("T=1000",f"{key}={target/1000:.17g}")
                point=parsed(job(inverse,"--t-min","800","--t-max","1110"),3)["points"][0]
                assert point["status"]=="ok"
                state=point["result"]["tp_result" if axis.startswith("P") else "tv_result"]
                assert abs(state["temperature_K"]-1000)<.0001
                for result in (direct["result"],state):
                    quantities={s["name"]:s["amount_mol"] for s in result["species"]}
                    assert quantities.get("H2",0)==0 and abs(quantities["H2O"]-1000/18.01528)<1e-10

    # Pure Be values from the original DOS report (docs/research/dos-astra-thermo.md).
    be_low = 'Be,298,4000,44.746,4.873,.000012,-.003,1.13,-2.617,2.74,31064;'
    be_high = 'Be,4000,12000,26.013,-20.032,.442,7.73,35.51,-10.2,1.7,31064;'
    full_low = be_low.replace('298,4000', '298,12000')
    full_high = be_high.replace('4000,12000', '298,12000')
    # Each tuple contains temperature, enthalpy, entropy and the index of the
    # selected source row. The original DOS run changes at 4000 K on reversal.
    be_cases = (
        ((be_low, be_high), [(3999, 5674.83, 5.04892, 0), (4000, 5675.43, 5.04907, 0),
                             (4001, -11472.6, 5.05119, 1)]),
        ((be_high, be_low), [(3999, 5674.83, 5.04892, 1), (4000, -11473.2, 5.05103, 0),
                             (4001, -11472.6, 5.05119, 0)]),
        ((be_low.replace('298,4000','298,4010'), be_high.replace('4000,12000','3990,12000')),
         [(4001, 5676.02, 5.04922, 0)]),
        ((full_low, full_high), [(4000, 5675.43, 5.04906, 0)]),
        ((full_high, full_low), [(4000, -11473.2, 5.05103, 0)]),
    )
    for ranges, reference_points in be_cases:
        for t, enthalpy, entropy, selected in reference_points:
            header = f'<Noion<Inbibl>P=.101325,T={t},[Be]=1;'
            source = '\n'.join((header, *ranges, 'ENDEND'))
            path.write_bytes(source.encode('ascii'))
            doc = parsed(invoke(path), 3)
            assert doc['input']['source_text'] == source and doc['status'] == 'partial'
            intervals = doc['thermodynamic_data']['astra_intervals']
            assert [(e['minimum_K'], e['maximum_K']) for e in intervals] == [
                tuple(map(int, row.split(',')[1:3])) for row in ranges]
            assert [e['active'] for e in intervals] == [selected == 0, selected == 1]
            point = doc['points'][0]
            assert point['candidates'] == ['Be'] and point['status'] == 'ok'
            state = point['result']
            assert abs(state['species'][0]['amount_mol'] - 110.961) < 0.0005
            assert abs(state['properties']['enthalpy_J'] / 4184 - enthalpy) < 0.05
            assert abs(state['properties']['entropy_J_per_K'] / 4184 - entropy) < 0.00002
    gap = job('<Noion<Inbibl>P=.101325,T=4000,[Be]=1;' +
              be_low.replace('298,4000', '298,3999') +
              be_high.replace('4000,12000', '4001,12000') + 'ENDEND')
    assert gap.returncode == 2 and b'outside' in gap.stderr and not gap.stdout

    # ASTRA.RES puts the catalog rows *after* the lower border of the job header.
    # These small neutral inputs mirror the observed CP866 Be and Ar reports.
    box_top = '┌' + '─'*28 + ' Исходные данные ' + '─'*28 + '┐'
    box_bottom = '└' + '─'*72 + '┘'
    def catalog_echo(directives, conditions, record_lines, terminator, results):
        lines = [box_top, '    '+directives, '    '+conditions, box_bottom]
        lines += ['     '+line.ljust(72) for line in record_lines]
        lines += ['     '+terminator, '   Брутто-формула раб.тела:', box_bottom, results]
        return '\r\n'.join(lines)

    result_tail = '                  Характеристики равновесия - техн\r\n      P=2.03944  T=3999  I=5674.83'
    # Diagnostics on either side of the catalog selector should produce
    # the ordinary warnings without changing the He/Ar data or equilibrium.
    conditions = 'P=.1,T=1000,1500,[He]=1,[Ar]=1;'
    rows = ['He,200,6000,45,5,0,0,0,0,0,0;', 'Ar,200,6000,50,5,0,0,0,0,0,0;']
    def diagnostic_warnings(doc):
        return [w for w in doc['warnings'] if w.startswith(('Диагностические директивы', 'Директива Dif', 'Pr0 '))]

    diagnostics = {}
    for before, after, count in (('<Last', '', 1), ('', '<Dif<Pr0', 2), ('<1-3', '', 1),
                                 ('', '<1-3<4-5', 1), ('<Pr0<1-3<Dif', '<4-5<6-9<Last', 3)):
        ordinary = parsed(job(f'<Noion{before}{after}>' + conditions), 0)
        expected = diagnostic_warnings(ordinary)
        assert len(expected) == len(set(expected)) == count
        diagnostics[before, after] = expected

    for mode, marker in (('Inbibl', 'ENDEND'), ('Incomp', 'END')):
        body = '\n'.join(('', conditions, *rows, marker))
        control = parsed(job(f'<Noion<{mode}>' + body), 3)
        assert len(control['points']) == 2 and all(p['status'] == 'ok' for p in control['points'])
        # A break before the first letter differs from a break inside
        # the three-letter prefix. Preserve the final ionization switch.
        for header in (f'<1-3<{mode}<\nNoion>', f'<Ion<\n{mode}<  \nNoi>'):
            raw = parsed(job(header + body), 3)
            echo = catalog_echo(header.replace('\n', '\r\n    '), conditions, rows, marker, result_tail)
            path.write_bytes(echo.encode('cp866'))
            for actual in (raw, parsed(invoke(path, '--dos-report-input'), 3)):
                assert not actual['input']['ionized']
                assert actual['points'] == control['points']
                assert actual['thermodynamic_data'] == control['thermodynamic_data']
        for (before, after), expected in diagnostics.items():
            header = f'<Noion{before}<{mode}{after}>'
            raw = parsed(job(header + body), 3)
            path.write_bytes(catalog_echo(header, conditions, rows, marker, result_tail).encode('cp866'))
            restored = parsed(invoke(path, '--dos-report-input'), 3)
            for actual in (raw, restored):
                assert diagnostic_warnings(actual) == expected
                assert actual['points'] == control['points']
                assert actual['thermodynamic_data'] == control['thermodynamic_data']
        for header in (f'<Noion<{mode}<NoSol>', f'<Noi<Nos<{mode}>'):
            path.write_bytes(catalog_echo(header, conditions, rows, marker, result_tail).encode('cp866'))
            echo = parsed(invoke(path, '--dos-report-input'), 3)
            for actual in (parsed(job(header + body), 3), echo,
                           parsed(job(header.replace("Inbibl","Incomp") + body), 3)):
                assert actual["thermodynamic_data"] == control["thermodynamic_data"]
                assert actual["points"] == control["points"]
                assert any("NoSol" in w and "газовые" in w for w in actual["warnings"])
        for invalid in (f'3-1<{mode}', f'{mode}<1-', f'{mode}<1-2x',
                        f'1-2<3-4<{mode}<5-6<7-8', f'{mode}<Nos<NoSol', f'Unknown<{mode}'):
            rejected = job(f'<Noion<{invalid}>' + body)
            assert rejected.returncode == 2 and rejected.stderr and not rejected.stdout, (mode, invalid)

    # A private NoSol table must be gas-only for every feed, even if a
    # later mixture is the first that could use a condensed row.
    private_header = '<Noion<Incomp<Inbibl<NoSol>'
    phases = '\n'.join(('', *rows, 'K*Ar,200,600,50,5,0,0,0,0,0,0;', 'ENDEND'))
    inert = parsed(job(private_header + 'P=.1,T=1000,[He]=1;' + phases), 3)
    assert [s['name'] for s in inert['points'][0]['result']['species']] == ['He']
    for feed in ('[Ar]=1', '(N0%Ar),(50%He),N0=0,50', '[Ar]=1,DEL=K*Ar'):
        refused = job(private_header + 'P=.1,T=1000,' + feed + ';' + phases)
        assert refused.returncode == 2 and b'NoSol' in refused.stderr and b'Ar' in refused.stderr
    assert job(private_header + conditions + phases.replace('ENDEND','END')).returncode == 2
    # Incomp END can add a condensate from the base even when the
    # overlay only specifies gases. Inspect all feeds before applying DEL.
    for feed in ('[C]=1,[Ar]=1', '(N0%C),(50%He),N0=0,50', '[C]=1,[He]=1,DEL=K*C',
                 'FUEL=(C),OX=(O2),ALPHA=.25,1'):
        rejected = job('<Noion<Incomp<NoSol>P=.1,T=1000,' + feed + ';\n' + rows[0] + '\nEND')
        assert rejected.returncode == 2 and b'NoSol' in rejected.stderr and b'NASA' in rejected.stderr
    # A user phase made only of absent elements cannot affect this mixture.
    only_he = parsed(job(private_header + 'P=.1,T=1000,[He]=1;' + phases.replace('ENDEND','END')), 3)
    assert [s['name'] for s in only_he['points'][0]['result']['species']] == ['He']
    assert any("NoSol" in w and "газовые" in w for w in only_he["warnings"])
    assert job('<Noion<NoSol<Inbibl<Nos>' + conditions + phases).returncode == 2

    check_table_del_order(job)
    check_private_flow_del(job)

    # In a private Shock job I fixes the upstream enthalpy, not the
    # final enthalpy. The gas never comes from the built-in catalog.
    for table in ("Inbibl","Incomp"):
        header = f"<Shock<Noion<{table}>"
        for axis,t,p in (("PS=.3",1029.23068160741,300000),
                         ("WS=500",1039.72170211513,305916.816033574),
                         ("PS=.2",845.59037,200000)):
            upstream = f"P=.1,I=600,V=2.5,{axis},[He]=1,[Ar]=1;"
            source = "\n".join([header,upstream,*rows,"ENDEND"])
            raw = parsed(job(source),3)
            path.write_bytes(catalog_echo(header,upstream,rows,"ENDEND",result_tail).encode("cp866"))
            restored = parsed(invoke(path,"--dos-report-input"),3)
            assert raw["points"] == restored["points"] and raw["status"] == "partial"
            assert raw["thermodynamic_data"]["kind"] == "user_supplied_astra_unverified"
            point = raw["points"][0]
            assert set(point["candidates"]) == {"He","Ar"}
            state = point["result"]
            tp = state["tp_result"]
            assert abs(tp["temperature_K"]-t)<.0001 and abs(tp["pressure_Pa"]-p)<.05
            assert abs(state["hugoniot_residual_J_kg"]) < 1e-8*state["energy_scale_J_kg"]
            assert abs(tp["properties"]["enthalpy_J"]/tp["temperature_K"]-951.9778591428621)<1e-6
            assert (point["status"]=="partial") == (axis=="PS=.2")
            if axis=="PS=.2":
                outside = parsed(job(source,"--t-min","1000","--t-max","4000"),3)
                assert outside["status"]=="failed" and "result" not in outside["points"][0]
                continue
            missing = source.replace("ENDEND","Ar2,200,600,50,5,0,0,0,0,0,0;\nENDEND")
            for args in ((),("--candidates","He,Ar"),("--t-min","1000","--t-max","1100")):
                failed = parsed(job(missing,*args),3)
                assert failed["status"]=="failed" and "result" not in failed["points"][0]
            excluded = parsed(job(missing.replace("[Ar]=1;","[Ar]=1,DEL=Ar2;")),3)
            assert abs(excluded["points"][0]["result"]["tp_result"]["temperature_K"]-t)<.0001
            rare = parsed(job(missing.replace("[Ar]=1;","[Ar]=1,DEL=Ar2,Tc,+1*Tc;")),3)
            assert rare["points"]==excluded["points"]
            assert [w.split()[0] for w in rare["warnings"] if "Tc" in w]==["DEL=Tc"]
            assert job(source.replace("ENDEND","K*Ar,200,600,50,5,0,0,0,0,0,0;\nENDEND")).returncode==2
            if table=="Incomp":
                # Both gases are replaced in the user interval. Outside
                # their fits WS can see further segments in the base.
                merged = parsed(job(source.replace("ENDEND","END")),3)["points"][0]
                if "result" in merged:
                    temperature=merged["result"]["tp_result"]["temperature_K"]
                else:
                    found, = [s for s in merged["shock_segment_search"]["segments"] if s["status"]=="found"]
                    temperature=found["result"]["tp_result"]["temperature_K"]
                assert abs(temperature-t)<.001

    # Explicit WS limits in Incomp END still allow automatic pressure
    # probes and phase selection, strictly inside the requested interval.
    bounded_ws = ("<Ion<Shock<Incomp>P=.1,I=600,V=2.5,WS=500,[He]=1,[H]=2,[O]=1;\n"
                  "He,200,6000,45,5,0,0,0,0,0,0;\nEND")
    bounded = parsed(job(bounded_ws,"--t-min","3000","--t-max","3500"),3)
    assert bounded["status"]=="partial"
    state = bounded["points"][0]["result"]["tp_result"]
    assert abs(state["temperature_K"]-3335.22503)<.001 and abs(state["pressure_Pa"]-1210067.05)<.1

    phase_ws = ("<Noion<Shock<Incomp>P=.1,I=600,V=2.5,WS=500,[Ar]=1;\n"
                "K*Ar,200,6000,-90,5,0,0,0,0,0,0;\nEND")
    limits = ("--t-min","300","--t-max","4000")
    bounded = parsed(job(phase_ws,*limits),3)
    assert bounded["status"]=="partial" and bounded["points"][0]["status"]=="partial"
    search = bounded["points"][0]["shock_segment_search"]
    assert search["range_K"]==[300,4000] and search["unchecked_boundaries_K"]==[300,1000,4000]
    local, = [s for s in search["segments"] if s["status"]=="found"]
    assert local["range_K"]==[1000,4000] and set(local["candidates"])=={"Ar","Ar(c)"}
    state = local["result"]["tp_result"]
    assert abs(state["temperature_K"]-2354.775)<.001 and abs(state["pressure_Pa"]-338049.75)<.1
    # Only one initial compression (above or below WS), or none at all.
    # Energy signs alone can never serve as velocity-bracket endpoints.
    for mode,lo,successes in (("Noion",2350,1),("Ion",2310,1),("Ion",2350,0)):
        narrow = parsed(job(phase_ws.replace("Noion",mode),"--t-min",str(lo),"--t-max","2360"),3)
        search = narrow["points"][0]["shock_segment_search"]
        part, = search["segments"]
        assert narrow["status"]=="partial" and part["range_K"]==[lo,2360] and part["status"]=="found"
        trace = part["pressure_trace"]
        assert trace["dropped"]==0 and len(trace["probes"])<=163
        scans = [q for q in trace["probes"] if q["stage"]=="scan"]
        assert len(scans)>33 and sum(q["status"]=="ok" for q in scans[:33])==successes
        left,right = part["shock_velocity"]["requested_pressure_bracket_Pa"]
        assert [q["status"] for q in scans if left<=q["pressure_Pa"]<=right]==["ok","ok"]
        state = part["result"]["tp_result"]
        assert abs(state["temperature_K"]-2354.775)<.001 and abs(state["pressure_Pa"]-338049.75)<.1
    outside = parsed(job(phase_ws,"--t-min","2400","--t-max","2900"),3)
    search = outside["points"][0]["shock_segment_search"]
    assert outside["status"]=="failed" and search["range_K"]==[2400,2900]
    assert all("result" not in s for s in search["segments"])
    missed = job(phase_ws,"--t-min","2350","--t-max","2354","--dos-output")
    text = missed.stdout.decode("utf-8")
    assert missed.returncode==3 and "Между пробами возможны другие решения" in text
    assert "Между пробами поиск не проводился" not in text
    assert job(phase_ws,*limits,"--candidates","Ar").returncode==2
    private = phase_ws.replace("END","Ar,200,6000,30,7,0,0,0,0,0,0;\nENDEND")
    assert job(private,*limits).returncode==2

    # A private WS table can be wholly outside 1000..4000 K. Its own
    # gas range applies to selection and pressure probes in automatic mode.
    for iv,lo,hi,t in (("100,V=1",300,800,622.02081),("100,V=1",300,6000,622.02081),
                       ("2300,V=9",4700,9000,5708.41235),("2300,V=9",300,9000,5708.41235)):
        source = (f"<Noion<Shock<Inbibl>P=.1,I={iv},WS=500,[Ar]=1;\n"
                  f"Ar,{lo},{hi},40,5,0,0,0,0,0,0;\nENDEND")
        ws = parsed(job(source),3)["points"][0]
        assert abs(ws["result"]["tp_result"]["temperature_K"]-t)<.001
    kink = ("<Noion<Shock<Inbibl>P=.1,I=600,V=2.5,WS=500,[Ar]=1;\n"
            "Ar,300,1500,40,5,0,0,0,0,0,0;\nAr,1500,6000,40,5,0,0,0,0,0,500;\nENDEND")
    split = parsed(job(kink),3)["points"][0]
    upper, = [s for s in split["shock_segment_search"]["segments"] if s["status"]=="found"]
    assert abs(upper["result"]["tp_result"]["temperature_K"]-1743.31928)<.001
    assert split["status"]=="partial" and "error" not in split
    assert "NASA" not in split["shock_segment_search"]["initial_error"]
    extra = kink.replace("Noion","Ion").replace("WS=500","PS=.3").replace(
        "[Ar]=1;","[Ar]=1,DEL=Ar2,He,+1*Ar;").replace("ENDEND","Ar2,300,6000,40,5,0,0,0,0,0,0;\nENDEND")
    private_del = parsed(job(extra),3)
    assert private_del["excluded_species"] == [{"input":"Ar2","resolved":"Ar2"}]
    assert all(any("DEL="+name+" " in w and "пропущено" in w for w in private_del["warnings"])
               for name in ("He","+1*Ar"))
    assert private_del["points"][0]["candidates"] == ["Ar"]

    # The implicit electron spans 1..100000 K. Only the segment covered
    # by the complete private gas table is a valid WS search region.
    private_ws = ("<Shock<Ion<Inbibl>P=.1,I=600,V=2.5,WS=500,[He]=1,[Ar]=1;\n"+
                  "\n".join(rows+["+1*Ar,200,6000,35,5,0,0,0,0,0,50000;","ENDEND"]))
    ion_doc = parsed(job(private_ws),3)
    rare_ion = parsed(job(private_ws.replace("[Ar]=1;","[Ar]=1,DEL=Tc,+1*Tc;")),3)
    assert [w.split()[0] for w in rare_ion["warnings"] if "Tc" in w]==["DEL=Tc","DEL=+1*Tc"]
    assert rare_ion["points"]==ion_doc["points"]
    assert ion_doc["status"]=="partial"
    segments = ion_doc["points"][0]["shock_segment_search"]["segments"]
    local, = [s for s in segments if s["status"]=="found"]
    assert local["range_K"]==[200,6000] and set(local["candidates"])=={"He","Ar","Ar+","e-"}
    assert all("result" not in s and s["unavailable"] for s in segments if s is not local)
    charge = {s["name"]:s["amount_mol"] for s in local["result"]["tp_result"]["species"]}
    assert charge["Ar+"]>0 and abs(charge["e-"]/charge["Ar+"]-1)<1e-9

    # Extreme negative entropy suppresses Ar2 below the numeric range.
    # It stays in the automatic product set even on a WS subinterval.
    ar_trace_rows = "Ar,300,6000,40,5,0,0,0,0,0,0;\nAr2,300,6000,-9000,7,0,0,0,0,0,0;\nENDEND"
    def check_ar_trace(state,temperature):
        gas = {a["name"]:a for a in state["species"]}
        assert abs(state["temperature_K"]-temperature)<.01
        assert abs(gas["Ar"]["amount_mol"]-1000/39.948)<1e-8
        assert gas["Ar2"]["amount_mol"] is None and gas["Ar2"]["trace"] is True
    trace_shock = "<Noion<Inbibl<Shock>P=.1,I=600,V=2.5,PS=.3,[Ar]=1;\n"+ar_trace_rows
    for cmd,t in (("PS=.3",1870.99632),("WS=500",1890.06752)):
        point = parsed(job(trace_shock.replace("PS=.3",cmd)),3)["points"][0]
        assert point["status"]=="ok" and set(point["candidates"])=={"Ar","Ar2"}
        check_ar_trace(point["result"]["tp_result"],t)
        assert any("следы" in w and "Ar2" in w for w in point["warnings"])
    trace_kink = kink.replace("<Noion","<PrC<Noion").replace("ENDEND",ar_trace_rows.split("\n",1)[1])
    segment_text = job(trace_kink,"--dos-output")
    assert segment_text.returncode==3 and "Ar2=следы" in segment_text.stdout.decode("utf-8")
    trace_nozzle = "<Noion<Inbibl>P=.1,T=2000,PA=.07,[Ar]=1;\n"+ar_trace_rows
    for cmd,t in (("PA=.07",1735.66389),("PA=KP",1503.99228),("FOTH=1.1",1212.7926),("DOTH=1.04880884817",1212.7926)):
        point = parsed(job(trace_nozzle.replace("PA=.07",cmd)),3)["points"][0]
        assert point["status"]=="ok" and set(point["candidates"])=={"Ar","Ar2"}
        check_ar_trace(point["result"],2000)
        section = point["nozzle"]["sections"][0]
        check_ar_trace(section["exit_state"],t)
        assert sum("следы" in w and "Ar2" in w for w in section["warnings"])==2
    for directive in ("PrM","PrDom","PrFull","PrC","PrR","PrP"):
        rendered=job(trace_nozzle.replace("<Noion","<"+directive+"<Noion"),"--dos-output")
        assert rendered.returncode==3 and rendered.stdout.decode("utf-8").count("Ar2 [газ] = следы")==2
    interrupted=parsed(job(trace_nozzle.replace("PA=.07","PA=.07,.09999999999,.06")),3)["points"][0]
    assert interrupted["status"]=="partial" and len(interrupted["nozzle"]["sections"])==1
    check_ar_trace(interrupted["nozzle"]["sections"][0]["exit_state"],1735.66389)
    # A missing interval is not a trace.
    gap=trace_nozzle.replace("Ar2,300,6000","Ar2,300,1100")
    assert parsed(job(gap),3)["points"][0]["status"]=="error"

    # Coverage follows each private mixture, including gases outside
    # a manual list. A nozzle can cross a continuous join on expansion.
    for table in ("Inbibl","Incomp"):
        for modifier,setting,expected in (
                ("","T=2000,PA=.2",1054.94729),("<Frex","T=2000,PA=.2",1054.94729),
                ("","I=2000,PA=.2",1108.16365),("","T=2000,PA=KP",1503.99228),
                ("","T=2000,FOTH=2",691.4235),("","T=2000,DOTH=1.41421356",691.4235),
                ("<Frex","T=2000,FOTH=2",691.4235),("<Frex","T=2000,Tfr=1500,PA=.2",1054.94729)):
            header = f"<Noion<{table}{modifier}>"
            inlet = f"P=1,{setting},[He]=1,[Ar]=1;"
            controls = ("--t-min","300","--t-max","4000") if modifier and "FOTH" in setting else ()
            path.write_bytes(catalog_echo(header,inlet,rows,"ENDEND",result_tail).encode("cp866"))
            restored = parsed(invoke(path,"--dos-report-input",*controls),3)
            source = "\n".join([header,inlet,*rows,"ENDEND"])
            raw = parsed(job(source,*controls),3)
            assert raw["points"]==restored["points"] and raw["status"]=="partial"
            assert raw["thermodynamic_data"]["kind"]=="user_supplied_astra_unverified"
            point = raw["points"][0]
            assert set(point["candidates"])=={"He","Ar"} and point["status"]=="ok"
            exit_state = point["nozzle"]["sections"][-1]["exit_state"]
            assert abs(exit_state["temperature_K"]-expected)<.01
            if setting.endswith("PA=KP"):
                # The mass-flux maximum is flat enough to be displaced
                # by pressure-dependent rounding in the entropy solve.
                for lo,hi in (("300","4000"),("200","6000")):
                    wide = parsed(job(source,"--t-min",lo,"--t-max",hi),3)["points"][0]
                    throat = wide["nozzle"]["sections"][0]["exit_state"]
                    assert abs(throat["temperature_K"]-exit_state["temperature_K"])<.001
                    assert abs(throat["pressure_Pa"]-488142.24158)<5
            assert all(abs(s["amount_mol"]-22.75281690112)<1e-8 for s in exit_state["species"])
            if not controls and "OTH" in setting:
                assert any("300 К" in w for w in point["warnings"])

    inlet = "P=1,T=2000,PA=.2,[He]=1,[Ar]=1;"
    nozzle_table = "\n".join(["<Noion<Incomp>",inlet,*rows,"ENDEND"])
    merged = parsed(job(nozzle_table.replace("ENDEND","END")),3)["points"][0]
    assert abs(merged["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-1054.94729)<.001
    # Incomp supplies only He. Ar must come from the base, including
    # after extracting the input from a DOS text report.
    for mode,conditions,expected in [
            ("","P=.2,T=2000,PA=.1",1517.0658),("<Frex","P=.2,T=2000,FOTH=2",687.9609),
            ("<Shock","P=.1,I=600,V=2.5,PS=.3",1204.413),("<Shock","P=.1,I=600,V=2.5,WS=500",1266.5815)]:
        header = f"<Noion{mode}<Incomp>"
        feed = conditions+",[He]=1,[Ar]=1;"
        overlay = "\n".join([header,feed,rows[0],"END"])
        report = parsed(job(overlay),3)
        path.write_bytes(catalog_echo(header,feed,rows[:1],"END",result_tail).encode("cp866"))
        assert parsed(invoke(path,"--dos-report-input"),3)["points"]==report["points"]
        assert report["status"]=="partial" and any("NASA" in w for w in report["warnings"])
        point, = report["points"]
        assert point["incomp_base"]=="NASA9_pinned"
        charged=parsed(job(overlay.replace("Noion","Ion")),3)["points"][0]
        sources={s["species"]:s["source"] for s in charged["thermodynamic_data"]["species"]}
        assert sources["He"]=="Incomp" and sources["Ar"]==sources["e-"]=="NASA9_pinned"
        if "WS=" in feed:
            found, = [s for s in point["shock_segment_search"]["segments"] if s["status"]=="found"]
            state = found["result"]["tp_result"]
        elif "PS=" in feed:
            state = point["result"]["tp_result"]
        else:
            state = point["nozzle"]["sections"][-1]["exit_state"]
        assert {s["name"] for s in state["species"]}=={"He","Ar"}
        assert abs(state["temperature_K"]-expected)<.01
    gas_inlet = "<Noion<Incomp>P=.2,T=2000,PA=.1,[He]=1,[Ar]=1;"
    additive = "\n"+rows[0]+"\nAr2,200,6000,55,7,0,0,0,0,0,0;\nEND"
    assert "Ar2" in parsed(job(gas_inlet+additive),3)["points"][0]["candidates"]
    extrapolated=gas_inlet.replace("Noion","Noion<Frex").replace("PA=.1","FOTH=2")
    report=parsed(job(extrapolated+additive.replace("Ar2,200,6000","Ar2,1800,2200")),3)
    assert any("крайний" in msg for msg in report["warnings"])
    out=report["points"][0]["nozzle"]["sections"][-1]["exit_state"]
    assert out["temperature_K"]<700 and any(r["name"]=="Ar2" and r["amount_mol"]>0 for r in out["species"])
    excluded = gas_inlet.replace(";",",DEL=Ar2;")+additive
    assert set(parsed(job(excluded),3)["points"][0]["candidates"])=={"He","Ar"}
    broken = gas_inlet+"\n"+rows[0].replace("200,6000","1800,2200")+"\nEND"
    missed=parsed(job(broken),3)["points"][0]
    assert missed["status"]=="error" and "nozzle" not in missed
    assert any("discontinuous" in warning and "1800" in warning for warning in missed["warnings"])
    for source in (broken, broken.replace(gas_inlet,extrapolated)):
        miss=parsed(job(source),3)["points"][0]
        assert miss["status"]=="error" and "nozzle" not in miss
        for detail in ("У He при 1800 К", "скачок энтальпии и энтропии"):
            assert detail in miss["error"], miss["error"]
        assert miss["error"] in job(source,"--dos-output").stdout.decode("utf8")
    # The frozen composition may reach the requested section before
    # encountering the discontinuity that stopped a colder trial.
    warm=extrapolated+"\nHe,600,2200,45,5,0,0,0,0,0,0;\nEND"
    for freeze in ("", "Tfr=1300,", "Tfr=1700,"):
        for condition,temperature in (("FOTH=2",687.96),("DOTH=1.414214",687.96),("PA=.02",798.6)):
            source=warm.replace("FOTH=2",freeze+condition)
            for args in ((),("--t-min","300","--t-max","2400")):
                point=parsed(job(source,*args),3)["points"][0]
                assert point["status"]=="ok",point.get("error")
                exit_state=point["nozzle"]["sections"][-1]["exit_state"]
                assert abs(exit_state["temperature_K"]-temperature)<.1
                assert sum("При 600 К у He скачок" in w for w in point["warnings"])==1
        for request,expected in (("PA=.02,.009,.03","oeo"),("PA=KP,.009,KP,.02,.03","oeooo"),
                                 ("PA=.25,0,.009,.02,.03","eseoo"),("FOTH=2,2.4,1.1","oeo"),
                                 ("DOTH=1.414214,1.55,1.1","oeo")):
            source=warm.replace("FOTH=2",freeze+request)
            point=parsed(job(source),3)["points"][0]
            assert point["status"]=="partial"
            entries=point["nozzle_condition_results"]
            assert "".join(r["status"][0] for r in entries)==expected
            for entry in entries:
                if entry["status"]=="ok":
                    section=point["nozzle"]["sections"][entry["section_index"]]["exit_state"]
                    assert section["temperature_K"]>=600
                    if entry["kind"]=="pressure":
                        assert abs(section["pressure_Pa"]-entry["pressure_MPa"]*1e6)<1e-6
                if entry.get("pressure_MPa")==.009:
                    assert "При 600 К у He" in entry["error"]
            if request=="PA=.02,.009,.03":
                text=job(source,"--dos-output").stdout.decode("utf8")
                assert "PA=0.009 МПа — ошибка" in text and "PA=0.03 МПа — рассчитано" in text
    # A hotter blocking join takes precedence over colder joins.
    two=warm.replace("END","Ar,900,2200,40,5,0,0,0,0,0,0;\nEND")
    missed=parsed(job(two),3)["points"][0]
    assert missed["status"]=="error" and "nozzle" not in missed
    assert any("При 900 К у Ar" in w for w in missed["warnings"])
    upper=parsed(job(warm.replace("600,2200","300,600")),3)["points"][0]
    assert upper["status"]=="ok" and any("только выше этой границы" in w for w in upper["warnings"])
    for cold in (warm.replace("600,2200","690,2200"),warm.replace("FOTH=2","PA=.009,.008")):
        missed=parsed(job(cold),3)["points"][0]
        assert missed["status"]=="error" and "nozzle" not in missed
        assert any("у He скачок" in w for w in missed["warnings"])
    # The automatic retry must stop at the same Incomp discontinuity
    # as a manual search starting at 300 K. All these exits are warmer.
    clipped = "<Noion<Incomp>P=.2,T=1200,{},[He]=1;\nHe,600,3000,45,5,0,0,0,0,0,0;\nEND"
    for condition,expected in (("PA=.09",873.68274),("PA=KP",902.62470),
                               ("FOTH=1.1",727.67529),("DOTH=1.05",725.47245)):
        text=clipped.format(condition)
        automatic=parsed(job(text),3)["points"][0]
        manual=parsed(job(text,"--t-min","300","--t-max","1600"),3)["points"][0]
        for result in (automatic,manual):
            assert result["status"]=="ok",result
            assert abs(result["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-expected)<.01
            assert any("600" in w and "discontinuous" in w for w in result["warnings"])
        assert any("Повторный поиск от 600 К" in w for w in automatic["warnings"])
        assert not any("Повторный поиск" in w for w in manual["warnings"])
    too_cold=parsed(job(clipped.format("FOTH=2")),3)["points"][0]
    assert too_cold["status"]=="error" and "nozzle" not in too_cold
    assert any("600" in w and "discontinuous" in w for w in too_cold["warnings"])
    mixed=parsed(job(clipped.format("PA=.18,KP,.09,.02")),3)["points"][0]
    assert mixed["status"]=="partial"
    assert [r["status"] for r in mixed["nozzle_condition_results"]]==["ok","ok","ok","error"]
    assert sum("Повторный поиск от 600 К" in w for w in mixed["warnings"])==1
    restricted=parsed(job(clipped.format("PA=.09"),"--t-min","1000","--t-max","4000"),3)["points"][0]
    assert restricted["status"]=="error" and "nozzle" not in restricted
    assert not any("Повторный поиск" in w for w in restricted.get("warnings",[]))
    assert job(nozzle_table.replace("ENDEND","K*Ar,200,600,50,5,0,0,0,0,0,0;\nENDEND")).returncode==2
    for modifier in ["", "<Frex"]:
        joined = nozzle_table.replace("Incomp","Incomp"+modifier).replace(
            rows[1],rows[1].replace("6000","1500")+"\nAr01,1500,6000,50,5,0,0,0,0,0,0;")
        for args in [(),("--candidates","He,Ar")]:
            p = parsed(job(joined,*args),3)["points"][0]
            assert abs(p["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-1054.94729)<.001
            broken = joined.replace("0,0;\nENDEND","0,500;\nENDEND")
            assert "discontinuous" in parsed(job(broken,*args),3)["points"][0]["error"]
            missing = joined.replace("ENDEND","Ar2,200,600,50,5,0,0,0,0,0,0;\nENDEND")
            assert "Ar2" in parsed(job(missing,*args),3)["points"][0]["error"]
            excluded = parsed(job(missing.replace("[Ar]=1;","[Ar]=1,DEL=Ar2,Tc;"),*args),3)
            assert excluded["points"][0]["status"]=="ok"
            assert any("DEL=Tc" in w for w in excluded["warnings"])
    cold = nozzle_table.replace("T=2000","I=700")
    chamber = parsed(job(cold),3)["points"][0]
    assert chamber["status"]=="ok" and any("300 К" in w for w in chamber["warnings"])
    assert parsed(job(cold,"--t-min","1000","--t-max","4000"),3)["status"]=="failed"
    sparse = nozzle_table.replace("[He]=1,[Ar]=1","(N0%He),(80%Ar),N0=20,0")
    sparse = sparse.replace("He,200,6000","He,200,600")
    for args in [(),("--candidates","He,Ar")]:
        first,second = parsed(job(sparse,*args),3)["points"]
        assert first["status"]=="error" and second["status"]=="ok" and second["candidates"]==["Ar"]
    ion_nozzle = nozzle_table.replace("Noion","Ion").replace("ENDEND","+1*Ar,200,6000,35,5,0,0,0,0,0,50000;\nENDEND")
    point = parsed(job(ion_nozzle),3)["points"][0]
    assert set(point["candidates"])=={"He","Ar","Ar+","e-"}
    for state in [point["result"],point["nozzle"]["sections"][0]["exit_state"]]:
        charged = {s["name"]:s["amount_mol"] for s in state["species"]}
        assert charged["Ar+"]>0 and abs(charged["e-"]/charged["Ar+"]-1)<1e-9

    # Original ASTRA echoed the header note above the frame border and read
    # the He data below it. Only one point was calculated in both modes.
    for mode, marker in (('Inbibl', 'ENDEND'), ('Incomp', 'END')):
        directive = f'<Noion<{mode}<PrSI<PrM>'
        conditions = 'P=.1,T=1000,[He]=1;'
        row = 'He,300,2000,40,5,0,0,0,0,0,0;'
        control = parsed(job('\n'.join((directive, conditions, row, marker))), 3)
        multi_catalog=catalog_echo(directive,conditions,[row],marker,result_tail)+"\r\n"+frame([variants[1]])
        frame_path.write_bytes(multi_catalog.encode("cp866"))
        selected=parsed(invoke(frame_path,"--dos-report-job","1"),3)
        assert selected["points"]==control["points"] and selected["input"]["report_input_count"]==2
        assert parsed(invoke(frame_path,"--dos-report-job","2"),0)["points"]==expected_variants[1]
        for note in (' комментарий;', '  проба, серия 2;', ' замер P=0.1', ' sample, series 2;'):
            source = '\r\n'.join((directive, conditions+note, row, marker))
            echo = catalog_echo(directive, conditions+note, [row], marker, result_tail)
            for codec in ('cp866', 'utf8'):
                path.write_bytes(source.encode(codec))
                raw = parsed(invoke(path), 3)
                path.write_bytes(echo.encode(codec))
                report = parsed(invoke(path, '--dos-report-input'), 3)
                assert parsed(invoke(path), 3) == report
                for actual in (raw, report):
                    assert actual['points'] == control['points']
                    assert actual['thermodynamic_data'] == control['thermodynamic_data']
                    assert conditions+note in actual['input']['source_text']
                    assert sum('Комментарий после строки условий' in w for w in actual['warnings']) == 1
                assert parsed(job(report['input']['source_text']), 3)['points'] == control['points']
        for invalid in (
            catalog_echo(directive, conditions+' комментарий;', [], marker, result_tail),
            catalog_echo(directive, conditions, ['комментарий;', row], marker, result_tail),
            catalog_echo(directive, conditions+' комментарий;\nещё одна строка', [row], marker, result_tail),
            catalog_echo(directive, conditions+' He,300,ошибка;', [row], marker, result_tail),
        ):
            rejected = job(invalid, '--dos-report-input')
            assert rejected.returncode == 2 and not rejected.stdout
    for mode, conditions, rows, end_marker in (
        ('Inbibl','P=.2,.1,T=4001,3999,4000,[Be]=1;', [be_low,be_high], 'ENDEND'),
        ('Incomp','P=.101325,T=3998,3999,4000,4001,[Ar]=1;', ['Ar3,3999,4000,300,5,0,0,0,0,0,0;'], 'END'),
    ):
        directives = f'<Noion<{mode}<Contr<PrTE>'
        original_job = '\n'.join([directives, conditions, *rows, end_marker])
        expected = parsed(job(original_job), 3)
        echo = catalog_echo(directives, conditions, rows, end_marker, result_tail)
        for encoding in ('utf8', 'cp866'):
            path.write_bytes(echo.encode(encoding))
            restored = parsed(invoke(path, '--dos-report-input', '--dos-encoding', encoding), 3)
            assert parsed(invoke(path), 3) == restored
            assert restored['input']['encoding'] == encoding
            assert ''.join(restored['input']['source_text'].split()) == ''.join(original_job.split())
            assert restored['points'] == expected['points']
            assert restored['thermodynamic_data'] == expected['thermodynamic_data']
        fake_results = 'Характеристики равновесия - техн\r\n      P=8000  T=99999  I=-900000'
        tampered = parsed(job(echo.replace(result_tail, fake_results), '--dos-report-input'), 3)
        assert tampered['points'] == expected['points']
        abbreviated = parsed(job(echo.replace('<'+mode, '<'+mode[:3]), '--dos-report-input'), 3)
        assert abbreviated['points'] == expected['points']
        if mode == 'Inbibl':
            short_echo = catalog_echo(directives, conditions, rows, 'END', result_tail)
            short = parsed(job(short_echo, '--dos-report-input'), 3)
            assert short['points'] == expected['points'] and short['thermodynamic_data'] == expected['thermodynamic_data']
        for invalid in (
            catalog_echo(directives, conditions, [], end_marker, result_tail),
            catalog_echo(directives, conditions, rows, 'ENDE', result_tail),
            catalog_echo(directives, conditions, rows, '', result_tail),
            catalog_echo(directives, conditions, [rows[0].rsplit(',', 1)[0]], end_marker, result_tail),
            catalog_echo(directives, conditions, [], '', result_tail + '\r\n' + '\r\n'.join([*rows, end_marker])),
            echo + '\r\n' + echo,
            echo + '\r\n<Noion>P=.1,T=900,[He]=1;',
        ):
            bad = job(invalid, '--dos-report-input')
            assert bad.returncode == 2 and not bad.stdout

    # Incomp END overlays the base catalog. ENDEND supplies the entire catalog.
    # The source job and its CP866 report echo reconstruct the same calculation.
    directives = '<Noion<Incomp>'
    conditions = 'P=.1,T=1000,1500,[Xe]=1;'
    rows = ['Xe,300,1200,40,5,0,0,0,0,0,0;', 'Xe2,300,1200,50,6,0,0,0,0,0,2000;',
            'Xe,1200,2000,44,5,0,0,0,0,0,0;', 'Xe2,1200,2000,54,6,0,0,0,0,0,1000;']
    raw_prefix = '\n'.join([directives, conditions, *rows, ''])
    def incomp_with_marker(conditions, records, marker):
        raw = parsed(job('\n'.join([directives, conditions, *records, marker])), 3)
        echo = catalog_echo(directives, conditions, records, marker, result_tail)
        path.write_bytes(echo.encode('cp866'))
        restored = parsed(invoke(path, '--dos-report-input'), 3)
        assert restored['input']['encoding'] == 'cp866'
        assert raw['status'] == restored['status'] == 'partial'
        assert raw['thermodynamic_data'] == restored['thermodynamic_data']
        assert raw['points'] == restored['points']
        return raw

    for marker in ('END', 'ENDEND', 'end', 'EnDeNd'):
        doc = incomp_with_marker(conditions, rows, marker)
        overlay = marker.upper() == 'END'
        kind = 'mixed_pinned_nasa_astra_unverified' if overlay else 'user_supplied_astra_unverified'
        assert doc['thermodynamic_data']['kind'] == kind and len(doc['points']) == 2
        key = 'astra_overlays' if overlay else 'astra_intervals'
        for i, point in enumerate(doc['points']):
            assert point['status'] == 'ok' and set(point['candidates']) == {'Xe', 'Xe2'}
            assert [entry['active'] for entry in point[key]] == [i==0, i==0, i==1, i==1]
            assert {s['name'] for s in point['result']['species']} == {'Xe', 'Xe2'}
        if not overlay:
            inbibl = parsed(job(raw_prefix.replace('<Incomp>', '<Inbibl>')+'ENDEND'), 3)
            assert doc['thermodynamic_data'] == inbibl['thermodynamic_data'] and doc['points'] == inbibl['points']

    # Only the dimer is supplied. The original DOS run selected both Xe and Xe2
    # with END, but only Xe2 (3.80807 mol/kg) with ENDEND.
    grid = 'P=.1,.2,T=300,500,700,1000,[Xe]=1;'
    dimer = [rows[1], rows[3]]
    for marker in ('END', 'ENDEND'):
        doc = incomp_with_marker(grid, dimer, marker)
        assert len(doc['points']) == 8
        for point in doc['points']:
            expected = {'Xe', 'Xe2'} if marker == 'END' else {'Xe2'}
            assert point['status'] == 'ok' and set(point['candidates']) == expected
            amounts = {s['name']: s['amount_mol'] for s in point['result']['species']}
            assert set(amounts) == expected
            assert abs(amounts.get('Xe', 0) + 2*amounts['Xe2'] - 1000/131.293) < 1e-8
            if marker == 'ENDEND':
                assert abs(amounts['Xe2'] - 3.80807) < .0003
    gap_conditions = 'P=.1,T=1000,1300,1500,[Xe]=1;'
    gapped = [dimer[0], dimer[1].replace('1200,2000', '1400,2000')]
    supplemented = incomp_with_marker(gap_conditions, gapped, 'END')
    assert [set(p['candidates']) for p in supplemented['points']] == [{'Xe','Xe2'}, {'Xe'}, {'Xe','Xe2'}]
    restricted = incomp_with_marker(gap_conditions, gapped, 'ENDEND')
    assert [p['status'] for p in restricted['points']] == ['ok', 'error', 'ok']
    assert 'result' not in restricted['points'][1]
    assert restricted['points'][2]['candidates'] == ['Xe2']
    invalid_markers = ('', 'EN', 'ENDE', 'ENDEN', 'ENDENDEND', 'END!', 'ENDENDextra', 'END END')
    for invalid in invalid_markers:
        bad = job(raw_prefix+invalid)
        assert bad.returncode == 2 and not bad.stdout, (invalid, bad.stderr)
    trailing = ('END\nENDEND', 'ENDEND\nEND', 'END\n'+rows[0], 'END\n'+rows[0]+'\nEND')
    for suffix in (*trailing, 'END\nКомментарии', 'END\nP=.1,T=2000,[He]=1;'):
        path.write_bytes((raw_prefix+suffix).encode('cp866'))
        accepted = parsed(invoke(path), 3)
        source = raw_prefix+suffix.split('\n')[0]
        control = parsed(job(source), 3)
        assert accepted['input']['source_text'] == source and accepted['points'] == control['points']
        assert len(accepted['warnings']) == len(control['warnings'])+1
    for invalid in (*invalid_markers, *trailing):
        echo = catalog_echo(directives, conditions, rows, invalid.replace('\n', '\r\n'), result_tail)
        path.write_bytes(echo.encode('cp866'))
        bad = invoke(path, '--dos-report-input')
        assert bad.returncode == 2 and not bad.stdout, (invalid, bad.stderr)

    # Original .RES files can contain a literal NUL in a historic pressure
    # column. The header and the entire echoed job must still be valid text.
    printed = 'Характеристики равновесия - техн\r\n      P=\x00.1  T=300   I=99'
    conditions = 'VAR=Газ,P=.1,T=1000,[Kr]=1;'
    for marker in (None, 'END', 'ENDEND'):
        directive = '<Noion<Incomp>' if marker else '<Noion>'
        rows = ['Kr2,300,2000,60,7,0,0,0,0,0,2000;'] if marker else []
        source = '\r\n'.join([directive, conditions, *rows, *([marker] if marker else [])])
        code = 3 if marker else 0
        expected = parsed(job(source), code)
        if marker:
            echo = catalog_echo(directive, conditions, rows, marker, printed)
        else:
            echo = '\r\n'.join([box_top, directive, conditions, box_bottom, 'Брутто-формула раб.тела: Kr', printed])
        for encoding in ('utf8', 'cp866'):
            path.write_bytes(echo.encode(encoding))
            restored = parsed(invoke(path, '--dos-report-input'), code)
            assert restored['input']['encoding'] == encoding
            assert '\0' not in restored['input']['source_text']
            assert restored['points'] == expected['points']
            assert restored['thermodynamic_data'] == expected['thermodynamic_data']
            assert parsed(invoke(path), code) == restored
            path.write_bytes((source+'\r\n'+printed).encode(encoding))
            raw = invoke(path)
            assert raw.returncode == 2 and not raw.stdout and b'NUL' in raw.stderr

            bad_reports = [
                echo.replace('Исходные данные', 'Исходные\0 данные', 1),
                echo.replace(box_top, box_top+'\0', 1),
                echo.replace('VAR=Газ', 'VAR=Г\0аз', 1),
                echo.replace('T=1000', 'T=10\x0000', 1),
                echo.replace('P=\x00.1', 'P=.1\0', 1),
                echo.replace('P=\x00.1  T=300', 'P=\x00.1  пропуск столбца', 1),
                echo+'\r\nПримечание:\0',
                echo+'\r\n'+box_top+'\r\n<Noion>P=.2,T=400,[Ar]=1;',
                echo+'\r\n<Noion>P=.2,T=400,[Ar]=1;',
            ]
            if marker:
                marker_line = '     '+marker+'\r\n'
                bad_reports.extend([
                    echo.replace('Kr2,300', 'Kr2,3\x0000', 1),
                    echo.replace(marker_line, '     '+marker[:1]+'\0'+marker[1:]+'\r\n', 1),
                    echo.replace(marker_line, '     '+marker+'\0\r\n', 1),
                    echo+'\r\nEND', echo+'\r\nENDEND',
                ])
            for bad_report in bad_reports:
                path.write_bytes(bad_report.encode(encoding))
                bad = invoke(path, '--dos-report-input')
                assert bad.returncode == 2 and not bad.stdout and bad.stderr, (encoding, marker, bad.stderr)

    # Synthetic fixed-width tables can also have a NUL in the leading k" digit.
    source = '<Noion<InSI<PrSI<PrM<PrFull>P=.3,T=1350,1450,[He]=1;'
    expected = parsed(job(source), 0)
    heading = ' '*18 + 'Характеристики равновесия - СИ' + ' '*23
    pressure = '      P=0.3          T=1350         V=1.23456      S=12.3456      I=12345.6  '
    energy = '      U=12345.7      M=12.3456     Cp=1.23456      k=1.23456    Cp"=2.34567  '
    ratio = '     k"=\x00.34567      A=1234.5      Mu=0.0000123   Lt=0.123456   Lt"=-0.234567'
    assert len(pressure) == len(energy) == len(ratio) == 77
    table = '\r\n'.join((heading, pressure, energy, ratio))
    second = table.replace('1350', '1450').replace('\x00.34567', '\x00.45678')
    # A Si/Ar run in DOSBox also prints k" with four digits after the dot.
    short_ratio = table.replace('\x00.34567', '\x00.3545 ')
    copper = table.replace('\x00.34567', '\x0016.527')
    lithium = table.replace('\x00.34567', '\x00795.89')
    report = frame([source], '\r\n'.join((short_ratio, second, copper, lithium)))
    for codec in ('cp866', 'utf8'):
        path.write_bytes(report.encode(codec))
        restored = parsed(invoke(path, '--dos-report-input'), 0)
        assert restored == parsed(invoke(path), 0)
        assert restored['points'] == expected['points'] and '\0' not in restored['input']['source_text']
        # DOSBox can erase the entire k" value. With no remaining
        # digits, identify the row and direct the caller to the source.
        empty_ratio = frame([source], table.replace('\x00.34567', '\x00' + ' '*6))
        path.write_bytes(empty_ratio.encode(codec))
        number = empty_ratio[:empty_ratio.index('\x00')].count('\n') + 1
        for args in ((), ('--dos-report-input',)):
            bad = invoke(path, *args)
            assert bad.returncode == 2 and not bad.stdout
            message = bad.stderr.decode('utf-8')
            assert all(x in message for x in (f"строка {number}", "k″", "NUL", "INP")), message
        for label in ('кp.ceчeниe','выx.ceчeниe'):
            nozzle_title=heading.rstrip()+'       ('+label+')   '
            section=table.replace(heading,nozzle_title)
            path.write_bytes(frame([source],section).encode(codec))
            assert parsed(invoke(path),0)["points"]==expected["points"]
        for damaged in (section.replace("выx.","xxx."),section.replace(" Mu="," XX="),
                        table.replace(heading, 'Примечание'), table.replace('k"=', 'k ='),
                        table.replace(' P=', ' X='), table.replace(' T=', ' X='),
                        table.replace(' U=', ' X='), table.replace(' M=', ' X='),
                        short_ratio.replace('\x00.3545 ', '\x00.     '),
                        short_ratio.replace('\x00.3545 ', '\x00.3545x'),
                        copper.replace('\x0016.527', '\x0016..52'),
                        copper.replace(' Cp=', ' xx='),
                        lithium.replace('\x00795.89', '\x0079a.89'),
                        lithium.replace(' S=', ' X='),
                        short_ratio.replace(' Mu=', ' ??='), table.replace(' A=', ' X='),
                        table.replace('Mu=0', 'Mu=\0'), table[:-1]):
            path.write_bytes(frame([source], second + '\r\n' + damaged).encode(codec))
            bad = invoke(path, '--dos-report-input')
            assert bad.returncode == 2 and not bad.stdout and b'NUL' in bad.stderr, (codec, damaged, bad.stderr)

    # A missing leading digit in U is confined to the printed SI table.
    # Recalculate the echoed job without guessing the lost digit.
    u_short = energy.replace('12345.7', '\x00123.45')
    u_long = energy.replace('12345.7', '\x000234.5').replace('2.34567  ', '-0.67e+13')
    assert len(u_short) == len(u_long) == 77
    p_short = pressure.replace('12345.6', '1493.82')
    p_long = pressure.replace('12345.6', '10604.9').replace('1350', '1450')
    u_table = '\r\n'.join((heading, p_short, u_short, ratio.replace('\0', '1')))
    u_second = '\r\n'.join((heading, p_long, u_long, ratio))
    # A third U width occurs in a DOSBox V,T report for pure silver.
    u_silver = '\r\n'.join((heading,
        '      P=0.0065225    T=2000         V=1            S=1.03847      I=684.226  ',
        '      U=\x0077.703      M=9.27059     Cp=0.304705     k=1.01082    Cp"=-0.13e+17'))
    # Three SI rows from a Mg/Ca/Si DOSBox V,T report. At 1700 K the
    # retained U digits agree with I - 1000*P*V to one decimal place.
    u_ternary = '\r\n'.join((heading,
        '      P=0.0049681    T=1300         V=1            S=2.47849      I=697.954  ',
        '      U=\x0092.986      M=21.8745     Cp=0.979027     k=1.00392    Cp"=-0.16e+17',
        heading,
        '      P=0.13904      T=1700         V=1            S=4.02274      I=3207.64  ',
        '      U=\x00068.6       M=26.7272     Cp=0.879325     k=1.10255    Cp"=-0.56e+18',
        heading,
        '      P=0.259893     T=1800         V=1            S=4.68665      I=4492.17  ',
        '      U=\x00232.28      M=30.8565     Cp=0.793158     k=1.22255    Cp"=-0.74e+17'))
    # Missing minus sign and non-unit volume: -268.56 rounds to -268.6.
    u_minus = '\r\n'.join((heading,
        '      P=0.13904      T=1700         V=2            S=4.02274      I=9.52     ',
        '      U=\x00268.6       M=26.7272     Cp=0.879325     k=1.10255    Cp"=2.34567  '))
    # A DOSBox Al/NaCl mixture at 1000 K has lost the minus sign
    # of a six-digit U. I - 1000*P*V gives -810.277931 kJ/kg.
    u_aluminium = '\r\n'.join((heading,
        '      P=0.9931e-5    T=1000         V=1            S=2.60053      I=-810.268 ',
        '      U=\x00810.278     M=32.0838     Cp=1.15845      k=1.00001    Cp"=-0.31e+14'))
    # Other placements of the decimal point in real H2O2/Ar reports.
    u_peroxide = '\r\n'.join((heading,
        '      P=0.1          T=1000         V=2.03591      S=4.69521      I=125.807  ',
        '      U=\x0077.7848     M=25.4858     Cp=0.611382     k=1.49926    Cp"=-0.376e+7',
        heading,
        '      P=0.237794     T=1168         V=1            S=4.61388      I=228.615  ',
        '      U=\x009.18011     M=25.4859     Cp=0.612493     k=1.4979     Cp"=-0.601e+7',
        heading,
        '      P=0.24207      T=1189         V=1            S=4.62117      I=241.48   ',
        '      U=\x000.591368    M=25.4859     Cp=0.612624     k=1.49774    Cp"=-0.624e+7'))
    # For these SI rows the printed V alone cannot identify U.
    # I - R.g*T*(1-Z)/1000 gives -157.880515 and +176.48 kJ/kg.
    composition_title = '                  Содержание компонентов - мoль/кг             '
    u_condensate = '\r\n'.join((heading,
        '      P=0.1          T=2500         V=3.40784      S=3.9497       I=182.914  ',
        '      U=\x00157.881     M=16.8949     Cp=0.445575     k=1.44079    Cp"=-0.975e+7',
        '     k"=1            A=582.122     Mu=0.0000914   Lt=0.062743   Lt"=0.089854 ',
        '     MM=59.1896   Cp.г=0.436816   k.г=1.49659   MM.г=57.3655    R.г=144.942  ',
        '      Z=0.059501    Пл=0           Bm=0        ',
        composition_title, heading,
        '      P=0.1          T=2500         V=2.94572      S=3.21701      I=471.058  ',
        '      U=\x0076.48       M=14.6715     Cp=0.355025     k=1.49677    Cp"=-0.733e+7',
        '     k"=1            A=540.712     Mu=0.0000955   Lt=0.0613165  Lt"=0.0805967',
        '     MM=68.1594   Cp.г=0.36723    k.г=1.58421   MM.г=61.3976    R.г=135.423  ',
        '      Z=0.129905    Пл=0           Bm=0        ',
        composition_title, heading,
        '      P=0.1          T=303.38       V=0.580886     S=3.72748      I=26.5276  ',
        '      U=\x0031.5629     M=24.0289     Cp=0.619345     k=1.44752    Cp"=-0.181e+6',
        '     k"=0.999999     A=241.016     Mu=0.0000231   Lt=0.0180064  Lt"=0.0180064',
        '     MM=41.6166   Cp.г=0.520329   k.г=1.6667    MM.г=39.9479    R.г=208.137  ',
        '      Z=0.0800432   Пл=0           Bm=0.6731e-6',
        composition_title))
    u_report = frame([source], '\r\n'.join((u_table, u_second, u_silver, u_ternary, u_minus, u_aluminium,
                                            u_peroxide, u_condensate)))
    damaged_tables = [
        u_condensate.replace('157.881', '157.899'),
        u_condensate.replace('3.40784', '0.0003 ').replace('0.059501', '0.999999').replace('157.881', '82.914 '),
        u_condensate.replace('582.122     ', '582.12200000'),
        u_condensate.replace('144.942  ', '144.94201'),
        u_condensate.replace('P=0.1 ', 'P=00.1'),
        u_condensate.replace('76.48 ', '76.47 '),
        u_condensate.replace('3.40784', '3.41784'),
        u_condensate.replace('0.059501', '0.059601'),
        u_condensate.replace('144.942', '144.947'),
        u_condensate.replace('582.122', '       '),
        u_condensate.replace('Cp.г=', 'Cp.x='),
        u_condensate.replace('Пл=0', 'Пл=1'),
        u_condensate.replace('0.6731e-6', '0.6731e- '),
        u_condensate.replace(composition_title, 'Примечание'),
        u_table.replace(heading, 'Примечание'),
        u_table.replace(' - СИ', ' - техн'),
        u_table.replace(p_short, p_short[:-1]),
        u_table.replace(u_short, u_short[:-1]),
        u_table.replace('\x00123.45', '1\x0023.45'),
        u_table.replace('\x00123.45', '\x001.2345'),
        u_silver.replace('\x0077.703', '\x0077.70 '),
        u_silver.replace('\x0077.703', '6\x007.703'),
        u_table.replace('\x00123.45', '\x00123.4 '),
        u_table.replace('\x00123.45', '\x00123.4\x00'),
        u_ternary.replace('\x00068.6', '\x00068.7'),
        u_ternary.replace('\x00068.6 ', '\x00068.6\t'),
        u_ternary.replace('\x00068.6', '\x00068.\x00'),
        u_ternary.replace('3207.64', '3207.70'),
        u_ternary.replace('3207.64 ', '13207.64'),
        u_minus.replace('9.52   ', '-990.52'),
        u_peroxide.replace('77.7848', '77.7948'),
        u_peroxide.replace('9.18011', '9.19011'),
        u_peroxide.replace('0.591368', '0.601368'),
        u_peroxide.replace('0.591368', '0.091368'),
        u_peroxide.replace('0.591368', '1.591368'),
        u_aluminium.replace('810.278', '810.280'),
        u_aluminium.replace('-810.268', '1810.288'),
        u_aluminium.replace('0.9931e-5', '0.9931e-4'),
        u_aluminium.replace('810.278', '81\x00.278'),
        u_aluminium.replace('810.278     M=', '810.278    M='),
        u_table.replace('V=1.23456', 'V=1.23x56'),
        u_table.replace('M=12.3456', 'M=       '),
        u_table.replace('Cp=1.23456', 'Cp=1.23\x0056'),
        u_second.replace('-0.67e+13', '-0.67e+  '),
        u_second.replace('-0.67e+13', '-0.67e+1X'),
        u_second.replace('-0.67e+13', '      NaN'),
    ]
    for label in ('P=', 'T=', 'V=', 'S=', 'I=', 'U=', 'M=', 'Cp=', 'k=', 'Cp"='):
        damaged_tables.append(u_table.replace(label, 'X' + label[1:], 1))
    for codec in ('cp866', 'utf8'):
        path.write_bytes(u_report.encode(codec))
        restored = parsed(invoke(path, '--dos-report-input'), 0)
        assert restored == parsed(invoke(path), 0)
        assert restored['input']['encoding'] == codec and '\0' not in restored['input']['source_text']
        assert restored['points'] == expected['points']
        for damaged in damaged_tables:
            path.write_bytes(frame([source], damaged).encode(codec))
            bad = invoke(path, '--dos-report-input')
            assert bad.returncode == 2 and not bad.stdout and b'NUL' in bad.stderr, (codec, damaged, bad.stderr)
        for damaged in (u_report.replace('T=1350,', 'T=1\x0050,', 1), source + '\r\n' + u_table):
            path.write_bytes(damaged.encode(codec))
            bad = invoke(path)
            assert bad.returncode == 2 and not bad.stdout and b'NUL' in bad.stderr, (codec, bad.stderr)

    # Missing leading digits in SI tables. Keep the echoed input only,
    # even when adjacent U and k" values were both damaged in DOSBox.
    def damaged_si_row(p, v, h, u, k):
        printed = f'      P={p:<13}T=1000         V={v:<13}S=2.34496      I={h:<9}'
        damaged_u = '      U=' + ('\0'+u).ljust(13) + energy[21:]
        damaged_k = '     k"=' + ('\0'+k).ljust(13) + ratio[21:]
        assert len(printed) == len(damaged_u) == len(damaged_k) == 77
        return '\r\n'.join((heading, printed, damaged_u, damaged_k))

    samples = [
        damaged_si_row('1.57062', '0.02', '1111.41', '080', '.274e+17'),
        damaged_si_row('0.0317071', '0.01', '5.71175', '.39467', '0.31e+16'),
        damaged_si_row('0.338363', '0.01', '794.433', '91.05', '16.52'),
        damaged_si_row('0.1', '2.01057', '227.693', '6.6347', '0.705'),
        damaged_si_row('0.1', '2.01057', '227.693', '6.6347', '.354'),
        damaged_si_row('0.1', '2.01057', '227.693', '6.6347', '9.7864'),
        damaged_si_row('0.1', '2.01057', '227.693', '6.6347', '4.4932').replace('-0.234567', '-0.117e+6'),
    ]
    broken = [
        samples[0].replace('080', '081'), samples[0].replace('080', '   '),
        samples[-1].replace('-0.117e+6', '-0.117e+X'),
        samples[0].replace('.274e+17', '        '), samples[0].replace('.274e+17', '.274e+1X'),
        samples[0].replace('.274e+17', '.274e 17'), samples[0].replace('Lt=', 'Xt='),
        samples[1].replace('V=', 'X='), samples[1].replace('Cp=', 'Xp='),
        samples[1].replace('.39467', '.39477'), samples[2].replace('91.05', '91.06'),
        u_table.replace('1493.82', '1493.92'),
        # Cancellation in I-PV leaves several possible leading digits.
        damaged_si_row('1000', '1', '1000005', '.39467', '0.705'),
    ]
    for codec in ('cp866', 'utf8'):
        path.write_bytes(frame([source], '\r\n'.join(samples)).encode(codec))
        restored = parsed(invoke(path, '--dos-report-input'), 0)
        assert restored == parsed(invoke(path), 0)
        assert restored['points'] == expected['points'] and '\0' not in restored['input']['source_text']
        for damaged in broken:
            path.write_bytes(frame([source], damaged).encode(codec))
            bad = invoke(path, '--dos-report-input')
            assert bad.returncode == 2 and not bad.stdout and b'NUL' in bad.stderr, (codec, damaged, bad.stderr)

    # Original DOSBox rows. Min130 and PrT0 lost the minus sign of U in
    # different units. Only the echoed input, not these values, is recalculated.
    te_heading = ' '*18 + 'Характеристики равновесия - техн' + ' '*21
    si_mineral = '\r\n'.join((heading,
        '      P=0.5729e-6    T=2000         V=1            S=2.89474      I=-13352.3 ',
        '      U=\x0013352.3     M=7.10767     Cp=1.44754      k=1          Cp"=-0.10e+13'))
    te_salt = '\r\n'.join((te_heading,
        '      P=1.33512      T=1800         V=1            S=1.02558      I=-847.812 ',
        '      U=\x00879.105     M=15.4357     Cp=0.207779     k=1.09131    Cp"=-0.10e+17'))
    # PrT6 has adjacent NULs in U and an exponential k". PrT18 and PrT23
    # print Mu in exponential notation next to a damaged k" or Z field.
    te_cu_ni = '\r\n'.join((te_heading,
        '      P=0.0547568    T=2300         V=1            S=0.416389     I=335.253  ',
        '      U=\x0033.97       M=16.3569     Cp=0.139585     k=1.00401    Cp"=-0.19e+16',
        '     k"=\x000.69e+16    A=54.4553     Mu=0.0000106   Lt=0.0454782  Lt"=-0.935431'))
    te_si_ar = '\r\n'.join((te_heading,
        '      P=1.01972      T=3500         V=8.84076      S=1.77148      I=3968.49  ',
        '      U=3757.19      M=30.3793     Cp=0.191473     k=1.46049    Cp"=1.18049  ',
        '     k"=\x00.35462      A=1034.77     Mu=0.7062e-5   Lt=0.0700586  Lt"=-0.088362'))
    te_z = '\r\n'.join((te_heading,
        '      P=0.879608     T=600          V=1            S=0.77753      I=-52.7498 ',
        '      U=-73.3664     M=19.4521     Cp=0.123777     k=1.38428    Cp"=0.123777 ',
        '     k"=1.38428      A=345.55      Mu=0.3805e-5   Lt=0.0250573  Lt"=0.0250573',
        '     MM=51.4084   Cp.г=0.124361   k.г=1.6667    MM.г=39.948     R.г=21.224   ',
        '      Z=\x00.30927     Пл=0           Bm=-0.20e-16',
        '                  Содержание компонентов - мoль/кг             '))

    # SI nozzle exit rows from Frex. Mu occupies nine columns beside
    # a damaged k" in either fixed or scientific notation.
    si_exit = ' '*18 + 'Характеристики равновесия - СИ       (выx.ceчeниe)   '
    si_frex = '\r\n'.join((si_exit,
        '      P=0.0129092    T=534.669      V=13.154       S=7.54833      I=4473.9   ',
        '      U=4304.09      M=39.1016     Cp=0.897154     k=1.54801    Cp"=0.332e+19',
        '     k"=\x00.198e+17    A=427.601     Mu=0.9169e-5   Lt=0.0121786  Lt"=-0.03036 '))
    si_frex_fixed = '\r\n'.join((si_exit,
        '      P=0.0150083    T=555.043      V=12.3484      S=7.71198      I=4662.52  ',
        '      U=4477.18      M=40.159      Cp=0.89195      k=1.59836    Cp"=6.40544  ',
        '     k"=\x00.25448      A=467.233     Mu=0.9466e-5   Lt=0.0126418  Lt"=-0.018581'))
    si_frex_small = si_frex.replace('\x00.198e+17', '\x000.21e+17').replace('-0.03036 ', '-0.497e-4')
    bad_frex = (si_frex_small.replace('0.497e-4', '0.497e-X'),
                si_frex.replace('0.9169e-5', '0.9169e-X'),
                si_frex.replace('0.9169e-5', '0.9169e+5'),
                si_frex.replace('0.9169e-5', '0.9169e- '),
                si_frex.replace('Lt=', 'Xt='),
                si_frex_fixed.replace('.25448', '      '),
                si_frex_fixed.replace('0.9466', '0.9\x0066'),
                si_frex_fixed.replace('выx.', 'выX.'))
    # A nozzle exit can have a rounded V that puts I-PV outside the
    # last printed digit of U. The gas and nozzle fields are complete.
    si_vapor = '\r\n'.join((si_exit,
        '      P=0.1          T=1156.81      V=3.62793      S=7.54833      I=4982.54  ',
        '      U=\x00619.73      M=39.3194     Cp=0.906049     k=1.52939    Cp"=-0.21e+18',
        '     k"=-0.75e+16    A=657.558     Mu=0.0000198   Lt=0.0264323  Lt"=0.000395 ',
        '     MM=25.4328   Cp.г=0.892106   k.г=1.57475   MM.г=25.5364    R.г=325.6    ',
        '      Z=0.0367856   Пл=0           Bm=0            n=1.27242      W=768.325  ',
        '    W/A=1.16845   F/F*=1.02405     F"=0.0047219 Iудп=126.505  ',
        '                  Содержание компонентов - мoль/кг             '))
    si_both = si_vapor.replace('-0.75e+16', '\x000.75e+16')
    si_throat = (si_vapor.replace('выx.', 'кp.').replace('1.02405', '1      ')
                 .replace('126.505  ', '126.505      B=33.6997  '))
    bad_vapor = tuple(si_vapor.replace(a, b) for a, b in (
        ('0.75e+16', '0.75e+X6'), ('0.75e+16', '0.75e 16'),
        ('619.73', '619.83'), ('V=3.62793', 'V=3.62893'), ('325.6', '325.8'),
        ('0.0367856', '0.0377856'), (' n=', ' x='), ('W=', 'V='),
        ('768.325', '768.825'), ('1.16845', '1.16945'), ('1.02405', '1.02X05'),
        ('0.0047219', '0.0047229'), ('0.0047219', '0.004721 '), ('Iудп=', 'IудX='),
        ('выx.', 'кp.'), ('мoль/кг', 'моль/кг'), ('Mu=', 'Xu='))) + (
        si_vapor.replace('1.02405', '0.02405'),
        si_both.replace('0.75e+16', '0.75e+X6'),
        si_both.replace('619.73', '619.83'),
        si_throat.replace('B=33.6997', 'B=33.X997'),
        # Even when W times the area agrees, the liquid fraction must agree too.
        si_vapor.replace('3.62793', '3.62693').replace('0.0047219', '0.0047206'))
    bad_si = (si_mineral.replace('\x0013352.3', '\x0013353.3'),
              si_mineral.replace(heading, 'Примечание'),
              si_mineral.replace('0.5729e-6', '0.5729e-X'),
              si_mineral.replace('13352.3     M=', '13352.3    M='),
              si_mineral.replace('Cp=1.44754', 'Cp=1.44\x0054'))
    bad_te = (te_salt.replace('\x00879.105', '\x00880.105'),
              te_salt.replace('техн', 'техх'),
              te_salt.replace('1.33512  ', '1.33512 '),
              te_salt.replace('M=', 'X='),
              te_cu_ni.replace('\x0033.97', '\x0034.97'),
              te_cu_ni.replace('0.69e+16', '0.69e+1X'),
              te_cu_ni.replace('0.69e+16', '0.69e 16'),
              te_cu_ni[:-1],
              te_si_ar.replace('0.7062e-5', '0.7062e-X'),
              te_si_ar.replace('0.7062e-5', '0.7062e+5'),
              te_si_ar.replace('Lt=', 'Xt='),
              te_z.replace('0.3805e-5', '0.3805e- '),
              te_z.replace('Пл=', 'XX='),
              te_z.replace('мoль/кг', 'моль/кг'))
    for echo, output, damaged_rows in (
        (source, si_mineral, bad_si),
        (source, '\r\n'.join((si_frex, si_frex_fixed, si_frex_small)), bad_frex),
        (source, '\r\n'.join((si_vapor, si_throat, si_both)), bad_vapor),
        (source.replace('PrSI', 'PrTE'), '\r\n'.join((te_salt, te_cu_ni, te_si_ar, te_z)), bad_te),
    ):
        original = parsed(job(echo), 0)
        for codec in ('cp866', 'utf8'):
            path.write_bytes(frame([echo], output).encode(codec))
            restored = parsed(invoke(path, '--dos-report-input'), 0)
            assert restored == parsed(invoke(path), 0)
            assert restored['input']['encoding'] == codec and restored['input']['source_text'].strip() == echo
            assert restored['points'] == original['points']
            for damaged in damaged_rows:
                path.write_bytes(frame([echo], damaged).encode(codec))
                bad = invoke(path, '--dos-report-input')
                assert bad.returncode == 2 and not bad.stdout and b'NUL' in bad.stderr, (codec, damaged, bad.stderr)

    # U can also have four digits and two decimals after the lost character.
    u_wide = energy.replace('12345.7 ', '\x004321.76').replace('2.34567  ', '-0.89e+15')
    p_wide = pressure.replace('I=12345.6 ', 'I=-3951.39')
    assert len(u_wide) == len(p_wide) == 77 and u_wide.index('M=') == 21
    wide_table = '\r\n'.join((heading, p_wide, u_wide, ratio.replace('\0', '1')))
    wide_report = frame([source], wide_table + '\r\n' + wide_table.replace('1350', '1450'))
    for codec in ('cp866', 'utf8'):
        path.write_bytes(wide_report.encode(codec))
        restored = parsed(invoke(path, '--dos-report-input'), 0)
        assert restored == parsed(invoke(path), 0)
        assert restored['points'] == expected['points'] and '\0' not in restored['input']['source_text']
        for damaged in (wide_table.replace('\x004321.76', '\x00432.176'),
                        wide_table.replace('\x004321.76 ', '\x004321.765'),
                        wide_table.replace('\x004321.76 ', '\x004321.76\t'),
                        wide_table.replace('4321.76', '4321.96'),
                        wide_table.replace('M=', 'X='), wide_table.replace('I=', 'X=')):
            path.write_bytes(frame([source], damaged).encode(codec))
            bad = invoke(path, '--dos-report-input')
            assert bad.returncode == 2 and not bad.stdout and b'NUL' in bad.stderr, (codec, damaged, bad.stderr)

    named_ordinary = '<Noion>VAR=INCOMP Исходные данные,P=.1,T=1000,[He]=1;'
    named = parsed(job(box_top+'\n'+named_ordinary+'\n'+box_bottom+'\n'+result_tail, '--dos-report-input'), 0)
    assert named['points'] == parsed(job(named_ordinary), 0)['points']

    # Original DOS prints the whole input line, while processing its first job only.
    for ordinary in ('<Noion>P=.1,T=1000,(100%H2O);', 'P=.1,T=3000,[He]=1;'):
        expected = parsed(job(ordinary), 0)
        next_job = '<Noion>P=.2,T=1500,[Ar]=1;'
        warning = 'Задание заканчивается первой точкой с запятой.'
        for codec in ('cp866', 'utf8'):
            for suffix in (' примечание; ещё текст', next_job, '\r\n'+next_job, '   '):
                path.write_bytes((ordinary+suffix).encode(codec))
                raw = parsed(invoke(path), 0)
                assert raw['points'] == expected['points']
                assert raw['input']['source_text'] == (ordinary if suffix.strip() else ordinary+suffix)
                assert sum(warning in w for w in raw['warnings']) == bool(suffix.strip())
                # DOS did not echo subsequent physical lines into the report frame.
                echoed = ordinary+suffix.split('\r\n')[0]
                report = '\r\n'.join((box_top, echoed, box_bottom, result_tail))
                path.write_bytes(report.encode(codec))
                restored = parsed(invoke(path, '--dos-report-input'), 0)
                assert restored == parsed(invoke(path), 0)
                assert restored['points'] == expected['points']
                assert restored['input']['source_text'] == ordinary
                assert sum(warning in w for w in restored['warnings']) == bool(echoed[len(ordinary):].strip())
        assert job(ordinary.replace('T=', 'T=?')+next_job).returncode == 2
        assert job('\n'.join((box_top, ordinary+' текст;', result_tail)), '--dos-report-input').returncode == 2

    # ASTRA echoes a same-line suffix even when it follows a DOS EOF marker.
    # Replaying the frame and the input should yield only the first job.
    def check_ordinary_tail(doc, clean, expected, eof):
        assert doc["status"] == "complete" and doc["points"] == expected["points"]
        assert doc["input"]["source_text"].lstrip(" ") == clean
        assert sum("первой точкой с запятой" in w for w in doc["warnings"]) == int(not eof)
        assert sum("Ctrl+Z" in w for w in doc["warnings"]) == int(eof)

    for state in ("P=.1,T=1000", "V=1,T=1000", "P=.1,I=2200", "V=1,U=1000", "P=.1,S=11.6", "V=1,S=10.65"):
        clean = f"<Noion>VAR=Смесь,{state},(20%He),(80%Ar);"
        expected = parsed(job(clean), 0)
        for codec in ("cp866", "utf8"):
            for suffix in (" проба 2", "\x1aignored"):
                eof = suffix.startswith("\x1a")
                path.write_bytes((clean + suffix).encode(codec))
                check_ordinary_tail(parsed(invoke(path), 0), clean, expected, eof)
                frame_path.write_bytes(frame([clean + suffix], result_tail).encode(codec))
                auto = parsed(invoke(frame_path), 0)
                assert auto == parsed(invoke(frame_path, "--dos-report-input"), 0)
                assert auto["input"]["encoding"] == codec
                check_ordinary_tail(auto, clean, expected, eof)

    for clean in ("<Noion>I=2000,2400,P=.1,.2,(20%He[2300]),(80%Ar[2200]);",
                  "<Noion>V=1,U=800,1300,(20%He[1100]),(80%Ar[1000]);"):
        expected = parsed(job(clean), 0)
        for suffix in (" note", "\x1aignored"):
            path.write_bytes((clean + suffix).encode("ascii"))
            check_ordinary_tail(parsed(invoke(path), 0), clean, expected, suffix.startswith("\x1a"))

    for clean in ("<Ion>V=1,T=1000,[He]=1,DEL=Ar;",
                  "<Noion<Frex>P=.2,T=2000,PA=.1,.05,(100%N2);",
                  "<Noion<NoSol>P=.1,T=1200,(40%K),(60%Na);",
                  "<Noion>P=.1,T=2000,FUEL=(H2),OX=(O2),ALPHA=1;",
                  "<Noion<Shock>P=.1,V=2.5,I=600,PS=.3,(100%N2);"):
        expected=parsed(job(clean),0)
        for suffix in ("extra","\r\nCALCULATION NOTES"," Примечание;"):
            check_ordinary_tail(parsed(job(clean+suffix),0),clean,expected,False)
        path.write_bytes(frame([clean+" примечание"],result_tail).encode("cp866"))
        check_ordinary_tail(parsed(invoke(path,"--dos-report-input"),0),clean,expected,False)
        assert job(clean+"\x00tail").returncode==2
        assert job(clean+"\x1atail").returncode==2

    complete = "<Noion>V=1,T=1000,[He]=1;"
    catalog = catalog_echo("<Noion<Incomp>", "P=.1,T=1000,[He]=1;",
                           ["He,300,2000,40,5,0,0,0,0,0,0;"], "END", result_tail)
    for damaged in (
        frame([complete[:-1] + "\x1aignored"]),
        frame([complete[:-1] + "\x1a;"]),
        frame([complete + "\x00ignored"]),
        border + "\r\n" + complete + "\x1aignored",
        "\x1aignored\r\n" + frame([complete]),
        frame([complete], "\x1aignored\r\n" + result_tail),
        frame([complete], result_tail.replace("T=3999", "T=39\x1a99")),
        catalog.replace("[He]=1;", "[He]=1;\x1aignored"),
        catalog.replace("He,300", "He,3\x1a00"),
    ):
        for codec in ("cp866", "utf8"):
            frame_path.write_bytes(damaged.encode(codec))
            for mode in ((), ("--dos-report-input",)):
                bad = invoke(frame_path, *mode)
                assert bad.returncode == 2 and not bad.stdout and bad.stderr, (codec, damaged, mode)

    # The original DOS program evaluated the same Be state with a wrapped row,
    # two records on one physical line, and ENDEND on the last record line.
    low = 'Be,298,4000,40,5,0,0,0,0,0,0;'
    high = 'Be,4000,9000,60,7,0,0,0,0,0,0;'
    for mode, element, lines, marker, dos_h, dos_s in (
        ('Inbibl', 'Be', ['Be,298,4000,40,', '5,0,0,0,0,0,0;', high], 'ENDEND', 1664.41, 4.32526),
        ('Inbibl', 'Be', [low + high], 'ENDEND', 1664.41, 4.32526),
        ('Inbibl', 'Be', [low + 'ENDEND'], '', 1664.41, 4.32526),
        ('Incomp', 'Ar', ['Ar,298,4000,40,', '5,0,0,0,0,0,0;'], 'END', 375.488, .975771),
    ):
        conditions = f'P=.101325,T=3000,[{element}]=1;'
        directives = f'<Noion<{mode}<PrTE>'
        echo = catalog_echo(directives, conditions, lines, marker, result_tail)
        restored = parsed(job(echo, '--dos-report-input'), 3)
        raw = parsed(job('\n'.join([directives, conditions, *lines, marker])), 3)
        assert restored['points'] == raw['points'] and restored['thermodynamic_data'] == raw['thermodynamic_data']
        props = restored['points'][0]['result']['properties']
        assert abs(props['enthalpy_J']/4184 - dos_h) < .006
        assert abs(props['entropy_J_per_K']/4184 - dos_s) < .00002

    # DOS ignored the low record printed on the same line as the main ';'
    # inside the frame. Treating every displayed record as effective would
    # reproduce another job: the two original runs reported 2330.18 vs 1664.41.
    ambiguous = catalog_echo('<Noion<Inbibl<PrTE>', 'P=.101325,T=3000,[Be]=1;'+low,
                             [high], 'ENDEND', result_tail)
    rejected = job(ambiguous, '--dos-report-input')
    assert rejected.returncode == 2 and not rejected.stdout and b'after main semicolon inside ASTRA report frame' in rejected.stderr

    def be_series(conditions, rows=(be_low, be_high), directive='', *args):
        source = f'<Noion<Inbibl{directive}>{conditions},[Be]=1;' + ''.join(rows) + 'ENDEND'
        return parsed(job(source, *args), 3)

    # Original DOSBox run from docs/research/dos-astra-thermo.md, including
    # the shared 4000 K endpoint. The original printed I and S on a 1 kg basis.
    captures = [(298.15, 3611.51, 3.61161), (3999, 5674.83, 5.04892),
                (4000, 5675.43, 5.04907), (4001, -11472.6, 5.05119)]
    series = be_series('P=.101325,T=298.15,3999,4000,4001', (be_low, be_high), '<Contr<PrTE')
    assert series['status'] == 'partial' and 'astra_intervals' not in series['thermodynamic_data']
    assert len(series['points']) == len(captures)
    for i, (point, (t, enthalpy, entropy)) in enumerate(zip(series['points'], captures)):
        assert (point['index'], point['parameter'], point['value']) == (i, 'T', t)
        assert point['status'] == 'ok' and point['candidates'] == ['Be']
        assert point['element_moles'] == {'Be': series['input']['element_moles']['Be']}
        assert [row['active'] for row in point['astra_intervals']] == [t <= 4000, t > 4000]
        state = point['result']
        assert state['temperature_K'] == t and state['pressure_Pa'] == 101325
        assert abs(state['species'][0]['amount_mol'] - 110.961) < 0.0005
        assert abs(state['properties']['enthalpy_J'] / 4184 - enthalpy) < 0.05
        assert abs(state['properties']['entropy_J_per_K'] / 4184 - entropy) < 0.00002

    pressures = [.2, .1]
    temps = [4001, 3999, 4000]
    # DOSBox pt and tp reports agree on these entropies to within 0.00001.
    printed_entropy = {(.2,4001):4.90124, (.2,3999):4.89898, (.2,4000):4.89913,
                       (.1,4001):5.05408, (.1,3999):5.05182, (.1,4000):5.05197}
    for spec, expected, directive in (
        ('P=.2,.1,T=4001,3999,4000', [(p,t) for p in pressures for t in temps], '<List'),
        ('T=4001,3999,4000,P=.2,.1', [(p,t) for t in temps for p in pressures], ''),
        ('P=.2,.1,T=4001,-1,3999', [(p,t) for p in pressures for t in (4001,4000,3999)], '<Step'),
    ):
        grid = be_series(spec, (be_low, be_high), directive, '--candidates', 'Be')
        assert [p['parameters'] for p in grid['points']] == [{'P':p,'T':t} for p,t in expected]
        for point, (p,t) in zip(grid['points'], expected):
            single = be_series(f'P={p},T={t}')
            assert point['result'] == single['points'][0]['result']
            assert grid['input']['element_moles'] == single['input']['element_moles']
            assert point['astra_intervals'] == single['thermodynamic_data']['astra_intervals']
            assert abs(point['result']['properties']['entropy_J_per_K'] / 4184 - printed_entropy[p,t]) < 0.00002

    pressure_only = be_series('P=2,1,T=4000', (be_low, be_high), '<InTE')['points']
    assert [p['parameter'] for p in pressure_only] == ['P','P']
    assert all(abs(p['value'] - value) < 1e-12 for p, value in zip(pressure_only, [.196133, .0980665]))
    assert [p['result']['pressure_Pa'] for p in pressure_only] == [196133, 98066.5]
    pressure_axis = ','.join(str(i) for i in range(1,17))
    temp_axis = ','.join(str(i) for i in range(300,316))
    largest = be_series(f'P={pressure_axis},T={temp_axis}')['points']
    assert len(largest) == 256 and all(p['status'] == 'ok' for p in largest)
    assert largest[-1]['parameters'] == {'P':16,'T':315}
    oversized = job(f'<Noion<Inbibl>P={pressure_axis},17,T={temp_axis},[Be]=1;{be_low}ENDEND')
    assert oversized.returncode == 2 and b'too many' in oversized.stderr

    # The gap only affects the second point. Check recovery against a standalone run.
    split_ranges = (be_low.replace('298,4000','298,3999'), be_high.replace('4000,12000','4001,12000'))
    gap_series = be_series('P=.101325,T=3999,4000,4001', split_ranges)
    pts = gap_series['points']
    assert [p['value'] for p in pts] == [3999,4000,4001]
    assert pts[0]['status'] == 'ok' and pts[1]['status'] == 'error'
    assert 'outside' in pts[1]['error'] and 'result' not in pts[1]
    assert [row['active'] for row in pts[1]['astra_intervals']] == [False,False]
    assert "При 4000 К нет данных для Be" in pts[1]['error']
    missing_ranges="Ближайшие интервалы 298–3999 К и 4001–12000 К"
    assert missing_ranges in pts[1]['error']
    # Preserve the last digit, even when the rejected temperature is
    # immediately adjacent to a valid endpoint. Source order is immaterial.
    for value,detail in (("3999.0000000000005",missing_ranges),
                         ("297","Ближайший интервал 298–3999 К"),
                         ("12001","Ближайший интервал 4001–12000 К")):
        denied=job(f"<Noion<Inbibl>P=.1,T={value},[Be]=1;"+''.join(reversed(split_ranges))+"ENDEND")
        message=denied.stderr.decode("utf8")
        assert denied.returncode==2 and f"При {value} К нет данных для Be" in message and detail in message
    assert pts[2]['status'] == 'ok' and pts[2]['candidates'] == ['Be']
    assert all(point['element_moles'] == {'Be': gap_series['input']['element_moles']['Be']} for point in pts)
    assert pts[2]['result'] == be_series('P=.101325,T=4001', split_ranges)['points'][0]['result']
    text_report = job(gap_series['input']['source_text'], '--dos-output')
    assert text_report.returncode == 3
    header, first, missing, resumed = re.split(r'Точка [1-3]\b', text_report.stdout.decode('utf-8'))
    assert 'Inbibl: Be,' not in header and first.count('Inbibl: Be,') == 2
    assert missing.count('Inbibl: Be,') == 2 and 'outside' in missing and missing_ranges in missing
    assert 'Точка пропущена' not in resumed and resumed.count('Inbibl: Be,') == 2

    # A missing fit at the start or in the middle must not poison the next
    # temperature. The second composition has no hydrogen, even on failure.
    for command in ("Inbibl", "Incomp"):
        for axis in ("P=.1", "V=1"):
            series = (f"<Noion<PrFull<{command}>{axis},T={{temps}},"
                      "(N0%H2),(90%O2),N0=10,0,20;"
                      "H2,300,6000,35,5,0,0,0,0,0,0;"
                      "O2,300,6000,35,5,0,0,0,0,0,0;ENDEND")
            points = parsed(job(series.format(temps="6500,3000,250,1000")), 3)["points"]
            assert [p["status"] for p in points] == ["error", "ok", "error", "ok"] * 3
            for offset, temp in ((0, 6500), (2, 250)):
                for p, gas in zip(points[offset::4], ("H2", "O2", "H2")):
                    assert "result" not in p and f"При {temp} К нет данных для {gas}." in p["error"]
            for offset, temp in ((1, 3000), (3, 1000)):
                reference = parsed(job(series.format(temps=temp)), 3)["points"]
                assert [p["candidates"] for p in reference] == [["H2", "O2"], ["O2"], ["H2", "O2"]]
                for p, ref in zip(points[offset::4], reference):
                    assert p["candidates"] == ref["candidates"] and p["result"] == ref["result"]

    # An artificial argon dimer has a gap between its two intervals at 1400 K.
    # In the gap the known monomer also falls back to its base catalog entry.
    ar_rows = ('Ar,300,1200,40,5,0,0,0,0,0,0;'
               'Ar2,300,1200,60,7,0,0,0,0,0,2000;'
               'Ar2,1600,2000,60,7,0,0,0,0,0,2000;')
    ar_template = '<Noion<Incomp>P=.1,T={},[Ar]=1;' + ar_rows + 'END'
    overlay_series = parsed(job(ar_template.format('1000,1100,1400')), 3)
    assert 'astra_overlays' not in overlay_series['thermodynamic_data']
    assert 'astra_overlay' not in overlay_series['thermodynamic_data']
    assert len(overlay_series['points']) == 3
    for point, t in zip(overlay_series['points'], (1000,1100,1400)):
        single = parsed(job(ar_template.format(t)), 3)
        assert point['status'] == 'ok' and point['result'] == single['points'][0]['result']
        assert point['astra_overlays'] == single['thermodynamic_data']['astra_overlays']
        assert point['candidates'] == single['points'][0]['candidates']
        assert ('Ar2' in point['candidates']) == (t <= 1200)
    fallback = parsed(job('<Noion>P=.1,T=1400,[Ar]=1;'), 0)
    assert overlay_series['points'][2]['result'] == fallback['points'][0]['result']
    explicit = parsed(job(ar_template.format('1000,1100,1400'), '--candidates', 'Ar,Ar2'), 3)['points']
    assert [p['status'] for p in explicit] == ['ok', 'ok', 'error']
    assert 'Ar2' in explicit[2]['error'] and 'result' not in explicit[2]
    assert [p['result'] for p in explicit[:2]] == [p['result'] for p in overlay_series['points'][:2]]
    invalid_name = job(ar_template.format('1000,1400,1100'), '--candidates', 'MissingSpecies')
    assert invalid_name.returncode == 2 and b'MissingSpecies' in invalid_name.stderr and not invalid_name.stdout

    # Explicit N inventories select species and polynomials independently at
    # each point. Compare with a separately parsed job using literal percentages.
    n_records = ('He,300,2000,40,5,0,0,0,0,0,0;\n'
                 'Xe2,300,1200,54,6,0,0,0,0,0,1000;\n'
                 'Xe2,1200,2000,60,8,0,0,0,0,0,2000;\n')
    for mode, marker, ratios, pressures, temps in (
        ('Incomp', 'END', (40,), (.1,), (1000,)),
        ('Inbibl', 'ENDEND', (40, 70), (.1,), (1000,)),
        ('Incomp', 'END', (40,), (.1,), (1500, 1000)),
        ('Incomp', 'ENDEND', (40, 70), (.1,), (1500, 1000)),
        ('Inbibl', 'ENDEND', (40,), (.2, .1), (1000, 1500)),
        ('Incomp', 'END', (40, 70), (.2, .1), (1000, 1500)),
    ):
        prefix = f'<Noion<{mode}>'
        states = 'P='+','.join(map(str, pressures))+',T='+','.join(map(str, temps))
        variables = ('(N0%He),(N1%Xe),N0='+','.join(map(str, ratios))+
                     ',N1='+','.join(str(100-he) for he in ratios))
        source = prefix+states+','+variables+';\n'+n_records+marker
        doc = parsed(job(source), 3)
        assert ''.join(doc['input']['source_text'].split()) == ''.join(source.split())
        assert doc['input']['composition_varies_by_point'] == (len(ratios) > 1)
        key = 'astra_overlays' if marker == 'END' else 'astra_intervals'
        kind = 'mixed_pinned_nasa_astra_unverified' if marker == 'END' else 'user_supplied_astra_unverified'
        assert doc['thermodynamic_data']['kind'] == kind and key not in doc['thermodynamic_data']
        expected = [(he, p, t) for he in ratios for p in pressures for t in temps]
        assert len(doc['points']) == len(expected)
        for point, (he, p, t) in zip(doc['points'], expected):
            fixed = parsed(job(f'{prefix}P={p},T={t},({he}%He),({100-he}%Xe);\n'+n_records+marker), 3)
            one = fixed['points'][0]
            assert point['status'] == 'ok' and point['candidates'] == one['candidates']
            assert point['result'] == one['result']
            assert ('Xe' in point['candidates']) == (marker == 'END')
            assert point['composition']['variables'] == {'N0': he, 'N1': 100-he}
            inventory = point['composition']['element_moles']
            assert point['element_moles'] == inventory and set(inventory) == {'He', 'Xe'}
            assert abs(inventory['He'] - 10*he/4.002602) < 1e-8
            assert abs(inventory['Xe'] - 10*(100-he)/131.293) < 1e-8
            amounts = {s['name']:s['amount_mol'] for s in point['result']['species']}
            assert abs(amounts['He'] - inventory['He']) < 1e-8
            assert abs(amounts.get('Xe', 0) + 2*amounts['Xe2'] - inventory['Xe']) < 1e-8
            assert [r['active'] for r in point[key]] == [True, t<1200, t>1200]
            if len(pressures) > 1:
                assert point['parameters'] == {'P': p, 'T': t}
            elif len(temps) > 1:
                assert point['parameter'] == 'T' and point['value'] == t
            else:
                assert point['parameter'] is None and point['value'] is None

    # Ethermo permits a zero fraction in a positive-sum mixture. An unrelated
    # Ar interval does not stop pure He; the next mixture actually needs Ar.
    records = ('He,300,2000,40,5,0,0,0,0,0,0;\n'
               'Ar,300,1200,50,5,0,0,0,0,0,0;\n'
               'Ar,1600,2000,60,6,0,0,0,0,0,0;\n')
    source = '<Noion<Inbibl>P=.1,T=1000,1400,1800,(N0%He),(N1%Ar),N0=100,40,N1=0,60;\n'+records+'ENDEND'
    points = parsed(job(source), 3)['points']
    assert [pt['status'] for pt in points] == ['ok','ok','ok','ok','error','ok']
    for point in points[:3]:
        assert point['candidates'] == ['He'] and set(point['element_moles']) == {'He'}
        assert [r['species'] for r in point['astra_intervals']] == ['He']
    assert all(set(p['element_moles']) == {'He', 'Ar'} for p in points[3:])
    assert [r['active'] for r in points[4]['astra_intervals']] == [True, False, False]
    assert 'Ar' in points[4]['error'] and 'result' not in points[4]
    assert set(points[5]['candidates']) == {'He', 'Ar'}

    he_only = records.splitlines()[0] + '\n'
    for temps in ('1400', '1000,1400,1800'):
        source = f'<Noion<Inbibl>P=.1,T={temps},[He]=1;\n'
        base = parsed(job(source+he_only+'ENDEND'), 3)
        with_unused_ar = parsed(job(source+records+'ENDEND'), 3)
        assert len(base['points']) == len(temps.split(','))
        for expected, actual in zip(base['points'], with_unused_ar['points']):
            assert actual['status'] == 'ok' and actual['candidates'] == ['He']
            assert actual['result'] == expected['result']
            assert all(row['species'] == 'He' for row in actual.get('astra_intervals', []))

    no_argon = '<Noion<Incomp>P=.1,T=1000,(N0%He),(N1%Ar),N0=100,40,N1=0,60;\n'+he_only+'ENDEND'
    incomplete = parsed(job(no_argon), 3)['points']
    assert [pt['status'] for pt in incomplete] == ['ok', 'error']
    assert incomplete[1]['error'] and 'result' not in incomplete[1]
    assert 'Ar' in incomplete[1]['element_moles'] and 'Ar' not in incomplete[1]['candidates']

    chosen = '<Noion<Incomp>P=.1,T=1000,(N0%He),(N1%Xe),N0=100,40,N1=0,60;\n'+n_records+'END'
    manual = parsed(job(chosen, '--candidates', 'He,Xe2'), 3)['points']
    assert [set(p['candidates']) for p in manual] == [{'He'}, {'He', 'Xe2'}]
    assert all(p['status'] == 'ok' for p in manual)
    unknown = job(chosen, '--candidates', 'He,MissingGas')
    assert unknown.returncode == 2 and b'MissingGas' in unknown.stderr and not unknown.stdout

    # The original DOS Incomp run used the same coefficients on argon.
    for ranges, enthalpy, entropy in (((be_low, be_high), 1280.36, 1.13906),
                                      ((be_high, be_low), -2588.32, 1.13950)):
        rows = [row.replace('Be,', 'Ar,') for row in ranges]
        source = '\n'.join(('<Noion<Incomp>P=.101325,T=4000,[Ar]=1;', *rows, 'END'))
        report = parsed(job(source), 3)
        assert report['points'][0]['candidates'] == ['Ar']
        props = report['points'][0]['result']['properties']
        assert abs(props['enthalpy_J'] / 4184 - enthalpy) < 0.015
        assert abs(props['entropy_J_per_K'] / 4184 - entropy) < 0.00001
        assert [(entry['kind'], entry['active']) for entry in
                report['thermodynamic_data']['astra_overlays']] == [('replace', True), ('inactive', False)]

    # Incomp replaces one pinned neutral gas only within the closed interval.
    def incomp(t):
        return (f'<Noion<Incomp>P=.1,T={t},[H]=2;\n'
                'H2,1000,2000,60,7,0,0,0,0,0,0;\nEND')
    for t,active in ((999,False),(1000,True),(1500,True),(2000,True),(2001,False)):
        overlay=parsed(job(incomp(t),'--candidates','H2'),3)
        meta=overlay['thermodynamic_data']
        assert overlay['status']=='partial' and overlay['points'][0]['status']=='ok'
        assert meta['kind']=='mixed_pinned_nasa_astra_unverified'
        assert meta['revision']=='2f79a647e85737742fb08a127da00d1ea1d069da' and meta['upstream_sha256']
        assert meta['astra_overlay']=={'species':'H2','minimum_K':1000,'maximum_K':2000,'active':active,'source_standard_pressure_Pa':101325,'user_data_verified':False}
        original=parsed(job(f'<Noion>P=.1,T={t},[H]=2;','--candidates','H2'),0)
        oh=overlay['points'][0]['result']['properties']['enthalpy_J']
        nh=original['points'][0]['result']['properties']['enthalpy_J']
        assert (abs(oh-nh)>1 if active else abs(oh-nh)<1e-7)
    for t,phrase in ((1500,'пользовательская запись применяется'),(999,'используется исходная запись NASA')):
        text_report=job(incomp(t),'--candidates','H2','--dos-output')
        assert text_report.returncode==3 and phrase in text_report.stdout.decode('utf-8')
    assert job(incomp(1500),'--candidates','C(gr)').returncode==2
    # A single K* entry replaces both solid and liquid Na in its interval.
    # At the two exterior temperatures compare against the original NASA fits.
    for axis in ("P=.1", "V=1"):
        feed = f"{axis},T=340,350,400,450,460,(50%Na),(50%Ar);"
        row = "\nK*Na,350,450,50,5,0,0,0,0,0,-20000;\nEND"
        source = "<Noion<Incomp>" + feed + row
        overlay = parsed(job(source), 3)
        original = parsed(job("<Noion>" + feed), 0)
        assert any("NASA" in w and "отлич" in w for w in overlay["warnings"])
        for i, (p, baseline) in enumerate(zip(overlay["points"], original["points"])):
            assert p["status"] == baseline["status"] == "ok" and p["incomp_base"] == "NASA9_pinned"
            assert [n for n in p["candidates"] if "(" in n] == ["Na(c)"]
            assert p["astra_overlays"][0]["active"] == (1 <= i <= 3)
            delta = abs(p["result"]["properties"]["enthalpy_J"] - baseline["result"]["properties"]["enthalpy_J"])
            if 1 <= i <= 3:
                assert delta > 1e5
            else:
                assert delta < 1e-6
        # With no K* row of its own, DEL and FIX still address all phases.
        neutral = "<Noion<Incomp>" + feed + "\nAr,300,6000,50,5,0,0,0,0,0,0;\nEND"
        for text in (source, neutral):
            removed = parsed(job(text.replace(";", ",DEL=K*Na;", 1)), 3)
            assigned = parsed(job(text.replace(";", ",FIX=K*Na-1;", 1)), 3)
            for p in removed["points"]:
                assert p["status"] == "ok" and not any("(" in n for n in p["candidates"])
            for p in assigned["points"]:
                assert p["status"] == "ok", p.get("error")
                assert [v["amount_mol"] for v in p["result"]["species"] if "(" in v["name"]] == [1]
        # A fixed condensate can change its NASA phase even if the only
        # supplied record replaces an unrelated gas. Invert the liquid point
        # with both product selection modes, keeping the phase in the report.
        for mode in ("Ion", "Noion"):
            text = (f"<{mode}<InSI<Incomp>{axis},T=340,500,(50%Na),(50%Ar),FIX=K*Na-1;"
                    "\nAr,300,6000,50,5,0,0,0,0,0,0;\nEND")
            solid, liquid = parsed(job(text), 3)["points"]
            assert solid["fixed_species"][0]["resolved"] == "Na(cr)"
            assert liquid["fixed_species"][0]["resolved"] == "Na(L)"
            energy = ("I", "enthalpy_J") if axis.startswith("P") else ("U", "internal_energy_J")
            for key, prop in (energy, ("S", "entropy_J_per_K")):
                target = liquid["result"]["properties"][prop] / 1000
                inverse = text.replace("T=340,500", f"{key}={target:.16g}")
                # Every phase of the bound condensate is removed. An empty
                # manual list must not turn into automatic product selection.
                for names in ("Na(cr)", "Na(L)", "Na(cr),Na(L)"):
                    failed, = parsed(job(inverse, "--candidates", names, "--t-min", "480",
                                         "--t-max", "520"), 3)["points"]
                    assert failed["status"] == "error" and "no free candidate" in failed["error"], failed
                for args in ((), ("--candidates", ",".join(liquid["candidates"]))):
                    restored, = parsed(job(inverse, *args, "--t-min", "480", "--t-max", "520"), 3)["points"]
                    assert restored["status"] == "ok", restored.get("error")
                    assert restored["fixed_species"] == liquid["fixed_species"]
                    state = restored["result"]
                    state = state.get("tp_result", state.get("tv_result", state))
                    assert abs(state["temperature_K"] - 500) < 1e-4
                    assert [(s["name"], s["amount_mol"]) for s in state["species"]
                            if "(" in s["name"]] == [("Na(L)", 1)]
    assert job(incomp(1500).replace('H2,1000','Unknown,1000')).returncode==2
    ionized_overlay = parsed(job(incomp(1500).replace('<Noion<Incomp>','<Ion<Incomp>')),3)
    assert ionized_overlay['input']['ionized']
    assert {'H2', 'H+', 'e-'} <= set(ionized_overlay['points'][0]['candidates'])
    extended_end = parsed(job(incomp(1500).replace('END','ENDEND')),3)
    assert extended_end['thermodynamic_data']['kind'] == 'user_supplied_astra_unverified'
    assert extended_end['points'][0]['candidates'] == ['H2']
    simple = parsed(job('Исходные данные\n'+incomp(1500),'--dos-report-input'),3)
    assert simple['points'] == parsed(job(incomp(1500)),3)['points']
    overlay_cp=incomp(1500).replace('P=.1','VAR=Проверка, P=.1')
    path.write_bytes(overlay_cp.encode('cp866'))
    cp=parsed(invoke(path,'--dos-encoding','cp866','--candidates','H2'),3)
    assert cp['input']['source_text']==overlay_cp and cp['thermodynamic_data']['astra_overlay']['active']

    # A range hint must leave both primary outcomes untouched, including the
    # error for the cooler point. Re-run just that point in the suggested range.
    hint_series = "<Noion>P=.1,I=7000,1000,(100%He);"
    default_run = parsed(job(hint_series), 3)
    hot, cold = default_run["points"]
    assert default_run["status"] == "partial" and default_run["thermodynamic_data"]["kind"] == "NASA9_pinned"
    assert hot["status"] == "ok" and "temperature_hint" not in hot
    assert cold["status"] == "error" and cold["error"] and not cold.get("result")
    hint = cold["temperature_hint"]
    assert hint["scope"] == "point"
    lo, hi = hint["range_K"]
    assert 0 < lo < hi and lo <= hint["temperature_K"] <= hi and hint["temperature_K"] < 1000
    assert hint["nasa_fallback"] is False
    retry = parsed(job("<Noion>P=.1,I=1000,(100%He);", "--t-min", str(lo), "--t-max", str(hi)), 0)["points"][0]
    assert retry["status"] == "ok" and "temperature_hint" not in retry
    assert abs(retry["result"]["tp_result"]["temperature_K"] - hint["temperature_K"]) < 1e-4
    text_hint = job(hint_series, "--dos-output")
    assert text_hint.returncode == 3 and text_hint.stdout.decode("utf-8").count("Проверенный интервал только для этой точки") == 1
    for lower in ("1000", "900"):
        bounds = ("--t-min", lower, "--t-max", "4000")
        manual = parsed(job(hint_series, *bounds), 3)["points"]
        assert [p["status"] for p in manual] == ["ok", "error"]
        assert all("temperature_hint" not in p for p in manual)
        if lower == "1000":
            assert manual[0]["result"] == hot["result"]
            assert "Проверенный интервал" not in job(hint_series, *bounds, "--dos-output").stdout.decode("utf-8")

    # A compatible condensed phase can change table inside the defaults.
    # A successful local rerun must stay a point-scoped hint on NASA.
    mx_feed = ",FUEL=(K1Na[-500]),OX=(O2Ar),ALPHA=.1,MX1=k*Na,k*K;"
    mx_series = "<Noion>P=.1,I=2382.08,2597.13" + mx_feed
    original = parsed(job(mx_series), 3)
    bounded = parsed(job(mx_series, "--t-min", "1000", "--t-max", "4000"), 3)
    assert len(original["points"]) == len(bounded["points"]) == 2
    assert any("Использовано заданное I" in w for w in original["warnings"])
    for p, fixed_bounds, h, expected in zip(original["points"], bounded["points"],
                                              (2382.08,2597.13), (1100.061,1208.487)):
        assert "temperature_hint" not in fixed_bounds and p["status"] == fixed_bounds["status"] == "error"
        assert p["error"] == fixed_bounds["error"] and not p.get("result")
        hint = p["temperature_hint"]
        assert hint["scope"] == "point" and not hint["nasa_fallback"]
        lo, hi = hint["range_K"]
        assert 1023 < lo < hint["temperature_K"] < hi < 1243 and abs(hint["temperature_K"]-expected)<.01
        one = parsed(job(f"<Noion>P=.1,I={h}" + mx_feed, "--t-min", str(lo), "--t-max", str(hi)), 0)
        assert one["points"][0]["result"]["tp_result"]["temperature_K"] == hint["temperature_K"]
    assert job(mx_series, "--dos-output").stdout.decode("utf-8").count("Проверенный интервал только для этой точки") == 2

    # The covered fit alone is insufficient if its endpoint phases differ.
    ion_mx = "<Ion>P=.1,I=3079.900658291854" + mx_feed
    whole_fit = parsed(job(ion_mx, "--t-min", "1406", "--t-max", "2199"), 3)["points"][0]
    assert "changes active phases" in whole_fit["error"] and "temperature_hint" not in whole_fit
    narrowed = parsed(job(ion_mx), 3)["points"][0]["temperature_hint"]
    lo, hi = narrowed["range_K"]
    assert 1405 < lo < 1650 < hi < 2200 and hi-lo < 793
    state = parsed(job(ion_mx, "--t-min", str(lo), "--t-max", str(hi)), 0)["points"][0]["result"]
    assert state["tp_result"]["temperature_K"] == narrowed["temperature_K"]
    assert abs(narrowed["temperature_K"] - 1650) < .001

    # NoSol with a gas-only mixture still needs a verified range for each
    # failed energy point. Keep the requested pressure and composition order.
    nosol_hint = "<Noion<NoSol>P=.2,.3,I=850,900,(50%Ar[850]),(50%He);"
    cold_series = parsed(job(nosol_hint), 3)["points"]
    explicit = parsed(job(nosol_hint, "--t-min", "1000", "--t-max", "4000"), 3)["points"]
    reference = parsed(job(nosol_hint, "--t-min", "300", "--t-max", "1000"), 0)["points"]
    assert len(cold_series) == len(explicit) == len(reference) == 4
    for original, bounded, solved in zip(cold_series, explicit, reference):
        assert original["status"] == bounded["status"] == "error" and "temperature_hint" not in bounded
        interval = original["temperature_hint"]
        assert interval["range_K"] == [300, 1000] and not interval["nasa_fallback"]
        assert abs(interval["temperature_K"] - solved["result"]["tp_result"]["temperature_K"]) < 1e-4

    # Initial density is a separate input property, not the equilibrium volume.
    dens_args=("--candidates", "N2,O2")
    energy_args=("--candidates","N2,O2","--t-min","300","--t-max","4000")
    for axis,condition in (("I","P=.1"),("U","V=1")):
        series=f"<Noion>{condition},{axis}=0,100,(50%N2[200]),(50%O2[400]);"
        single=f"<Noion>{condition},{axis}=300,(50%N2[200]),(50%O2[400]);"
        actual=parsed(job(series,*energy_args),0);one=parsed(job(single,*energy_args),0)
        assert actual["input"]["source_text"]==series and len(actual["points"])==1
        assert actual["input"]["component_energy_override"]=={"axis":axis,"unit":"kJ/kg","requested_values":[0,100],"effective_value":300}
        assert actual["points"][0]["value"] is None and actual["points"][0]["result"]==one["points"][0]["result"]
        target="target_enthalpy_J" if axis=="I" else "target_internal_energy_J"
        residual="enthalpy_residual_J" if axis=="I" else "internal_energy_residual_J"
        result=actual["points"][0]["result"]
        assert result[target]==300000 and abs(result[residual])<=1e-8*result["energy_scale_J"]
        incomplete_run=job(f"<Noion>{condition},{axis}=0,100,(50%N2[200]),(50%O2);",*energy_args)
        assert incomplete_run.returncode in (0,3)
        incomplete=parsed(incomplete_run,incomplete_run.returncode)
        assert len(incomplete["points"])==2 and [p["value"] for p in incomplete["points"]]==[0,100]
        assert "component_energy_override" not in incomplete["input"]
        te=series.replace("<Noion>","<Noion<InTE<PrTE>")
        te_doc=parsed(job(te,*energy_args),0)
        assert abs(te_doc["input"]["component_energy_override"]["requested_values"][1]-418.4)<1e-8
        assert abs(te_doc["input"]["component_energy_override"]["effective_value"]-1255.2)<1e-8
        report=job(te,*energy_args,"--dos-output")
        assert report.returncode==0 and f"Введённая серия {axis}, ккал/кг: 0 100" in report.stdout.decode('utf-8')
        assert f"Применено {axis}, ккал/кг = 300" in report.stdout.decode('utf-8')
        assert job(series.replace(f"{axis}=0,100",f"{axis}=0,1e308"),*energy_args).returncode==2
        step_source=series.replace("<Noion>","<Noion<Step>").replace(f"{axis}=0,100",f"{axis}=0,10,100")
        step_doc=parsed(job(step_source,*energy_args),0)
        assert step_doc["input"]["component_energy_override"]["requested_values"] == list(range(0,101,10))
        assert step_doc["points"]==one["points"]
        # DEL and FIX constrain products, independently of the energies
        # associated with the incoming N2 and O2 mass fractions.
        mix = "(N0%N2[360]),(N1%O2[600]),N0=20,50,N1=80,50"
        for modes, unit, divisor in (("PrSI<PrTE", "ккал/кг", 4.184), ("PrTE<PrSI", "кДж/кг", 1)):
            printed = job(f"<Noion<{modes}>{condition},{axis}=0,{mix};", *energy_args, "--dos-output")
            assert printed.returncode == 0, printed.stderr
            values = re.findall(rf"^{axis}, {unit} = (\S+)", printed.stdout.decode("utf-8"), re.MULTILINE)
            assert len(values) == 2 and all(abs(float(v)*divisor - k) < .001 for v,k in zip(values, (552,480)))
        coords = condition + (",.2" if axis=="I" else ",2")
        for constraint in ("DEL=N", "FIX=O-.01"):
            src = f"<Noion<Step>{coords},{axis}=1,1,500,{mix},{constraint};"
            actual = parsed(job(src,*energy_args),0)
            info = actual["input"]["component_energy_override"]
            assert info["requested_values"] == list(range(1,501)) and info["effective_value"] is None
            assert [pt["value"] for pt in actual["points"]] == ([.1,.2] if axis=="I" else [1,2])*2
            assert [pt["result"][target] for pt in actual["points"]] == [552000,552000,480000,480000]
            assert actual["excluded_species" if constraint=="DEL=N" else "fixed_species"][0]["resolved"] == constraint[4]
            scalar = parsed(job(f"<Noion>{coords},{axis}=0,{mix},{constraint};",*energy_args),0)
            assert [pt["result"] for pt in actual["points"]] == [pt["result"] for pt in scalar["points"]]
            assert job(src.replace("1,1,500","1,1,501"),*energy_args).returncode == 2
    collapsed=parsed(job("<Noion>P=.1,.2,I=0,100,(50%N2[200]),(50%O2[400]);",*energy_args),0)
    assert [pt["value"] for pt in collapsed["points"]]==[.1,.2]
    assert all(pt["result"]["target_enthalpy_J"]==300000 for pt in collapsed["points"])
    chamber_energy="<Noion>P=.2,I=0,100,PA=.1,(50%N2[200]),(50%O2[400]);"
    from_components=parsed(job(chamber_energy,*energy_args),0)
    override=from_components["input"]["component_energy_override"]
    assert override["requested_values"]==[0,100] and override["effective_value"]==300
    assert from_components["points"]==parsed(job(chamber_energy.replace("I=0,100","I=0"),*energy_args),0)["points"]
    # NoSol alters phases only. Complete component energies replace
    # the I/U list once per mixture, leaving all chamber pressures or volumes.
    for prefix,condition,axis,nozzle in (("<Noion<NoSol<Step>","P=.2,.3","I",",PA=.1"),
                                        ("<Noion<NoSol<Step>","V=1,2","U","")):
        src=prefix+condition+","+axis+"=850,25,900"+nozzle+",(N0%He[900]),(N1%Ar[850]),N0=50,20,N1=50,80;"
        args=("--t-min","300","--t-max","4000")
        replaced=parsed(job(src,*args),0)
        assert replaced["input"]["component_energy_override"]["requested_values"]==[850,875,900]
        assert [p["value"] for p in replaced["points"]]==([.2,.3] if nozzle else [1,2])*2
        plain=src.replace("<Step","").replace("850,25,900","0")
        assert replaced["points"]==parsed(job(plain,*args),0)["points"]
        incomplete=src.replace("He[900]","He")
        requested=parsed(job(incomplete,*args),0)
        assert len(requested["points"])==12 and "component_energy_override" not in requested["input"]
    dens_source="<Noion>P=.1,T=2000,(75%N2[0 $ 1000]),(25%O2[0 $ 2000]);"
    dp=parsed(job(dens_source,*dens_args),0)["points"][0]
    assert dp["initial_mixture_density_status"]=="available"
    assert abs(dp["initial_mixture_density"]-1000/0.875)<1e-8
    no_density=parsed(job("<Noion>P=.1,T=2000,(75%N2),(25%O2);",*dens_args),0)["points"][0]
    assert dp["result"]["species"]==no_density["result"]["species"]
    assert dp["result"]["properties"]["ideal_gas_volume_m3"]==no_density["result"]["properties"]["ideal_gas_volume_m3"]
    dn=parsed(job(dens_source.replace("75%","30%").replace("25%","20%"),*dens_args),0)["points"][0]
    assert abs(dn["initial_mixture_density"]-1250)<1e-8
    missing=parsed(job(dens_source.replace("O2[0 $ 2000]","O2[0]"),*dens_args),0)["points"][0]
    for incomplete in (missing,no_density):
        assert incomplete["initial_mixture_density"]==0 and incomplete["initial_mixture_density_status"]=="incomplete"
    # DOSBox reports the same Пл for $0 and a missing density. Keep
    # these inputs distinct even though both yield the incomplete flag.
    for state in ("P=.1,T=1000","V=1,T=1000"):
        source=f"<Noion>{state},(50%He[2000$0]),(50%Ar[2000$3]);"
        explicit=parsed(job(source),0)
        omitted=parsed(job(source.replace("$0","")),0)
        assert explicit["input"]["components"][0]["input_density"]==0
        assert omitted["input"]["components"][0]["input_density"] is None
        assert explicit["points"]==omitted["points"]
        point=explicit["points"][0]
        assert point["initial_mixture_density"]==0 and point["initial_mixture_density_status"]=="incomplete"
        text=job(source,"--dos-output")
        assert text.returncode==0 and "= 0 (неполные данные)" in text.stdout.decode("utf8")
    density_text=job(dens_source,*dens_args,"--dos-output")
    assert density_text.returncode==0 and "Плотность исходной смеси" in density_text.stdout.decode("utf-8")
    dseries=parsed(job("<Noion>P=.1,T=2000,(N1%N2[0 $ 1000]),(N2%O2[0 $ 2000]),N1=75,50,N2=25,50;",*dens_args),0)
    assert abs(dseries["points"][1]["initial_mixture_density"]-4000/3)<1e-8
    zero=parsed(job("<Noion>P=.1,T=2000,(N1%N2[0 $ 1000]),(N2%O2[0]),N1=100,50,N2=0,50;",*dens_args),0)
    assert all(p["initial_mixture_density"]==0 and p["initial_mixture_density_status"]=="incomplete" for p in zero["points"])
    invalid_src="<Noion>P=.1,T=2000,(N1%N2[0 $ 1000]),(N2%O2[0 $ 2000]),N1=0,50,N2=0,50;"
    invalid=parsed(job(invalid_src,*dens_args),3)["points"][0]
    assert invalid["initial_mixture_density"] is None and invalid["initial_mixture_density_status"]=="invalid_composition"
    invalid_text=job(invalid_src,*dens_args,"--dos-output")
    assert invalid_text.returncode==3 and "недоступно: invalid_composition" in invalid_text.stdout.decode("utf-8")
    dtemp=parsed(job(dens_source.replace("T=2000","T=2000,2100"),*dens_args),0)
    assert all(abs(p["initial_mixture_density"]-1000/0.875)<1e-8 for p in dtemp["points"])
    technical=parsed(job(dens_source.replace("<Noion>","<Noion<InTE<PrTE>").replace("P=.1",f"P={100000/98066.5:.17g}"),*dens_args),0)["points"][0]
    assert abs(technical["initial_mixture_density"]-dp["initial_mixture_density"])<1e-8
    tiny=parsed(job(dens_source.replace("1000]","1e-300]").replace("2000]","1e300]"),*dens_args),0)["points"][0]
    assert tiny["initial_mixture_density_status"]=="available"
    assert abs(tiny["initial_mixture_density"]/1e-300-4/3)<1e-12

    # Raw elemental moles and each entered formula portion survive the
    # conversion to elemental moles per kilogram in the public report.
    # A fixed composition must keep all entered portions and their own
    # densities, even if phase selection or the energy axis changes.
    for source, energies, densities in [
        ("<Noion>V=1,U=800,(0%He[0$1]),(100%Ar[800$2]);", [0,800], [1,2]),
        ("<Noion<NoSol>P=.1,T=1200,(0%He[0$1]),(20%K[400$2]),(80%Na[600$3]);", [0,400,600], [1,2,3]),
        ("<Noion>P=.1,T=1200,(20%K[400$2]),(80%Na[600$3]),MX1=K*K,K*Na;", [400,600], [2,3]),
    ]:
        portions_input = parsed(job(source), 0)["input"]
        parts = portions_input["components"]
        key = "specific_internal_energy_kJ_kg" if "U=" in source else "input_energy_kJ_kg"
        assert [c[key] for c in parts] == energies
        assert [c["input_density"] for c in parts] == densities
        report = job(source, "--dos-output").stdout.decode("utf-8")
        for value in densities:
            assert any(line.endswith(f"введённая плотность = {value}") for line in report.splitlines())
    series = "<Noion<PrTE>V=1,U=800,(N0%He[0$1]),(100%Ar[800$2]),N0=0;"
    report = job(series, "--dos-output").stdout.decode("utf-8")
    assert "введённая плотность = 2" in report and "ккал/кг = 191.204" in report
    # Filtering for FIX/DEL must preserve the identity of the source catalog
    # without letting excluded rows back into the ion coverage check.
    for mixture in ("", "MX1=K*Fe3O4,K*Fe2O3,"):
        for constraint in ("", "FIX=+1*Ar-.1,", "DEL=O2,"):
            source = f"<Ion>P=.1,T=850,{mixture}{constraint}(40%Fe3O4),(40%Fe2O3),(20%Ar);"
            pt, = parsed(job(source), 3)["points"]
            assert pt["status"] == "error"
            assert all(key in pt["error"] for key in ("Fe", "NASA", "ASTRA.BAS", "ионизац")), pt["error"]
    # Close input values must stay distinguishable in the text report.
    n_mass = "<Noion>P=.1,T=1000,(N0%He[220.00000000000003$1.0000000000000002]),(80%Ar),N0=20,20.000000000000004;"
    n_moles = "<Noion>P=.1,T=1000,[He]=N0,[Ar]=1,N0=.5,.5000000000000001;"
    for source, expected in ((n_mass, [20, 20.000000000000004]), (n_moles, [.5, .5000000000000001])):
        text = job(source, "--dos-output").stdout.decode("utf-8")
        actual = [float(line.split("N0 = ")[1].split()[0])
                  for line in text.splitlines() if line.startswith("Переменные состава:")]
        assert actual == expected
        if source == n_mass:
            assert "He: исходно 20.000000000000004%" in text
            assert "энергия компонента, кДж/кг = 220.00000000000003" in text
            assert "введённая плотность = 1.0000000000000002" in text
    ions = "<Ion>P=.1,T=3000,[He]=1,[Ar]=1,FIX=+1*Ar-.10000000000000002,+1*He-.1;"
    report = job(ions, "--dos-output").stdout.decode("utf-8")
    assert "+1*Ar (Ar+) = 0.10000000000000002 +1*He (He+) = 0.1" in report
    portions = "<Noion>P=.1,T=1000,(40%H2O),(60%H2O);"
    portion_input = parsed(job(portions), 0)["input"]
    assert [(c["formula"], c["original_percent"], c["normalized_percent"])
            for c in portion_input["components"]] == [("H2O", 40, 40), ("H2O", 60, 60)]
    assert "mixed_element_moles" not in portion_input and "mixed_input_mass_kg" not in portion_input
    for axis in ("P=.1", "V=1"):
        for constraint in ("DEL=O3", "FIX=O2-1"):
            source = f"<Noion>{axis},T=1500,[He]=1,(20%O2),(30%O2),(50%Ar),{constraint};"
            split = parsed(job(source), 0)
            combined = parsed(job(source.replace("(20%O2),(30%O2)", "(50%O2)")), 0)
            assert split["input"]["mixed_element_moles_applied"]
            assert abs(split["input"]["element_moles"]["He"] - 1 / 1.004002602) < 1e-12
            assert [(c["formula"], c["original_percent"]) for c in split["input"]["components"]] == [
                ("O2", 20), ("O2", 30), ("Ar", 50)]
            actual, expected = (doc["points"][0]["result"]["species"] for doc in (split, combined))
            amounts = {sp["name"]: sp["amount_mol"] for sp in actual}
            assert set(amounts) == {sp["name"] for sp in expected}
            for sp in expected:
                assert abs(amounts[sp["name"]] - sp["amount_mol"]) < 1e-10
            if constraint.startswith("DEL"):
                assert "O3" not in amounts
            else:
                assert amounts["O2"] == 1
    mixed = "<Noion>P=.1,T=1000,[He]=1,(100%H2O[0 $ 1000]);"
    captured = parsed(job(mixed), 0)
    mixed_input = captured["input"]
    source_kg = 1 + .004002602
    assert mixed_input["mixed_element_moles"] == {"He": 1} and mixed_input["basis_kg"] == 1
    assert mixed_input["mixed_element_moles_applied"] is True
    assert abs(mixed_input["mixed_input_mass_kg"] - source_kg) < 1e-12
    assert abs(mixed_input["element_moles"]["He"] - 1/source_kg) < 1e-12
    water = mixed_input["components"][0]
    assert water["formula"] == "H2O" and water["original_percent"] == 100 and water["input_density"] == 1000
    assert abs(water["normalized_percent"] - 100/source_kg) < 1e-10
    assert captured["points"][0]["initial_mixture_density"] is None
    assert captured["points"][0]["initial_mixture_density_status"] == "incomplete"
    assert captured["points"][0]["formula_component_density"] == 1000
    split_density = "<Noion>P=.1,T=1000,[He]=1,(20%H2O[0 $ 1000]),(30%H2O[0 $ 2000]);"
    split = parsed(job(split_density), 0)["points"][0]
    assert split["initial_mixture_density"] is None and abs(split["formula_component_density"] - 1000/.7) < 1e-10
    for data in ("","[0$0]"):
        missing_density = parsed(job(mixed.replace("[0 $ 1000]", data)), 0)["points"][0]
        assert missing_density["formula_component_density"] == 0
        assert missing_density["initial_mixture_density"] is None and missing_density["initial_mixture_density_status"] == "incomplete"
    mixed_report = job(mixed, "--dos-output")
    assert mixed_report.returncode == 0
    readable = mixed_report.stdout.decode("utf-8")
    assert "Введённые количества атомов, моль: He=1" in readable
    assert "Масса смеси до приведения к 1 кг = 1.004002602 кг" in readable
    assert "H2O: исходно 100%, доля от массы всей смеси 99." in readable
    assert "Плотность по формульным компонентам (Пл в DOS) = 1000" in readable

    varied = "<Noion>P=.1,T=1000,[He]=1,(40%H2O[0 $ 1000]),(N0%He[0 $ 2000]),N0=20,50;"
    sequence = parsed(job(varied), 0)
    assert sequence["input"]["mixed_element_moles"] == {"He": 1}
    assert sequence["input"]["mixed_element_moles_applied"] is False
    assert "mixed_input_mass_kg" not in sequence["input"]
    assert len(sequence["points"]) == 2
    for point, he_portion in zip(sequence["points"], (20, 50)):
        comp = point["composition"]
        he_fraction = he_portion / (he_portion + 40)
        assert comp["mixed_input_mass_kg"] == 1 and point["status"] == "ok"
        assert abs(comp["element_moles"]["He"] - he_fraction*1000/4.002602) < 1e-10
        assert abs(comp["components"][1]["normalized_percent"] - he_fraction*100) < 1e-10
        assert abs(point["initial_mixture_density"] - 1000/(1-he_fraction/2)) < 1e-8
        assert point["initial_mixture_density_status"] == "available"
    sequence_report = job(varied, "--dos-output")
    assert sequence_report.returncode == 0
    assert "не прибавляются" in sequence_report.stdout.decode("utf-8")
    one_missing = varied.replace("N0=20,50", "N0=0,50")
    rejected, succeeded = parsed(job(one_missing), 3)["points"]
    assert rejected["status"] == "error" and "result" not in rejected
    assert rejected["composition"]["mixed_input_mass_kg"] is None
    assert all(c["normalized_percent"] is None for c in rejected["composition"]["components"])
    assert succeeded["status"] == "ok" and succeeded["composition"]["mixed_input_mass_kg"] == 1

    # Original ASTRA at V=1 m³/kg, T=1000 K. Formula portions form one kg
    # before the bracketed moles are added and the combined mass is normalized.
    for mixture, dos_pa, dos_moles in (
        ("(40%H2O),(60%H2O)", 461535, {"H2O": 55.5087}),
        ("(0%H2O),(100%H2O)", 461535, {"H2O": 55.5087}),
        ("(5%He),(80%Ar),(15%He)", 581971, {"He": 49.9675, "Ar": 20.026}),
        ("[He]=1,(20%H2O),(30%H2O)", 467976, {"He": .996013, "H2O": 55.2874}),
        ("(20%H2O),(30%H2O),[He]=1", 467976, {"He": .996013, "H2O": 55.2874}),
        ("[He]=1,(20%He),(80%Ar)", 587932, {"He": 50.7643, "Ar": 19.9462}),
    ):
        doc = parsed(job(f"<Noion>V=1,T=1000,{mixture};"), 0)
        assert len(doc["input"]["components"]) == mixture.count("%")
        if "[He]" in mixture:
            assert doc["input"]["mixed_element_moles_applied"] is True
            assert abs(doc["input"]["mixed_input_mass_kg"] - source_kg) < 1e-12
        point = doc["points"][0]
        assert abs(point["result"]["pressure_Pa"] / dos_pa - 1) < 3e-5
        amounts = {sp["name"]: sp["amount_mol"] for sp in point["result"]["species"]}
        for symbol, amount in dos_moles.items():
            assert abs(amounts[symbol] - amount) < .0005
    vt_n = "<Noion>V=1,T=1000,(N0%He),(N1%Ar),N0=20,50,N1=80,50;"
    control = parsed(job(vt_n), 0)["points"]
    repeated_vt = parsed(job("<Noion>V=1,T=1000,(5%He),(N0%He),(N1%Ar),N0=15,45,N1=80,50;"), 0)
    assert len(control) == len(repeated_vt["points"]) == 2
    for repeated, original in zip(repeated_vt["points"], control):
        assert abs(repeated["result"]["pressure_Pa"] - original["result"]["pressure_Pa"]) < 1e-8
        assert repeated["candidates"] == original["candidates"]
    for amount in (1, 50):
        varied_vt = parsed(job(vt_n.replace("(N0%He)", f"[He]={amount},(N0%He)")), 0)
        assert varied_vt["input"]["mixed_element_moles"] == {"He": amount}
        assert varied_vt["input"]["mixed_element_moles_applied"] is False
        assert [p["result"] for p in varied_vt["points"]] == [p["result"] for p in control]
    missing_vt = parsed(job("<Noion>V=1,T=1000,[He]=1,(N0%Ar),N0=50,100;"), 3)
    assert len(missing_vt["points"]) == 2
    assert all(p["status"] == "error" and "He" in p["error"] and "result" not in p for p in missing_vt["points"])

    result = job("<Noion<Step>P=.01,T=4000,-500,3000,(20%C1O2),(80%O2);")
    obj = parsed(result, 0)
    assert obj["kind"] == "dos_job" and obj["status"] == "complete"
    provenance = obj["thermodynamic_data"]
    assert provenance["kind"] == "NASA9_pinned" and provenance["standard_pressure_Pa"] == 100000
    assert provenance["revision"] == "2f79a647e85737742fb08a127da00d1ea1d069da"
    assert provenance["upstream_sha256"] == "fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363"
    assert obj["input"]["basis_kg"] == 1 and obj["input"]["pressure_unit"] == "MPa"
    assert abs(obj["input"]["element_moles"]["C"] - 4.54447335234438) < 1e-8
    assert [point["value"] for point in obj["points"]] == [4000, 3500, 3000]
    assert all(point["status"] == "ok" and point["parameter"] == "T" for point in obj["points"])

    # Each fuel mixture has its own equilibrium chamber and exit sections.
    fuel_nozzle_args=("--candidates","H2,O2,H2O,H,O,OH","--t-min","1000","--t-max","3000")
    # ALPHA is the outer coordinate; the thermodynamic axis is inner.
    alpha_t="<Noion>P=.1,T=2000,2500,FUEL=(H2),OX=(O2),ALPHA=1,2;"
    alpha_points=parsed(job(alpha_t,*fuel_nozzle_args),0)["points"]
    assert len(alpha_points)==4
    for i,point in enumerate(alpha_points):
        alpha=(1,2)[i//2];temperature=(2000,2500)[i%2]
        one=parsed(job(f"<Noion>P=.1,T={temperature},FUEL=(H2),OX=(O2),ALPHA={alpha};",*fuel_nozzle_args),0)["points"][0]
        assert point["parameters"]=={"ALPHA":alpha,"T":temperature}
        assert point["element_moles"]==one["element_moles"] and point["result"]==one["result"]
        assert point["oxidizer_fuel_mass_ratio"]==one["oxidizer_fuel_mass_ratio"]
    one_alpha=parsed(job(alpha_t.replace("ALPHA=1,2","ALPHA=1"),*fuel_nozzle_args),0)["points"]
    assert [p["parameters"] for p in one_alpha]==[{"ALPHA":1,"T":2000},{"ALPHA":1,"T":2500}]
    stepped=parsed(job(alpha_t.replace("<Noion>","<Noion<Step>").replace("T=2000,2500","T=2000,500,2500"),*fuel_nozzle_args),0)["points"]
    assert [p["parameters"] for p in stepped]==[p["parameters"] for p in alpha_points]
    auto_source=alpha_t.replace("ALPHA=1,2;","ALPHA=1,2,DEL=O3,FIX=H2-.01;")
    auto_series=parsed(job(auto_source),0)["points"]
    for i,point in enumerate(auto_series):
        alpha=(1,2)[i//2];temperature=(2000,2500)[i%2]
        one=parsed(job(f"<Noion>P=.1,T={temperature},FUEL=(H2),OX=(O2),ALPHA={alpha},DEL=O3,FIX=H2-.01;"),0)["points"][0]
        assert "O3" not in point["candidates"] and point["candidates"]==one["candidates"]
        assert point["result"]==one["result"]
    fixed_partial=parsed(job("<Noion>P=.1,T=2000,2500,FUEL=(C1H4),OX=(O2),ALPHA=2,.5,FIX=H2-20;"),3)["points"]
    assert [p["status"] for p in fixed_partial]==["error","error","ok","ok"]
    assert [p["parameters"]["ALPHA"] for p in fixed_partial]==[2,2,.5,.5]
    alpha_p="<Noion<InTE<PrTE>P=1,2,T=2000,FUEL=(H2),OX=(O2),ALPHA=1,2;"
    pressure_points=parsed(job(alpha_p,*fuel_nozzle_args),0)["points"]
    for i,point in enumerate(pressure_points):
        assert abs(point["parameters"]["P"]-(.0980665,.196133)[i%2])<1e-12
    pressure_text=job(alpha_p,*fuel_nozzle_args,"--dos-output")
    assert pressure_text.returncode==0 and [float(v) for v in re.findall(r'P = ([0-9.]+) кгс/см²',pressure_text.stdout.decode('utf-8'))]==[1,2,1,2]
    alpha_hp="<Noion>P=.1,.2,I=0,FUEL=(H2[-2000]),OX=(O2[1000]),ALPHA=1,2;"
    alpha_hp_args=("--candidates","H2,O2,H2O,H,O,OH","--t-min","1000","--t-max","5000")
    hp_series=parsed(job(alpha_hp,*alpha_hp_args),0)["points"]
    for i,point in enumerate(hp_series):
        assert "fuel_internal_energy_kJ_kg" not in point
        alpha=(1,2)[i//2];pressure=(.1,.2)[i%2]
        one=parsed(job(f"<Noion>P={pressure},I=0,FUEL=(H2[-2000]),OX=(O2[1000]),ALPHA={alpha};",*alpha_hp_args),0)["points"][0]
        assert point["parameters"]=={"ALPHA":alpha,"P":pressure}
        assert point["result"]==one["result"]
    for mode,axes in (("<Noion>", "P=.1,.2,I=100,200"),
                      ("<Noion<Step>", "I=100,200,P=.1,.1,.2"),
                      ("<Noion<Step>", "P=.1,.2,I=100,100,200")):
        src=mode+axes+",FUEL=(H2[-2000]),OX=(O2[1000]),ALPHA=1,2;"
        replaced=parsed(job(src,*alpha_hp_args),0)
        assert replaced["input"]["component_energy_override"]=={
            "axis":"I","requested_values":[100,200],"unit":"kJ/kg","effective_value":None}
        assert replaced["points"]==hp_series
        txt=job(src,*alpha_hp_args,"--dos-output").stdout.decode("utf8")
        assert "Введённая серия I" in txt and "FUEL/OX для каждого ALPHA" in txt
    one_hp=parsed(job("<Noion<InTE>P=1,I=100,200,FUEL=(H2[0]),OX=(O2[0]),ALPHA=1;",*alpha_hp_args),0)
    assert len(one_hp["points"])==1 and one_hp["points"][0]["value"]==1
    assert one_hp["input"]["component_energy_override"]["requested_values"]==[100*4.184,200*4.184]
    assert one_hp["points"][0]["fuel_enthalpy_kJ_kg"]==one_hp["points"][0]["result"]["target_enthalpy_J"]==0
    # Without a complete pair of component enthalpies, ASTRA keeps every I for each ALPHA and P.
    for feed in ("FUEL=(H2[-2000]),OX=(O2)", "FUEL=(H2),OX=(O2[1000])", "FUEL=(H2),OX=(O2)"):
        specified=parsed(job(f"<Noion>P=.1,.2,I=100,200,{feed},ALPHA=.8,1.2;",*alpha_hp_args),0)
        assert "component_energy_override" not in specified["input"]
        assert [p["parameters"] for p in specified["points"]]==[
            {"ALPHA":a,"P":p,"I":h} for a in (.8,1.2) for p in (.1,.2) for h in (100,200)]
        for point in specified["points"]:
            assert "fuel_enthalpy_kJ_kg" not in point
            assert point["result"]["target_enthalpy_J"]==point["parameters"]["I"]*1000
    fixed_hp=parsed(job("<Noion>P=.1,I=-4000,FUEL=(H2),OX=(O2),ALPHA=1;",*alpha_hp_args),0)
    assert fixed_hp["points"][0]["result"]["target_enthalpy_J"]==-4000000
    signed_hp=parsed(job("<Noion>P=.1,I=-4000,0,FUEL=(H2),OX=(O2),ALPHA=1;",*alpha_hp_args),0)
    assert [p["result"]["target_enthalpy_J"] for p in signed_hp["points"]]==[-4000000,0]
    fuel_partial="FUEL=(H2[-2000]),OX=(O2),ALPHA=1;"
    stepped=parsed(job("<Noion<Step>P=.1,I=-4000,2000,0,"+fuel_partial,*alpha_hp_args),0)
    assert [p["result"]["target_enthalpy_J"] for p in stepped["points"]]==[-4000000,-2000000,0]
    swapped=parsed(job("<Noion<InTE>I=-100,0,P=1,2,"+fuel_partial,*alpha_hp_args),0)
    for pt, h in zip(swapped["points"], (-100,-100,0,0), strict=True):
        assert abs(pt["result"]["target_enthalpy_J"]-4184*h)<1e-8
    for bad in ("<Noion>P=.1,T=2000,2500,PA=.05,FIX=+1*H2-.01,FUEL=(H2),OX=(O2),ALPHA=1,2;",
                "<Noion>P=.1,I=1000,1e308,FUEL=(H2[0]),OX=(O2[0]),ALPHA=1,2;",
                "<Noion>V=1,2,T=1000,0,FUEL=(H2),OX=(O2),ALPHA=1,2;"):
        assert job(bad,*fuel_nozzle_args).returncode==2
    # K/Na at the disappearance of a binary solution. Compare with
    # the pinned NASA9 Cantera check in dos_mx_cantera.py.
    for charge_mode in ("Noion","Ion"):
        source=f"<{charge_mode}>P=.1,T=1100,T=1150,FUEL=(K1Na),OX=(O2Ar),ALPHA=.1,.2,MX1=k*Na,k*K;"
        series=parsed(job(source),0)["points"]
        assert len(series)==4
        for i,point in enumerate(series):
            assert point["status"]=="ok"
            assert point["parameters"]=={"ALPHA":(.1,.2)[i//2],"T":(1100,1150)[i%2]}
            state=point["result"]
            solution={a["name"]:a["amount_mol"] for a in state["species"] if a.get("solution_group")=="MX1"}
            assert set(solution)=={"Na(L)","K(L)"} and state["max_kkt_residual"]<1e-8
            if i==0:
                assert abs(solution["Na(L)"]-.631519)<2e-6 and abs(solution["K(L)"]-.292443)<2e-6
            else:
                assert solution["Na(L)"]==solution["K(L)"]==0

    # Removing the last pure condensate must not disable the pressure
    # retry with an independent argon balance. Check P,T and V,U as well.
    oxides="FUEL=(K1Na),OX=(O2Ar),ALPHA=.1,MX1=k*Na,k*K,DEL=K*Na2O,K*K2O,K*Na1O2,K*K1O2,K*Na2O2,K*K2O2;"
    for mode in ("Noion","Ion"):
        direct=parsed(job(f"<{mode}>V=1,T=1100,{oxides}"),0)["points"][0]
        state=direct["result"]
        phase={a["name"]:a["amount_mol"] for a in state["species"] if a.get("solution_group")}
        assert abs(state["pressure_Pa"]-120766.403)<.01 and state["max_kkt_residual"]<1e-8
        assert set(phase)=={"Na(L)","K(L)"} and abs(phase["Na(L)"]-10.237188)<1e-5
        p=state["pressure_Pa"]/1e6
        tp=parsed(job(f"<{mode}>P={p},T=1100,{oxides}"),0)["points"][0]["result"]
        assert abs(tp["properties"]["ideal_gas_volume_m3"]-1)<1e-8
        u=state["properties"]["internal_energy_J"]/1000
        uv=parsed(job(f"<{mode}>V=1,U={u},{oxides}","--t-min","1099","--t-max","1101"),0)
        assert abs(uv["points"][0]["result"]["tv_result"]["temperature_K"]-1100)<1e-5

    # Two ideal solutions share the same ALPHA grid. Step applies to
    # the second thermodynamic axis, independently of the feed.
    salts="FUEL=(K1Na1Ar),OX=(Cl2),ALPHA=.5,1,MX1=K*K,K*Na,MX2=K*NaCl,K*K1Cl;"
    for header,outer,xs,inner,ys in (
            ("<Noion>P=.1,.2,T=1150,1200", "P", (.1,.2), "T", (1150,1200)),
            ("<Noion<Step>T=1150,1200,V=.1,.1,.2", "T", (1150,1200), "V", (.1,.2))):
        series=parsed(job(header+","+salts),0)["points"]
        assert len(series)==8
        for i,p in enumerate(series):
            a,x,y=(.5,1)[i//4],xs[(i//2)%2],ys[i%2]
            assert list(p["parameters"].items())==[("ALPHA",a),(outer,x),(inner,y)]
            single=salts.replace("ALPHA=.5,1",f"ALPHA={a}")
            one=parsed(job(f"<Noion>{outer}={x},{inner}={y},{single}"),0)["points"][0]
            for key in ("element_moles","candidates","result"):
                assert p[key]==one[key],(header,i,key)
    # Reversing the groups must preserve a near-stoichiometric metal
    # excess before scaling the balances, including with ionization.
    for mode in ("Noion","Ion"):
        src=(f"<{mode}>P=.2,T=1100,FUEL=(K1Na),OX=(Cl2),ALPHA=.99999999999,1,"
             "MX2=K*NaCl,K*K1Cl,MX1=K*K,K*Na;")
        scarce,exact=parsed(job(src),0)["points"]
        for p in (scarce,exact):
            n={a["name"]:a["amount_mol"] for a in p["result"]["species"]}
            b=p["element_moles"]
            excess=b["K"]+b["Na"]-b["Cl"]
            assert p["result"]["properties"]["ideal_gas_volume_m3"]==0
            assert abs(n["K(L)"]+n["Na(L)"]-excess)<1e-21
            if p is scarce:
                assert abs(n["K(L)"]/1.187303340615e-11-1)<1e-9
            else:
                assert n["K(L)"]==n["Na(L)"]==0
    mx_args=("--t-min","1109","--t-max","1111")
    mx_pair="FUEL=(K1Na),OX=(O2Ar),ALPHA=.5,1,MX2=k*Na,k*K;"
    # Diagonal targets are from direct calculations at 1110 K. Failure
    # off the diagonal must not suppress the second feed's valid root.
    for axis,key,values,kind in (
            ("P=.1","S",(4.121996489768863,3.1285447108155506),"tp_result"),
            ("V=.2","U",(-1476.213123591133,-3015.699623880764),"tv_result"),
            ("V=.2","S",(3.422786238854731,3.0921051678418605),"tv_result")):
        pair_grid=f"<Noion>{axis},{key}={values[0]},{values[1]},{mx_pair}"
        series=parsed(job(pair_grid,*mx_args),3)["points"]
        assert [p["status"] for p in series]==["ok","error","error","ok"]
        for i,p in enumerate(series):
            assert p["parameters"]=={"ALPHA":(.5,1)[i//2],key:values[i%2]}
            if i in (0,3):
                assert abs(p["result"][kind]["temperature_K"]-1110)<1e-5
    # Component energies chosen to reproduce the same two 1110 K states.
    for axis,key,f,o,kind in (
            ("P=.1","I",2669.079399846306,-12698.55422538919,"tp_result"),
            ("V=.2","U",955.2412486184821,-9869.320767770258,"tv_result")):
        src=f"<Noion>{axis},{key}=100,200,FUEL=(K1Na[{f}]),OX=(O2Ar[{o}]),ALPHA=.5,1,MX1=k*Na,k*K;"
        data=parsed(job(src,*mx_args),0)
        override=data["input"]["component_energy_override"]
        assert override["axis"]==key and override["requested_values"]==[100,200]
        assert [p["value"] for p in data["points"]]==[.5,1]
        assert all(abs(p["result"][kind]["temperature_K"]-1110)<1e-5 for p in data["points"])
    assert job("<Noion>P=.1,.2,T=1100,1150,"+mx_pair.replace("k*Na","k*Na(1$0$0$0)")).returncode==2
    assert job("<Noion<Step>P=.1,.2,T=1100,1,1164,"+mx_pair).returncode==2

    # DOS visits ALPHA first, then the thermodynamic axes in input order.
    pair="FUEL=(H2),OX=(O2),ALPHA="
    for mode,axes,outer,xs,inner,ys in (
            ("<Noion>", "P=.1,P=.2,T=2000,2500", "P", (.1,.2), "T", (2000,2500)),
            ("<Noion<Step>", "T=2000,2500,V=2,-1,1", "T", (2000,2500), "V", (2,1)),
            ("<Noion>", "V=1,2,U=-8000,-7000", "V", (1,2), "U", (-8000,-7000)),
            ("<Noion>", "P=.1,.2,S=17,18", "P", (.1,.2), "S", (17,18)),
            ("<Noion>", "S=16,17,V=1,2", "S", (16,17), "V", (1,2))):
        series=parsed(job(f"{mode}{axes},{pair}.8,1.2;"),0)["points"]
        assert len(series)==8
        for i,p in enumerate(series):
            a,x,y=(.8,1.2)[i//4],xs[(i//2)%2],ys[i%2]
            assert list(p["parameters"].items())==[("ALPHA",a),(outer,x),(inner,y)]
            assert p["parameter"] is None and p["value"] is None
            one=parsed(job(f"<Noion>{outer}={x},{inner}={y},{pair}{a};"),0)["points"][0]
            for key in ("element_moles","oxidizer_fuel_mass_ratio","candidates","result"):
                assert p[key]==one[key],(axes,i,key)
    repeated=parsed(job("<Noion>P=.1,.1,.2,T=2000,2000,2500,"+pair+".8,.8,1.2;"),0)["points"]
    assert len(repeated)==12 and [p["parameters"]["ALPHA"] for p in repeated]==[.8]*8+[1.2]*4
    split=parsed(job("<Noion>ALPHA=.8,P=.1,.1,.2,T=2000,2000,2500,"+pair+".8,ALPHA=1.2;"),0)
    assert split["points"]==repeated
    assert split["input"]["composition_varies_by_point"] is True
    single=parsed(job("<Noion>V=1,2,T=2000,"+pair+"1;"),0)
    assert [p["parameters"] for p in single["points"]]==[{"ALPHA":1,"V":1},{"ALPHA":1,"V":2}]
    assert single["input"]["composition_varies_by_point"] is False
    grid_te=job("<Noion<InTE<PrTE>T=2000,2500,P=1,2,"+pair+".8,1.2;","--dos-output")
    assert grid_te.returncode==0
    assert [float(v) for v in re.findall(r'T = [0-9.]+ K  P = ([0-9.]+) кгс/см²',grid_te.stdout.decode('utf-8'))]==[1,2]*4
    partial=parsed(job("<Noion>P=.1,.2,T=2000,2500,FUEL=(C1H4),OX=(O2),ALPHA=2,.5,FIX=H2-20;"),3)["points"]
    assert [p["status"] for p in partial]==["error"]*4+["ok"]*4
    assert partial[3]["parameters"]=={"ALPHA":2,"P":.2,"T":2500}
    alpha_256="<Noion>P=.1,T="+','.join(str(1000+i) for i in range(16))+",FUEL=(H2),OX=(O2),ALPHA="+','.join(['1']*16)+";"
    assert len(parsed(job(alpha_256,"--candidates","H2,O2"),0)["points"])==256
    assert len(parsed(job(alpha_256.replace("ALPHA=", "ALPHA=0,0,"),"--candidates","H2,O2"),0)["points"])==256
    alpha_260="<Noion>P=.1,T="+','.join(str(1000+i) for i in range(13))+",FUEL=(H2),OX=(O2),ALPHA="+','.join(['1']*20)+";"
    assert job(alpha_260,"--candidates","H2,O2").returncode==2
    # The same nine mixtures and 30 thermodynamic states can be supplied
    # as a list or progression. A DOS report may stop after 103 points.
    fuel_grid="FUEL=(H2),OX=(O2),ALPHA="+",".join(str(i/10) for i in range(1,10))+";"
    axes="P=.1,.2,.3,\nT="
    full_grid="<Noion>\n"+axes+','.join(str(t) for t in range(1000,2000,100))+",\n"+fuel_grid
    full_step="<Noion<Step>\n"+axes+"1000,100,1900,\n"+fuel_grid
    listed=parsed(job(full_grid),0)["points"]
    assert len(listed)==270 and all(p["status"]=="ok" for p in listed)
    assert listed[-1]["parameters"]=={"ALPHA":.9,"P":.3,"T":1900}
    assert [p["parameters"] for p in listed]==[p["parameters"] for p in parsed(job(full_step),0)["points"]]
    report=job(full_step,"--dos-output")
    assert report.returncode==0 and report.stdout.count(b"\nT, K = ")==270
    maximum="<Noion<Step>\nP=.1,.2,T=1000,2,1198,\n"+fuel_grid[:-1]+",1;"
    last=parsed(job(maximum,"--candidates","H2,O2"),0)["points"]
    assert len(last)==2000 and last[-1]["parameters"]=={"ALPHA":1,"P":.2,"T":1198}
    assert job(maximum.replace("1198","1200")).returncode==2
    del listed, last
    fuel_nozzle_src="<Noion>P=.2,T=2000,PA=KP,.1,FUEL=(H2),OX=(O2),ALPHA=1,2;"
    fuel_nozzle=parsed(job(fuel_nozzle_src,*fuel_nozzle_args),0)
    assert [p["value"] for p in fuel_nozzle["points"]]==[1,2]
    for point in fuel_nozzle["points"]:
        sections=point["nozzle"]["sections"]
        assert sections[0]["critical"] and abs(sections[1]["exit_state"]["pressure_Pa"]-100000)<1e-7
        assert point["oxidizer_fuel_mass_ratio"]>0
    fuel_auto=parsed(job(fuel_nozzle_src.replace("PA=KP,.1","PA=.1"),"--t-min","1000","--t-max","3000"),0)
    assert [p["value"] for p in fuel_auto["points"]]==[1,2]
    assert all(p["candidates"] and p["nozzle"]["sections"] for p in fuel_auto["points"])
    chamber_fuel="<Noion<Step>P=.2,.3,T=2000,300,2300,PA=.1,FUEL=(H2),OX=(O2),ALPHA=1,2;"
    fuel_grid=parsed(job(chamber_fuel,*fuel_nozzle_args),0)["points"]
    assert [pt["parameters"] for pt in fuel_grid]==[
        {"ALPHA":a,"P":p,"T":t} for a in (1,2) for p in (.2,.3) for t in (2000,2300)]
    for i,pt in enumerate(fuel_grid[:4]):
        axes=pt["parameters"]
        solo=f'<Noion>P={axes["P"]},T={axes["T"]},PA=.1,FUEL=(H2),OX=(O2),ALPHA=1,2;'
        for point,one in zip((pt,fuel_grid[i+4]),parsed(job(solo,*fuel_nozzle_args),0)["points"]):
            assert point["result"]==one["result"] and point["nozzle"]["sections"]==one["nozzle"]["sections"]
    # Component enthalpies override I only as a pair, including for
    # nozzle chambers and NoSol. A single zero is still a supplied value.
    for header,outlet in (("<Noion<NoSol>",""),("<Noion>",",PA=.1"),("<Noion<Frex>",",PA=.1")):
        baseline = None
        for fuel,ox in (("",""),("[-2000]",""),("","[0]")):
            source = f"{header}P=.2,I=100,200{outlet},FUEL=(H2{fuel}),OX=(O2{ox}),ALPHA=.8,1.2;"
            doc = parsed(job(source), 0)
            assert "component_energy_override" not in doc["input"]
            assert any("Использовано заданное I" in w for w in doc["warnings"]) == bool(fuel or ox)
            assert [p["parameters"] for p in doc["points"]] == [
                {"ALPHA":a,"I":h} for a in (.8,1.2) for h in (100,200)]
            assert all("fuel_enthalpy_kJ_kg" not in p and
                       p["result"]["target_enthalpy_J"] == p["parameters"]["I"]*1000 for p in doc["points"])
            states = [(p["result"], p.get("nozzle")) for p in doc["points"]]
            if baseline is None:
                baseline = states
            assert states == baseline
    hp_source="<Noion>P=.2,I=0,PA=.1,FUEL=(H2[-2000]),OX=(O2[1000]),ALPHA=1,2;"
    hp=parsed(job(hp_source,"--candidates","H2,O2,H2O,H,O,OH","--t-min","1000","--t-max","6000"),0)
    assert [p["value"] for p in hp["points"]]==[1,2]
    assert abs(hp["points"][0]["result"]["target_enthalpy_J"]/1000-664.317)<1
    assert abs(hp["points"][1]["result"]["target_enthalpy_J"]/1000-822.212)<1
    nozzle_hp_grid=parsed(job(hp_source.replace("P=.2,I=0","I=0,100,P=.2,.3"),
                              "--candidates","H2,O2,H2O,H,O,OH","--t-min","1000","--t-max","6000"),0)
    assert nozzle_hp_grid["input"]["component_energy_override"]["requested_values"]==[0,100]
    assert [p["parameters"] for p in nozzle_hp_grid["points"]]==[
        {"ALPHA":a,"P":p} for a in (1,2) for p in (.2,.3)]
    for point,one in zip(nozzle_hp_grid["points"][::2],hp["points"]):
        assert point["result"]==one["result"] and point["nozzle"]["sections"]==one["nozzle"]["sections"]
    partial_hp=parsed(job(hp_source,"--candidates","H2,O2,H2O,H,O,OH","--t-min","1000","--t-max","3200"),3)
    assert partial_hp["status"]=="partial" and [p["status"] for p in partial_hp["points"]]==["error","ok"]
    assert "nozzle" not in partial_hp["points"][0] and partial_hp["points"][1]["nozzle"]["sections"]
    for mode in ("FOTH","DOTH"):
        area=parsed(job(fuel_nozzle_src.replace("PA=KP,.1",f"{mode}=KP,2"),*fuel_nozzle_args),0)
        assert all(len(p["nozzle"]["sections"])==2 and p["nozzle"]["sections"][0]["critical"] for p in area["points"])

    # ASTRA accepts spaces inside these tokens; the original source stays intact.
    spaced="<No ion>P=0 . 2,T=2000,P A=.1,(100%N 2);"
    compact="<Noion>P=.2,T=2000,PA=.1,(100%N2);"
    space_args=("--candidates","N2","--t-min","1000","--t-max","2200")
    spaced_result=parsed(job(spaced,*space_args),0)
    compact_result=parsed(job(compact,*space_args),0)
    assert spaced_result["input"]["source_text"]==spaced
    assert spaced_result["points"][0]["nozzle"]["sections"][0]["exit_state"]==compact_result["points"][0]["nozzle"]["sections"][0]["exit_state"]

    # Original EXAMPLE3: an explicitly partial empirical result, with H/S
    # labelled as estimates rather than verified thermodynamic properties.
    mx_source="<Noion<Step>V=.01,T=1300,-50,1100,(100%K68.1Na31.9),MX1=k*Na(1.414$0.001125$0$0),k*K(.262$.000878$0$0);"
    mx=parsed(job(mx_source),3)
    assert mx["status"]=="partial" and len(mx["points"])==5
    # Only an unparameterized component missing from the catalog may be
    # dropped. Do not assign coefficients by position in the original list.
    binary = mx_source.replace("<Step", "").replace("1300,-50,1100", "1300").replace(
        "(100%K68.1Na31.9)", "(99%K68.1Na31.9),(1%Ar)")
    for group in ("MX1", "MX2"):
        control = binary.replace("MX1", group)
        baseline = parsed(job(control), 3)
        for extra in (control.replace(",k*K", ",K*Ar2,k*K"),
                      control.replace(group+"=", ("MX2=" if group=="MX1" else "MX1=")+"K*Ar2,"+group+"=")):
            calc = parsed(job(extra), 3)
            assert calc["input"]["source_text"] == extra
            assert calc["points"] == baseline["points"]
            assert sum("K*Ar2" in w and "отсутствует" in w for w in calc["warnings"]) == 1
            phases = [s for s in calc["points"][0]["result"]["species"] if s["phase"] == "condensed"]
            assert len(phases) == 2 and all(s["solution_group"] == group for s in phases)
    text = job(binary.replace("MX1=", "MX1=K*Ar2,MX2="), "--dos-output")
    assert text.returncode == 3
    report_text = text.stdout.decode("utf-8")
    assert report_text.count("отсутствует в базе и исключён: K*Ar2") == 1
    assert report_text.count("(MX2, раствор)") == 2
    for inactive in ("+2*Ar", "+1*Ar", "Ar2"):
        reference = parsed(job(binary.replace(";", ",DEL="+inactive+";")), 3)
        source = binary.replace(";", ",K*Ar2,DEL="+inactive+";")
        calc = parsed(job(source), 3)
        assert calc["points"] == reference["points"]
        assert calc["excluded_species"] == reference["excluded_species"]
        assert [w for w in calc["warnings"] if "K*Ar2" not in w] == reference["warnings"]
    for extra in (",K*Ar2,K*Ar02", ",K*Ar2(.1)", ",K*Na1", ",K*Ar2,DEL=K*Ar2"):
        assert job(binary.replace(";", extra+";")).returncode == 2
    # The manual's printed asterisk belongs only to charged or condensed
    # product prefixes. Preserve the copied input and literal metadata.
    star = "\uf0dd"
    pasted = mx_source.replace("*",star)
    for source in (pasted,manual_frame(pasted)):
        copied = parsed(job(source),3)
        assert copied["points"]==mx["points"] and copied["input"]["source_text"]==pasted
    for source in (
            "<Noion>P=.1,T=1000,[C]=1,[Ar]=1,DEL=K*C;",
            "<Noion>P=.1,T=1000,[C]=1,[Ar]=1,DEL=12*C;",
            "<Ion>P=.1,T=1000,[Ar]=1,FIX=+1*Ar-.1;",
            "<Noion<Incomp>P=.1,T=1000,[Ar]=1,FIX=K*Ar-.1;\nK*Ar,800,1500,50,5,0,0,0,0,0,-20000;\nEND",
            "<Ion<Inbibl>P=.1,T=1000,[Ar]=1;\nAr,300,6000,35,5,0,0,0,0,0,0;\n+1*Ar,300,6000,35,5,0,0,0,0,0,10000;\nENDEND"):
        plain = job(source)
        expected = parsed(plain,plain.returncode)
        assert expected["points"][0]["status"]=="ok"
        copied = parsed(job(source.replace("*",star)),plain.returncode)
        assert copied["points"]==expected["points"] and star in copied["input"]["source_text"]
    literal = parsed(job(f"<Noion>VAR=K{star}Ar,P=.1,T=1000,[Ar]=1;"),0)
    assert f"K{star}Ar" in literal["input"]["source_text"]
    assert job(mx_source.replace("k*Na","k?Na")).returncode==2
    assert job(f"<Noion>P=.1,T=1000,(100%Ar{star}2);").returncode==2
    for point in mx["points"]:
        assert point["status"]=="partial" and point["result"]["model"]=="experimental-binary-mx"
        assert "properties" not in point["result"] and abs(point["result"]["fixed_point_residual"])<1e-8
        assert point["result"]["estimated_properties"]["kind"]=="experimental"
        assert "gibbs_energy_J" not in point["result"]["estimated_properties"]
        assert abs(point["result"]["gas_volume_m3"]-.01)<1e-10
    assert abs(mx["points"][0]["result"]["pressure_Pa"]/589716.448-1)<1e-5
    estimate=mx["points"][0]["result"]["estimated_properties"]
    assert abs(estimate["enthalpy_J_per_kg"]/1032626.67-1)<1e-5
    assert abs(estimate["entropy_J_per_kg_K"]/3495.47749-1)<1e-5
    assert abs(estimate["internal_energy_J_per_kg"]-(estimate["enthalpy_J_per_kg"]-mx["points"][0]["result"]["pressure_Pa"]*.01))<1e-4
    # Exercise all inverse modes using the independently verified 1200 K
    # forward state; these are partial empirical results, not ASTRA evidence.
    middle=mx['points'][2]['result']
    e=middle['estimated_properties']
    mixture='(100%K68.1Na31.9),MX1=k*Na(1.414$0.001125$0$0),k*K(.262$.000878$0$0);'
    for constraint,axis,key in ((f"P={middle['pressure_Pa']/1e6:.17g}",'I','enthalpy_J_per_kg'),
                                (f"P={middle['pressure_Pa']/1e6:.17g}",'S','entropy_J_per_kg_K'),
                                ('V=.01','U','internal_energy_J_per_kg'),('V=.01','S','entropy_J_per_kg_K')):
        bounds=('1199.99','1200.01') if constraint.startswith('P=') else ('1100','1300')
        inverse=parsed(job(f"<Noion>{constraint},{axis}={e[key]/1000:.17g},{mixture}",'--t-min',bounds[0],'--t-max',bounds[1]),3)
        point=inverse['points'][0]
        assert inverse['status']=='partial' and point['status']=='partial',point
        assert abs(point['result']['temperature_K']-1200)<.01
        diagnostic=point['empirical_mx_inverse']
        assert diagnostic['searched_temperature_K']==[float(x) for x in bounds]
        assert abs(diagnostic['residual'])<=1e-8*diagnostic['scale']
        assert 'gibbs_energy_J' not in point['result']['estimated_properties']
    invalid_inverse=parsed(job(f"<Noion>V=.01,U=1e9,{mixture}",'--t-min','1150','--t-max','1250'),3)
    assert invalid_inverse['points'][0]['error'] and invalid_inverse['points'][0]['empirical_mx_inverse']['error']
    wide_pressure=parsed(job(f"<Noion>P={middle['pressure_Pa']/1e6:.17g},I={e['enthalpy_J_per_kg']/1000:.17g},{mixture}",'--t-min','1100','--t-max','1300'),3)
    assert wide_pressure['points'][0]['status']=='error' and wide_pressure['points'][0]['error']
    assert wide_pressure['points'][0]['empirical_mx_inverse']['searched_temperature_K']==[1100,1300]
    # Distinct targets verify that each point uses its own prepared input.
    pressure=middle['pressure_Pa']/1e6
    pressure_states=[parsed(job(f"<Noion>P={pressure:.17g},T={t},{mixture}"),3)['points'][0]['result'] for t in (1199.995,1200.005)]
    for constraint,axis,key,states in ((f'P={pressure:.17g}','I','enthalpy_J_per_kg',pressure_states),
                                      ('V=.01','U','internal_energy_J_per_kg',[mx['points'][3]['result'],mx['points'][1]['result']]),
                                      ('V=.01','S','entropy_J_per_kg_K',[mx['points'][3]['result'],mx['points'][1]['result']])):
        targets=','.join(f"{state['estimated_properties'][key]/1000:.17g}" for state in states)
        bounds=('1199.99','1200.01') if axis=='I' else ('1100','1300')
        series=parsed(job(f'<Noion>{constraint},{axis}={targets},{mixture}','--t-min',bounds[0],'--t-max',bounds[1]),3)
        assert len(series['points'])==2
        for point,t in zip(series['points'],(1199.995,1200.005) if axis=='I' else (1150,1250)):
            assert point['status']=='partial' and abs(point['result']['temperature_K']-t)<(.001 if axis=='I' else .01),point
    te_mixture=f'(100%K68.1Na31.9),MX1=k*Na({1.414/4.184:.17g}${.001125/4.184:.17g}$0$0),k*K({.262/4.184:.17g}${.000878/4.184:.17g}$0$0);'
    inverse_te=parsed(job(f"<Noion<InTE>V=.01,U={e['internal_energy_J_per_kg']/4184:.17g},{te_mixture}",'--t-min','1150','--t-max','1250'),3)
    assert abs(inverse_te['points'][0]['result']['temperature_K']-1200)<.01
    mx_text=job(mx_source,"--dos-output")
    assert mx_text.returncode==3 and "Экспериментальная оценка H" in mx_text.stdout.decode('utf-8')
    outside_source=mx_source.replace('<Noion<Step>','<Noion>').replace('T=1300,-50,1100','T=1350')
    outside=parsed(job(outside_source),3)['points'][0]['result']
    assert 'estimated_properties' not in outside and outside['estimated_hs_unavailable_reason']

    def check_mx_moles(report, state, *, dominant=False):
        rows = [x for x in state["species"] if x.get("solution_group")]
        lines = report.stdout.decode("utf-8").splitlines()
        shown = [x for x in rows if not dominant or x["amount_mol"] >= 1e-6]
        assert shown and sum(line.startswith("Мольная доля в MX") for line in lines) == len(shown)
        for row in rows:
            name, group, moles = row["name"], row["solution_group"], row["amount_mol"]
            amount = f"{name} ({group}, раствор) [конденсированная] = "
            fraction = f"Мольная доля в {group} для {name} = "
            amounts = [line[len(amount):] for line in lines if line.startswith(amount)]
            fractions = [line[len(fraction):] for line in lines if line.startswith(fraction)]
            if row not in shown:
                assert not amounts and not fractions
                continue
            assert len(amounts) == len(fractions) == 1, (name, lines)
            assert abs(float(amounts[0]) - moles) < 1e-10 * max(1, moles)
            total = sum(x["amount_mol"] for x in rows if x["solution_group"] == group)
            if total:
                assert abs(float(fractions[0]) - moles / total) < 1e-10, (name, fractions)
            else:
                assert fractions == ["не определена"]

    si="<Noion>P=.5,T=1300,[K]=1,[Na]=1,MX1=k*Na(1.414$0.001125$0$0),k*K(.262$.000878$0$0);"
    te=f"<Noion<InTE>P={.5/0.0980665:.17g},T=1300,[K]=1,[Na]=1,MX1=k*Na({1.414/4.184:.17g}${.001125/4.184:.17g}$0$0),k*K({.262/4.184:.17g}${.000878/4.184:.17g}$0$0);"
    si_result=parsed(job(si),3)['points'][0]['result']
    te_result=parsed(job(te),3)['points'][0]['result']
    assert si_result['gas_only'] is False and si_result['fixed_point_residual'] is not None
    assert abs(si_result['pressure_Pa']/te_result['pressure_Pa']-1)<1e-10
    assert all(abs(a['amount_mol']-b['amount_mol'])<1e-8 for a,b in zip(si_result['species'],te_result['species']))
    nonideal_report = job(si.replace("<Noion>", "<Noion<PrM<PrFull>"), "--dos-output")
    assert nonideal_report.returncode == 3
    check_mx_moles(nonideal_report, si_result)

    gas_source=si.replace('P=.5','P=.45')
    gas_doc=parsed(job(gas_source),3)
    gas_result=gas_doc['points'][0]['result']
    assert gas_doc['status']=='partial' and gas_result['gas_only'] is True
    assert 'estimated_properties' not in gas_result and gas_result['estimated_hs_unavailable_reason']
    assert all(item['amount_mol']==0 for item in gas_result['species'] if item['phase']=='condensed')
    for key in ('fixed_point_residual','correction_J_mol','correction_residual_J_mol','activity_fixed_point_residual_RT','sampled_composition_bounds'):
        assert gas_result[key] is None,(key,gas_result[key])
    assert gas_result['candidate_brackets']==[] and any('stability' in w.lower() or 'phase' in w.lower() for w in gas_result['warnings'])
    gas_text=job(gas_source,'--dos-output')
    assert gas_text.returncode==3 and 'невязка состава недоступны' in gas_text.stdout.decode('utf-8')
    gas_density=job(gas_source.replace('<Noion>','<Noion<PrC<PrFull>'),'--dos-output')
    assert gas_density.returncode==3
    assert 'K(L) (MX1, раствор) [конденсированная, моль/кг] = 0' in gas_density.stdout.decode('utf-8').splitlines()
    gas_k=float(re.search(r'^K \[газ, 1/см³\] = ([^\s]+)',gas_density.stdout.decode('utf-8'),re.M).group(1))
    gas_species={item['name']:item for item in gas_result['species']}
    expected_k=gas_species['K']['amount_mol']/gas_result['gas_volume_m3']*6.02214076e17
    assert abs(gas_k/expected_k-1)<1e-9
    composition={item['name']:item for item in si_result['species']}
    gas_total=sum(item['amount_mol'] for item in composition.values() if item['phase']=='gas')
    for mode in ('PrM','PrR','PrP','PrP<PrTE','PrC'):
        formatted=job(si.replace('<Noion>',f'<Noion<{mode}<PrFull>'),'--dos-output')
        assert formatted.returncode==3,(mode,formatted.stderr)
        output=formatted.stdout.decode('utf-8')
        gas=float(re.search(r'^K \[газ[^\]]*\] = ([^\s]+)',output,re.M).group(1))
        liquid=float(re.search(r'^K\(L\) \(MX1, раствор\) \[конденсированная[^\]]*\] = ([^\s]+)',output,re.M).group(1))
        expected_gas=composition['K']['amount_mol']
        expected_liquid=composition['K(L)']['amount_mol']
        if mode=='PrC':
            assert 'K [газ, 1/см³]' in output and 'K(L) (MX1, раствор) [конденсированная, моль/кг]' in output
            expected_gas=expected_gas/si_result['gas_volume_m3']*6.02214076e17
        elif mode!='PrM':
            expected_gas/=gas_total
            expected_liquid*=.0390983
            if mode.startswith('PrP'):expected_gas*=si_result['pressure_Pa']/(98066.5 if 'PrTE' in mode else 1e6)
        assert abs(gas/expected_gas-1)<1e-9,(mode,gas,expected_gas)
        assert abs(liquid/expected_liquid-1)<1e-9,(mode,liquid,expected_liquid)
        if 'PrTE' in mode:assert 'P, кгс/см²' in output
    dominant=job(si.replace('<Noion>','<Noion<PrDom>'),'--dos-output')
    full=job(si.replace('<Noion>','<Noion<PrFull>'),'--dos-output')
    assert dominant.returncode==full.returncode==3
    dominant_text=dominant.stdout.decode('utf-8');full_text=full.stdout.decode('utf-8')
    for item in si_result['species']:
        name=item['name']
        line=re.compile(r'^'+re.escape(name)+r'(?: \(MX1, раствор\))? \[(?:газ|конденсированная)\] = ',re.M)
        assert bool(line.search(full_text))
        assert bool(line.search(dominant_text))==(item['amount_mol']>=1e-6)
    # Ionized nonideal MX is still unsupported; P,I is covered above as an
    # explicitly partial inverse calculation.
    bad=job(si.replace('<Noion>','<Ion>'))
    assert bad.returncode==2 and not bad.stdout

    # Check trace balances separately from the bulk MX constituents.
    # A missing pure phase in the initial guess must not remove it from the search.
    oxides = parsed(job("<Noion>V=1,T=850,2050,[Zr]=.1,[Ca]=1,[O]=1,[Ar]=4,MX2=k*Zr,k*CaO;"), 0)
    assert len(oxides["points"]) == 2
    for point in oxides["points"]:
        result = point["result"]
        rows = result["species"]
        a = {x["name"]: x["amount_mol"] for x in rows}
        assert set(a) == set(point["candidates"])
        assert {x["name"] for x in rows if x.get("solution_group") == "MX2"} == {
            "CaO(cr)", "Zr(a)" if result["temperature_K"] == 850 else "Zr(b)"}
        ca = a["Ca"] + 2*a["Ca2"] + a.get("Ca(L)", 0)
        oxygen = a["O"] + 2*a["O2"] + 3*a["O3"] + a["ZrO"] + 2*sum(
            v for k,v in a.items() if k.startswith("ZrO2"))
        assert ca > 0 and oxygen > 0 and abs(ca/oxygen-1) < 1e-9
        assert abs(result["properties"]["ideal_gas_volume_m3"]-1) < 1e-9
    sulfide = parsed(job("<Noion>P=.1,T=500,[Zr]=1,[Si]=1,[S]=1,[Ar]=4,MX1=k*SiS,k*Zr;"), 0)
    rows = sulfide["points"][0]["result"]["species"]
    a = {x["name"]: x["amount_mol"] for x in rows}
    si = a["Si"] + 2*a["Si2"] + 3*a["Si3"]
    sulfur = a["S"] + a["S(L)"] + sum(i*a["S"+str(i)] for i in range(2,9)) + a["SiS2"] + a["SiS2(cr)"]
    assert 0 < si < 1e-30 and sulfur > 0 and abs(si/sulfur-1) < 1e-9

    # Repeating a mass portion in an MX feed affects the component
    # metadata, not the set of phases available from the same atoms.
    for coord in ("P=.1", "V=.01"):
        feed = f"<Noion>{coord},T=1200,(100%K68.1Na31.9),MX1=K*K,K*Na;"
        reference = parsed(job(feed), 0)["points"][0]
        for extra in ("(0%K68.1Na31.9)", "(0%He)", "(0%Tc)"):
            pair = parsed(job(feed.replace("(100%", extra+",(100%")), 0)
            assert pair["input"]["components"][0]["normalized_percent"] == 0
            assert pair["points"][0]["candidates"] == reference["candidates"]
            assert pair["points"][0]["result"] == reference["result"]
        split_feed = feed.replace("(100%K68.1Na31.9)", "(40%K68.1Na31.9[0$1]),(60%K68.1Na31.9[1000$2])")
        split_mx = parsed(job(split_feed), 0)
        assert [x["input_energy_kJ_kg"] for x in split_mx["input"]["components"]] == [0,1000]
        actual = split_mx["points"][0]
        assert abs(actual["initial_mixture_density"] - 1/.7) < 1e-10
        assert actual["candidates"] == reference["candidates"]
        for a,b in zip(actual["result"]["species"], reference["result"]["species"], strict=True):
            assert a["name"] == b["name"] and abs(a["amount_mol"]-b["amount_mol"]) < 1e-9
        variable = split_feed.replace("40%", "N0%").replace("MX1=", "N0=0,40,MX1=")
        series = parsed(job(variable), 0)["points"]
        assert len(series)==2 and series[0]["result"] == reference["result"]
        assert series[1]["result"] == actual["result"]
        assert job(feed.replace("100%","0%")).returncode != 0

    # Each composition owns the full thermodynamic grid. Repeated state
    # keys continue their named axes, whereas repeated N rows must survive.
    for header, group in (("<Noion>", ",MX1=K*K,K*Na"), ("<Noion<NoSol>", "")):
        for coordinate, values in (("P", (0.1, 0.2)), ("V", (0.01, 0.02))):
            a,b = values
            feed = ",(N0%K),(N1%Na),N0=40,60,N1=60,40" + group + ";"
            first = f"{coordinate}={a},{b}"
            for reverse in (False,True):
                axes = "T=1200,1300,"+first if reverse else first+",T=1200,1300"
                grid = parsed(job(header+axes+feed), 0)["points"]
                assert len(grid) == 8
                for index, pt in enumerate(grid):
                    k = (40,60)[index//4]
                    assert pt["composition"]["variables"] == {"N0": k, "N1": 100-k}
                    order = (index%2,index//2%2) if reverse else (index//2%2,index%2)
                    coord, temp = values[order[0]], (1200,1300)[order[1]]
                    single = f"{header}{coordinate}={coord},T={temp},({k}%K),({100-k}%Na){group};"
                    ref = parsed(job(single), 0)["points"][0]
                    assert pt["candidates"] == ref["candidates"] and pt["result"] == ref["result"]
                if not reverse:
                    baseline = grid
            for continued in (f"{coordinate}={a},{coordinate}={b},T=1200,T=1300",
                              f"{coordinate}={a},{a},{b},T=1200,1300,1300"):
                assert parsed(job(header+continued+feed), 0)["points"] == baseline
            step_header = header.replace(">", "<Step>")
            stepped = first+",T=1200,T=100,1300"
            assert parsed(job(step_header+stepped+feed), 0)["points"] == baseline

    mx_example = Path(__file__).resolve().parents[1]/"examples"/"mx-mixtures.inp"
    mx_points = parsed(invoke(mx_example), 0)["points"]
    assert len(mx_points)==8
    for i,pt in enumerate(mx_points):
        assert pt["parameters"]=={"V": (.01,.02)[i//2%2], "T": (1200,1300)[i%2]}
        assert pt["composition"]["variables"]["N0"] == (40,60)[i//4]
        assert any(row.get("solution_group")=="MX1" for row in pt["result"]["species"])

    # Component energies replace only I/U. Both pressures or volumes
    # remain independent for every N row, regardless of axis order.
    for coord, energy, lo, hi in (("P=.1,.12", "I", 3700, 4250), ("V=.01,.02", "U", 1000, 1200)):
        args = ("--t-min","1000","--t-max","1800")
        parts = f",(N0%K[{lo}]),(N1%Na[{hi}]),N0=40,60,N1=60,40,MX1=K*K,K*Na;"
        ref = parsed(job(f"<Noion>{coord},{energy}=0"+parts,*args), 0)["points"]
        assert len(ref)==4
        for line in (f"{coord},{energy}=0,100", f"{energy}=0,{energy}=100,{coord}"):
            report = parsed(job("<Noion>"+line+parts, *args), 0)
            assert report["input"]["component_energy_override"]["requested_values"] == [0,100]
            assert report["points"] == ref
        for pt,k in zip(ref,(40,40,60,60)):
            expected = (lo*k+hi*(100-k))/100
            assert abs(pt["composition"]["energy_kJ_kg"]-expected)<1e-8
        retained = parsed(job(f"<Noion>{coord},{energy}=0,100"+parts.replace(",(N0%", ",(0%He),(N0%"), *args), 3)
        assert len(retained["points"])==8 and "component_energy_override" not in retained["input"]

    # PrM keeps amounts for both solutions. Each fraction uses its own group only.
    salts = "<Noion<PrM<PrFull>V=.01,T=1300,(48%K1Cl),(48%NaCl),(4%Ar),"
    for na_group, k_group in (("MX1", "MX1"), ("MX2", "MX2"), ("MX1", "MX2")):
        k_clause = "K*K1Cl" if k_group == na_group else f"{k_group}=K*K1Cl"
        salt_job = f"{salts}{na_group}=K*NaCl,{k_clause};"
        salt_state = parsed(job(salt_job), 0)["points"][0]["result"]
        liquids = {x["name"]: x["solution_group"] for x in salt_state["species"]
                   if x.get("solution_group") and x["amount_mol"] > 0}
        assert liquids == {"NaCl(L)": na_group, "KCl(L)": k_group}
        salt_report = job(salt_job, "--dos-output")
        assert salt_report.returncode == 0
        check_mx_moles(salt_report, salt_state)

    empty_mx = "<Noion<PrM<PrFull>P=1,T=1300,[K]=1,[Na]=1,MX1=k*K,MX2=k*Na;"
    empty_state = parsed(job(empty_mx), 0)["points"][0]["result"]
    assert any(x.get("solution_group") == "MX1" and x["amount_mol"] == 0 for x in empty_state["species"])
    empty_report = job(empty_mx, "--dos-output")
    assert empty_report.returncode == 0
    check_mx_moles(empty_report, empty_state)

    # A component hidden by PrDom still contributes to the denominator.
    trace_mx = "<Noion<PrM<PrDom>P=.1,T=700,[K]=1,[Na]=1e-8,MX1=k*K,k*Na;"
    trace_state = parsed(job(trace_mx), 0)["points"][0]["result"]
    assert any(x["name"] == "Na(L)" and 0 < x["amount_mol"] < 1e-6 for x in trace_state["species"])
    trace_report = job(trace_mx, "--dos-output")
    assert trace_report.returncode == 0
    check_mx_moles(trace_report, trace_state, dominant=True)

    # Ideal K-Na solution: independent NASA9 chemical-potential root at 450 kPa.
    source = "<Noion>P=.45,T=1300,[K]=1,[Na]=1,MX1=k*K,k*Na;"
    ideal = parsed(job(source), 0)
    result = ideal["points"][0]["result"]
    assert result["model"] == "ideal-gas-ideal-solution"
    basis = ideal["input"]["element_moles"]["K"]
    assert abs(basis - ideal["input"]["element_moles"]["Na"]) < 1e-12
    species = {entry["name"]: entry for entry in result["species"]}
    expected = {"K": .713817765252, "Na": .555522620828, "K2": .027966895002,
                "Na2": .056442324280, "KNa": .098912182563,
                "K(L)": .131336262182, "Na(L)": .232680548050}
    assert set(species) == set(expected)
    for name, value in expected.items():
        assert abs(species[name]["amount_mol"]/basis - value) < 1e-7, (name, species[name], value)
        assert species[name].get("solution_group") == ("MX1" if name in ("K(L)", "Na(L)") else None)
    assert abs(species["K"]["amount_mol"] + 2*species["K2"]["amount_mol"] + species["KNa"]["amount_mol"] + species["K(L)"]["amount_mol"] - basis) < 1e-8
    assert abs(species["Na"]["amount_mol"] + 2*species["Na2"]["amount_mol"] + species["KNa"]["amount_mol"] + species["Na(L)"]["amount_mol"] - basis) < 1e-8
    text_ideal = job(source, "--dos-output")
    assert text_ideal.returncode == 0 and "MX1, раствор" in text_ideal.stdout.decode("utf-8")
    second = parsed(job(source.replace("MX1=", "MX2=")), 0)["points"][0]["result"]
    assert all(x.get("solution_group") == "MX2" for x in second["species"] if x["name"] in ("K(L)", "Na(L)"))
    two = parsed(job(source.replace("MX1=k*K,k*Na", "MX1=k*K,MX2=k*Na")), 0)["points"][0]["result"]
    numeric = parsed(job(source.replace("MX1=k*K,k*Na", "MX1=0*K,MX2=12*Na")), 0)
    assert numeric["points"][0]["result"] == two
    two_species = {x["name"]: x for x in two["species"]}
    assert two_species["K(L)"]["solution_group"] == "MX1" and two_species["Na(L)"]["solution_group"] == "MX2"
    # V approximates gas volume only; the true condensed volume is unknown.
    mx_v=result["properties"]["ideal_gas_volume_m3"]
    tv_source=f"<Noion>V={mx_v:.17g},T=1300,[K]=1,[Na]=1,MX1=k*K,k*Na;"
    mx_tv=parsed(job(tv_source),0)
    tv_result=mx_tv["points"][0]["result"]
    assert tv_result["volume_model"]=="gas_only_condensed_volume_ignored"
    assert any("Объём конденсата не учитывается" in w for w in mx_tv["warnings"])
    assert abs(tv_result["pressure_Pa"]/450000-1)<1e-7
    assert abs(tv_result["properties"]["ideal_gas_volume_m3"]/mx_v-1)<1e-9
    assert abs(tv_result["properties"]["internal_energy_J"]-(tv_result["properties"]["enthalpy_J"]-tv_result["pressure_Pa"]*mx_v))<1e-6
    tv_report=job(tv_source,"--dos-output")
    assert tv_report.returncode==0 and "U (без объёма конденсатов), кДж/кг" in tv_report.stdout.decode("utf-8")
    tv_species={x["name"]:x for x in tv_result["species"]}
    for name in expected:
        assert abs(tv_species[name]["amount_mol"]-species[name]["amount_mol"])<1e-5
        assert tv_species[name].get("solution_group")==species[name].get("solution_group")
    two_v=two["properties"]["ideal_gas_volume_m3"]
    two_tv=parsed(job(f"<Noion>V={two_v:.17g},T=1300,[K]=1,[Na]=1,MX1=k*K,MX2=k*Na;"),0)["points"][0]["result"]
    two_tv_species={x["name"]:x for x in two_tv["species"]}
    assert two_tv_species["K(L)"]["solution_group"]=="MX1" and two_tv_species["Na(L)"]["solution_group"]=="MX2"
    tv_grid=parsed(job(f"<Noion<List>V={mx_v:.17g},{mx_v*1.001:.17g},T=1300,1301,[K]=1,[Na]=1,MX1=k*K,k*Na;"),0)
    assert len(tv_grid["points"])==4 and all(x["status"]=="ok" for x in tv_grid["points"])
    tv_manual=parsed(job(tv_source,"--candidates","K,Na,K2,Na2,KNa,K(L),Na(L)"),0)
    assert abs(tv_manual["points"][0]["result"]["pressure_Pa"]/450000-1)<1e-7
    tv_deleted=parsed(job(tv_source.replace("MX1=","DEL=K2,MX1=")),0)
    assert "K2" not in {x["name"] for x in tv_deleted["points"][0]["result"]["species"]}
    no_tv_gas=parsed(job(tv_source,"--candidates","K(L),Na(L)"),3)
    assert no_tv_gas["points"][0]["status"]=="error"
    bad_volume=job(tv_source.replace(f"V={mx_v:.17g}","V=0"))
    assert bad_volume.returncode!=0
    zeros = parsed(job(source.replace("k*K,k*Na", "k*K(0$0$0$0),k*Na")), 0)
    assert zeros["points"][0]["result"]["model"] == "ideal-gas-ideal-solution"
    partial = parsed(job(source.replace("k*K,k*Na", "k*K(1$0$0$0),k*Na")),3)
    assert partial["points"][0]["status"]=="partial" and partial["points"][0]["result"]["model"]=="experimental-binary-mx"
    ion_mx = parsed(job(source.replace("<Noion>", "<Ion>")),0)["points"][0]["result"]
    assert ion_mx["ionized"] is True
    positive=sum(x["amount_mol"]*max(x["charge"],0) for x in ion_mx["species"])
    negative=sum(x["amount_mol"]*max(-x["charge"],0) for x in ion_mx["species"])
    assert positive>0 and negative>0 and abs(positive-negative)<1e-9*max(positive,negative)
    assert any(x["name"]=="e-" and x["amount_mol"]>0 for x in ion_mx["species"])
    default_ion=parsed(job(source.replace("<Noion>", "")),0)["points"][0]["result"]
    assert default_ion["ionized"] is True and abs(default_ion["charge_residual_mol"])<1e-9*positive
    ion_condensed=parsed(job(source.replace("<Noion>","<Ion>").replace("P=.45","P=1")),0)
    ion_condensed_result=ion_condensed["points"][0]["result"]
    assert ion_condensed_result["ionized"] and ion_condensed_result["charge_residual_mol"]==0
    assert all(x["amount_mol"]==0 for x in ion_condensed_result["species"] if x["phase"]=="gas")
    assert all(x.get("solution_group")=="MX1" for x in ion_condensed_result["species"] if x["name"] in ("K(L)","Na(L)"))
    assert any("объём конденсата неизвестен" in w for w in ion_condensed["warnings"])
    incomplete = parsed(job(source, "--candidates", "K,Na,K2,Na2,KNa,K(L)"), 3)
    assert "candidate list" in incomplete["points"][0]["error"]
    transition = parsed(job("<Noion>P=.1,T=371.01,[Na]=1,MX1=k*Na;"), 3)
    assert "ambiguous" in transition["points"][0]["error"]
    # HP must recover the same ideal-solution state within a verified interval.
    h = result["properties"]["enthalpy_J"]/1000
    hp_source = f"<Noion>P=.45,I={h:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;"
    hp = parsed(job(hp_source, "--t-min", "1200", "--t-max", "1400"), 0)
    hp_result = hp["points"][0]["result"]["tp_result"]
    assert abs(hp_result["temperature_K"]-1300)<1e-4
    assert hp_result["model"]=="ideal-gas-ideal-solution"
    hp_species={x["name"]:x for x in hp_result["species"]}
    for name in expected:
        assert abs(hp_species[name]["amount_mol"]-species[name]["amount_mol"])<1e-5
        assert hp_species[name].get("solution_group")==species[name].get("solution_group")
    for name in ("enthalpy_J","entropy_J_per_K","gibbs_energy_J"):
        assert abs(hp_result["properties"][name]-result["properties"][name])<1e-6*max(1,abs(result["properties"][name]))
    hp_report = job(hp_source.replace("<Noion>", "<Noion<PrM<PrFull>"),
                    "--t-min", "1200", "--t-max", "1400", "--dos-output")
    assert hp_report.returncode == 0
    check_mx_moles(hp_report, hp_result)
    unreachable=parsed(job(hp_source.replace(f"I={h:.17g}","I=1e9"),"--t-min","1200","--t-max","1400"),3)
    assert unreachable["points"][0]["status"]=="error"
    hp_boundary=parsed(job(hp_source,"--t-min","300","--t-max","400"),3)
    assert hp_boundary["points"][0]["status"]=="error"
    two_h=two["properties"]["enthalpy_J"]/1000
    two_hp=parsed(job(f"<Noion>P=.45,I={two_h:.17g},[K]=1,[Na]=1,MX1=k*K,MX2=k*Na;","--t-min","1200","--t-max","1400"),0)
    two_hp_result=two_hp["points"][0]["result"]["tp_result"]
    assert abs(two_hp_result["temperature_K"]-1300)<1e-4
    two_hp_species={x["name"]:x for x in two_hp_result["species"]}
    assert two_hp_species["K(L)"]["solution_group"]=="MX1" and two_hp_species["Na(L)"]["solution_group"]=="MX2"
    names="K,Na,K2,Na2,KNa,K(L),Na(L)"
    manual_hp=parsed(job(hp_source,"--t-min","1200","--t-max","1400","--candidates",names),0)
    assert abs(manual_hp["points"][0]["result"]["tp_result"]["temperature_K"]-1300)<1e-4
    # Manual candidate lists may include species requiring absent elements;
    # they must be filtered independently for each composition point.
    alkali_names="Na,Na2,Na(L),K,K2,K(L)"
    na_mx=parsed(job("<Noion>P=.1,T=600,[Na]=1,MX1=k*Na;","--candidates",alkali_names),0)
    na_point=na_mx["points"][0]
    assert all(not x["name"].startswith("K") for x in na_point["result"]["species"])
    na_h=na_point["result"]["properties"]["enthalpy_J"]/1000
    na_hp=parsed(job(f"<Noion>P=.1,I={na_h:.17g},[Na]=1,MX1=k*Na;","--candidates",alkali_names,"--t-min","500","--t-max","650"),0)
    assert abs(na_hp["points"][0]["result"]["tp_result"]["temperature_K"]-600)<1e-3
    mx_series="<Noion>P=.1,T=600,(N1%Na),(N2%K),N1=100,0,N2=0,100,MX1=k*Na,k*K;"
    varying=parsed(job(mx_series,"--candidates",alkali_names),0)
    mx_rows=mx_series.replace("N1=100,0,N2=0,100","N1=100,N2=0,N1=0,N2=100")
    assert parsed(job(mx_rows,"--candidates",alkali_names),0)["points"]==varying["points"]
    for point,prefix in zip(varying["points"],("Na","K")):
        present={item["name"] for item in point["result"]["species"]}
        assert f"{prefix}(L)" in present
        assert not any(name.startswith("K" if prefix=="Na" else "Na") for name in present)
    low=parsed(job(source.replace("T=1300","T=1250")),0)["points"][0]["result"]
    low_h=low["properties"]["enthalpy_J"]/1000
    series=parsed(job(f"<Noion>P=.45,I={low_h:.17g},{h:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;","--t-min","1200","--t-max","1400"),0)
    assert len(series["points"])==2 and all(abs(point["result"]["tp_result"]["temperature_K"]-t)<1e-3 for point,t in zip(series["points"],(1250,1300)))

    # Only the effective DEL entries may change the state. The missing
    # neutral gets a warning, the disabled ion does not.
    del_prefix="<Noion>P=.1,T=850,1000,1200,[Ar]=1,[K]=1,[Na]=1,MX1=K*K,FIX=K-.001,DEL="
    reference=parsed(job(del_prefix+"Na2;"),0)
    for absent in ("Ar9","+2*Ar"):
        reduced=parsed(job(del_prefix+absent+",Na2;"),0)
        assert reduced["points"]==reference["points"]
        assert reduced["excluded_species"]==[{"input":"Na2","resolved":"Na2"}]
        assert any("DEL="+absent in w for w in reduced["warnings"])==(absent=="Ar9")
    for excluded in ("K*Na","12*Na"):
        phase_del=parsed(job(del_prefix+excluded+";"),0)
        assert phase_del["excluded_species"][0]["phases"]==["Na(cr)","Na(L)"]
        for point in phase_del["points"]:
            assert not {"Na(cr)","Na(L)"}.intersection(point["candidates"])
            assert any(x.get("solution_group")=="MX1" for x in point["result"]["species"])

    # A fully pinned Ar carrier leaves one liquid and its saturated vapor.
    # TP and TV must agree without counting Ar as a free gas a second time.
    pinned_mix="T=1000,(3.9948%Ar),(96.0052%Na),MX1=K*Na,FIX=Ar-1;"
    pinned_p=parsed(job("<Noion>P=.1,"+pinned_mix),0)["points"][0]
    assert "Ar" not in pinned_p["candidates"]
    volume_m3=pinned_p["result"]["properties"]["ideal_gas_volume_m3"]
    pinned_v=parsed(job(f"<Noion>V={volume_m3:.17g},"+pinned_mix),0)["points"][0]
    for point in (pinned_p,pinned_v):
        gas=point["result"]
        assert abs(gas["pressure_Pa"]-1e5)<1e-4
        by_name={a["name"]:a for a in gas["species"]}
        assert len(by_name)==len(gas["species"]) and by_name["Ar"]["amount_mol"]==1
        assert by_name["Na(L)"]["solution_group"]=="MX1" and by_name["Na(L)"]["amount_mol"]>40
        assert 0.22<by_name["Na"]["amount_mol"]<0.23
        for key in ("enthalpy_J","entropy_J_per_K"):
            assert abs(gas["properties"][key]-pinned_p["result"]["properties"][key])<1e-5
    # Rebuilding an Incomp V,U bracket must retain the user's products,
    # including FIX, and leave an explicit search interval untouched.
    uv_rows=("\nAr,300,6000,50,5,0,0,0,0,0,0;\nAr2,1500,2000,100,5,0,0,0,0,0,0;"
             "\nHe,300,6000,45,5,0,0,0,0,0,0;\nEND")
    uv_mix="<Noion<Incomp>V=1,U=1719.82,(50%Ar),(50%He)"
    uv_fuel=("<Noion<Incomp>V=1,U=0,FUEL=(H2[5000]),OX=(O2[5000]),ALPHA=.5,1,2;"
             "\nH2,300,6000,35,5,0,0,0,0,0,0;\nEND")
    for uv_source,index,limit in ((uv_mix+",FIX=Ar2-1;"+uv_rows,0,999.99032),(uv_fuel,1,4094.4798)):
        automatic_points=parsed(job(uv_source),3)["points"]
        products=automatic_points[index]["candidates"]
        assert products
        uv_args=("--candidates",",".join(products))
        manual_points=parsed(job(uv_source,*uv_args),3)["points"]
        assert len(manual_points)==len(automatic_points)
        for manual,auto in zip(manual_points,automatic_points):
            assert manual["candidates"]==products
            assert manual["result"]["tv_result"]["species"]==auto["result"]["tv_result"]["species"]
        assert abs(manual_points[index]["result"]["tv_result"]["temperature_K"]-limit)<.001
        assert any("расширении границ" in w for w in manual_points[index]["warnings"])
        if uv_source!=uv_fuel:
            for recovered in (manual_points[index],automatic_points[index]):
                assert any("Ar2" in w and "экстраполяция" in w for w in recovered["warnings"])
        bounded=parsed(job(uv_source,*uv_args,"--t-min","1000","--t-max","4000"),3)["points"]
        assert [i for i,p in enumerate(bounded) if "error" in p]==[index]
    subset=parsed(job(uv_mix+";"+uv_rows,"--candidates","Ar,He"),3)["points"][0]
    assert subset["candidates"]==["Ar","He"]
    assert abs(subset["result"]["tv_result"]["temperature_K"]-992.71423)<.001

    # A closed table has no NASA fallback. Rebuild only the requested
    # gases and the mandatory FIX row on either side of the default range.
    for directive in ("Inbibl","Incomp"):
        private_rows=uv_rows.replace("1500,2000","300,6000")+"END"
        private=uv_mix.replace("Incomp",directive).replace("1719.82","1719.82,3095.67,8000")
        private+=",FIX=Ar2-1;"+private_rows
        listed=("--candidates","Ar,He")
        automatic_points=parsed(job(private),3)["points"]
        manual_points=parsed(job(private,*listed),3)["points"]
        bounded=parsed(job(private,*listed,"--t-min","1000","--t-max","4000"),3)["points"]
        assert len(manual_points)==len(automatic_points)==len(bounded)==3
        for i,point in enumerate(manual_points):
            assert point["candidates"]==["Ar","He"] and point["status"]=="ok"
            assert point["result"]==automatic_points[i]["result"]
            t=point["result"]["tv_result"]["temperature_K"]
            assert (t<1000 if i==0 else t>4000 if i==2 else 1000<t<4000)
            assert any("расширении границ" in w for w in point.get("warnings",[]))==(i!=1)
            assert bounded[i]["status"]==("ok" if i==1 else "error")
        restricted=parsed(job(uv_mix.replace("Incomp",directive)+";"+private_rows,*listed),3)["points"][0]
        assert restricted["candidates"]==["Ar","He"]
        assert abs(restricted["result"]["tv_result"]["temperature_K"]-992.71423)<.001

    # MX uses only the listed free products. FIX is accounted for once,
    # whether its species was copied into the list or not.
    for mode,fixed,product,extra in (("Noion","K","K",""),("Ion","+1*K","K+",",K,e-")):
        manual_feed=f"<{mode}>P=.1,T=1010,[K]=1,[Na]=1,[He]=1,MX1=K*K,K*Na,FIX={fixed}-.001;"
        allowed="He,Na,K(L),Na(L)"+extra
        for names_in in (allowed,allowed+","+product):
            point=parsed(job(manual_feed,"--candidates",names_in),0)["points"][0]
            assert point["candidates"]==allowed.split(",")
            amounts=point["result"]["species"]
            assert len(amounts)==len(point["candidates"])+1
            by_product={a["name"]:a["amount_mol"] for a in amounts}
            assert set(by_product)==set(point["candidates"])|{product} and by_product[product]==.001
            if mode=="Ion":
                assert abs(by_product["e-"]-.001)<1e-12
        h_mx=point["result"]["properties"]["enthalpy_J"]/1000
        selected=parsed(job(manual_feed.replace("T=1010",f"I={h_mx:.17g}"),"--candidates",allowed,
                            "--t-min","1009","--t-max","1011"),0)["points"][0]
        assert abs(selected["result"]["tp_result"]["temperature_K"]-1010)<.001
        for bad in (allowed.replace("He,",""),allowed+",He",allowed.replace(",K(L)","")):
            assert parsed(job(manual_feed,"--candidates",bad),3)["points"][0]["error"]
        if mode=="Ion":
            missing_e=parsed(job(manual_feed,"--candidates",allowed.replace(",e-","")),3)
            assert "e-" in missing_e["points"][0]["error"]
    # The inverse must validate the whole state even when all free
    # candidates are condensed or the inventory is completely fixed.
    for feed in ("[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na,FIX=K-.001",
                 "[K]=1,[Na]=1,MX1=K*K,K*Na,FIX=K-.001,Na-.1,DEL=K1Na,Na2,K2",
                 "[K]=1,MX1=K*K,FIX=K-25.576559594662683"):
        for first in ("P=.1","V=.01"):
            prefix=f"<Noion>{first},"
            forward=parsed(job(f"{prefix}T=1010,{feed};"),0)["points"][0]["result"]
            props=forward["properties"]
            energy=props["enthalpy_J"]
            tv=first.startswith("V")
            if tv:
                energy-=forward["pressure_Pa"]*props["ideal_gas_volume_m3"]
            for axis,target in (("S",props["entropy_J_per_K"]),("U" if tv else "I",energy)):
                inverse=parsed(job(f"{prefix}{axis}={target/1000:.17g},{feed};",
                                   "--t-min","1009","--t-max","1011"),0)["points"][0]
                recovered=inverse["result"]["tv_result" if tv else "tp_result"]
                assert abs(recovered["temperature_K"]-1010)<1e-3
                assert "K" not in inverse["candidates"]
                assert [a["amount_mol"] for a in recovered["species"] if a["name"]=="K"]==[
                    a["amount_mol"] for a in forward["species"] if a["name"]=="K"]
    # A prescribed pure phase is outside MX and contributes no gas
    # volume. Its H and S must still enter all four inverse targets.
    for first in ("P=.1","V=.01"):
        for mode,extra in (("Noion",""),("Ion",",+1*K-.001")):
            prefix=f"<{mode}>{first},"
            feed=f"[K]=1,[Na]=1,[Ar]=1,MX1=K*K,FIX=K*Na-1{extra};"
            doc=parsed(job(prefix+"T=1150,"+feed),0)
            point=doc["points"][0]
            assert point["fixed_species"][0]["resolved"]=="Na(L)"
            assert not {"Na(cr)","Na(L)"}.intersection(point["candidates"])
            volume=first.startswith("V")
            if volume:
                assert any("объём" in w.lower() and "FIX" in w for w in doc["warnings"])
            state=point["result"]
            props=state["properties"]
            energy=props["enthalpy_J"]-(state["pressure_Pa"]*props["ideal_gas_volume_m3"] if volume else 0)
            checked=[state]
            for axis,target in (("S",props["entropy_J_per_K"]),("U" if volume else "I",energy)):
                inverse=parsed(job(prefix+f"{axis}={target/1000:.17g},"+feed,
                                   "--t-min","1147","--t-max","1152"),0)["points"][0]
                checked.append(inverse["result"]["tv_result" if volume else "tp_result"])
            for state in checked:
                assert abs(state["temperature_K"]-1150)<1e-3
                rows={a["name"]:a for a in state["species"]}
                assert len(rows)==len(state["species"])
                assert rows["Na(L)"]["amount_mol"]==1 and not rows["Na(L)"].get("solution_group")
                assert rows["K(L)"]["solution_group"]=="MX1"
                if extra:
                    assert rows["K+"]["amount_mol"]==.001
    conflict=parsed(job("<Noion>P=.1,T=1000,[K]=1,[Na]=1,MX1=K*K,K*Na,FIX=K*K-.1;"),3)
    assert "conflicts with FIX" in conflict["points"][0]["error"]
    # The NASA model has additional anions. Requiring e- alone to
    # balance the fixed cation would overestimate its amount.
    for first in ("P=.1","V=.01"):
        feed="[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na,FIX=+1*K-.001;"
        direct=parsed(job(f"<Ion>{first},T=1010,{feed}"),0)["points"][0]
        assert "K+" not in direct["candidates"]
        state=direct["result"]
        props=state["properties"]
        volume=first.startswith("V")
        energy=props["enthalpy_J"]-(state["pressure_Pa"]*props["ideal_gas_volume_m3"] if volume else 0)
        checked=[state]
        for axis,target in (("S",props["entropy_J_per_K"]),("U" if volume else "I",energy)):
            document=parsed(job(f"<Ion>{first},{axis}={target/1000:.17g},{feed}",
                                "--t-min","1008","--t-max","1011"),0)
            inv=document["points"][0]
            assert document["candidates"]==inv["candidates"] and "K+" not in inv["candidates"]
            checked.append(inv["result"]["tv_result" if volume else "tp_result"])
        for value in checked:
            assert abs(value["temperature_K"]-1010)<1e-4
            rows=value["species"]
            n={a["name"]:a["amount_mol"] for a in rows}
            assert n["K+"]==.001 and len(n)==len(rows)
            assert 0<n["e-"]<.001 and n["K-"]>0 and n["Na-"]>0
            assert abs(sum(a["charge"]*a["amount_mol"] for a in rows))<1e-12
            assert value["max_kkt_residual"]<1e-8
    # Each sign group has an exactly representable total. One order
    # rounds its intermediate sum, which must not change the result.
    ion_feed="<Ion>P=.1,T=1000,[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na,FIX="
    first_amounts=None
    for fixed in ("+1*K-.1,+1*Na-.03,+1*Ar-.5","+1*K-.1,+1*Ar-.5,+1*Na-.03"):
        state=parsed(job(ion_feed+fixed+";"),0)["points"][0]["result"]
        amounts={row["name"]:row["amount_mol"] for row in state["species"]}
        assert amounts["K+"]==.1 and amounts["Na+"]==.03 and amounts["Ar+"]==.5
        if first_amounts is not None:
            assert all(abs(n-first_amounts[name])<1e-10 for name,n in amounts.items())
        first_amounts=amounts
    split=ion_feed.replace("MX1=K*K,K*Na","MX1=K*K,MX2=K*Na")
    for fix in ("+1*K-.001,K-.001","+1*K-.001,DEL=K"):
        state=parsed(job(split+fix+";"),0)["points"][0]["result"]
        n={a["name"]:a["amount_mol"] for a in state["species"]}
        assert n["K+"]==.001 and n.get("K")==(.001 if "DEL" not in fix else None)
        assert abs(state["charge_residual_mol"])<1e-12
    # Sum the original charges, including the low part of every
    # addition. Rounding the two cations before subtracting e- would
    # incorrectly report a zero residual for the fully specified gas.
    for fixed in ("+1*K-.001,+1*Na-.01","+1*Na-.01,+1*K-.001"):
        state=parsed(job(ion_feed+fixed+";"),0)["points"][0]["result"]
        rows=state["species"]
        amounts={row["name"]:row["amount_mol"] for row in rows}
        assert amounts["K+"]==.001 and amounts["Na+"]==.01
        assert state["charge_residual_mol"]==math.fsum(a["amount_mol"]*a["charge"] for a in rows)
    for fixed in ("+1*Ar-.1,+1*He-.01","+1*He-.01,+1*Ar-.1"):
        for rest in ("",",Ar-22.65281690112003,He-22.74281690112003"):
            src="<Ion>P=.1,T=1000,[Ar]=1,[He]=1,FIX="+fixed+rest+";"
            state=parsed(job(src),0)["points"][0]["result"]
            amounts={row["name"]:row["amount_mol"] for row in state["species"]}
            assert amounts["Ar+"]==.1 and amounts["He+"]==.01 and abs(amounts["e-"]-.11)<1e-12
            assert state["charge_residual_mol"]==math.fsum([.1,.01,-amounts["e-"]])
            if rest:
                assert state["iterations"]==0 and state["charge_residual_mol"]==math.fsum([.1,.01,-.11])!=0
    small=parsed(job(ion_feed+"+1*K-.000000000001;"),3)
    assert "FIX" in small["points"][0]["error"] and "K+" in small["points"][0]["error"]
    for invalid_mx in ("<Ion>P=.1,T=1000,[K]=1,[Na]=1,MX1=K*K,K*Na,FIX=-1*Na-.1;",
                       "<Ion>P=.1,T=1000,[K]=1,[Na]=1,MX1=K*K,K*Na,FIX=e--.1;"):
        failure=job(invalid_mx)
        assert failure.returncode==2 and b"MX1/MX2" in failure.stderr

    # P,S uses the same fixed phase mapping, including entropy of mixing.
    mx_s=result["properties"]["entropy_J_per_K"]/1000
    mx_ps_source=f"<Noion>P=.45,S={mx_s:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;"
    mx_ps_args=("--t-min","1299.9","--t-max","1300.1")
    mx_ps=parsed(job(mx_ps_source,*mx_ps_args),0)
    mx_ps_result=mx_ps["points"][0]["result"]["tp_result"]
    assert abs(mx_ps_result["temperature_K"]-1300)<1e-3
    mx_ps_species={x["name"]:x for x in mx_ps_result["species"]}
    for name in expected:
        assert abs(mx_ps_species[name]["amount_mol"]-species[name]["amount_mol"])<1e-4
        assert mx_ps_species[name].get("solution_group")==species[name].get("solution_group")
    assert mx_ps_result["model"]=="ideal-gas-ideal-solution"
    mx_ps_report=job(mx_ps_source,*mx_ps_args,"--dos-output")
    assert mx_ps_report.returncode==0 and "MX1, раствор" in mx_ps_report.stdout.decode("utf-8")
    liquid=parsed(job(source.replace("P=.45","P=1")),0)["points"][0]["result"]
    liquid_s=liquid["properties"]["entropy_J_per_K"]/1000
    liquid_ps=parsed(job(f"<Noion>P=1,S={liquid_s:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;",*mx_ps_args),0)
    assert liquid_ps["points"][0]["result"]["tp_result"]["properties"]["ideal_gas_volume_m3"]==0
    assert any("объём конденсата неизвестен" in w for w in liquid_ps["warnings"])
    two_s=two["properties"]["entropy_J_per_K"]/1000
    two_ps=parsed(job(f"<Noion>P=.45,S={two_s:.17g},[K]=1,[Na]=1,MX1=k*K,MX2=k*Na;",*mx_ps_args),0)["points"][0]["result"]["tp_result"]
    two_ps_species={x["name"]:x for x in two_ps["species"]}
    assert two_ps_species["K(L)"]["solution_group"]=="MX1" and two_ps_species["Na(L)"]["solution_group"]=="MX2"
    na_s=na_point["result"]["properties"]["entropy_J_per_K"]/1000
    na_ps=parsed(job(f"<Noion>P=.1,S={na_s:.17g},[Na]=1,MX1=k*Na;","--candidates",alkali_names,"--t-min","599.9","--t-max","600.1"),0)
    assert abs(na_ps["points"][0]["result"]["tp_result"]["temperature_K"]-600)<1e-3
    assert all(not x["name"].startswith("K") for x in na_ps["points"][0]["result"]["tp_result"]["species"])
    near_low=parsed(job(source.replace("T=1300","T=1299.98")),0)["points"][0]["result"]["properties"]["entropy_J_per_K"]/1000
    ps_series=parsed(job(f"<Noion>P=.45,S={near_low:.17g},{mx_s:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;",*mx_ps_args),0)
    assert len(ps_series["points"])==2 and all(abs(point["result"]["tp_result"]["temperature_K"]-t)<1e-3 for point,t in zip(ps_series["points"],(1299.98,1300)))
    bad_ps=parsed(job(mx_ps_source.replace(f"S={mx_s:.17g}","S=1e9"),*mx_ps_args),3)
    assert bad_ps["points"][0]["status"]=="error"
    boundary_ps=parsed(job(mx_ps_source,"--t-min","300","--t-max","400"),3)
    assert boundary_ps["points"][0]["status"]=="error"
    manual_boundary=parsed(job(mx_ps_source,"--t-min","350","--t-max","400","--candidates",names),3)
    assert "MX P,S" in manual_boundary["points"][0]["error"]
    # Missing/incompatible MX components are reported; remaining phases still run.
    absent_tp=parsed(job("<Noion>P=.1,T=1300,[N]=2,MX1=k*Na;","--candidates","N,N2"),0)
    absent_s=absent_tp["points"][0]["result"]["properties"]["entropy_J_per_K"]/1000
    absent_ps=parsed(job(f"<Noion>P=.1,S={absent_s:.17g},[N]=2,MX1=k*Na;","--candidates","N,N2","--t-min","1299.9","--t-max","1300.1"),0)
    assert abs(absent_ps["points"][0]["result"]["tp_result"]["temperature_K"]-1300)<1e-3
    assert any("не осталось доступных компонентов" in w for w in absent_ps["warnings"])
    # With all solution components absent, each condensate is a pure phase.
    # Reuse the ordinary equilibrium at every probe, including ionized P,T.
    for coord,feed in (("<Noion>V=.01","(100%K68.1Na31.9)"),
                       ("<Noion>P=.1","[C]=1,[O]=1,[Ar]=1"),
                       ("<Ion>P=.1","[C]=1,[O]=1,[Ar]=1")):
        direct=f"{coord},T=1200,{feed}"
        base=parsed(job(direct+";"),0)["points"][0]["result"]
        empty_mx=",MX1=K*SiO2,K*FeO;"
        doc=parsed(job(direct+empty_mx),0)
        assert any("не осталось доступных компонентов" in w for w in doc["warnings"])
        state=doc["points"][0]["result"]
        assert state["species"]==base["species"] and state["pressure_Pa"]==base["pressure_Pa"]
        assert all("solution_group" not in a for a in state["species"])
        tv=coord.startswith("<Noion>V")
        for axis,key in (("U","internal_energy_J") if tv else ("I","enthalpy_J"), ("S","entropy_J_per_K")):
            target=base["properties"][key]/1000
            inverse=parsed(job(f"{coord},{axis}={target:.17g},{feed}"+empty_mx,
                               "--t-min","1199.9","--t-max","1200.1"),0)
            recovered=inverse["points"][0]["result"]["tv_result" if tv else "tp_result"]
            assert abs(recovered["temperature_K"]-1200)<1e-3
            assert not any(a.get("solution_group") for a in recovered["species"])
    for bad in (mx_ps_source.replace("Noion","Ion").replace("MX1=","FIX=e--.1,MX1="),):
        invalid=job(bad,*mx_ps_args)
        assert invalid.returncode==2 and not invalid.stdout and b"MX1/MX2" in invalid.stderr

    # Inverse modes recover independently checked forward states, including
    # a charged gas and an all-condensed ionized state.
    for pressure,forward in ((.45,ion_mx),(1,ion_condensed_result)):
        for axis,key in (("I","enthalpy_J"),("S","entropy_J_per_K")):
            target=forward["properties"][key]/1000
            inverse=parsed(job(f"<Ion>P={pressure}, {axis}={target:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;",*mx_ps_args),0)
            state=inverse["points"][0]["result"]["tp_result"]
            assert state["ionized"] and abs(state["temperature_K"]-1300)<1e-3
            got={x["name"]:x for x in state["species"]}
            for entry in forward["species"]:
                assert abs(got[entry["name"]]["amount_mol"]-entry["amount_mol"])<1e-4
                assert got[entry["name"]].get("solution_group")==entry.get("solution_group")
            if pressure==1:
                assert any("объём конденсата неизвестен" in w for w in inverse["warnings"])
    # Rebuild the charged two-phase reference at its gas volume.
    ion_v=ion_mx["properties"]["ideal_gas_volume_m3"]
    ion_u=ion_mx["properties"]["enthalpy_J"]-450000*ion_v
    for axis,target in (("T",1300),("U",ion_u/1000),("S",ion_mx["properties"]["entropy_J_per_K"]/1000)):
        job_text=f"<Ion>V={ion_v:.17g},{axis}={target:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;"
        doc=parsed(job(job_text,*mx_ps_args),0)
        state=doc["points"][0]["result"]
        if axis!="T":
            state=state["tv_result"]
        assert state["ionized"] and abs(state["temperature_K"]-1300)<1e-3
        assert abs(state["pressure_Pa"]/450000-1)<1e-6
        assert state["volume_model"]=="gas_only_condensed_volume_ignored"
        assert abs(state["properties"]["ideal_gas_volume_m3"]/ion_v-1)<1e-9
        assert abs(state["properties"]["internal_energy_J"]-ion_u)<.01
        assert any("Объём конденсата не учитывается" in w for w in doc["warnings"])
        got={x["name"]:x for x in state["species"]}
        assert got["e-"]["amount_mol"]>0
        for entry in ion_mx["species"]:
            current=got[entry["name"]]
            assert current.get("solution_group")==entry.get("solution_group")
            assert abs(current["amount_mol"]/entry["amount_mol"]-1)<1e-5
        pos=sum(x["amount_mol"]*max(x["charge"],0) for x in got.values())
        neg=sum(x["amount_mol"]*max(-x["charge"],0) for x in got.values())
        assert pos>0 and abs(neg/pos-1)<1e-9 and abs(state["charge_residual_mol"])<1e-9*pos
    for axis,key in (("U","internal_energy_J"),("S","entropy_J_per_K")):
        target=tv_result["properties"][key]/1000
        inverse=parsed(job(f"<Noion>V={mx_v:.17g},{axis}={target:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;",*mx_ps_args),0)
        state=inverse["points"][0]["result"]["tv_result"]
        assert abs(state["temperature_K"]-1300)<1e-3 and abs(state["pressure_Pa"]/450000-1)<1e-6
        assert state["volume_model"]=="gas_only_condensed_volume_ignored"
        assert abs(state["properties"]["internal_energy_J"]-(state["properties"]["enthalpy_J"]-state["pressure_Pa"]*mx_v))<1e-5
        assert any("Объём конденсата не учитывается" in w for w in inverse["warnings"])

    # Pure phases are also available without MX in P,S. Single-component MX
    # phases provide a forward reference with the same ideal pure-phase model.
    for mode in ("Noion", "Ion"):
        for temperature,mixture in ((600,False),(1010,True)):
            elements="[K]=1,[Na]=1" if mixture else "[Na]=1"
            groups="MX1=k*K,MX2=k*Na" if mixture else "MX1=k*Na"
            gas="K,Na,K2,Na2,KNa" if mixture else "Na,Na2"
            ions=(",K+,Na+,K-,Na-,K2+,e-" if mixture else ",Na+,Na-,e-") if mode=="Ion" else ""
            phases=",K(L),Na(L)" if mixture else ",Na(L)"
            candidates=gas+ions+phases
            forward=parsed(job(f"<{mode}>P=.1,T={temperature},{elements},{groups};","--candidates",candidates),0)["points"][0]["result"]
            target=forward["properties"]["entropy_J_per_K"]/1000
            args=("--candidates",candidates,"--t-min",str(temperature-.1),"--t-max",str(temperature+.1))
            inverse=parsed(job(f"<{mode}>P=.1,S={target:.17g},{elements};",*args),0)
            state=inverse["points"][0]["result"]["tp_result"]
            assert abs(state["temperature_K"]-temperature)<1e-3
            got={x["name"]:x for x in state["species"]}
            for entry in forward["species"]:
                assert abs(got[entry["name"]]["amount_mol"]-entry["amount_mol"])<1e-4
                assert not got[entry["name"]].get("solution_group")
            if not mixture:
                assert state["properties"]["ideal_gas_volume_m3"]==0
                assert any("объём конденсата неизвестен" in w for w in inverse["warnings"])

    # Dif requests unavailable diffusion output without changing equilibrium.
    plain_dif = parsed(job("<Noion>P=.1,T=1000,(100%N2);", "--candidates", "N2"), 0)
    with_dif = parsed(job("<Noion<Dif>P=.1,T=1000,(100%N2);", "--candidates", "N2"), 0)
    assert with_dif["points"][0]["result"]["species"] == plain_dif["points"][0]["result"]["species"]
    assert any("коэффициенты диффузии" in w and "не рассчитываются" in w and "недоступны" in w for w in with_dif["warnings"])
    text_dif = job("<Noion<Dif>P=.1,T=1000,(100%N2);", "--candidates", "N2", "--dos-output")
    assert text_dif.returncode == 0 and "коэффициенты диффузии" in text_dif.stdout.decode("utf-8")

    # Expanded names remain usable in DOS FIX/DEL; isomers stay distinct.
    for name,spelling,formula in (
            ("AlO2H2","AlO2H2","[Al]=1,[O]=2,[H]=2"),
            ("AlO3H3","AlO3H3","[Al]=1,[O]=3,[H]=3"),
            ("AlO2H2Cl","AlO2H2Cl","[Al]=1,[O]=2,[H]=2,[Cl]=1"),
            ("HAlO","H1AlO","[H]=1,[Al]=1,[O]=1"),
            ("AlOH","AlO1H","[H]=1,[Al]=1,[O]=1")):
        for action in ("FIX","DEL"):
            assignment=spelling+("-0.1" if action=="FIX" else "")
            doc=parsed(job(f"<Noion>P=.1,T=3000,{formula},{action}={assignment};"),0)
            found={entry["name"]:entry["amount_mol"] for entry in doc["points"][0]["result"]["species"]}
            if action=="FIX": assert abs(found[name]-.1)<1e-10
            else:
                assert name not in found
                if name in ("HAlO","AlOH"): assert ("AlOH" if name=="HAlO" else "HAlO") in found

    # Independently calculated Cantera/SciPy N2 states for the gas-only DOS
    # nozzle and pressure-specified shock; this does not validate ASTRA physics.
    nozzle_args=("--candidates","N2","--t-min","1000","--t-max","2200")
    nozzle_input="<Noion>P=.2,T=2000,PA=.1,.08,(100%N2);"
    nozzle_doc=parsed(job(nozzle_input,*nozzle_args),0)
    sections=nozzle_doc["points"][0]["nozzle"]["sections"]
    assert len(sections)==2
    first=sections[0]
    assert abs(first["exit_state"]["temperature_K"]-1701.7303109474421)<.01
    assert abs(first["velocity_m_s"]-871.8187153082633)<.01
    assert abs(first["vacuum_velocity_m_s"]-1451.1579072500717)<.02
    # A single N composition uses the same chamber, nozzle and budget as a
    # numerically identical ordinary mixture; it is not a composition series.
    n_mixture="(N0%N2),N0=100"
    for condition in ("PA=.1", "PA=KP,.1", "FOTH=KP,2", "DOTH=KP,1.2"):
        n_input=f"<Noion>P=.2,T=2000,{condition},{n_mixture};"
        fixed_input=f"<Noion>P=.2,T=2000,{condition},(100%N2);"
        n_point=parsed(job(n_input,*nozzle_args),0)["points"][0]
        fixed_point=parsed(job(fixed_input,*nozzle_args),0)["points"][0]
        assert len(n_point["nozzle"]["sections"])==(1 if condition=="PA=.1" else 2)
        assert n_point["composition"]["variables"]["N0"]==100
        assert n_point["result"]==fixed_point["result"]
        assert n_point["nozzle"]["sections"]==fixed_point["nozzle"]["sections"]
    n_hp=f"<Noion>P=.2,I={nozzle_doc['points'][0]['result']['properties']['enthalpy_J']/1000:.17g},PA=.1,{n_mixture};"
    fixed_hp=n_hp.replace(n_mixture,"(100%N2)")
    hp_point=parsed(job(n_hp,*nozzle_args),0)["points"][0]
    hp_fixed=parsed(job(fixed_hp,*nozzle_args),0)["points"][0]
    assert hp_point["result"]==hp_fixed["result"]
    assert hp_point["nozzle"]["sections"]==hp_fixed["nozzle"]["sections"]
    auto_args=("--t-min","1000","--t-max","3000")
    auto_n="<Noion>P=.2,T=2000,PA=.1,(N0%N2),(N1%O2),N0=80,N1=20;"
    auto_fixed="<Noion>P=.2,T=2000,PA=.1,(80%N2),(20%O2);"
    auto_n_point=parsed(job(auto_n,*auto_args),0)["points"][0]
    auto_fixed_point=parsed(job(auto_fixed,*auto_args),0)["points"][0]
    assert auto_n_point["candidates"]==auto_fixed_point["candidates"] and auto_n_point["candidates"]
    assert auto_n_point["result"]==auto_fixed_point["result"]
    assert auto_n_point["nozzle"]["sections"]==auto_fixed_point["nozzle"]["sections"]
    energy_n="<Noion>P=.2,I=0,PA=.1,(N0%N2[2000]),(N1%O2[3000]),N0=80,N1=20;"
    energy_fixed="<Noion>P=.2,I=0,PA=.1,(80%N2[2000]),(20%O2[3000]);"
    energy_point=parsed(job(energy_n,*auto_args),0)["points"][0]
    energy_fixed_point=parsed(job(energy_fixed,*auto_args),0)["points"][0]
    assert energy_point["composition"]["energy_kJ_kg"]==2200
    assert energy_point["result"]["target_enthalpy_J"]==2200000
    assert energy_point["result"]==energy_fixed_point["result"]
    assert energy_point["nozzle"]["sections"]==energy_fixed_point["nozzle"]["sections"]
    n_nozzle="<Noion>P=.2,T=2000,PA=.1,(N0%N2[0$1000]),(N1%O2[0$2000]),N0=80,60,N1=20,40,DEL=O3;"
    n_nozzle_points=parsed(job(n_nozzle,*auto_args),0)["points"]
    assert len(n_nozzle_points)==2
    for i,point in enumerate(n_nozzle_points):
        n,o=((80,20) if i==0 else (60,40))
        one=parsed(job(f"<Noion>P=.2,T=2000,PA=.1,({n}%N2[0$1000]),({o}%O2[0$2000]),DEL=O3;",*auto_args),0)["points"][0]
        assert point["composition"]["variables"]=={"N0":n,"N1":o}
        assert point["candidates"]==one["candidates"] and "O3" not in point["candidates"]
        assert point["result"]==one["result"] and point["nozzle"]["sections"]==one["nozzle"]["sections"]
        assert abs(point["initial_mixture_density"]-one["initial_mixture_density"])<1e-8
    energy_series="<Noion>P=.2,I=0,PA=.1,(N0%N2[2000]),(N1%O2[3000]),N0=80,60,N1=20,40;"
    energy_points=parsed(job(energy_series,*auto_args),0)["points"]
    for i,point in enumerate(energy_points):
        n,o=((80,20) if i==0 else (60,40))
        one=parsed(job(f"<Noion>P=.2,I=0,PA=.1,({n}%N2[2000]),({o}%O2[3000]);",*auto_args),0)["points"][0]
        assert point["result"]["target_enthalpy_J"]==(2200000 if i==0 else 2400000)
        assert point["result"]==one["result"] and point["nozzle"]["sections"]==one["nozzle"]["sections"]
    for regular in (n_nozzle, energy_series, n_nozzle.replace("<Noion>", "<Noion<Frex>")):
        split=regular.replace("N0=80,60,N1=20,40","N0=80,N1=20,\nN0=60,N1=40")
        assert split!=regular
        assert parsed(job(split,*auto_args),0)["points"]==parsed(job(regular,*auto_args),0)["points"]
    n_nozzle_text=job(n_nozzle,*auto_args,"--dos-output")
    assert n_nozzle_text.returncode==0 and "N0 = 80" in n_nozzle_text.stdout.decode('utf-8') and "N0 = 60" in n_nozzle_text.stdout.decode('utf-8')
    n_critical=parsed(job(n_nozzle.replace("PA=.1","PA=KP,.1"),"--candidates","N2,O2","--t-min","1000","--t-max","2200"),0)["points"]
    assert len(n_critical)==2 and all(len(p["nozzle"]["sections"])==2 and p["nozzle"]["sections"][0]["critical"] for p in n_critical)
    six=parsed(job(n_nozzle.replace("PA=.1","PA=.1,.1,.1,.1,.1,.1"),*auto_args),0)["points"]
    assert all(len(p["nozzle"]["sections"])==6 for p in six)
    assert job(n_nozzle.replace("PA=.1","PA=.1,.1,.1,.1,.1,.1,.1"),*auto_args).returncode==2
    bad_n=parsed(job(n_nozzle.replace("N0=80,60,N1=20,40","N0=0,60,N1=0,40"),*auto_args),3)["points"]
    assert [p["status"] for p in bad_n]==["error","ok"] and len(bad_n[1]["nozzle"]["sections"])==1
    n_text=job(f"<Noion>P=.2,T=2000,PA=.1,{n_mixture};",*nozzle_args,"--dos-output")
    assert n_text.returncode==0 and "N0" in n_text.stdout.decode("utf-8")
    shock_n = "<Noion<Shock>P=.1,I=600,V=2.5,PS=.3,(N0%He),(80%Ar),N0=20,0,50;"
    rows = parsed(job(shock_n), 3)["points"]
    assert [p["composition"]["variables"]["N0"] for p in rows] == [20,0,50]
    assert [set(p["candidates"]) for p in rows] == [{"Ar","He"},{"Ar"},{"Ar","He"}]
    for n,p in zip([20,0,50], rows):
        single = parsed(job(shock_n.replace("20,0,50",str(n))), 3 if n==50 else 0)["points"][0]
        assert p["status"]==single["status"] and p["result"]==single["result"]

    # Each chamber has its own expansion. ASTRA visits the second axis first.
    chamber_src="<Noion>P=.2,.3,T=2000,2500,PA=.1,[Ar]=1;"
    chambers=parsed(job(chamber_src,*auto_args),0)["points"]
    chamber_axes=[(.2,2000),(.2,2500),(.3,2000),(.3,2500)]
    assert [p["parameters"] for p in chambers]==[{"P":p,"T":t} for p,t in chamber_axes]
    for point,(p,t),expected in zip(chambers,chamber_axes,(1515.7,1894.66,1288.78,1610.98)):
        one=parsed(job(f"<Noion>P={p},T={t},PA=.1,[Ar]=1;",*auto_args),0)["points"][0]
        assert point["candidates"]==["Ar"] and point["result"]==one["result"]
        assert point["nozzle"]["sections"]==one["nozzle"]["sections"]
        assert abs(point["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-expected)<.1
    stepped_src="<Noion<Step>P=.2,.3,T=2000,500,2500,PA=.1,[Ar]=1;"
    assert parsed(job(stepped_src,*auto_args),0)["points"]==chambers
    rendered=job(chamber_src,*auto_args,"--dos-output")
    assert rendered.returncode==0
    report=rendered.stdout.decode("utf-8")
    assert report.count("СОПЛО: P выхода")==4
    assert [line.split() for line in report.splitlines() if line.startswith("Точка ")]==[
        f"Точка {i} P = {p} МПа T = {t} K".split() for i,(p,t) in enumerate(chamber_axes,1)]

    hp_grid=parsed(job("<Noion<Frex>I=850,900,P=.2,.3,PA=.1,PA=.08,[Ar]=1;",*auto_args),0)["points"]
    hp_axes=[(850,.2),(850,.3),(900,.2),(900,.3)]
    assert [p["parameters"] for p in hp_grid]==[{"I":h,"P":p} for h,p in hp_axes]
    for point,(h,p) in zip(hp_grid,hp_axes):
        one=parsed(job(f"<Noion<Frex>I={h},P={p},PA=.1,.08,[Ar]=1;",*auto_args),0)["points"][0]
        assert point["result"]==one["result"] and point["nozzle"]["sections"]==one["nozzle"]["sections"]

    for column in ("100","80,60"):
        series=parsed(job(f"<Noion>P=.2,T=1900,2000,PA=.1,(N0%N2),N0={column};",*nozzle_args),0)["points"]
        assert [(p["composition"]["variables"]["N0"],p["value"]) for p in series]==[
            (int(n),t) for n in column.split(",") for t in (1900,2000)]
    mixtures=chamber_src.replace("[Ar]=1","(N0%He),(N1%Ar),N0=50,20,N1=50,80")
    mixed=parsed(job(mixtures,*auto_args),0)["points"]
    assert len(mixed)==8
    for i,point in enumerate(mixed):
        he=50 if i<4 else 20
        p,t=chamber_axes[i%4]
        assert point["composition"]["variables"]=={"N0":he,"N1":100-he}
        assert point["parameters"]=={"P":p,"T":t}
        one=parsed(job(f"<Noion>P={p},T={t},PA=.1,({he}%He),({100-he}%Ar);",*auto_args),0)["points"][0]
        assert point["result"]==one["result"] and point["nozzle"]["sections"]==one["nozzle"]["sections"]
    condensed_args=("--candidates","K,Na,K2,Na2,KNa,K(L),Na(L)","--t-min","1008.9","--t-max","1010.1")
    condensed_src="<Noion>P=.1,T=1010,PA=.099,[K]=1,[Na]=1;"
    condensed_nozzle=parsed(job(condensed_src,*condensed_args),0)
    condensed_point=condensed_nozzle["points"][0]
    condensed_chamber=condensed_point["result"]
    condensed_section=condensed_point["nozzle"]["sections"][0]
    condensed_exit=condensed_section["exit_state"]
    assert abs(condensed_exit["temperature_K"]-1009.0152659)<.001
    assert condensed_exit["volume_model"]=="gas_only_condensed_volume_ignored"
    assert any(a["name"]=="Na(L)" and a["amount_mol"]>0 for a in condensed_exit["species"])
    drop=condensed_chamber["properties"]["enthalpy_J"]-condensed_exit["properties"]["enthalpy_J"]
    assert abs(condensed_section["velocity_m_s"]**2/2-drop)<1e-4
    assert abs(condensed_chamber["properties"]["entropy_J_per_K"]-condensed_exit["properties"]["entropy_J_per_K"])<.001
    assert any("condensed volume" in w and "velocity" in w for w in condensed_section["warnings"])
    gas_total=sum(a["amount_mol"] for a in condensed_exit["species"] if a["phase"]=="gas")
    outlet_amounts={a["name"]:a["amount_mol"] for a in condensed_exit["species"]}
    for mode in ("PrP","PrR","PrP<PrTE"):
        rendered=job(condensed_src.replace("<Noion>",f"<Noion<{mode}>"),*condensed_args,"--dos-output")
        text=rendered.stdout.decode("utf-8")
        assert rendered.returncode==0 and "СОСТАВ ВЫХОДА, газ:" in text
        output=text.split("СОСТАВ ВЫХОДА, газ:",1)[1]
        assert "Na(L) [конденсат," in output
        liquid=float(re.search(r"Na\(L\) \[конденсат, массовая доля\]\s*=\s*([^\s]+)",output).group(1))
        assert abs(liquid/(outlet_amounts["Na(L)"]*.02298977)-1)<1e-8
        potassium=float(re.search(r"(?m)^K\s*=\s*([^\s]+)",output).group(1))
        expected=outlet_amounts["K"]/gas_total
        if mode!="PrR":
            unit="ата" if mode=="PrP<PrTE" else "МПа"
            assert f"парциальное давление ({unit})" in output
            expected*=condensed_exit["pressure_Pa"]/(98066.5 if unit=="ата" else 1e6)
            assert "Na(L) =" not in output
        else: assert "газ: объёмная доля" in text
        assert abs(potassium/expected-1)<1e-8,(mode,potassium,expected)
    density=job(condensed_src.replace("<Noion>","<Noion<PrC>"),*condensed_args,"--dos-output")
    assert density.returncode==0,density.stderr
    chamber_text,exit_text=density.stdout.decode("utf-8").split("СОСТАВ ВЫХОДА, газ: частиц/см³; конденсат: моль/кг")
    assert "Na(L) [конденсированная, моль/кг]" in chamber_text
    liquid=float(re.search(r"Na\(L\) \[конденсат, моль/кг\] = (\S+)",exit_text).group(1))
    potassium=float(re.search(r"(?m)^K = (\S+)",exit_text).group(1))
    assert abs(liquid/outlet_amounts["Na(L)"]-1)<1e-8
    assert abs(potassium/(outlet_amounts["K"]/condensed_exit["properties"]["ideal_gas_volume_m3"]*6.02214076e17)-1)<1e-8
    for assignment in ("PA=KP", "FOTH=2"):
        failure=parsed(job(condensed_src.replace("PA=.099",assignment),*condensed_args),3)
        assert failure["points"][0]["status"]=="error" and "nozzle" not in failure["points"][0]
    failure=parsed(job(condensed_src.replace("<Noion>","<Noion<Frex>"),*condensed_args),3)
    assert failure["points"][0]["status"]=="error" and "nozzle" not in failure["points"][0]
    assert "entropy root not bracketed" in failure["points"][0]["error"]
    wider=parsed(job(condensed_src.replace("<Noion>","<Noion<Frex>"),*condensed_args[:2],
                     "--t-min","1000","--t-max","1010.1"),3)
    mixed,=wider["points"]
    assert mixed["status"]=="partial" and not any("300 К" in w for w in mixed["warnings"])
    section,=mixed["nozzle"]["sections"]
    assert abs(section["exit_state"]["temperature_K"]-1007.7633)<.001
    # Frozen expansion retains the graphite in the energy and entropy
    # balances. Only the gas contributes to the outlet volume.
    frost="<Frex> Variant=FROST1, P=7.5,I=817,{},(1%C52.43 H83.888 O17.858);"
    for condition in ("FOTH=18.318",f"DOTH={math.sqrt(18.318):.17g}","PA=.0395"):
        document=parsed(job(frost.format(condition)),3)
        point,=document["points"]
        assert document["status"]==point["status"]=="partial" and not point.get("error")
        warnings=" ".join(point["warnings"]).lower()
        assert all(w in warnings for w in ("конденсат","объём","газ","300 к")),warnings
        chamber=point["result"]["tp_result"]
        assert abs(chamber["temperature_K"]-1567.24)<.01
        sections=point["nozzle"]["sections"]
        if condition.startswith("PA"):
            frozen_exit,=sections
            origin=chamber
            expected_t,expected_p,graphite=608.506,39500,32.43322
        else:
            throat,frozen_exit=sections
            assert throat["critical"] and throat.get("model")!="frozen"
            assert "Freezing is not modeled" not in str(throat["warnings"])
            origin=throat["exit_state"]
            assert origin["volume_model"]=="gas_only_condensed_volume_ignored"
            assert abs(origin["temperature_K"]-1446.385)<.01
            assert abs(frozen_exit["area_ratio"]["requested"]-18.318)<1e-12
            assert abs(frozen_exit["area_ratio"]["actual"]-18.318)<1e-4
            assert "давлен" in warnings and re.search(r"0[,.]1\s*%",warnings),warnings
            expected_t,expected_p,graphite=621.327,39422,32.77392
        state=frozen_exit["exit_state"]
        assert frozen_exit["model"]=="frozen" and "max_kkt_residual" not in state
        assert abs(state["temperature_K"]-expected_t)<.01 and abs(state["pressure_Pa"]-expected_p)<1
        assert len(state["species"])==len(origin["species"])
        for a,b in zip(state["species"],origin["species"]):
            assert all(a[k]==b[k] for k in ("name","phase","charge"))
            assert math.isclose(a["amount_mol"],b["amount_mol"],rel_tol=1e-12)
        carbon=next(a for a in state["species"] if a["name"]=="C(gr)")
        assert carbon["phase"]=="condensed" and abs(carbon["amount_mol"]-graphite)<.001
        gas=sum(a["amount_mol"] for a in state["species"] if a["phase"]=="gas")
        assert math.isclose(state["ideal_gas_volume_m3"]*state["pressure_Pa"],
                            gas*8.31446261815324*state["temperature_K"],rel_tol=1e-10)
        assert abs(state["entropy_J_per_K"]-chamber["properties"]["entropy_J_per_K"])<.001
        drop=chamber["properties"]["enthalpy_J"]-state["enthalpy_J"]
        assert abs(frozen_exit["velocity_m_s"]**2/2-drop)<1e-4
    for mode in ("PrC","PrR","PrP"):
        rendered=job(frost.format("PA=.0395").replace("<Frex>",f"<Frex<{mode}>"),"--dos-output")
        assert rendered.returncode==3
        exit_text=rendered.stdout.decode("utf-8").split("СОСТАВ ВЫХОДА, газ:",1)[1]
        unit,expected=("моль/кг",32.4332233504) if mode=="PrC" else ("массовая доля",.389545715694)
        graphite=float(exit_text.split(f"C(gr) [конденсат, {unit}] = ",1)[1].split()[0])
        assert abs(graphite-expected)<1e-8
    # Entering the standard numbers explicitly still disables automatic widening.
    for condition in ("PA=.0395","FOTH=18.318"):
        bounded=parsed(job(frost.format(condition),"--t-min","1000","--t-max","4000"),3)
        point,=bounded["points"]
        assert point.get("error") and not any("300 К" in w for w in point.get("warnings",[]))
        assert not any(s.get("model")=="frozen" for s in point.get("nozzle",{}).get("sections",[]))
    # Manual bounds apply to every physical state. A pressure retry
    # never lowers an explicit temperature floor.
    for condition,low,high,t_exit in (("PA=.0395",300,4000,608.506),("FOTH=18.318",300,1900,621.327),
                                      ("FOTH=18.318",620,1900,621.327)):
        manual=parsed(job(frost.format(condition).replace("<Frex>","<Noion<Frex>"),
                          "--t-min",str(low),"--t-max",str(high)),3)
        p,=manual["points"]
        assert p["status"]=="partial" and not p.get("error")
        chamber=p["result"]
        assert chamber["requested_temperature_bracket_K"]==[low,high]
        lo,hi=chamber["searched_temperature_bracket_K"]
        assert 1000<=lo<=chamber["tp_result"]["temperature_K"]<=hi<=min(2000,high)
        assert abs(p["nozzle"]["sections"][-1]["exit_state"]["temperature_K"]-t_exit)<.001
        if condition.startswith("FOTH"):
            assert any("0,1%" in w and "заданных границах" in w for w in p["warnings"])
    for condition,low in (("FOTH=18.318",622),("PA=.0395",609)):
        bounded=parsed(job(frost.format(condition).replace("<Frex>","<Noion<Frex>"),
                           "--t-min",str(low),"--t-max","1900"),3)
        assert bounded["status"]=="failed" and "nozzle" not in bounded["points"][0]
    # Neighboring representable temperatures on the two sides of a
    # table join can satisfy the residual tolerance simultaneously.
    for temperature,enthalpy in ((600,-4677.11292),(1000,-3292.456693),(2000,2397.7311827)):
        join=frost.format("PA=6.9").replace("I=817",f"I={enthalpy}")
        p,=parsed(job(join,"--t-min","300","--t-max","4000"),3)["points"]
        assert p["result"]["tp_result"]["temperature_K"]==temperature
    for tfr in (0,200,1200,1950,2000,2100):
        edge=f"<Noion<Frex>P=.2,T=2000,Tfr={tfr},FOTH=6,(99.99%Ar),(.01%C);"
        p,=parsed(job(edge),3)["points"]
        assert p["status"]=="partial"
        assert "Freezing is not modeled" not in str(p["nozzle"])
        assert abs(p["nozzle"]["sections"][-1]["exit_state"]["temperature_K"]-302.48729)<.001
    # A missing peak at 1000 K triggers a retry for the throat as well
    # as for the exit. Check the actual freeze point via gaseous carbon.
    for tfr,carbon in ((0,1.4393e-36),(1000,8.2402e-29),(1200,6.91895e-90)):
        cold=f"<Noion<Frex>P=.2,T=1100,Tfr={tfr},FOTH=2,(99.99%Ar),(.01%C);"
        p,=parsed(job(cold),3)["points"]
        assert p["status"]=="partial" and any("горла от 300 К" in w for w in p["warnings"])
        throat,out=p["nozzle"]["sections"]
        assert abs(throat["exit_state"]["temperature_K"]-825.1144)<.03
        assert abs(out["exit_state"]["temperature_K"]-376.6236)<.002
        assert (out.get("model")=="frozen")==(tfr<=1100)
        c=next(x for x in out["exit_state"]["species"] if x["name"]=="C")
        assert math.isclose(c["amount_mol"],carbon,rel_tol=.005)
        fixed,=parsed(job(cold,"--t-min","1000","--t-max","4000"),3)["points"]
        assert fixed.get("error") and not any("горла от 300 К" in w for w in fixed.get("warnings",[]))
    # Na(s) and Na(L) share an endpoint in the requested bracket.
    # Neither the lower phase nor a failed cold probe may enter the chamber.
    for enthalpy,exits in ((1080.1936,(1089.891,1086.790,1060.000)),
                           (1211.6594,(1188.597,1184.702,1150.361))):
        for cond,temp in zip(("PA=1.2","Tfr=1190,PA=1.2","FOTH=2"),exits):
            na=f"<Noion<Frex>P=2,I={enthalpy},{cond},(90%Na),(10%Ar);"
            for bounds,expected in (((),[1000,4000]),(("--t-min","300","--t-max","2000"),[300,2000])):
                p,=parsed(job(na,*bounds),3)["points"]
                assert p["status"]=="partial" and not p.get("error"),p
                assert p["result"]["requested_temperature_bracket_K"]==expected
                assert "Na(L)" in p["candidates"] and "Na(cr)" not in p["candidates"]
                assert any("отдельно на каждом участке" in w for w in p["warnings"])
                last=p["nozzle"]["sections"][-1]["exit_state"]
                assert abs(last["temperature_K"]-temp)<.005
                assert any(x["name"]=="Na(L)" and x["amount_mol"]>0 for x in last["species"])
    for mix,code,temperature in (("(100%Ar)",0,302.25),("(99.99%Ar),(.01%C)",3,302.276)):
        chamber=f"<Noion<Frex>P=.2,T=403,PA=KP,{mix};"
        p,=parsed(job(chamber),code)["points"]
        assert abs(p["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-temperature)<.01
        restricted=job(chamber,"--t-min","303","--t-max","500")
        assert parsed(restricted,3)["points"][0].get("error")
    # At exactly 371.01 K the chamber must consider both phases. Only
    # the solid is active and only the solid is available while cooling.
    for mode in ("Noion","Ion"):
        for initial in ("T=371.01","I=88.46305603751232"):
            case=f"<{mode}<Frex>P=2,{initial},FOTH=2,(90%Na),(10%Ar);"
            p,=parsed(job(case,"--t-min","300","--t-max","2000"),3)["points"]
            assert p["status"]=="partial"
            state=p["result"].get("tp_result",p["result"])
            assert state["temperature_K"]==371.01
            phases={x["name"]:x["amount_mol"] for x in state["species"] if x["phase"]=="condensed"}
            assert phases["Na(L)"]==0 and phases["Na(cr)"]>39
            throat,out=p["nozzle"]["sections"]
            for section,temp in ((throat,367.97363),(out,359.83717)):
                state=section["exit_state"]
                assert abs(state["temperature_K"]-temp)<.001
                assert {x["name"] for x in state["species"] if x["phase"]=="condensed"}=={"Na(cr)"}
        liquid=f"<{mode}<Frex>P=2,T=371.01000000000005,FOTH=2,(90%Na),(10%Ar);"
        p,=parsed(job(liquid,"--t-min","300","--t-max","2000"),3)["points"]
        assert p.get("error") and "nozzle" not in p
    # With a frozen chamber the lower bracket need not admit every
    # species that could have formed during equilibrium cooling.
    for initial in ("T=1800","I=5181.7396482"):
        gas=f"<Noion<Frex>P=2,{initial},PA=1.99,(90%Na),(10%Ar);"
        p,=parsed(job(gas,"--t-min","300","--t-max","2000"),0)["points"]
        assert abs(p["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-1796.634)<.01
    # Suggest a colder range separately for each verified section.
    # Never publish this extra trial as an exit.
    for initial,cond,expected in (("T=1200","FOTH=2,4",242.5925),
                                  ("I=469.25991805","DOTH=2",242.5925),
                                  ("T=1100","DOTH=1.635306187",299.9591)):
        below=f"<Noion<Frex>P=.2,{initial},{cond},(100%Ar);"
        p,=parsed(job(below),3)["points"]
        expected_status="partial" if "," in cond else "error"
        assert p["status"]==expected_status and ("nozzle" in p)==("," in cond)
        assert any("200–4000" in w for w in p["warnings"])
        p,=parsed(job(below,"--t-min","300","--t-max","4000"),3)["points"]
        assert p["status"]==expected_status and not any("200–4000" in w for w in p.get("warnings",[]))
        p,=parsed(job(below,"--t-min","200","--t-max","4000"),0)["points"]
        assert abs(p["nozzle"]["sections"][-1]["exit_state"]["temperature_K"]-expected)<.01
    failed,=parsed(job("<Noion<Frex>P=.2,T=1200,FOTH=4,8,(100%Ar);"),3)["points"]
    assert failed.get("error") and "nozzle" not in failed
    assert ["200–4000" in c["error"] for c in failed["nozzle_condition_results"]]==[True,False]
    # The private table remains authoritative below the original floor,
    # including a compatible gas not listed in a manual selection.
    private_cold=("<Noion<Inbibl<Frex>P=1,T=1100,PA=KP,[Ar]=1;\n"
                  "Ar,200,6000,50,5,0,0,0,0,0,0;\nAr2,1000,6000,50,5,0,0,0,0,0,0;\nENDEND")
    p,=parsed(job(private_cold,"--candidates","Ar"),3)["points"]
    assert "Ar2" in p["error"] and "nozzle" not in p
    p,=parsed(job(private_cold.replace("[Ar]","DEL=Ar2,[Ar]"),"--candidates","Ar"),3)["points"]
    assert abs(p["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-827.2)<.1
    # Freeze at Tfr both upstream and downstream of the throat. If
    # Tfr lies outside the trajectory the final section is equilibrium.
    for tfr,condition,expected_t in ((1500,"PA=.0395",614.85630),(1000,"PA=.0395",804.16326),
                                    (600,"PA=.0395",900.59935),(1600,"PA=.0395",900.59935),
                                    (1300,"FOTH=18.318",654.43236),(1500,f"DOTH={math.sqrt(18.318):.17g}",614.15255),
                                    (1600,"FOTH=18.318",920.35030)):
        mixed=frost.format(f"Tfr={tfr},{condition}").replace("<Frex>","<Noion<Frex>")
        doc=parsed(job(mixed),3)
        p,=doc["points"]
        assert p["status"]==doc["status"]=="partial" and not p.get("error")
        nozzle=p["nozzle"]
        sections=nozzle["sections"]
        exit_section=sections[-1]
        exit_state=exit_section["exit_state"]
        assert abs(exit_state["temperature_K"]-expected_t)<.002
        if tfr in (600,1600):
            assert "model" not in exit_section and nozzle["freeze_temperature"]["temperature_K"] is None
            assert any("300 К" in w for w in p["warnings"])
        else:
            assert exit_section["model"]=="frozen"
            freeze=nozzle["freeze_temperature"]
            assert freeze["temperature_K"]==tfr and abs(freeze["entropy_residual_J_per_K"])<1e-5
            assert exit_state["pressure_Pa"]<freeze["pressure_Pa"]<7.5e6
        if condition.startswith(("DOTH","FOTH")):
            critical=sections[0]
            assert critical["critical"] and any("Горло" in w for w in p["warnings"])
            assert (critical.get("model")=="frozen")==(tfr==1500)
            assert abs(exit_section["area_ratio"]["actual"]-18.318)<1e-4
        assert any(a["name"]=="C(gr)" and a["amount_mol"]>0 for a in exit_state["species"])
    # The liquid sodium fit starts above 300 K. All sampled states needed
    # for the frozen section are inside its own data interval.
    for tfr,expected in ((1200,1188.59745),(1190,1184.70204),(1100,1180.87824),(350,1180.87824)):
        mixed=f"<Noion<Frex>P=2,T=1200,Tfr={tfr},PA=1.2,(90%Na),(10%Ar);"
        p,=parsed(job(mixed),3)["points"]
        assert p["status"]=="partial" and not p.get("error")
        s,=p["nozzle"]["sections"]
        assert (s.get("model")=="frozen")==(tfr>=1190)
        assert abs(s["exit_state"]["temperature_K"]-expected)<.002
        if tfr==350:
            assert p["nozzle"]["freeze_temperature"]["temperature_K"] is None
            assert any("Na(L)" in w and "Tfr" in w for w in p["warnings"])
            assert any(x["name"]=="Na(L)" and x["amount_mol"]>0 for x in s["exit_state"]["species"])
    # The gas maximum can occur before any liquid is stable. Check
    # both the approach to the throat and the local sound speed probes.
    for temp,throat_T,exit_T in ((1768,1488.497,759.148),(1800,1509.226,764.676),(2700,2085.132,973.348)):
        gas=f"<Noion<Frex>P=2,T={temp},FOTH=2,(90%Na),(10%Ar);"
        p,=parsed(job(gas),3)["points"]
        assert p["status"]=="partial" and any("Между пробами" in w for w in p["warnings"])
        throat,out=p["nozzle"]["sections"]
        for section,t in ((throat,throat_T),(out,exit_T)):
            assert abs(section["exit_state"]["temperature_K"]-t)<.02
            assert {a["name"] for a in section["exit_state"]["species"]}=={"Na","Na2","Ar"}
        assert any("Шаг проверки скорости звука" in w for w in p["warnings"])==(temp==1768)
        assert "sound_speed_m_s" in throat and "sound_speed_lower_pressure_m_s" not in throat
    # Condensation may set in before freezing or exactly at the local maximum.
    for temp,target,expected_t in ((1700,"FOTH=2",1498.091),(1748,"PA=KP",1499.912),
                                   (1750,"PA=KP,.15",1498.701),(1750,"FOTH=2",1498.701),
                                   (1750,"DOTH=1.41421356237",1498.701)):
        mix=f"<Noion<Frex>P=2,T={temp},{target},(90%Na),(10%Ar);"
        p,=parsed(job(mix),3)["points"]
        assert p["status"]=="partial" and not p.get("error")
        critical,*rest=p["nozzle"]["sections"]
        state=critical["exit_state"]
        assert critical["critical"] and abs(state["temperature_K"]-expected_t)<.005
        composition={a["name"]:a["amount_mol"] for a in state["species"]}
        assert abs(composition["Na"]+2*composition["Na2"]+composition["Na(L)"]-900/22.98977)<.0001
        if temp==1750:
            assert any("началом конденсации" in w for w in p["warnings"])
            assert "sound_speed_m_s" not in critical and composition["Na(L)"]==0
            low,high=critical["local_pressure_bracket_Pa"]
            assert low<state["pressure_Pa"]<=high and high/low-1<1e-5
            assert abs(critical["sound_speed_lower_pressure_m_s"]-752.293)<.03
            assert abs(critical["sound_speed_higher_pressure_m_s"]-799.930)<.03
            assert abs(critical["velocity_m_s"]-756.910)<.01
        else:
            assert "sound_speed_m_s" in critical and "sound_speed_lower_pressure_m_s" not in critical
            assert composition["Na(L)"]>0
            if temp==1748:
                assert any("Шаг проверки скорости звука" in w for w in p["warnings"])
        assert len(rest)==(0 if target=="PA=KP" else 1)
        for out in rest:
            assert out["model"]=="frozen"
            assert {a["name"]:a["amount_mol"] for a in out["exit_state"]["species"]}==composition
    text=job("<Noion<Frex>P=2,T=1750,PA=KP,(90%Na),(10%Ar);","--dos-output")
    assert text.returncode==3
    report=text.stdout.decode("utf-8")
    assert "КРИТИЧЕСКОЕ СЕЧЕНИЕ" in report and "Скорость звука по локальной изоэнтропе" not in report
    for side in ("меньшего","большего"):
        assert f"Скорость звука со стороны {side} давления" in report
    # The liquid fit can end before the throat yet affect the outer sound probe.
    p,=parsed(job("<Noion<Frex>P=300,T=3070,PA=KP,[Na]=1,[Ar]=9,DEL=Na2;"),3)["points"]
    assert p["status"]=="partial" and any("Шаг проверки скорости звука" in w for w in p["warnings"])
    section,=p["nozzle"]["sections"]
    assert 2300<section["exit_state"]["temperature_K"]<2310 and section["sound_speed_m_s"]>0
    # A finite liquid amount at the edge of its table does not define
    # a continuous onset of condensation along the expansion path.
    edge_phase="<Noion<Frex>P=300,T=3050,PA=KP,[Na]=1,[Ar]=9,DEL=Na2;"
    p,=parsed(job(edge_phase),3)["points"]
    assert p["status"]=="error" and "Na(L)" in p["error"] and "2300 К" in p["error"] and "nozzle" not in p
    p,=parsed(job(edge_phase.replace("P=300","P=100")),3)["points"]
    assert p["status"]=="partial" and 2288<p["nozzle"]["sections"][0]["exit_state"]["temperature_K"]<2289
    edge="<Noion<Frex>P=.01,T=1336,PA=KP,(90%Na),(10%Ar),DEL=Na2;"
    p,=parsed(job(edge),3)["points"]
    assert abs(p["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-1001.8)<.5
    assert any("300 К" in w for w in p["warnings"])
    # For gas-only Tfr the lower pressure samples share the throat
    # deadline. A 300 K freeze need not actually occur by the exit.
    cold_gas="<Noion<Frex>P=.2,T=1100,Tfr=1000,FOTH=2,(100%Ar);"
    p,=parsed(job(cold_gas),0)["points"]
    assert abs(p["nozzle"]["sections"][-1]["exit_state"]["temperature_K"]-376.465)<.01
    assert all(any(marker in w for w in p["warnings"]) for marker in ("300 К","0,1%"))
    assert parsed(job(cold_gas,"--t-min","1000","--t-max","4000"),3)["status"]=="failed"
    for src,expected in (("T=1360,Tfr=1030,PA=KP,(100%Ar)",1019.997),
                         ("T=2000,Tfr=300,FOTH=6,(100%Ar)",302.242),
                         ("T=2000,Tfr=2500,FOTH=2,(50%H2),(50%O2)",1156.702)):
        p,=parsed(job("<Noion<Frex>P=.2,"+src+";"),0)["points"]
        assert abs(p["nozzle"]["sections"][-1]["exit_state"]["temperature_K"]-expected)<.02
    for extra in ("", "<NoSol"):
        gas=f"<Noion<Frex{extra}>P=.2,T=2000,Tfr=1500,PA=.005,(100%Ar);"
        p,=parsed(job(gas),0)["points"]
        assert abs(p["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-457.305)<.01
    # Between the last cold pressure and the first regular probe there
    # are valid roots just above the agreed 300 K lower limit.
    argon="<Noion<Frex>P=.2,T=2000,{},(100%Ar);"
    for target,expected in (("FOTH=5.8",309.599),("FOTH=6",302.242),("DOTH=2.4",311.124)):
        point,=parsed(job(argon.format(target)),0)["points"]
        throat,frozen=point["nozzle"]["sections"]
        assert throat["critical"] and frozen["model"]=="frozen"
        assert abs(frozen["exit_state"]["temperature_K"]-expected)<.001
        assert any("300 К" in w and "0,1%" in w for w in point["warnings"])
    below=parsed(job(argon.format("FOTH=6.1")),3)
    assert below["status"]=="failed" and "nozzle" not in below["points"][0]
    for condition in ("PA=.005","FOTH=5.8"):
        nitrogen=f"<Noion<Frex>P=.2,T=2000,{condition},(100%N2);"
        a,=parsed(job(nitrogen),0)["points"]
        b,=parsed(job(nitrogen.replace("Frex>","Frex<NoSol>")),0)["points"]
        assert a["nozzle"]==b["nozzle"] and any("300 К" in w for w in b["warnings"])
    frozen_source="<Noion<Frex>P=.2,T=2000,PA=.1,.08,(100%N2);"
    frozen=parsed(job(frozen_source,*nozzle_args),0)
    assert frozen["input"]["source_text"]==frozen_source and frozen["input"]["frozen_nozzle"]
    chamber=frozen["points"][0]["result"]
    frozen_sections=frozen["points"][0]["nozzle"]["sections"]
    assert len(frozen_sections)==2
    for section in frozen_sections:
        state=section["exit_state"]
        assert section["model"]=="frozen" and "max_kkt_residual" not in state
        assert state["species"]==[{"name":a["name"],"amount_mol":a["amount_mol"],"charge":a.get("charge",0),"phase":a["phase"]} for a in chamber["species"]]
        assert abs(state["entropy_J_per_K"]-chamber["properties"]["entropy_J_per_K"])<1e-5
        assert abs(section["entropy_residual_J_per_K"])<1e-5 and section["velocity_m_s"]>0
    assert abs(frozen_sections[0]["exit_state"]["temperature_K"]-1701.7303109474421)<.01
    frozen_text=job(frozen_source,*nozzle_args,"--dos-output")
    assert frozen_text.returncode==0 and "ЗАМОРОЖЕННЫЙ СОСТАВ КАМЕРЫ" in frozen_text.stdout.decode("utf-8") and "СОСТАВ ВЫХОДА" in frozen_text.stdout.decode("utf-8")
    h=chamber["properties"]["enthalpy_J"]/1000
    frozen_hp=parsed(job(f"<Noion<Frex>P=.2,I={h:.17g},PA=.1,(100%N2);",*nozzle_args),0)
    assert abs(frozen_hp["points"][0]["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-frozen_sections[0]["exit_state"]["temperature_K"])<.01
    auto_frozen=parsed(job(frozen_source,"--t-min","1000","--t-max","2200"),0)
    assert auto_frozen["points"][0]["nozzle"]["sections"][0]["model"]=="frozen"
    frozen_state=frozen_sections[0]["exit_state"]
    frozen_n2=next(a["amount_mol"] for a in frozen_state["species"] if a["name"]=="N2")
    for mode,unit,expected in (("PrR","объёмная доля",1.),("PrP","МПа",.1),
                               ("PrC","частиц/см³",frozen_n2/frozen_state["ideal_gas_volume_m3"]*6.02214076e17),
                               ("PrTE","моль/кг",frozen_n2)):
        text=job(frozen_source.replace("<Noion<Frex>",f"<Noion<{mode}<Frex>"),*nozzle_args,"--dos-output")
        rendered=text.stdout.decode("utf-8")
        assert text.returncode==0 and "ЗАМОРОЖЕННЫЙ СОСТАВ КАМЕРЫ" in rendered
        output=rendered.split(f"СОСТАВ ВЫХОДА, {unit}",1)[1]
        amount=float(re.search(r"\bN2\s*=\s*([^\s]+)",output).group(1))
        assert abs(amount/expected-1)<1e-8,(mode,amount,expected)
        if mode=="PrTE":
            assert "P выхода, ата" in rendered
            printed_pressure=float(re.search(r"P выхода, ата\s*=\s*([^;\s]+)",rendered).group(1))
            assert abs(printed_pressure/(100000/98066.5)-1)<1e-8
    fuel_frozen=parsed(job(fuel_nozzle_src.replace("<Noion>","<Noion<Frex>").replace("PA=KP,.1","PA=.1"),*fuel_nozzle_args),0)
    assert [point["value"] for point in fuel_frozen["points"]]==[1,2]
    assert all(point["nozzle"]["sections"][0]["model"]=="frozen" for point in fuel_frozen["points"])
    fuel_hp_frozen=parsed(job("<Noion<Frex>P=.2,I=0,PA=.1,FUEL=(H2[-2000]),OX=(O2[1000]),ALPHA=1,2;","--candidates","H2,O2,H2O,H,O,OH","--t-min","1000","--t-max","6000"),0)
    assert all(point["nozzle"]["sections"][0]["model"]=="frozen" for point in fuel_hp_frozen["points"])
    ion_frozen=parsed(job("<Ion<Frex>P=.2,T=3000,PA=.1,[N]=2;","--t-min","2000","--t-max","3200"),0)
    ion_chamber=ion_frozen["points"][0]["result"];ion_frozen_exit=ion_frozen["points"][0]["nozzle"]["sections"][0]["exit_state"]
    assert any(a.get("charge",0)>0 and a["amount_mol"]>0 for a in ion_chamber["species"])
    assert abs(sum(a["charge"]*a["amount_mol"] for a in ion_frozen_exit["species"]))<1e-8
    tfr_args=("--candidates","H2,O2,H2O,H,O,OH","--t-min","1200","--t-max","4000")
    # Without Frex the retained Tfr is only a warning. A high value
    # must not extend the NoSol liquid-carbon temperature range.
    for source in ("<Noion<NoSol>P=.2,T=2000,PA=.1,[O]=2,[C]=1;",
                   "<Noion>P=.1,T=1000,[He]=1,DEL=He2;"):
        base=parsed(job(source),0)
        extra=parsed(job(source.replace("P=","Tfr=6001,P=")),0)
        assert extra["input"]["freeze_temperature_K"]==6001
        assert extra["points"]==base["points"]
        assert extra["warnings"].count("Tfr без Frex игнорируется.")==1
    active=job("<Noion<NoSol<Frex>P=.2,T=2000,PA=.1,Tfr=6001,[O]=2,[C]=1;")
    assert active.returncode==2 and b"Experimental carbon liquid" in active.stderr

    tfr_source="<Noion<Frex>P=.2,T=3500,Tfr=3300,PA=.15,.05,(50%H2),(50%O2);"
    tfr=parsed(job(tfr_source,*tfr_args),0)
    assert tfr["input"]["freeze_temperature_K"]==3300
    nozzle=tfr["points"][0]["nozzle"]; eq,fr=nozzle["sections"]
    assert eq.get("model")!="frozen" and fr["model"]=="frozen"
    assert abs(eq["exit_state"]["temperature_K"]-3411.92)<70
    assert abs(fr["exit_state"]["temperature_K"]-2771.07)<60
    assert "max_kkt_residual" not in fr["exit_state"]
    assert abs(nozzle["freeze_temperature"]["temperature_K"]-3300)<.01
    assert nozzle["freeze_temperature"]["pressure_bracket_Pa"][0]<=nozzle["freeze_temperature"]["pressure_Pa"]<=nozzle["freeze_temperature"]["pressure_bracket_Pa"][1]
    report=job(tfr_source,*tfr_args,"--dos-output")
    assert report.returncode==0 and "СОСТАВ ЗАМОРОЖЕН ПРИ Tfr" in report.stdout.decode("utf-8")
    for boundary in (2800,3600):
        value=parsed(job(tfr_source.replace("Tfr=3300",f"Tfr={boundary}"),*tfr_args),0)
        assert all(s.get("model")!="frozen" for s in value["points"][0]["nozzle"]["sections"])
    for boundary in (0,3500):
        value=parsed(job(tfr_source.replace("Tfr=3300",f"Tfr={boundary}"),*tfr_args),0)
        assert all(s.get("model")=="frozen" for s in value["points"][0]["nozzle"]["sections"])
    nofrex=parsed(job(tfr_source.replace("<Noion<Frex>","<Noion>"),*tfr_args),0)
    assert all(s.get("model")!="frozen" for s in nofrex["points"][0]["nozzle"]["sections"])
    fuel_tfr=fuel_nozzle_src.replace("<Noion>","<Noion<Frex>").replace("PA=KP,.1","Tfr=1900,PA=.1")
    fuel_tfr_doc=parsed(job(fuel_tfr,*fuel_nozzle_args),0)
    assert [point["value"] for point in fuel_tfr_doc["points"]]==[1,2]
    assert all(point["nozzle"]["sections"][0]["model"]=="frozen" for point in fuel_tfr_doc["points"])
    te=f"<Noion<Frex<InTE>P={200000/98066.5:.17g},T=3500,Tfr=3300,PA={150000/98066.5:.17g},{50000/98066.5:.17g},(50%H2),(50%O2);"
    technical=parsed(job(te,*tfr_args),0)
    assert abs(technical["points"][0]["nozzle"]["sections"][1]["exit_state"]["temperature_K"]-fr["exit_state"]["temperature_K"])<.01
    technical_report=job(te.replace("<InTE>","<InTE<PrTE>"),*tfr_args,"--dos-output")
    assert technical_report.returncode==0 and "Tfr, K = 3300" in technical_report.stdout.decode("utf-8") and "P, ата" in technical_report.stdout.decode("utf-8")
    # Tfr with KP: the critical state may be equilibrium or frozen. In the
    # latter case it is an enthalpy-based approximation, not a sonic claim.
    for boundary, frozen_critical in ((3300,False),(3400,True),(3500,False),(3600,False)):
        critical_source=f"<Noion<Frex>P=.2,T=3500,Tfr={boundary},PA=.05,KP,.15,KP,(50%H2),(50%O2);"
        value=parsed(job(critical_source,*tfr_args),0)
        critical,low,high=value["points"][0]["nozzle"]["sections"]
        assert critical["critical"] and (critical.get("model")=="frozen")==frozen_critical
        assert "reference_enthalpy_J" in critical
        if frozen_critical:
            assert "sound_speed_m_s" not in critical and "max_kkt_residual" not in critical["exit_state"]
        assert abs(low["exit_state"]["pressure_Pa"]-50000)<1e-5
        assert abs(high["exit_state"]["pressure_Pa"]-150000)<1e-5
    for mode in ("FOTH","DOTH"):
        source=f"<Noion<Frex>P=.2,T=3500,Tfr=3400,{mode}=2,(50%H2),(50%O2);"
        critical,output=parsed(job(source,*tfr_args),0)["points"][0]["nozzle"]["sections"]
        assert critical["critical"] and critical["model"]=="frozen" and output["model"]=="frozen"
        assert abs(output["area_ratio"]["requested"]-(2 if mode=="FOTH" else 4))<1e-12
    near_chamber=parsed(job("<Noion<Frex>P=.2,T=3500,Tfr=3499.9,PA=KP,.05,(50%H2),(50%O2);",*tfr_args),0)
    near_nozzle=near_chamber["points"][0]["nozzle"]
    assert abs(near_nozzle["freeze_temperature"]["pressure_Pa"]-199936.000869)<3
    assert abs(near_nozzle["freeze_temperature"]["entropy_residual_J_per_K"])<1e-4
    assert near_nozzle["sections"][0]["critical"] and near_nozzle["sections"][0]["model"]=="frozen"
    text=job("<Noion<Frex>P=.2,T=3500,Tfr=3400,PA=KP,.05,(50%H2),(50%O2);",*tfr_args,"--dos-output")
    assert text.returncode==0 and "ПРИБЛИЖЕНИЕ ПО ЭНТАЛЬПИИ" in text.stdout.decode("utf-8")
    assert "Опорная равновесная энтальпия" in text.stdout.decode("utf-8")
    critical_te=f"<Noion<Frex<InTE>P={200000/98066.5:.17g},T=3500,Tfr=3400,PA=KP,{50000/98066.5:.17g},(50%H2),(50%O2);"
    te_critical=parsed(job(critical_te,*tfr_args),0)["points"][0]["nozzle"]["sections"]
    assert te_critical[0]["critical"] and te_critical[0]["model"]=="frozen"
    critical_fuel=fuel_nozzle_src.replace("<Noion>","<Noion<Frex>").replace("PA=KP", "Tfr=1900,PA=KP")
    fuel_results=parsed(job(critical_fuel,*fuel_nozzle_args),0)["points"]
    assert [point["value"] for point in fuel_results]==[1,2]
    assert all(point["nozzle"]["sections"][0]["critical"] for point in fuel_results)
    for invalid in ("<Noion<Frex>P=.2,T=3500,Tfr=-1,PA=.05,(50%H2),(50%O2);",):
        assert job(invalid,*tfr_args).returncode!=0
    # ASTRA places one equilibrium throat before the numeric PA sections,
    # even when KP is repeated and comes after the numeric pressures.
    throat_frozen_src="<Noion<Frex>P=.2,T=2000,PA=.05,KP,.15,KP,(100%N2);"
    throat_frozen_args=("--candidates","N2","--t-min","300","--t-max","2200")
    throat_frozen=parsed(job(throat_frozen_src,*throat_frozen_args),0)
    tf_sections=throat_frozen["points"][0]["nozzle"]["sections"]
    assert len(tf_sections)==3 and tf_sections[0]["critical"]
    zero_tfr=parsed(job(throat_frozen_src.replace("PA=", "Tfr=0,PA="),*throat_frozen_args),0)
    assert zero_tfr["points"][0]["nozzle"]["sections"]==tf_sections
    assert not any("freezing are not modeled" in w.lower() for w in tf_sections[0]["warnings"])
    for section,pressure in zip(tf_sections[1:],(50000,150000)):
        assert section["model"]=="frozen" and abs(section["exit_state"]["pressure_Pa"]-pressure)<1e-5
        assert "max_kkt_residual" not in section["exit_state"]
        assert not any("frozen at chamber equilibrium" in w.lower() for w in section["warnings"])
        assert section["exit_state"]["species"]==[{"name":a["name"],"amount_mol":a["amount_mol"],"charge":a.get("charge",0),"phase":a["phase"]} for a in tf_sections[0]["exit_state"]["species"]]
    tf_text=job(throat_frozen_src,*throat_frozen_args,"--dos-output")
    assert tf_text.returncode==0 and "ЗАМОРОЖЕННЫЙ СОСТАВ ГОРЛА" in tf_text.stdout.decode("utf-8")
    assert "freezing are not modeled" not in tf_text.stdout.decode("utf-8").lower()
    for mode,expected in (("FOTH",2.),("DOTH",4.)):
        area_src=f"<Noion<Frex>P=.2,T=2000,{mode}=2,(100%N2);"
        area_sections=parsed(job(area_src,*throat_frozen_args),0)["points"][0]["nozzle"]["sections"]
        assert len(area_sections)==2 and area_sections[0]["critical"] and area_sections[1]["model"]=="frozen"
        assert abs(area_sections[1]["area_ratio"]["actual"]-expected)<1e-4
        assert abs(area_sections[1]["area_ratio"]["requested"]-expected)<1e-12
    tf_fuel=parsed(job(fuel_nozzle_src.replace("<Noion>","<Noion<Frex>"),*fuel_nozzle_args),0)
    assert [point["value"] for point in tf_fuel["points"]]==[1,2]
    for point in tf_fuel["points"]:
        critical,downstream=point["nozzle"]["sections"]
        assert critical["critical"] and downstream["model"]=="frozen"
        assert downstream["exit_state"]["species"]==[{"name":a["name"],"amount_mol":a["amount_mol"],"charge":a.get("charge",0),"phase":a["phase"]} for a in critical["exit_state"]["species"]]
    tf_ion=parsed(job("<Ion<Frex>P=.2,T=3000,PA=KP,.1,[N]=2;","--t-min","2000","--t-max","3200"),0)
    tf_ion_throat,tf_ion_exit=tf_ion["points"][0]["nozzle"]["sections"]
    assert tf_ion_throat["critical"] and tf_ion_exit["model"]=="frozen"
    assert any(a["charge"]>0 and a["amount_mol"]>0 for a in tf_ion_exit["exit_state"]["species"])
    assert abs(sum(a["charge"]*a["amount_mol"] for a in tf_ion_exit["exit_state"]["species"]))<1e-8
    assert tf_ion_exit["exit_state"]["species"]==[{"name":a["name"],"amount_mol":a["amount_mol"],"charge":a.get("charge",0),"phase":a["phase"]} for a in tf_ion_throat["exit_state"]["species"]]
    # NASA Ar has a discontinuity at 6000 K. Its hot and cold roots
    # are not the same state even if the ordinary tolerance accepts both.
    for mode,temperature,pressure in (("Noion",3080.73965,".072565533"),("Ion",3220.54891,".064737377")):
        hot=f"<{mode}>P=.2,T=9000,FOTH=2,(100%Ar);"
        section=parsed(job(hot),0)["points"][0]["nozzle"]["sections"][0]
        assert abs(section["exit_state"]["temperature_K"]-temperature)<.001
        assert any("6000 К" in warning for warning in section["warnings"])
        near=hot.replace("FOTH=2","PA="+pressure)
        pair=parsed(job(near),3)["points"][0]
        assert "две температуры" in pair["error"] and "5999.9995" in pair["error"] and "6000.0004" in pair["error"]
        upper=parsed(job(near,"--t-min","6000","--t-max","9000"),0)["points"][0]["nozzle"]["sections"][0]
        assert 6000.00039<upper["exit_state"]["temperature_K"]<6000.00044
        for limit in ("5999.9999","6000","6000.0002"):
            cold=parsed(job(near,"--t-min","1000","--t-max",limit),0)["points"][0]
            assert 5999.99955<cold["nozzle"]["sections"][0]["exit_state"]["temperature_K"]<5999.99959
            assert any("границы температуры относятся к выходу" in w for w in cold["warnings"])
        for lo,hi in (("1000","5999"),("5999.9998","6000.0002"),("6000.0006","9000")):
            miss=parsed(job(near,"--t-min",lo,"--t-max",hi),3)["points"][0]
            assert miss["status"]=="error" and "две температуры" not in miss["error"] and "nozzle" not in miss
    he_pa="<Noion<Incomp>P=.2,T=2000,PA=.1,[He]=1;\nHe,200,6000,45,5,0,0,0,0,0,0;\nEND"
    pa_bounds=("--t-min","700","--t-max","1600")
    nozzle=parsed(job(he_pa,*pa_bounds),3)["points"][0]["nozzle"]
    assert abs(nozzle["sections"][0]["exit_state"]["temperature_K"]-1518.407631)<.001
    for directive,marker in (("Inbibl","END"),("Inbibl","ENDEND"),("Incomp","ENDEND")):
        private_pa=he_pa.replace("Incomp",directive).replace("END",marker)
        section=parsed(job(private_pa,*pa_bounds),3)["points"][0]["nozzle"]["sections"][0]
        assert abs(section["exit_state"]["temperature_K"]-1518.407631)<.001
        gap=private_pa.replace("200,6000","200,1700").replace(";\n"+marker,";\nHe,1800,6000,45,5,0,0,0,0,0,0;\n"+marker)
        missing=job(gap,*pa_bounds)
        assert missing.returncode==2 or parsed(missing,3)["points"][0]["status"]=="error"
    clipped=job(he_pa.replace("6000","1700"),*pa_bounds)
    assert clipped.returncode==2 or parsed(clipped,3)["points"][0]["status"]=="error"
    kp_source="<Noion>P=.2,T=2000,PA=KP,.1,KP,(100%N2);"
    kp_doc=parsed(job(kp_source,*nozzle_args),0)
    assert kp_doc["input"]["nozzle_conditions"]==["KP",.1,"KP"]
    kp_sections=kp_doc["points"][0]["nozzle"]["sections"]
    assert len(kp_sections)==3 and kp_sections[0]["critical"] and kp_sections[0]==kp_sections[2]
    assert not kp_sections[1].get("critical",False) and abs(kp_sections[1]["exit_state"]["pressure_Pa"]-100000)<1e-8
    assert abs(kp_sections[0]["exit_state"]["pressure_Pa"]/108895.88930403675-1)<.002
    assert abs(kp_sections[0]["velocity_m_s"]/kp_sections[0]["sound_speed_m_s"]-1)<.002
    kp_report=job(kp_source,*nozzle_args,"--dos-output")
    assert kp_report.returncode==0 and "КРИТИЧЕСКОЕ СЕЧЕНИЕ" in kp_report.stdout.decode("utf-8")
    # Homogeneous two-phase critical flow: the liquid remains active at every
    # accepted probe and the condensate volume is explicitly neglected.
    ckp_source="<Noion>P=.1,T=3500,PA=KP,.08,[Ar]=.1,[Zr]=1,[O]=2;"
    ckp_args=("--candidates","Ar,Zr,O,O2,ZrO2,ZrO2(L)","--t-min","3100","--t-max","3600")
    ckp_doc=parsed(job(ckp_source,*ckp_args),0)
    ckp_chamber=ckp_doc["points"][0]["result"]
    critical, ckp_exit=ckp_doc["points"][0]["nozzle"]["sections"]
    ckp_state=critical["exit_state"]
    assert critical["critical"] and ckp_state["volume_model"]=="gas_only_condensed_volume_ignored"
    assert any(a["name"]=="ZrO2(L)" and a["amount_mol"]>0 for a in ckp_state["species"])
    assert any(a["name"]=="ZrO2(L)" and a["amount_mol"]>0 for a in ckp_exit["exit_state"]["species"])
    assert abs(critical["velocity_m_s"]/critical["sound_speed_m_s"]-1)<.002
    assert abs(ckp_state["properties"]["entropy_J_per_K"]-ckp_chamber["properties"]["entropy_J_per_K"])<.001
    assert any("two-phase" in w and "not validated" in w for w in critical["warnings"])
    trace=ckp_doc["points"][0]["nozzle_throat_trace"]
    scan=[probe for probe in trace["pressure_probes"] if probe["stage"]=="scan"]
    assert len(scan)==25 and all(p["status"]=="recoverable" and "MX P,S bracket changes active phases" in p["error"] for p in scan[:5])
    assert all(p["status"]=="ok" for p in scan[5:])
    assert any("rejected edge probes are unchecked regions, not physical boundaries" in w for w in critical["warnings"])
    ckp_text=job(ckp_source,*ckp_args,"--dos-output")
    assert ckp_text.returncode==0 and "Эффективная равновесная скорость двухфазной модели" in ckp_text.stdout.decode("utf-8")
    mixed_kp=parsed(job(ckp_source.replace("<Noion>","<Noion<Frex>"),*ckp_args),3)
    point,=mixed_kp["points"]
    assert point["status"]=="partial" and not any("300 К" in w for w in point["warnings"])
    critical,frozen_out=point["nozzle"]["sections"]
    assert critical["critical"] and frozen_out["model"]=="frozen"
    assert abs(frozen_out["exit_state"]["temperature_K"]-3489.7954)<.001
    def condensed_area(source, phase, expected, *args):
        doc = parsed(job(source, *args), 3)
        point, = doc["points"]
        assert doc["status"] == point["status"] == "partial"
        assert any("Объём учитывает только газ" in w for w in point["warnings"])
        inlet = point["result"]["properties"]
        sections = point["nozzle"]["sections"]
        for section in sections:
            state = section["exit_state"]
            assert state["volume_model"] == "gas_only_condensed_volume_ignored"
            species = state["species"]
            assert any(a["name"] == phase and a["amount_mol"] > 0 for a in species)
            gas = sum(a["amount_mol"] for a in species if a["phase"] == "gas")
            props = state["properties"]
            volume = gas*8.31446261815324*state["temperature_K"]/state["pressure_Pa"]
            assert math.isclose(props["ideal_gas_volume_m3"], volume, rel_tol=1e-8)
            assert abs(inlet["entropy_J_per_K"]-props["entropy_J_per_K"]) < 1e-3
            assert abs(inlet["enthalpy_J"]-props["enthalpy_J"]-.5*section["velocity_m_s"]**2) < 1e-5
            if "area_ratio" in section:
                assert abs(section["area_ratio"]["relative_residual"]) < 2e-5
        assert abs(sections[-1]["exit_state"]["temperature_K"]-expected) < .02
        return sections

    for outlet, temperature in (("FOTH=2",3423.133), ("DOTH=2",3372.285)):
        condensed_area(ckp_source.replace("PA=KP,.08",outlet), "ZrO2(L)", temperature, *ckp_args)
    area_carbon = "<Noion>P=.2,T=2000,FOTH=KP,1,1.5,2,(80%Ar),(20%C);"
    sections = condensed_area(area_carbon, "C(gr)", 1281.567)
    assert len(sections) == 4 and sections[0]["exit_state"] == sections[1]["exit_state"]
    assert abs(sections[0]["mass_flux_kg_m2_s"]/sections[-1]["mass_flux_kg_m2_s"]-2) < 4e-5
    cold_carbon = "<Noion>P=.2,T=2000,DOTH=KP,2,(99.99%Ar),(.01%C);"
    sections = condensed_area(cold_carbon, "C(gr)", 404.621)
    assert any("C(gr)" in w and "600" in w for w in sections[-1]["warnings"])
    fixed_carbon = "<Noion>P=.2,T=2000,FOTH=KP,2,(80%N2),(20%C),FIX=N-.1;"
    sections = condensed_area(fixed_carbon, "C(gr)", 1400.074)
    assert all(any(a["name"] == "N" and a["amount_mol"] == .1 for a in row["exit_state"]["species"])
               for row in sections)
    # A solid not present at the exit cannot block the liquid path.
    alumina = "<Noion>P=.2,T=3000,FOTH=KP,1.05,(70%Ar),(30%Al2O3);"
    sections = condensed_area(alumina, "Al2O3(L)", 2597.57)
    assert len(sections) == 2 and sections[0]["critical"]
    for kind, expected in (("FOTH", 2597.57), ("DOTH", 2533.68)):
        source = alumina.replace("FOTH=KP,1.05", kind+"=1.5,1.05,2")
        point, = parsed(job(source), 3)["points"]
        assert point["status"] == "partial"
        conditions = point["nozzle_condition_results"]
        assert [x["status"] for x in conditions] == ["error", "ok", "error"]
        assert conditions[1]["section_index"] == 0
        section, = point["nozzle"]["sections"]
        assert abs(section["exit_state"]["temperature_K"]-expected) < .02
        for issue in (conditions[0], conditions[2]):
            assert all(x in issue["error"] for x in ("2327 К", "Al2O3(a)", "Al2O3(L)"))
            assert "200–" not in issue["error"]
        magnesium = f"<Noion>P=.2,T=1000,{kind}=KP,2,(90%Ar),(10%Mg);"
        mg, = parsed(job(magnesium), 3)["points"]
        assert mg["status"] == "error" and "nozzle" not in mg
        assert all(x in mg["error"] for x in ("923 К", "Mg(cr)", "Mg(L)"))
    # Na2 changes its fit, not the phases. Check both the chamber exactly
    # at the join and the closest temperatures where cooling crosses it.
    sodium = "<Noion>P=.2,T=1000,FOTH=KP,1.05,1.5,2,(90%Ar),(10%Na);"
    for kind, reference in (("FOTH", (930.794, 896.700, 804.625, 740.872)),
                            ("DOTH", (930.794, 879.871, 712.696, 548.391))):
        source = sodium.replace("FOTH",kind)
        sections = condensed_area(source, "Na(L)", 740.7575 if kind=="FOTH" else 548.1141)
        assert len(sections) == len(reference)
        for section, ref in zip(sections, reference):
            assert abs(section["exit_state"]["temperature_K"]-ref) < .29
            assert any("Na2 при 1000 К" in w for w in section["warnings"])
    for temp, crosses in ((math.nextafter(1000.,0.), False), (math.nextafter(1000.,1100.), True)):
        sections = condensed_area(sodium.replace("1000",str(temp)).replace("KP,1.05,1.5,",""), "Na(L)", 740.7575)
        assert any("Na2 при 1000 К" in w for w in sections[0].get("warnings",())) == crosses
    bounded, = parsed(job(sodium, "--t-min", "990", "--t-max", "1100"), 3)["points"]
    assert bounded["status"] == "error" and "nozzle" not in bounded
    assert not any("от 300 К" in w for w in bounded.get("warnings",()))
    assert "Na2 при 1000 К" in job(sodium,"--dos-output").stdout.decode("utf8")
    rendered = job(area_carbon, "--dos-output")
    assert rendered.returncode == 3 and "Объём учитывает только газ" in rendered.stdout.decode("utf8")

    sodium_pa = sodium.replace("FOTH=KP,1.05,1.5,2", "PA=KP,.02")
    for mode in ("Ion", "Noion"):
        sections = condensed_area(sodium_pa.replace("Noion",mode), "Na(L)", 719.024)
        assert abs(sections[0]["exit_state"]["temperature_K"]-930.794) < .02
        assert all(any("Na2 при 1000 К" in w for w in s["warnings"]) for s in sections)
        fixed_pa = fixed_carbon.replace("FOTH=KP,2", "PA=KP,.02").replace("Noion",mode)
        sections = condensed_area(fixed_pa, "C(gr)", 1356.475)
        assert abs(sections[0]["exit_state"]["temperature_K"]-1819.458) < .02
        for section in sections:
            fixed_n, = [a for a in section["exit_state"]["species"] if a["name"]=="N"]
            assert fixed_n["amount_mol"] == .1
    # Leave the known chamber outside the explicitly bounded numeric outlet.
    narrow = sodium_pa.replace("KP,.02", ".02")
    condensed_area(narrow,"Na(L)",719.024,"--t-min","680","--t-max","800")
    outside = parsed(job(narrow,"--t-min","725","--t-max","800"),3)["points"][0]
    assert outside["status"]=="error" and "nozzle" not in outside
    # The first and third requests require cooling below the phase boundary.
    # Preserve the second, fourth and duplicate fifth requests in input order.
    mixed_pa = "<Noion>P=.2,T=1000,PA=.02,.15,KP,.19,.15,0,(90%Ar),(10%Mg);"
    mg, = parsed(job(mixed_pa),3)["points"]
    assert mg["status"] == "partial"
    conditions = mg["nozzle_condition_results"]
    assert [s.get("section_index",s["status"]) for s in conditions] == ["error",0,"error",1,2,"skipped"]
    for issue in (conditions[0],conditions[2]):
        assert all(x in issue["error"] for x in ("923 К", "Mg(cr)", "Mg(L)"))
    assert [s["exit_state"]["pressure_Pa"] for s in mg["nozzle"]["sections"]] == [150000,190000,150000]
    all_cold = parsed(job(mixed_pa.replace(".02,.15,KP,.19,.15,0","KP,.02")),3)["points"][0]
    assert all_cold["status"]=="error" and "nozzle" not in all_cold
    assert "923 К" in all_cold["error"]
    # A probe pressure may straddle a phase change on the wrong side
    # of a search bracket, even though the entire selected path is liquid.
    warm_sections = condensed_area(sodium_pa.replace("1000","1020"),"Na(L)",765.556)
    assert abs(warm_sections[0]["exit_state"]["temperature_K"]-953.263) < .02
    warm_sections = condensed_area(sodium_pa.replace("1000","1030"),"Na(L)",784.705)
    assert abs(warm_sections[0]["exit_state"]["temperature_K"]-964.168) < .02
    assert all(any("Na2 при 1000 К" in w for w in s["warnings"]) for s in warm_sections)
    assert "923 К" in job(mixed_pa,"--dos-output").stdout.decode("utf8")

    # A gas inlet may reach saturation before the throat or only in the
    # diverging branch. The PA list need not be sorted in pressure order.
    gas_inlet = sodium_pa.replace("1000","1200")
    for mode in ("Noion","Ion"):
        sections = condensed_area(gas_inlet.replace("Noion",mode),"Na(L)",821.289)
        assert abs(sections[0]["exit_state"]["temperature_K"]-991.471) < .003
        assert all(any("начало конденсации Na(L)" in w for w in s["warnings"]) for s in sections)
    for param, temperature in (("FOTH",842.048), ("DOTH",751.387)):
        sections = condensed_area(gas_inlet.replace("PA=KP,.02",param+"=KP,2"), "Na(L)",temperature)
        assert abs(sections[0]["exit_state"]["temperature_K"]-991.471) < .003
    ordered = gas_inlet.replace("KP,.02",".02,.19,.15")
    point, = parsed(job(ordered),3)["points"]
    assert not point.get("error") and not point["result"].get("volume_model")
    assert all(a["amount_mol"]==0 for a in point["result"]["species"] if a["phase"]!="gas")
    sections = point["nozzle"]["sections"]
    assert [s["exit_state"]["pressure_Pa"] for s in sections]==[20000,190000,150000]
    for s, expected in zip(sections, (821.289,1177.258,1080.272)):
        assert abs(s["exit_state"]["temperature_K"]-expected)<.003
        wet = expected < 900
        assert any("начало конденсации Na(L)" in w for w in s["warnings"])==wet
        assert (s["exit_state"].get("volume_model")=="gas_only_condensed_volume_ignored")==wet
    # At a cusp the pressure derivatives are different. A unit area
    # ratio must preserve the same pair of sound speeds as KP.
    cusp = gas_inlet.replace("1200","1220")
    for target in ("PA=KP", "FOTH=KP,1", "DOTH=KP,1"):
        point, = parsed(job(cusp.replace("PA=KP,.02",target)),3)["points"]
        assert any("началом конденсации" in w for w in point["warnings"])
        assert len(point["nozzle"]["sections"])==target.count(",")+1
        for s in point["nozzle"]["sections"]:
            assert abs(s["exit_state"]["temperature_K"]-988.152)<.003
            assert "sound_speed_m_s" not in s
            assert s["sound_speed_lower_pressure_m_s"]<s["velocity_m_s"]<s["sound_speed_higher_pressure_m_s"]
    text=job(cusp, "--dos-output").stdout.decode("utf8")
    assert "со стороны меньшего давления" in text and "со стороны большего давления" in text
    assert "начало конденсации Na(L)" in text

    # A finite jump can invalidate just one requested path. Do not lose
    # a warmer section that follows the rejected one in the input.
    for target, missing, expected in (("PA=.02,.19,.15",0,1154.743),
                                      ("FOTH=KP,2,1.05",1,1066.638),
                                      ("DOTH=KP,2,1.05",1,1044.854)):
        source = gas_inlet.replace("PA=KP,.02",target+",FIX=Na-.1")
        point, = parsed(job(source),3)["points"]
        assert point["status"]=="partial"
        conditions=point["nozzle_condition_results"]
        assert [c.get("section_index") for c in conditions]==([None,0,1] if missing==0 else [0,None,1])
        assert "Na2 при 1000 К" in conditions[missing]["error"]
        sections=point["nozzle"]["sections"]
        assert abs(sections[-1]["exit_state"]["temperature_K"]-expected)<.003
        for state in [point["chamber"],*(s["exit_state"] for s in sections)]:
            assert next(a["amount_mol"] for a in state["species"] if a["name"]=="Na")==.1

    # Na(L) is unavailable in a 2301 K chamber. At low pressure it is
    # inactive at the 2300 K table edge, then appears along the cold leg.
    hot = gas_inlet.replace("1200","2301")
    for target, temperature in (("PA=KP,.02",929.811),("FOTH=KP,2",848.696),("DOTH=KP,2",782.547)):
        point, = parsed(job(hot.replace("PA=KP,.02",target)),3)["points"]
        assert point["status"]=="partial" and not point.get("error")
        assert any("Na(L)" in w and "2300 К" in w and "равно нулю" in w for w in point["warnings"])
        assert all(a["name"]!="Na(L)" for a in point["result"]["species"])
        critical, outlet = point["nozzle"]["sections"]
        assert abs(critical["exit_state"]["temperature_K"]-1726.634)<.003
        assert abs(outlet["exit_state"]["temperature_K"]-temperature)<.003
        assert next(a["amount_mol"] for a in critical["exit_state"]["species"] if a["name"]=="Na(L)")==0
        liquid=next(a["amount_mol"] for a in outlet["exit_state"]["species"] if a["name"]=="Na(L)")
        assert (liquid>0)==(temperature<853)
    bounded_hot = hot.replace("PA=KP,.02","PA=.19")
    out, = parsed(job(bounded_hot, "--t-min","2250","--t-max","2280"),3)["points"]
    assert abs(out["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-2254.312)<.003
    out, = parsed(job(bounded_hot, "--t-min","2000","--t-max","2250"),3)["points"]
    assert out["status"]=="error" and "nozzle" not in out
    # At high pressure the liquid has a finite amount at the edge.
    # Neither a pressure scan nor an area scan may cross it.
    high = hot.replace("P=.2,","P=146,")
    for target in ("PA=KP", "FOTH=2", "DOTH=2"):
        point, = parsed(job(high.replace("PA=KP,.02",target)),3)["points"]
        assert point["status"]=="error" and "nozzle" not in point
        assert "2300 К" in point["error"] and "Na(L)" in point["error"] and "ненулевое" in point["error"]
    point, = parsed(job(high.replace("KP,.02","KP,145.9,140,145.95")),3)["points"]
    assert [r.get("section_index") for r in point["nozzle_condition_results"]]==[None,0,None,1]
    assert [s["exit_state"]["pressure_Pa"] for s in point["nozzle"]["sections"]]==[145900000,145950000]
    assert all(2300<s["exit_state"]["temperature_K"]<2301 for s in point["nozzle"]["sections"])

    # Independent upper limits for two new phases. The inlet inventory
    # and each outlet's candidate set must be checked on its own side.
    metals = "<Noion>P=.2,T=2301,PA=.19999,.19,.15,(90%Ar),(5%K),(5%Na);"
    point, = parsed(job(metals),3)["points"]
    assert not point.get("error")
    warnings=point["warnings"]
    for phase, boundary in (("Na(L)","2300 К"),("K(L)","2200 К")):
        assert any(phase in w and boundary in w and "равно нулю" in w for w in warnings)
    def phases(section):
        return {a["name"] for a in section["exit_state"]["species"] if a["phase"]!="gas"}
    assert [phases(s) for s in point["nozzle"]["sections"]]==[set(),{"Na(L)"},{"K(L)","Na(L)"}]
    for inlet, expected in ((2301,1726.416),(2250,1688.161),(2100,1575.767)):
        source = metals.replace("2301",str(inlet)).replace("PA=.19999,.19,.15","FOTH=KP,1.05")
        point, = parsed(job(source),3)["points"]
        assert not point.get("error")
        critical, outlet = point["nozzle"]["sections"]
        assert abs(critical["exit_state"]["temperature_K"]-expected)<.006
        assert phases(outlet)=={"K(L)","Na(L)"}
        assert sum("равно нулю" in w for w in point["warnings"])==int(inlet>2300)+int(inlet>2200)
    # Both liquid tables begin with zero amounts. At a lower pressure
    # sodium condenses, and the original gas-only inlet remains unchanged.
    high_mix=metals.replace("P=.2","P=180").replace(".19999,.19,.15","126,171,179.982")
    point, = parsed(job(high_mix),3)["points"]
    assert not point.get("error")
    cold, middle, hottest=point["nozzle"]["sections"]
    assert abs(cold["exit_state"]["temperature_K"]-2017.1544)<.003
    assert any("начало конденсации Na(L)" in w for w in cold["warnings"])
    assert phases(middle)=={"Na(L)"} and not phases(hottest)

    # Only the incoming phase must have zero amount. At 210 MPa Na(L)
    # is already active when K(L) enters the temperature interval.
    dense = metals.replace("P=.2","P=210").replace(".19999,.19,.15","147")
    point, = parsed(job(dense),3)["points"]
    assert not point.get("error")
    outlet, = point["nozzle"]["sections"]
    assert abs(outlet["exit_state"]["temperature_K"]-2036.06647)<.003
    dense_amounts = {a["name"]: a["amount_mol"] for a in outlet["exit_state"]["species"]}
    assert abs(dense_amounts["Na(L)"]-.26986935)<1.e-6 and dense_amounts["K(L)"]==0
    assert any("начало конденсации Na(L)" in w and "2208" in w for w in outlet["warnings"])
    assert any("K(L)" in w and "сохранение" in w for w in point["warnings"])
    wet_inlet = dense.replace("2301","2250").replace("147","180")
    point, = parsed(job(wet_inlet),3)["points"]
    assert not point.get("error")
    assert any(a["name"]=="Na(L)" and a["amount_mol"]>0 for a in point["result"]["species"])
    outlet, = point["nozzle"]["sections"]
    assert abs(outlet["exit_state"]["temperature_K"]-2136.859)<.003
    for requests, expected in (("161,218.5,229.977",[None,None,0]), ("229.977,218.5,161",[0,None,None])):
        blocked = dense.replace("210","230").replace("147",requests)
        point, = parsed(job(blocked),3)["points"]
        assert [c.get("section_index") for c in point["nozzle_condition_results"]]==expected
        assert "ненулевое" in point["error"] and "Na(L)" in point["error"] and "2300 К" in point["error"]
        outlet, = point["nozzle"]["sections"]
        assert 2300 < outlet["exit_state"]["temperature_K"] < 2301
    # The K2 join is checked for its effect on the whole mixture with
    # the original tolerance. Only Na2 uses a wider enthalpy bound.
    for feed, inlet, temp in (("(90%Ar),(10%K)",2201,648.664), ("(90%Ar),(5%K),(5%Na)",2301,732.047)):
        point, = parsed(job(f"<Noion>P=.2,T={inlet},DOTH=1.05,2,{feed};"),3)["points"]
        assert not point.get("error")
        warm, cold = point["nozzle"]["sections"]
        assert abs(cold["exit_state"]["temperature_K"]-temp)<.003
        assert any("K2" in w and "1000 К" in w for w in cold["warnings"])
        assert not any("K2" in w and "1000 К" in w for w in warm["warnings"])

    check_graphite_throat(job)
    check_segmented_nozzle_chamber(job)
    ckp_boundary=parsed(job(ckp_source,"--candidates","Ar,Zr,O,O2,ZrO2,ZrO2(L)","--t-min","2900","--t-max","3600"),3)
    assert ckp_boundary["status"]=="failed" and ckp_boundary["points"][0]["error"]
    nozzle_text=job(nozzle_input,*nozzle_args,"--dos-output")
    assert nozzle_text.returncode==0 and "СОПЛО" in nozzle_text.stdout.decode("utf-8")
    for mode,unit in (("PrM","моль/кг"),("PrR","объёмная доля"),("PrP","МПа"),("PrC","частиц/см³")):
        formatted=job(nozzle_input.replace("<Noion>",f"<Noion<{mode}<PrFull>"),*nozzle_args,"--dos-output")
        text=formatted.stdout.decode("utf-8")
        assert formatted.returncode==0 and f"СОСТАВ ВЫХОДА, {unit}" in text
        section_text=text.split(f"СОСТАВ ВЫХОДА, {unit}",1)[1]
        printed=float(re.search(r"\bN2\s*=\s*([^\s]+)",section_text).group(1))
        n=first["exit_state"]["species"][0]["amount_mol"]
        expected_value={"PrM":n,"PrR":1.,"PrP":.1,"PrC":n/first["exit_state"]["properties"]["ideal_gas_volume_m3"]*6.02214076e17}[mode]
        assert abs(printed/expected_value-1)<1e-10,(mode,printed,expected_value)
    technical_nozzle=job(nozzle_input.replace("<Noion>","<Noion<PrTE<PrP>"),*nozzle_args,"--dos-output")
    assert technical_nozzle.returncode==0 and "СОПЛО: P выхода, ата" in technical_nozzle.stdout.decode("utf-8") and "СОСТАВ ВЫХОДА, ата" in technical_nozzle.stdout.decode("utf-8")
    area_args=("--candidates","N2","--t-min","300","--t-max","2200")
    for mode in ("FOTH", "DOTH"):
        sections=parsed(job(f"<Noion>P=.2,T=2000,{mode}=KP,1,2,(100%N2);",*area_args),0)["points"][0]["nozzle"]["sections"]
        assert sections[0]["critical"] and sections[1]["critical"]
        assert abs(sections[1]["area_ratio"]["actual"]-1)<1e-12
        assert abs(sections[2]["area_ratio"]["actual"]-(2 if mode=="FOTH" else 4))<1e-4
        only_kp=parsed(job(f"<Noion>P=.2,T=2000,{mode}=KP,(100%N2);",*area_args),0)
        assert only_kp["points"][0]["nozzle"]["sections"][0]["critical"]
    shock_input="<Noion<Shock>P=.1,I=537.0950172214237,V=2.374424416358811,PS=.3,(100%N2);"
    shock_args=("--candidates","N2","--t-min","800","--t-max","2000")
    shock_doc=parsed(job(shock_input,*shock_args),0)
    assert abs(shock_doc["input"]["initial_pressure_MPa"]-.1)<1e-14
    assert abs(shock_doc["input"]["initial_enthalpy_kJ_kg"]-537.0950172214237)<1e-9
    shock=shock_doc["points"][0]["result"]
    assert abs(shock["tp_result"]["temperature_K"]-1099.5558632088332)<.01
    assert abs(shock["tp_result"]["properties"]["ideal_gas_volume_m3"]-1.0878384536473094)<1e-5
    assert abs(shock["hugoniot_residual_J_kg"])<.1
    assert shock["shock_speed_relative_to_upstream_m_s"]>shock["particle_velocity_jump_m_s"]>0
    jump=shock["particle_velocity_jump_m_s"]
    ws_input=shock_input.replace("PS=.3",f"WS={jump:.17g}")
    ws_doc=parsed(job(ws_input,*shock_args),0)
    ws_state=ws_doc["points"][0]["result"]["tp_result"]
    assert abs(ws_state["temperature_K"]-1099.5558632088332)<.01
    assert abs(ws_state["pressure_Pa"]/300000-1)<1e-5
    assert abs(ws_doc["input"]["shock_velocity_m_s"]/jump-1)<1e-12
    assert "scanned_pressure_range_Pa" in ws_doc["points"][0]["shock_velocity"]
    # Keep neutral FIX independent of the point where free reactions stop.
    # O, NO and the other free species must still react up to that point.
    def fixed_nozzle(start, outlet, freeze="", feed="(80%N2),(20%O2)", args=(), expected_code=0):
        source = f"{start},{outlet}{freeze},{feed},FIX=N-.1;"
        point = parsed(job(source, *args), expected_code)["points"][0]
        sections = point["nozzle"]["sections"]
        assert "N" not in point["candidates"]
        amounts = [{a["name"]: a["amount_mol"] for a in s["species"]}
                   for s in [point["result"].get("tp_result", point["result"]),
                             *(section["exit_state"] for section in sections)]]
        assert all(mix["N"] == .1 for mix in amounts)
        return point, amounts

    base = "<Noion>P=.2,T=2000"
    frex = base.replace("<Noion>", "<Noion<Frex>")
    equilibrium, reacting = fixed_nozzle(base, "PA=KP,.02")
    assert reacting[0]["NO"] > reacting[1]["NO"] > reacting[2]["NO"]
    assert abs(equilibrium["nozzle"]["sections"][-1]["exit_state"]["temperature_K"]-1173.58) < .02
    _, chamber = fixed_nozzle(frex, "PA=.02")
    assert chamber[0] == chamber[1] == reacting[0]
    _, throat = fixed_nozzle(frex, "PA=KP,.02")
    assert throat[0] == reacting[0] and throat[1] == throat[2]
    assert math.isclose(throat[1]["NO"], reacting[1]["NO"], rel_tol=1e-5)
    # CN couples the free vapor to graphite. The active phase must
    # survive the throat scan, including when fixed N is a gas carrier.
    point, carbon = fixed_nozzle(frex, "FOTH=2", feed="(80%N2),(20%C)", expected_code=3)
    assert point["status"] == "partial" and len(carbon) == 3
    assert all(16.65 < mix["C(gr)"] < 16.66 and mix["CN"] > 0 for mix in carbon)
    assert carbon[-1] == carbon[1]
    assert abs(point["nozzle"]["sections"][-1]["exit_state"]["temperature_K"]-1400.074) < .02
    # The same independent gases must give the same throat without Tfr,
    # including when the solver crosses several NASA fits.
    for model in ("", "<Frex"):
        for temperature, feed, expected in ((2000, "[Ar]=1", 1500.), (4500, "[Ar]=1,[Ne]=1", 3375.)):
            source = f"<Noion{model}>P=.2,T={temperature},PA=KP,{feed};"
            throat, = parsed(job(source), 0)["points"][0]["nozzle"]["sections"]
            assert throat["critical"] and abs(throat["exit_state"]["temperature_K"]-expected) < .02
    # For argon the element balance (or a full FIX) determines the path.
    # A Tfr at the sonic point must not change the maximum or hide exits.
    for condition, expected in (("PA=KP,.02", 796.2143), ("FOTH=2", 684.4826), ("DOTH=1.5", 623.2707)):
        for fix in ("", ",FIX=Ar-25.032542304996496"):
            source = f"{frex},{condition},Tfr=1500,(100%Ar){fix};"
            nozzle = parsed(job(source), 0)["points"][0]["nozzle"]
            assert nozzle["freeze_temperature"]["temperature_K"] == 1500
            critical, outlet = nozzle["sections"]
            assert critical["critical"] and critical["sound_speed_m_s"] > 0
            assert abs(critical["exit_state"]["temperature_K"]-1500) < .01
            assert abs(outlet["exit_state"]["temperature_K"]-expected) < .001
            for section in (critical, outlet):
                amounts = section["exit_state"]["species"]
                assert [s["name"] for s in amounts] == ["Ar"]
                assert math.isclose(amounts[0]["amount_mol"], 25.032542304996496, rel_tol=1e-10)
    # A numeric exit without a throat must use the exact Tfr as well.
    point, early = fixed_nozzle(frex, "PA=.02", ",Tfr=1850")
    assert point["nozzle"]["freeze_temperature"]["temperature_K"] == 1850
    assert reacting[0]["NO"] > early[-1]["NO"] > reacting[1]["NO"]
    for condition in ("PA=KP,.02", "FOTH=2", "DOTH=1.5"):
        point, frozen = fixed_nozzle(frex, condition, ",Tfr=1500")
        freeze = point["nozzle"]["freeze_temperature"]
        assert freeze["temperature_K"] == 1500 and len(frozen) == 3
        assert frozen[1]["NO"] > frozen[2]["NO"] > reacting[2]["NO"]
        check = parsed(job(f'<Noion>P={freeze["pressure_Pa"]/1e6:.17g},T=1500,(80%N2),(20%O2),FIX=N-.1;'), 0)
        ref = {s["name"]: s["amount_mol"] for s in check["points"][0]["result"]["species"]}
        assert ref.keys() == frozen[-1].keys()
        assert all(math.isclose(ref[k], v, rel_tol=1e-8, abs_tol=1e-14) for k,v in frozen[-1].items())
    for start in (base, frex, frex.replace("T=2000", "I=1900"), base.replace("Noion", "Ion")):
        point, nitrogen = fixed_nozzle(start, "PA=.1", feed="(100%N2)")
        assert all(abs(mix["N2"]-35.64720205) < 1e-6 for mix in nitrogen)
    _, replay = fixed_nozzle(base, "PA=KP,.02", args=("--candidates", ",".join(equilibrium["candidates"])))
    assert replay == reacting
    for start in (base, frex):
        mixed = parsed(job(start + ",PA=.1,(N0%N2),(N1%Ar),N0=50,0,50,N1=50,100,50,FIX=N-.1;"), 3)
        rows = mixed["points"]
        assert [p["status"] for p in rows] == ["ok", "error", "ok"]
        assert "FIX" in rows[1]["error"]
        assert rows[0]["nozzle"]["sections"] == rows[2]["nozzle"]["sections"]
        assert job(start+",PA=.1,(100%N2),FIX=K*N2-.1;").returncode == 2
        missing = parsed(job(start+",PA=.1,(80%Ar),(20%C),FIX=Ar-.1;"), 3)["points"][0]
        assert "FIX" in missing["error"] and "Ar" in missing["error"] and "моль/кг" in missing["error"]
        table = (start.replace(">", "<Inbibl>") + ",PA=.1,(3.9948%Ar),(96.0052%N2),FIX=Ar-1,N-.1;\n"
                 "N,300,6000,45,5,0,0,0,0,0,0;N2,300,6000,45,5,0,0,0,0,0,0;"
                 "Ar,300,6000,45,5,0,0,0,0,0,0;ENDEND")
        fixed = parsed(job(table), 3)["points"][0]
        assert fixed["status"] == "ok" and fixed["candidates"] == ["N2"]
        for state in (fixed["result"], fixed["nozzle"]["sections"][0]["exit_state"]):
            mol = {s["name"]: s["amount_mol"] for s in state["species"]}
            assert mol["N"] == .1 and mol["Ar"] == 1
        gap = parsed(job(table.replace("Ar,300,", "Ar,1900,")), 3)["points"][0]
        assert gap["status"] == "error" and "Ar" in gap["error"]

    # Free candidates and fixed gases participate in the same energy balance.
    for target, temp in (("PS=.3", 1125.16402), ("WS=500", 1105.87672)):
        start = f"<Noion<Shock>P=.1,I=600,V=2.5,{target},"
        source = start + "(100%N2),FIX=N-.1;"
        for text, args in ((source, ()), (source, ("--candidates", "N2")),
                           (source.replace("<Shock", "<Shock<NoSol"), ())):
            row = parsed(job(text, *args), 0)["points"][0]
            assert row["candidates"] == ["N2"]
            state = row["result"]["tp_result"]
            assert abs(state["temperature_K"] - temp) < .001
            n = {s["name"]: s["amount_mol"] for s in state["species"]}
            assert n["N"] == .1 and abs((2*n["N2"] + .1)*14.0067 - 1000) < 1e-6
            props = state["properties"]
            work = .5*(state["pressure_Pa"]-1e5)*(2.5+props["ideal_gas_volume_m3"])
            assert abs(props["enthalpy_J"] - 600000 - work) < .1
            if target == "WS=500":
                assert abs(row["result"]["particle_velocity_jump_m_s"] - 500) < .001
        rows = parsed(job(start+"(N0%N2),(N1%Ar),N0=50,0,50,N1=50,100,50,FIX=N-.1;"), 3)["points"]
        assert [p["status"] for p in rows] == ["ok", "error", "ok"]
        assert "FIX" in rows[1]["error"]
        assert rows[0]["result"]["tp_result"] == rows[2]["result"]["tp_result"]
        table = source.replace("<Shock", "<Shock<Inbibl") + "\n" + (
            "N,300,6000,45,5,0,0,0,0,0,0;N2,300,6000,45,6,0,0,0,0,0,0;ENDEND")
        row = parsed(job(table), 3)["points"][0]
        assert row["status"] == "ok" and row["candidates"] == ["N2"]
        assert {s["name"]: s["amount_mol"] for s in row["result"]["tp_result"]["species"]}["N"] == .1
    # Third-position I stays independent of component enthalpies, even on a P,V grid.
    for condition,temperature in (("PS=.3",1563.66),("WS=500",1501.31)):
        for axes in ("P=.1,.15,V=2.5,3","V=2.5,3,P=.1,.15"):
            source = f"<Noion<Shock>{axes},I=300,{condition},(100%Ar[600]);"
            given = parsed(job(source),0)
            control = parsed(job(source.replace("[600]","")),0)
            assert len(given["points"])==4 and any("третьим параметром I" in w for w in given["warnings"])
            assert given["input"]["components"][0]["input_energy_kJ_kg"]==600
            for point,reference in zip(given["points"],control["points"]):
                assert point["initial_enthalpy_kJ_kg"]==300 and point["result"]==reference["result"]
            assert abs(given["points"][0]["result"]["tp_result"]["temperature_K"]-temperature)<.01
    for feed in ("(N0%He[900]),(80%Ar[600]),N0=20","FUEL=(H2[2200]),OX=(O2[1800]),ALPHA=1"):
        source=f"<Noion<Shock>P=.1,V=2.5,I=300,PS=.3,{feed};"
        given=parsed(job(source),3)["points"][0]
        control=parsed(job(re.sub(r"\[\d+\]","",source)),3)["points"][0]
        assert given["initial_enthalpy_kJ_kg"]==300 and given["result"]==control["result"]
    # The upstream volume is independent of the optional component densities.
    # ASTRA uses the weighted enthalpy only when every portion has one.
    for condition in ("PS=.3","WS=500"):
        prefix=f"<Noion<Shock>P=.1,{condition},"
        args=("--candidates","N2,O2","--t-min","800","--t-max","2000")
        direct=parsed(job(prefix+"I=600,V=2.5,(80%N2),(20%O2);",*args),0)
        complete=parsed(job(prefix+"I=0,V=2.5,(80%N2[500 $ 1.25]),(20%O2[1000 $ 1.43]);",*args),0)
        partial=parsed(job(prefix+"I=600,V=2.5,(80%N2[500]),(20%O2);",*args),0)
        assert any("Component enthalpies replaced" in w for w in complete["warnings"])
        assert any("Component enthalpies are incomplete" in w for w in partial["warnings"])
        assert complete["points"][0]["initial_mixture_density_status"]=="available"
        split=parsed(job(prefix+"I=0,V=2.5,(40%N2[400]),(40%N2[600]),(20%O2[1000]);",*args),0)
        zero=parsed(job(prefix+"I=600,V=2.5,(0%He),(80%N2[0]),(20%O2[0]);",*args),0)
        assert [c["input_energy_kJ_kg"] for c in split["input"]["components"]]==[400,600,1000]
        assert zero["input"]["components"][0]["normalized_percent"]==0
        assert zero["input"]["element_moles"]==direct["input"]["element_moles"]
        for variant in (complete,partial,split,zero):
            assert variant["input"]["initial_enthalpy_kJ_kg"]==600
            assert variant["input"]["volume_m3_kg"]==2.5
            assert variant["points"][0]["result"]==direct["points"][0]["result"]
    chamber="<Noion>P=.5,I=1800,PA=.2,"
    base=parsed(job(chamber+"(80%N2),(20%O2);"),0)
    split=parsed(job(chamber+"(0%He),(40%N2[0]),(40%N2[0]),(20%O2[0]);"),0)
    assert [c["original_percent"] for c in split["input"]["components"]]==[0,40,40,20]
    assert split["points"][0]["nozzle"]==base["points"][0]["nozzle"]
    # Each Shock feed uses the same upstream P and V, with its own energy.
    def shock_solution(point):
        if "result" in point:
            return point["result"]
        found, = [s for s in point["shock_segment_search"]["segments"] if s["status"]=="found"]
        return found["result"]

    for condition, expected, alpha_temperatures in (
            ("PS=.3", 1065.73, (3065.01, 3307.74, 3170.49)),
            ("WS=500", 1201.67, (3352.68, 3543.92, 3336.23))):
        upstream = f"<Shock<Noion>P=.1,I=600,V=2.5,{condition},"
        code = 0 if condition=="PS=.3" else 3
        single, = parsed(job(upstream+"(N0%He[900]),(80%Ar[600]),N0=20;"),code)["points"]
        control, = parsed(job(upstream+"(20%He[900]),(80%Ar[600]);"),code)["points"]
        assert single["initial_enthalpy_kJ_kg"]==660 and single["composition"]["variables"]=={"N0":20}
        assert shock_solution(single)==shock_solution(control)
        assert abs(shock_solution(single)["tp_result"]["temperature_K"]-expected)<.04
        fuel = upstream+"FUEL=(H2[900]),OX=(O2[600]),ALPHA=.5,1,2;"
        doc = parsed(job(fuel),3)
        assert doc["input"]["input_enthalpy_kJ_kg"]==600 and doc["input"]["volume_m3_kg"]==2.5
        if condition=="WS=500":
            assert sum("WS: локальный поиск" in w for w in doc["warnings"])==1
        assert [(p["parameter"],p["value"]) for p in doc["points"]]==[("ALPHA",a) for a in (.5,1,2)]
        for p, reference in zip(doc["points"],alpha_temperatures):
            ratio = p["oxidizer_fuel_mass_ratio"]
            assert abs(p["initial_enthalpy_kJ_kg"]-(900+600*ratio)/(1+ratio))<1e-10
            assert p["initial_enthalpy_kJ_kg"]==p["fuel_enthalpy_kJ_kg"]
            state = shock_solution(p)
            tp = state["tp_result"]
            assert abs(tp["temperature_K"]-reference)<7
            assert {sp["name"] for sp in tp["species"]}=={"H","H2","O","O2","H2O","OH","HO2","H2O2","O3"}
            assert abs(state["hugoniot_residual_J_kg"])<1e-8*state["energy_scale_J_kg"]
            if condition=="PS=.3":
                assert p["status"]=="partial" and set(p["candidates"])=={sp["name"] for sp in tp["species"]}
            else:
                assert abs(state["particle_velocity_jump_m_s"]-500)<.01
        one, = parsed(job(fuel.replace("ALPHA=.5,1,2","ALPHA=1")),3)["points"]
        assert shock_solution(one)==shock_solution(doc["points"][1])
        incomplete = parsed(job(fuel.replace("O2[600]","O2")),3)
        assert [p["initial_enthalpy_kJ_kg"] for p in incomplete["points"]]==[600]*3
        output = job(fuel,"--dos-output").stdout.decode("utf8")
        if condition=="PS=.3":
            assert all(f"I, кДж/кг = {p['initial_enthalpy_kJ_kg']:.12g}" in output for p in doc["points"])
        else:
            assert "см. по точкам и температурным участкам WS" in output

    # The second list varies fastest in a Shock grid. All results, including
    # WS segment results, have to use the point's actual initial state.
    for condition, targets in (("PS=.3",(2228.92,2450.68,2012.90,2226.44)),
                               ("WS=500",(2354.8,2647.86,2200.99,2476.21))):
        source = f"<Shock<Noion>P=.1,.15,I=600,700,V=2.5,{condition},(100%Ar);"
        grid = parsed(job(source),0)
        if condition=="PS=.3":
            example = Path(__file__).resolve().parents[1]/"examples"/"shock-argon.inp"
            assert parsed(invoke(example),0)["points"]==grid["points"]
        assert "initial_pressure_MPa" not in grid["input"] and "initial_enthalpy_kJ_kg" not in grid["input"]
        assert grid["input"]["volume_m3_kg"]==2.5 and len(grid["points"])==4
        for i,p in enumerate(grid["points"]):
            pressure = (.1,.15)[i//2]
            enthalpy = (600,700)[i%2]
            assert p["parameters"]=={"P":pressure,"I":enthalpy}
            assert p["initial_pressure_MPa"]==pressure and p["initial_enthalpy_kJ_kg"]==enthalpy
            assert p["volume_m3_kg"]==2.5
            state = shock_solution(p)
            tp = state["tp_result"]
            assert abs(tp["temperature_K"]-targets[i])<.05
            props = tp["properties"]
            residual = props["enthalpy_J"]-enthalpy*1000-(tp["pressure_Pa"]-pressure*1e6)*(p["volume_m3_kg"]+props["ideal_gas_volume_m3"])/2
            assert abs(residual)<1e-8*state["energy_scale_J_kg"]
        step_grid = parsed(job(source.replace("<Shock","<Shock<Step").replace("I=600,700","I=600,50,700")),0)
        assert [p["parameters"]["I"] for p in step_grid["points"]]==[600,650,700]*2
        assert step_grid["points"][4]["initial_pressure_MPa"]==.15
        text = job(source,"--dos-output").stdout.decode("utf8")
        assert "начальное P, МПа = 0.15; I, кДж/кг = 700; V, м³/кг = 2.5" in text
        volume = source.replace("P=.1,.15,I=600,700,V=2.5","V=2.5,3,P=.1,I=600")
        doc = parsed(job(volume),0)
        assert "volume_m3_kg" not in doc["input"]
        assert [p["volume_m3_kg"] for p in doc["points"]]==[2.5,3]
        assert abs(shock_solution(doc["points"][1])["tp_result"]["temperature_K"]-
                   (2339.80 if condition=="PS=.3" else 2287.25))<.04
        overridden = parsed(job(source.replace("100%Ar","100%Ar[600]")),0)
        assert overridden["input"]["component_energy_override"]["requested_values"]==[600,700]
        assert [shock_solution(p) for p in overridden["points"]]==[shock_solution(p) for p in grid["points"][::2]]
    # Third input and target vary inside the existing thermal grid.
    # An invalid pressure pair or velocity is local to that combination.
    for key, values, field in (("PS",(.3,.4),"shock_final_pressure_MPa"),("WS",(500,650),"shock_velocity_m_s")):
        shock = f"<Shock<Noion>P=.1,I=600,V=2.5,3,{key}={values[0]},{key}={values[1]},(100%Ar);"
        report = parsed(job(shock),0)
        assert field not in report["input"] and "volume_m3_kg" not in report["input"]
        assert len(report["points"])==4
        for i,p in enumerate(report["points"]):
            v, target = (2.5,3)[i//2],values[i%2]
            assert p["parameters"] == {"V":v,key:target} and p[field]==target and p["volume_m3_kg"]==v
            single = f"<Shock<Noion>P=.1,I=600,V={v},{key}={target},(100%Ar);"
            assert p["result"] == parsed(job(single),0)["points"][0]["result"]
        text = job(shock,"--dos-output").stdout.decode("utf8")
        assert text.count("  "+key+" = ")==4 and text.count("  V = ")>=4
        bad = f"<Shock<Noion>P=.1,I=600,V=2.5,{key}=0,{values[0]},-1,{values[1]},(100%Ar);"
        mixed = parsed(job(bad),3)["points"]
        assert [p["value"] for p in mixed] == [0,values[0],-1,values[1]]
        assert [p["status"] for p in mixed] == ["error","ok","error","ok"]
        assert [p.get("result") for p in mixed[1::2]] == [p["result"] for p in report["points"][:2]]
    pairs = parsed(job("<Shock<Noion>P=.1,.3,I=600,V=2.5,PS=.2,.4,(100%Ar);"),3)["points"]
    assert [p["status"] for p in pairs]==["ok","ok","error","ok"] and "PS" in pairs[2]["error"]
    assert pairs[3]["parameters"]=={"P":.3,"PS":.4}
    given_i = parsed(job("<Noion<Shock>P=.1,V=2.5,I=300,600,PS=.3,.4,(100%Ar[600]);"),0)["points"]
    assert [p["initial_enthalpy_kJ_kg"] for p in given_i]==[300,300,600,600]
    assert abs(given_i[0]["result"]["tp_result"]["temperature_K"]-1563.66)<.02
    # A row without C must neither disable C(L) for later rows nor
    # inherit their model limits. Check both direct and segmented WS.
    for target in ("PS=.3","WS=500"):
        source=f"<Noion<Shock<NoSol>P=.1,I=600,V=2.5,{target},(N0%C),(80%Ar),N0=0,2;"
        plain, carbon=parsed(job(source),3)["points"]
        assert plain["status"]=="ok" and plain["candidates"]==["Ar"]
        assert carbon["status"]=="partial" and "C(L)" in carbon["candidates"] and "C(gr)" not in carbon["candidates"]
        assert carbon["result"]==parsed(job(source.replace("N0=0,2","N0=2")),3)["points"][0]["result"]
        table=(f"<Noion<Shock<Inbibl>P=.1,I=600,V=2.5,{target},(N0%He),(80%Ar),N0=0,2;\n"
               "He,200,6000,40,5,0,0,0,0,0,0;\nAr,200,6000,40,5,0,0,0,0,0,0;\nENDEND")
        plain, blend=parsed(job(table,"--candidates","He,Ar"),3)["points"]
        assert plain["candidates"]==["Ar"] and set(blend["candidates"])=={"He","Ar"}
        assert plain["status"]==blend["status"]=="ok"
    # The current ALPHA covers the entire pressure/enthalpy grid before
    # the next mixture. N and ALPHA energy overrides leave pressure intact.
    for condition, expected, weighted, n_targets in (
            ("PS=.3",(3060.56,3067.91,3039.13,3046.73,3305.97,3311.23,3294.31,3299.64),
             (3065.01,3043.73,3307.74,3296.11),(1018.14,1097.45,932.702,1009.07)),
            ("WS=500",(3347.48,3356.07,3338.11,3346.81,3541.66,3548.38,3535.73,3542.49),
             (3352.68,3343.37,3543.92,3538),(1137.11,1244.87,1065.37,1167.98))):
        base = f"<Shock<Noion>P=.1,.15,I=600,700,V=2.5,{condition},"
        rows = parsed(job(base+"FUEL=(H2),OX=(O2),ALPHA=.5,1;"),3)
        assert not {"initial_pressure_MPa","input_enthalpy_kJ_kg","initial_enthalpy_kJ_kg"}.intersection(rows["input"])
        assert [p["parameters"] for p in rows["points"]]==[
            {"ALPHA":a,"P":pressure,"I":h} for a in (.5,1) for pressure in (.1,.15) for h in (600,700)]
        for p,t in zip(rows["points"],expected):
            assert p["initial_pressure_MPa"]==p["parameters"]["P"]
            assert p["initial_enthalpy_kJ_kg"]==p["parameters"]["I"]
            assert abs(shock_solution(p)["tp_result"]["temperature_K"]-t)<6
        energy_rows = parsed(job(base+"FUEL=(H2[900]),OX=(O2[600]),ALPHA=.5,1;"),3)
        assert len(energy_rows["points"])==4
        assert "input_enthalpy_kJ_kg" not in energy_rows["input"]
        assert energy_rows["input"]["component_energy_override"]["requested_values"]==[600,700]
        for p,t in zip(energy_rows["points"],weighted):
            assert p["initial_enthalpy_kJ_kg"]==p["fuel_enthalpy_kJ_kg"]
            assert abs(shock_solution(p)["tp_result"]["temperature_K"]-t)<6
        n_grid = parsed(job(base+"(N0%He),(80%Ar),N0=20;"),3)["points"]
        assert len(n_grid)==4
        for p,t in zip(n_grid,n_targets):
            assert p["initial_enthalpy_kJ_kg"]==p["composition"]["energy_kJ_kg"]==p["parameters"]["I"]
            assert abs(shock_solution(p)["tp_result"]["temperature_K"]-t)<.04
        weighted_n = parsed(job(base+"(N0%He[900]),(80%Ar[600]),N0=20;"),3)
        assert "input_enthalpy_kJ_kg" not in weighted_n["input"]
        assert weighted_n["input"]["component_energy_override"]["requested_values"]==[600,700]
        normalized = weighted_n["points"]
        assert [(p["initial_pressure_MPa"],p["initial_enthalpy_kJ_kg"]) for p in normalized]==[(.1,660),(.15,660)]

    # The independent tables use only the two supplied gases. All six
    # ALPHA roots are below 1000 K, including the WS pressure searches.
    for condition, targets, n_temp in (
            ("PS=.3", (375.267,562.503,796.549),716.378),
            ("WS=500", (379.095,568.241,804.674),736.666)):
        header = f"<Shock<Noion<Inbibl>P=.1,I=600,V=2.5,{condition},"
        pair = header + "FUEL=(H2),OX=(O2),ALPHA=.5,1,2;"
        gases = "\nH2,200,6000,40,5,0,0,0,0,0,0;\nO2,200,6000,40,5,0,0,0,0,0,0;\nENDEND"
        raw = parsed(job(pair+gases),3)
        assert len(raw["points"])==3
        for p, expected in zip(raw["points"],targets):
            assert set(p["candidates"])=={"H2","O2"}
            assert abs(shock_solution(p)["tp_result"]["temperature_K"]-expected)<.01
        source = header + "(N0%He[900]),(80%Ar[600]),N0=20;"
        mixture = source + gases.replace("H2,","He,").replace("O2,","Ar,")
        for table in ("Incomp","Inbibl"):
            point, = parsed(job(mixture.replace("Inbibl",table)),3)["points"]
            assert set(point["candidates"])=={"He","Ar"} and point["initial_enthalpy_kJ_kg"]==660
            assert abs(shock_solution(point)["tp_result"]["temperature_K"]-n_temp)<.01
        assert job(mixture.replace("ENDEND","K*Ar,200,6000,40,5,0,0,0,0,0,0;\nENDEND")).returncode==2
        opened=parsed(job(pair.replace("Inbibl","Incomp")+gases.replace("ENDEND","END")),3)
        assert len(opened["points"])==3
        for p in opened["points"]:
            state=shock_solution(p)["tp_result"]
            assert p["incomp_base"]=="NASA9_pinned"
            assert any(row["name"]=="H2O" and row["amount_mol"]>0 for row in state["species"])
        # A required gas may not be missing. Different condensed phases
        # of the same element need not all be available simultaneously.
        case=header.replace("Inbibl","Incomp").replace("I=600","I=5000")
        sodium=case+"(100%Na);\nHe,200,6000,45,5,0,0,0,0,0,0;\nEND"
        p,=parsed(job(sodium),3)["points"]
        assert abs(shock_solution(p)["tp_result"]["temperature_K"]-
                   (1401.811 if condition=="PS=.3" else 1447.735))<.002
        for base in (source,pair):
            code = 0 if base==source and condition=="PS=.3" else 3
            normal = parsed(job(base.replace("<Inbibl","")),code)
            nosol = parsed(job(base.replace("<Inbibl","<NoSol")),code)
            assert normal["points"]==nosol["points"]
    # NoSol leaves the original gas data and the automatic WS range intact.
    for condition,args in (("PS=.3",()),("WS=500",()),("WS=500",("--t-min","1000","--t-max","3500"))):
        plain=f"<Noion<Shock>P=.1,I=600,V=2.5,{condition},(100%N2);"
        with_nosol=plain.replace("<Shock","<NoSol<Shock")
        reference=parsed(job(plain,*args),0)
        gas=parsed(job(with_nosol,*args),0)
        assert gas["points"]==reference["points"]
        assert gas["thermodynamic_data"]==reference["thermodynamic_data"]
        assert not gas["no_sol"]["mappings"] and not gas["no_sol"]["extrapolations"]
        assert "Замена фаз не требуется" in gas["no_sol"]["model"]
    # NoSol resolves exclusions against gases and liquids. A missing gas
    # or ion must not remove the other exclusions or alter the shock state.
    air = "P=.1,I=600,V=2.5,PS=.3,(80%N2),(20%O2),DEL=N"
    for mode,missing in (("Noion",["N3"]),("Ion",["N3","+1*N1O2"])):
        source = f"<{mode}<NoSol<Shock>"+air
        reference = parsed(job(source+";"),0)
        data = parsed(job(source+","+",".join(missing)+";"),0)
        assert reference["points"]==data["points"]
        assert data["excluded_species"]==[{"input":"N","resolved":"N"}]
        assert all(any(name in w and "пропущено" in w for w in data["warnings"]) for name in missing)
        assert "N" not in data["points"][0]["candidates"]
    inactive=parsed(job("<Noion<NoSol<Shock>P=.1,I=600,V=2.5,PS=.3,[Ar]=1,DEL=K*Na;"),0)
    assert inactive["excluded_species"]==[{"input":"K*Na","resolved":"Na(L)"}]
    assert inactive["points"][0]["candidates"]==["Ar"]
    for removal,expected in (("C2,C3",(1723.225,1695.889)),("K*C",(1398.639,1301.537))):
        for condition,target in zip(("PS=.3","WS=500"),expected):
            source=f"<Noion<Shock<NoSol>P=.1,I=600,V=2.5,{condition},(98%Ar),(2%C),DEL={removal};"
            doc=parsed(job(source),3)
            point,=doc["points"]
            assert doc["status"]=="partial"
            if condition=="WS=500":
                search=point["shock_segment_search"]
                assert search["range_K"]==[200,6000]
                result,=[s["result"] for s in search["segments"] if s["status"]=="found"]
            else:
                result=point["result"]
            tp=result["tp_result"]
            assert abs(tp["temperature_K"]-target)<.02
            assert abs(result["hugoniot_residual_J_kg"])<1e-8*result["energy_scale_J_kg"]
            names={s["name"] for s in tp["species"]}
            assert ("C(L)" in names)==(removal=="C2,C3")
            if removal=="C2,C3":
                assert not names.intersection({"C2","C3"})
            else:
                assert any("только газы" in w for w in doc["warnings"])
                assert not any("использована экспериментальная" in w for w in doc["warnings"])

    # NoSol Shock. The six archived jobs use the transformed liquid data.
    # Targets come from solving the energy and velocity equations separately
    # with NoSol TP states. In particular, DOSBox uses a different C(L) model.
    for energy, feed, solid, liquid, ps_t, ws_t, ws_p in (
        (-8000, "(100%C1O2)", "C(gr)", "C(L)", 1407.0585, 1366.6967, 264189),
        (5000, "(100%Na)", "Na(cr)", "Na(L)", 1401.8108, 1447.7347, 335976),
        (600, "(98%Ar),(2%C)", "C(gr)", "C(L)", 1723.2243, 1695.8888, 290780),
    ):
        for condition, target, pressure in (("PS=.3", ps_t, 300000), ("WS=500", ws_t, ws_p)):
            source = f"<Noion<Shock<PrFull<NoSol>P=.1,I={energy},V=2.5,{condition},{feed};"
            doc = parsed(job(source), 3)
            point, = doc["points"]
            assert doc["status"] == "partial"
            assert any("NoSol" in w for w in doc["warnings"] + point.get("warnings", []))
            assert {"solid": solid, "liquid": liquid} in doc["no_sol"]["mappings"]
            if condition == "WS=500":
                search = point["shock_segment_search"]
                if liquid == "C(L)":
                    assert search["range_K"] == [200, 6000]
                    assert all(200 <= a < b <= 6000 for a, b in (s["range_K"] for s in search["segments"]))
                found, = [s for s in search["segments"] if s["status"] == "found"]
                result = found["result"]
                assert abs(result["particle_velocity_jump_m_s"] - 500) < .01
            else:
                result = point["result"]
            tp = result["tp_result"]
            assert abs(tp["temperature_K"] - target) < .02 and abs(tp["pressure_Pa"] - pressure) < 3
            assert abs(result["hugoniot_residual_J_kg"]) < 1e-8 * result["energy_scale_J_kg"]
            amounts = {s["name"]: s["amount_mol"] for s in tp["species"]}
            assert liquid in amounts and solid not in amounts
            if liquid == "C(L)":
                model = doc["no_sol"]["carbon_model"]
                assert model["minimum_K"] == 200 and model["maximum_K"] == 6000
            if "Ar" in feed:
                assert tp["volume_model"] == "gas_only_condensed_volume_ignored"
                assert abs(amounts["C(L)"] - 1.66518) < .00001 and abs(amounts["Ar"] - 24.53189) < .00001

    liquid_ps = "<Noion<Shock<NoSol>P=.1,I=600,V=2.5,PS=.3,(98%Ar),(2%C);"
    bounded = parsed(job(liquid_ps, "--t-min", "1500", "--t-max", "1900"), 3)
    assert abs(bounded["points"][0]["result"]["tp_result"]["temperature_K"] - 1723.2243) < .02
    for lo, hi in (("199", "1900"), ("1500", "6001")):
        assert job(liquid_ps, "--t-min", lo, "--t-max", hi).returncode == 2
    liquid_ws = liquid_ps.replace("PS=.3", "WS=500")
    manual = job(liquid_ws, "--t-min", "1500", "--t-max", "1900")
    assert manual.returncode == 2 and "конденсат" in manual.stderr.decode("utf-8")
    manual = job(liquid_ws, "--candidates", "Ar,C,C2,C3,C4,C5,C(gr)")
    assert manual.returncode == 2 and "NoSol" in manual.stderr.decode("utf-8")

    # Unknown DEL entries warn individually. Keep the known gas or ion
    # exclusions in both the direct PS solve and every automatic WS segment.
    for exclusion in ("DEL=N,N3", "DEL=N,DEL=N3"):
        doc = parsed(job(f"<Noion<Shock>P=.1,I=537.0950172214,V=2.3744244164,PS=.3,(100%N2),{exclusion};"), 0)
        assert sum("DEL=N3" in w for w in doc["warnings"]) == 1
        assert doc["excluded_species"] == [{"input": "N", "resolved": "N"}]
        point, = doc["points"]
        assert point["candidates"] == ["N2"]
        assert abs(point["result"]["tp_result"]["temperature_K"] - 1099.56) < .01

    # The catalog can rule out a gas without knowing its molecular mass.
    # Inspect the mode even when DEL precedes PS/WS and the feed.
    for mode, target in (("Ion", "PS=.3"), ("Noion", "WS=500")):
        shock = f"<Shock<{mode}>DEL=N,P=.1,I=537.0950172214,V=2.3744244164,{target},(100%N2);"
        reference = parsed(job(shock), 0)
        missing = parsed(job(shock.replace("DEL=N", "DEL=N,Ru9,+2*Ru")), 0)
        assert missing["points"] == reference["points"]
        assert missing["excluded_species"] == [{"input": "N", "resolved": "N"}]
        for name in ("Ru9", "+2*Ru"):
            assert sum("DEL=" + name in w for w in missing["warnings"]) == 1
        for invalid in ("K*Ru", "+2*Ru2Ar1e308", "Ru0", "+1*Xx"):
            assert job(shock.replace("DEL=N", "DEL=N," + invalid)).returncode == 2

    archived_ws = ("<Shock<Ion<PrFull>\nP=.01,I=.1,V=.085,WS=8000,(80%N2),(20%O2),\n"
                   "DEL=N3,N1O2,N2O,N2O3,N2O4,N2O5,O3,-1*O2,+1*N1O2,-1*N1O2,\n-1*N1O3,+1*N2O;")
    doc = parsed(job(archived_ws), 3)
    assert doc["status"] == "partial"
    for missing in ("N3", "+1*N1O2"):
        assert sum("DEL=" + missing in w for w in doc["warnings"]) == 1
    excluded = {"NO2", "N2O", "N2O3", "N2O4", "N2O5", "O3", "O2-", "NO2-", "NO3-", "N2O+"}
    assert {x["resolved"] for x in doc["excluded_species"]} == excluded
    segments = doc["points"][0]["shock_segment_search"]["segments"]
    assert all(excluded.isdisjoint(s["candidates"]) for s in segments)
    found, = [s for s in segments if s["status"] == "found"]
    tp = found["result"]["tp_result"]
    assert tp["ionized"] and abs(found["result"]["particle_velocity_jump_m_s"] - 8000) < .01
    assert excluded.isdisjoint(x["name"] for x in tp["species"])

    # Default WS retains an ordinary complete result when the original range works.
    ws_default=parsed(job(ws_input),0)
    assert ws_default["status"]=="complete" and "shock_segment_search" not in ws_default["points"][0]
    assert abs(ws_default["points"][0]["result"]["tp_result"]["temperature_K"]-1099.5558632088332)<.1
    # After DEL only the diatomic molecule carries Cl or Na. Its upper
    # table ends at 6000 K. For a known gap there is no pressure scan.
    for extra in ("", "<NoSol"):
        for gas,element,energy,target,pressure in (("Cl2","Cl",600,2343.14553,335782.18),
                                                ("Na","Na",750,2574.90781,353286.93)):
            source=f"<Noion<Shock{extra}>P=.1,I={energy},V=2.5,WS=500,(98%Ar),(2%{gas}),DEL={element};"
            doc=parsed(job(source),3)
            point,=doc["points"]
            assert doc["status"]=="partial" and any("части элементов" in w for w in point["warnings"])
            search=point["shock_segment_search"]
            assert not search["interrupted"] and not search["complete"]
            high=search["segments"][-1]
            assert high["status"]=="failed" and high["candidates"]==["Ar"] and "pressure_trace" not in high
            assert high["error"].endswith(" "+element)
            root,=[s for s in search["segments"] if s["status"]=="found"]
            tp=root["result"]["tp_result"]
            assert abs(tp["temperature_K"]-target)<.003 and abs(tp["pressure_Pa"]-pressure)<1
            assert {s["name"] for s in tp["species"]}=={"Ar",element+"2"}
            assert abs(root["result"]["particle_velocity_jump_m_s"]-500)<.01
    ps=parsed(job("<Noion<Shock>P=.1,I=2300,V=2.5,PS=.3,(98%Ar),(2%Cl2),DEL=Cl;"),3)
    point,=ps["points"]
    assert abs(point["result"]["tp_result"]["temperature_K"]-5976.725)<.01
    assert any("данными для Cl" in w for w in point["warnings"])
    assert not any("Element balance failed" in w for w in point["warnings"])
    # A full scan can miss WS with valid energy roots. Keep searching lower segments.
    for feed, t_dos, p_dos in (("(80%N2),(20%O2)", 1162.1, 287783),
                               ("(100%N2)", 1154.95, 289805),
                               ("(100%Ar)", 2354.8, 338055)):
        for extra in ("", "<NoSol"):
            auto_source = f"<Shock<Ion<PrFull{extra}>\nP=.1,I=600,V=2.5,WS=500,{feed};"
            auto_ws = parsed(job(auto_source), 3)
            point = auto_ws["points"][0]
            assert auto_ws["status"] == "partial" and point["status"] == "partial" and "error" not in point
            assert any("33 пробы давления" in w for w in point["warnings"])
            search = point["shock_segment_search"]
            assert not search["complete"] and search["interrupted"] and "e-" in search["stop_reason"]
            segments = search["segments"]
            high, root = segments[-1], segments[-2]
            assert high["range_K"] == [6000, 20000] and "result" not in high
            assert high["status"] == high["pressure_trace"]["status"] == "velocity_unbracketed"
            probes = high["pressure_trace"]["probes"]
            assert len(probes) == 33 and all(p["stage"] == "scan" for p in probes)
            assert {p["status"] for p in probes} == {"unbracketed", "ok"}
            assert root["status"] == "found" and root["range_K"] == [1000, 6000]
            assert search["initial_error"] and point["result"] == root["result"]
            assert point["candidates"] == root["candidates"] and point["shock_velocity"] == root["shock_velocity"]
            tp = root["result"]["tp_result"]
            assert tp["ionized"] and abs(tp["temperature_K"] - t_dos) < .3
            assert abs(tp["pressure_Pa"] - p_dos) < 30
            assert abs(root["result"]["hugoniot_residual_J_kg"]) < 1e-8 * root["result"]["energy_scale_J_kg"]
            assert abs(root["shock_velocity"]["velocity_residual_m_s"]) < .01
            pos = sum(x["amount_mol"] * max(x["charge"], 0) for x in tp["species"])
            neg = sum(x["amount_mol"] * max(-x["charge"], 0) for x in tp["species"])
            assert pos > 0 and neg > 0 and abs(pos - neg) < 1e-9 * max(pos, neg)
    ws_miss = job(auto_source, "--dos-output")
    assert ws_miss.returncode == 3
    report = ws_miss.stdout.decode("utf-8")
    assert "ЧАСТИЧНЫЙ РЕЗУЛЬТАТ" in report and report.count("Локально: P")==1
    assert "Проверено одно решение Shock WS" in report and "ОШИБКА:" not in report
    assert "33 пробы давления" in report and "Между пробами поиск не проводился" in report
    # Expansion can be set aside at scan edges only after verifying the energy root.
    air = "<Shock<Noion<PrFull<InTE>P=.1,I=0,V=2.5,WS=500,(80%N2[500]),(20%O2[1000]);"
    steam = "<Noion<Shock<PrFull>P=.1,I=-11000,V=2.5,WS=500,(100%H2O);"
    for source, target in ((air, 2952.0024), (steam, 1672.0292),
                           (steam.replace("PrFull>", "PrFull<NoSol>"), 1672.0292)):
        doc = parsed(job(source), 3)
        point = doc["points"][0]
        analysis = point["shock_segment_search"]
        assert doc["status"] == "partial" and not analysis["complete"]
        assert any("с расширением" in w for w in point["warnings"])
        found, = [s for s in analysis["segments"] if s["status"] == "found"]
        assert abs(found["result"]["tp_result"]["temperature_K"] - target) < .001
        probes = found["pressure_trace"]["probes"]
        skipped = found["expansion_edges"]
        assert 0 < skipped < 33 and all(p["status"] == "expansion" for p in probes[:skipped])
        assert all(p["status"] == "ok" for p in probes[skipped:])
        assert found["result"]["tp_result"]["properties"]["ideal_gas_volume_m3"] < 2.5

    sodium = parsed(job("<Noion<Shock<PrFull>P=.1,I=5000,V=2.5,WS=500,(100%Na);"), 3)
    point = sodium["points"][0]
    assert sodium["status"] == "partial" and any("нулевой объём газа" in w for w in point["warnings"])
    found, = [s for s in point["shock_segment_search"]["segments"] if s["status"] == "found"]
    assert found["result"]["used_condensate_only_probe"] is True
    tp = found["result"]["tp_result"]
    assert abs(tp["temperature_K"] - 1447.7347) < .001 and 0 < tp["properties"]["ideal_gas_volume_m3"] < 2.5
    assert {x["name"] for x in tp["species"] if x["amount_mol"] > 0} == {"Na", "Na2"}
    assert "Na(L)" in found["candidates"]

    carbon = "<Noion<Shock<PrFull>P=.1,I=600,V=2.5,WS=500,(98%Ar),(2%C);"
    doc = parsed(job(carbon), 3)
    point = doc["points"][0]
    assert doc["status"] == "partial" and any("Объём конденсата" in w for w in point["warnings"])
    found, = [s for s in point["shock_segment_search"]["segments"] if s["status"] == "found"]
    assert not doc["candidates"] and point["candidates"]==found["candidates"]
    assert point["status"]=="partial" and point["result"]==found["result"]
    assert "C(gr)" in found["candidates"] and "C(gr)" not in found["omitted_condensed"]
    tp = found["result"]["tp_result"]
    assert tp["volume_model"] == "gas_only_condensed_volume_ignored"
    assert abs(tp["temperature_K"] - 2194.88) < .4
    assert abs(tp["pressure_Pa"] - 323768) < 30
    solid, = [x for x in tp["species"] if x["phase"] == "condensed"]
    assert solid["name"] == "C(gr)" and abs(solid["amount_mol"] - 1.66514) < .00005
    for mode in ("PrM", "PrC", "PrP", "PrR"):
        output = job(carbon.replace("PrFull>", f"PrFull<{mode}>"), "--dos-output")
        assert output.returncode == 3
        lines = output.stdout.decode("utf-8").splitlines()
        gas_line, = [line for line in lines if line.startswith("Состав, ")]
        solid_line, = [line for line in lines if line.startswith("Конденсаты, ")]
        assert "Ar=" in gas_line and "C(gr)=" not in gas_line
        expected = solid["amount_mol"]
        if mode in ("PrP", "PrR"):
            assert "массовая доля рабочего тела" in solid_line
            expected *= .0120107
        else:
            assert "моль/кг" in solid_line
        assert abs(float(solid_line.split("C(gr)=")[1]) - expected) < 1e-10
    # The high-energy solution is visible alongside the entire local search.
    ws_high="<Shock>P=.01,I=.1,V=.085,WS=8000,(80%N2),(20%O2);"
    ws_local=parsed(job(ws_high),3)
    assert ws_local["thermodynamic_data"]["kind"] == "NASA9_pinned"
    assert any("нет ASTRA.BAS" in w and "NASA" in w for w in ws_local["warnings"])
    assert ws_local["status"]=="partial" and ws_local["points"][0]["status"]=="partial"
    analysis=ws_local["points"][0]["shock_segment_search"]
    assert analysis["complete"] is False and analysis["unchecked_boundaries_K"]
    roots=[segment for segment in analysis["segments"] if segment["status"]=="found"]
    assert roots and roots[0]["result"]["tp_result"]["temperature_K"]>4000
    assert abs(roots[0]["result"]["hugoniot_residual_J_kg"])<1e-8*roots[0]["result"]["energy_scale_J_kg"]
    assert abs(roots[0]["shock_velocity"]["velocity_residual_m_s"])<.01
    for segment in analysis["segments"]:
        assert "candidates" in segment and "unavailable" in segment and "omitted_condensed" in segment
    # The guide's EXAMPLE8 interval must be usable without copying the
    # list of products from the initial automatic segment search.
    local = roots[0]
    manual_ws = parsed(job(ws_high, "--t-min", "12000", "--t-max", "16000"), 0)
    repeat, = manual_ws["points"]
    assert repeat["status"] == "ok" and "shock_segment_search" not in repeat
    assert len(repeat["candidates"]) == 14 and set(repeat["candidates"]) == set(local["candidates"])
    assert "e-" in repeat["candidates"]
    state = repeat["result"]["tp_result"]
    assert abs(state["temperature_K"] - 14020.44) < .02
    assert abs(state["temperature_K"] - local["result"]["tp_result"]["temperature_K"]) < .01
    assert abs(repeat["result"]["particle_velocity_jump_m_s"] - 8000) < .01
    explicit=parsed(job(ws_high,"--t-min","1000","--t-max","4000"),3)
    assert "shock_segment_search" not in explicit["points"][0]

    # A verified PS energy root can be useful even when V increases. Only
    # compression provides a real velocity jump and shock front velocity.
    def check_shock_ps(source, target, expansion, *args):
        doc = parsed(job(source, *args), 3)
        point, = doc["points"]
        assert doc["status"] == point["status"] == "partial", (source, point)
        result = point["result"]
        tp = result["tp_result"]
        props = tp["properties"]
        initial = doc["input"]
        p1, p2 = initial["initial_pressure_MPa"]*1e6, tp["pressure_Pa"]
        v1, v2 = initial["volume_m3_kg"], props["ideal_gas_volume_m3"]
        h1, h2 = initial["initial_enthalpy_kJ_kg"]*1000, props["enthalpy_J"]
        assert abs(tp["temperature_K"] - target) < (.3 if expansion else 3), (source, tp)
        assert abs(p2 - initial["shock_final_pressure_MPa"]*1e6) < 1e-6 and p2 > p1
        assert abs(h2 - h1 - .5*(p2-p1)*(v1+v2)) < .01
        assert abs(result["internal_energy_J_kg"] - (h2-p2*v2)) < .01
        assert abs(result["hugoniot_residual_J_kg"]) < 1e-8*result["energy_scale_J_kg"]
        if expansion:
            assert v2 > v1 and result["expansion"] is True
            assert "particle_velocity_jump_m_s" not in result
            assert "shock_speed_relative_to_upstream_m_s" not in result
        else:
            assert 0 < v2 < v1 and not result.get("expansion")
            assert result["shock_speed_relative_to_upstream_m_s"] > result["particle_velocity_jump_m_s"] > 0
        return result

    # These eight DOSBox jobs fall below the normal search range. Explicit
    # bounds must be honored even when they match the default values.
    for energy, feed, target in (
        (".1", "(80%N2),(20%O2)", 353.964),
        (".1", "(80%N2[500]),(20%O2[1000])", 990.498),
        ("600", "(80%N2),(20%O2)", 990.498),
        (".1", "(80%N2[500]),(20%O2)", 353.964),
        (".1", "(80%N2[500 $ 1.25]),(20%O2[1000 $ 1.43])", 990.498),
        (".1", "(80%N2[0]),(20%O2[.5])", 353.964),
        (".1", "(80%N2[-10]),(20%O2[40])", 353.85),
        ("-0.0", "(100%N2[0])", 353.718),
    ):
        source = f"<Shock<Noion<PrFull>P=.01,I={energy},V=.085,PS=.2,{feed};"
        auto_ps = check_shock_ps(source, target, True)
        low_ps = check_shock_ps(source, target, True, "--t-min", "300", "--t-max", "999.99999")
        assert abs(auto_ps["tp_result"]["temperature_K"] - low_ps["tp_result"]["temperature_K"]) < 1e-5
        blocked = parsed(job(source, "--t-min", "1000", "--t-max", "4000"), 3)
        assert blocked["status"] == "failed" and blocked["points"][0]["status"] == "error"
        assert "result" not in blocked["points"][0]

    air_ps = check_shock_ps(air.replace("WS=500", "PS=.3"), 2502.14, True)
    assert abs(air_ps["tp_result"]["pressure_Pa"] - 29419.95) < 1e-6
    check_shock_ps("<Noion<Shock<PrFull>P=.1,I=-8000,V=2.5,PS=.3,(100%C1O2);", 1407.95, False)
    check_shock_ps("<Noion<Shock<PrFull>P=.1,I=5000,V=2.5,PS=.3,(100%Na);", 1402.26, False)
    graphite_ps = check_shock_ps(carbon.replace("WS=500", "PS=.3"), 2122.15, False)
    tp = graphite_ps["tp_result"]
    props = tp["properties"]
    assert tp["volume_model"] == "gas_only_condensed_volume_ignored"
    assert abs(tp["temperature_K"] - 2122.15) < .3 and abs(tp["pressure_Pa"] - 300000) < 1e-6
    assert abs(props["ideal_gas_volume_m3"] - 1.44285) < .0003
    assert abs(props["enthalpy_J"] - 994287) < 50
    assert abs(props["entropy_J_per_K"] - 4645.64) < .1
    assert abs(graphite_ps["internal_energy_J_kg"] - 561423) < 50
    products = {x["name"]: x for x in tp["species"]}
    assert products["Ar"]["phase"] == "gas" and abs(products["Ar"]["amount_mol"] - 24.5319) < .00005
    assert products["C(gr)"]["phase"] == "condensed" and abs(products["C(gr)"]["amount_mol"] - 1.66514) < .00005

    shock_text=job(shock_input,*shock_args,"--dos-output")
    assert shock_text.returncode==0 and "относительно исходного газа" in shock_text.stdout.decode("utf-8")
    shock_technical=job(shock_input.replace("<Noion<Shock>","<Noion<Shock<PrTE>"),*shock_args,"--dos-output")
    assert shock_technical.returncode==0 and "начальное P, ата" in shock_technical.stdout.decode("utf-8") and "Внутренняя энергия за фронтом, ккал/кг" in shock_technical.stdout.decode("utf-8")
    shock_tech_input=f"<Noion<Shock<InTE<PrTE>P={100000/98066.5:.17g},I={537.0950172214237/4.184:.17g},V=2.374424416358811,PS={300000/98066.5:.17g},(100%N2);"
    shock_tech=parsed(job(shock_tech_input,*shock_args),0)
    assert abs(shock_tech["input"]["initial_pressure_MPa"]-.1)<1e-12
    assert abs(shock_tech["input"]["initial_enthalpy_kJ_kg"]-537.0950172214237)<1e-8
    assert abs(shock_tech["input"]["shock_final_pressure_MPa"]-.3)<1e-12
    ion_nozzle=parsed(job("<Ion>P=.2,T=3000,PA=.1,[N]=2;","--t-min","2000","--t-max","3200"),0)
    ion_exit=ion_nozzle["points"][0]["nozzle"]["sections"][0]["exit_state"]
    ion_start=parsed(job("<Ion>P=.1,T=3000,[N]=2;"),0)["points"][0]["result"]["properties"]
    ion_shock_input=f"<Ion<Shock>P=.1,I={ion_start['enthalpy_J']/1000:.17g},V={ion_start['ideal_gas_volume_m3']:.17g},PS=.3,[N]=2;"
    ion_shock=parsed(job(ion_shock_input,"--t-min","2500","--t-max","5000"),0)["points"][0]["result"]["tp_result"]
    for state in (ion_exit,ion_shock):
        assert state["ionized"]
        pos=sum(x["amount_mol"]*max(x["charge"],0) for x in state["species"])
        neg=sum(x["amount_mol"]*max(-x["charge"],0) for x in state["species"])
        assert pos>0 and neg>0 and abs(pos-neg)<1e-9*max(pos,neg)
    for bad in ("<Noion<Shock>P=.1,I=1,V=.1,PS=.2,WS=8000,(100%N2);",
                "<Noion>P=.2,T=2000,PA=KP,.1,FOTH=2,(100%N2);",
                "<Noion<NoSol<Shock>P=.1,I=1,V=.1,WS=1000,(100%N2);"):
        invalid=job(bad,*shock_args);assert invalid.returncode!=0 and not invalid.stdout
    weak=parsed(job("<Noion>P=.2,T=2000,PA=.19999999998,(100%N2);",*nozzle_args),3)
    assert weak["status"]=="failed" and "nozzle" not in weak["points"][0]
    # The first checked section survives a real numerical failure in the next
    # condition; later conditions are explicitly left unattempted.
    partial_source="<Noion>P=.2,T=2000,PA=.1,.19999999998,.05,(100%N2);"
    partial=parsed(job(partial_source,*nozzle_args),3)
    assert partial["status"]=="partial"
    partial_point=partial["points"][0]
    assert partial_point["status"]=="partial" and "chamber" in partial_point
    assert len(partial_point["nozzle"]["sections"])==1
    assert abs(partial_point["nozzle"]["sections"][0]["exit_state"]["pressure_Pa"]-100000)<1e-6
    conditions=partial_point["nozzle_condition_results"]
    assert [c["index"] for c in conditions]==[0,1,2]
    assert [c["kind"] for c in conditions]==["pressure"]*3
    assert [c["status"] for c in conditions]==["ok","error","unattempted"]
    assert conditions[0]["section_index"]==0 and conditions[1]["error"]==partial_point["error"]
    assert [c["pressure_MPa"] for c in conditions]==[.1,.19999999998,.05]
    partial_text=job(partial_source,*nozzle_args,"--dos-output")
    assert partial_text.returncode==3
    report=partial_text.stdout.decode("utf-8")
    assert "УСЛОВИЯ СОПЛА" in report and "рассчитано" in report and "ошибка:" in report and "не выполнено" in report
    assert "СОПЛО: P выхода" in report

    # A bad pressure only invalidates a single pair. Frex may share one
    # critical section across several positions in the original list.
    for frozen in ("","<Frex"):
        for pressures in (".2,.3",".3,.2"):
            for exits in (".25,.1",".1,.25"):
                src=f"<Noion{frozen}>P={pressures},T=2000,PA={exits},[Ar]=1;"
                result=parsed(job(src),3)
                assert result["status"]=="partial"
                for pt,p0 in zip(result["points"],map(float,pressures.split(","))):
                    assert pt["status"]==("partial" if p0==.2 else "ok")
                    requested=list(map(float,exits.split(",")))
                    sections=pt["nozzle"]["sections"]
                    assert [s["exit_state"]["pressure_Pa"] for s in sections]==[p*1e6 for p in requested if p<p0]
                    if p0==.2:
                        conditions=pt["nozzle_condition_results"]
                        assert [c["pressure_MPa"] for c in conditions]==requested
                        assert [c["status"] for c in conditions]==["ok" if p<p0 else "error" for p in requested]
                        assert conditions[requested.index(.1)]["section_index"]==0
                        assert abs(sections[0]["exit_state"]["temperature_K"]-1515.717)<.01
        mixed=f"<Noion{frozen}>P=.2,T=2000,PA=.25,.1,KP,.05,KP,(100%N2);"
        pt=parsed(job(mixed),3)["points"][0]
        positions=[c.get("section_index") for c in pt["nozzle_condition_results"]]
        assert positions==([None,1,0,2,0] if frozen else [None,0,1,2,3])
        for kind,values in (("PA",".1,0,.05"),("FOTH","2,0,3"),("DOTH","2,0,3")):
            src=f"<Noion{frozen}>P=.2,T=2000,{kind}={values},(100%N2);"
            pt=parsed(job(src),0)["points"][0]
            assert pt["status"]=="ok" and any("Нулевые" in w for w in pt["warnings"])
            assert [c["status"] for c in pt["nozzle_condition_results"]]==["ok","skipped","ok"]
            negative=parsed(job(src.replace(",0,",",-.5,")),3)["points"][0]
            assert [c["status"] for c in negative["nozzle_condition_results"]]==["ok","error","ok"]
            assert negative["nozzle"]==pt["nozzle"]
        mixed=f"<Noion{frozen}>P=.2,T=2000,DOTH=2,0,3,-2,KP,1,(100%N2);"
        conditions=parsed(job(mixed),3)["points"][0]["nozzle_condition_results"]
        assert [c.get("section_index") for c in conditions]==([1,None,2,None,0,0] if frozen else [0,None,1,None,2,3])
        assert conditions[3]["kind"]=="DOTH" and conditions[3]["requested_ratio"]==-2
        report=job(mixed,"--dos-output").stdout.decode("utf-8")
        assert "DOTH=0 — ноль пропущен" in report and "DOTH=-2 — ошибка" in report and "DOTH=3 — рассчитано" in report
    # Adjacent machine values on opposite sides of the input checks must
    # remain distinct when copying a condition back from the text report.
    for kind in ("FOTH","DOTH"):
        src=f"<Noion>P=.2,T=2000,{kind}=.9999999999999999,1,2,(100%N2);"
        report=job(src,"--dos-output").stdout.decode("utf-8")
        assert f"{kind}=0.9999999999999999 — ошибка" in report
        assert f"{kind}=1 — рассчитано" in report
    for mode in ("Noion","Noion<Frex"):
        src=f"<{mode}>P=.2,T=2000,PA=.1,.10000000000000003,.20000000000000004,[Ar]=1;"
        report=job(src,"--dos-output").stdout.decode("utf-8")
        assert "PA=0.20000000000000004 МПа — ошибка" in report
        assert "PA=0.10000000000000003 МПа — рассчитано" in report
        assert "P выхода, МПа = 0.10000000000000003;" in report
    pts=parsed(job("<Noion>P=.2,.3,T=2000,PA=.25,[Ar]=1;"),3)["points"]
    assert [p["status"] for p in pts]==["error","ok"] and "nozzle" not in pts[0]
    assert pts[0]["nozzle_condition_results"][0]["status"]=="error"
    failed=parsed(job("<Noion>P=.2,T=2000,PA=.2,.1,.19999999998,.05,(100%N2);",*nozzle_args),3)["points"][0]
    assert [c["status"] for c in failed["nozzle_condition_results"]]==["error","ok","error","unattempted"]
    assert failed["nozzle_condition_results"][1]["section_index"]==0
    for spec in ("PA=.2,.3","DOTH=.9,0","FOTH=-1,0","PA=0,-1"):
        assert job(f"<Noion>P=.2,T=2000,{spec},(100%N2);").returncode==2
    partial=parsed(job("<Noion>P=.2,T=2000,FOTH=2,.9,3,(100%N2);"),3)["points"][0]
    assert [c["status"] for c in partial["nozzle_condition_results"]]==["ok","error","ok"]
    assert [s["area_ratio"]["requested"] for s in partial["nozzle"]["sections"]]==[2,3]

    # Preserve the shared throat and the validated outlets after a missed
    # target. A colder manual solve must only contribute a hint.
    for frozen,tfr in (("",""),("<Frex",""),("<Frex","Tfr=1800,")):
        for spec in ("DOTH=3,0,2,4,KP,1","FOTH=9,0,4,16,KP,1"):
            src=f"<Noion{frozen}>P=.2,T=2000,{tfr}{spec},(100%Ar);"
            p,=parsed(job(src),3)["points"]
            assert p["status"]=="partial"
            out=p["nozzle_condition_results"]
            assert [c["status"] for c in out]==["error","skipped","ok","error","ok","ok"]
            assert [c.get("section_index") for c in out[2:]]==([1,None,0,0] if frozen else [0,None,1,2])
            assert "200–4000" in out[0]["error"] and "200–4000" not in out[3]["error"]
            sections=p["nozzle"]["sections"]
            assert abs(sections[out[2]["section_index"]]["exit_state"]["temperature_K"]-404.32)<.01
            assert len(sections)==(2 if frozen else 3)
            report=job(src,"--dos-output").stdout.decode("utf8")
            assert spec[:6]+" — ошибка" in report and "200–4000" in report
            explicit,=parsed(job(src,"--t-min","300","--t-max","4000"),3)["points"]
            assert explicit["status"]=="partial" and "200–4000" not in str(explicit)
    # The second and third exits require less than 1% of the inlet pressure.
    for spec in ("DOTH=2,3,4","FOTH=4,9,16"):
        src=f"<Noion>P=.2,T=2000,{spec},(100%N2);"
        sections=parsed(job(src),0)["points"][0]["nozzle"]["sections"]
        assert len(sections)==3
        for sec,area,temp in zip(sections,(4,9,16),(877.9142,631.6451,498.093)):
            assert abs(sec["exit_state"]["temperature_K"]-temp)<.001
            assert abs(sec["area_ratio"]["actual"]-area)<.00001
            assert any("0,1%" in w for w in sec["warnings"])==(area>4)
            assert (sec["exit_state"]["pressure_Pa"]<2000)==(area>4)
        assert job(src,"--dos-output").stdout.decode("utf-8").count("с 1% до 0,1%")==2

    # A gas and graphite remain in equilibrium along the sampled PA path.
    for mode in ("Noion","Ion"):
        for feed,t0,pa,temp in (("[Ar]=10,[C]=1",2000,.1,1560.83894),("[Ar]=10,[C]=1",1500,.15,1352.76279),
                                ("[C]=2,[O]=1,[Ar]=1",2000,.1,1736.65047),("[C]=2,[O]=1,[Ar]=1",1500,.15,1413.51278)):
            src=f"<{mode}>P=.2,T={t0},PA={pa},{feed};"
            point=parsed(job(src),0)["points"][0]
            section=point["nozzle"]["sections"][0]
            assert abs(section["exit_state"]["temperature_K"]-temp)<.001
            assert any("активные фазы" in w for w in section["warnings"])
            if mode=="Noion":
                assert any("После singular" in w for w in section["warnings"])
                probes=section["pure_ps_local"]["probes"]
                assert len(probes)==17 and all(p["solver"]=="ordinary_tp" for p in probes)
    across="<Noion>P=.2,T=2200,PA=.1,[Ar]=10,[C]=1;"
    for high in ("1999","2199"):
        section=parsed(job(across,"--t-min","1200","--t-max",high),0)["points"][0]["nozzle"]["sections"][0]
        assert abs(section["exit_state"]["temperature_K"]-1717.6186)<.001
    assert "nozzle" not in parsed(job(across,"--t-min","1200","--t-max","1700"),3)["points"][0]

    # Numeric PA may retry below 1000 K, never outside explicit bounds.
    for mode,feed,t0,p0,pa,temp in (
        ("","[Ar]=10,[C]=1",2000,.1,.01,873.154503),
        ("","[Ar]=10,[C]=1",2000,.1,.002,482.317507),
        ("","[C]=2,[O]=1,[Ar]=1",2000,.1,.01,1242.138627),
        ("","[C]=2,[O]=1,[Ar]=1",2000,.1,.002,927.650017),
        ("","[C]=2,[O]=1,[Ar]=1",1500,.1,.001,817.294550),
        ("<NoSol","(20%C),(80%Ar),DEL=C2",2000,.1,.01,1294.773060),
        ("<NoSol","(20%C),(80%Ar),DEL=C2",2000,.2,.1,1754.645028),
        ("<NoSol","[Ar]=10,[C]=1",2000,.1,.01,888.146871),
        ("<NoSol","[Ar]=10,[C]=1",2000,.2,.1,1566.437707),
        ("<NoSol","[C]=2,[O]=1,[Ar]=1",2000,.1,.01,1268.977329),
        ("<NoSol","[C]=2,[O]=1,[Ar]=1",2000,.2,.1,1745.757983)):
        src=f"<Noion{mode}>P={p0},T={t0},PA={pa},{feed};"
        point=parsed(job(src),3 if mode else 0)["points"][0]
        assert point["status"]==("partial" if mode else "ok")
        section=point["nozzle"]["sections"][0]
        state=section["exit_state"]
        phases={a["name"] for a in state["species"] if a["amount_mol"]>0}
        assert ("C(L)" if mode else "C(gr)") in phases and ("DEL=C2" not in feed or "C2" not in point["candidates"])
        assert abs(state["temperature_K"]-temp)<.001 and section.get("model")!="frozen"
        assert any("После singular" in w for w in section["warnings"])
        assert any("стыка C(gr) при 600 К" in w for w in section["warnings"])==(temp<600)
        assert any("расширен до 300 К" in w for w in point.get("warnings",[]))==(temp<1000)
        if mode:
            assert any("C(L)" in w and "отличия от DOSBox" in w for w in point["warnings"])
            assert "Frex" not in job(src,"--dos-output").stdout.decode("utf-8")
        if temp<1000:
            limited=parsed(job(src,"--t-min","1000","--t-max","4000"),3)["points"][0]
            assert "nozzle" not in limited and not any("расширен до 300 К" in w for w in limited.get("warnings",[]))
    graphite="<Noion>P=.1,T=1500,PA=.001,[Ar]=10,[C]=1;"
    cold=parsed(job(graphite),3)["points"][0]
    assert "nozzle" not in cold and any("расширен до 300 К" in w for w in cold["warnings"])
    assert "Ниже 300 К" in cold["error"] and "C(gr)" in cold["error"] and "C5" in cold["error"]
    assert "Ar" not in cold["error"] and cold["error"] in job(graphite,"--dos-output").stdout.decode("utf8")
    limited=parsed(job(graphite,"--t-min","400","--t-max","1800"),3)["points"][0]
    assert limited["status"]=="error" and "Ниже 300 К" not in limited["error"]

    # EXAMPLE7 chamber: a singular full P,S bracket can be searched locally.
    local_source="<NoSol>P=4.5,I=-798.27,PA=4.4,(100%H23.874N14.925O24.48Cl1.277Al7.412C10.821);"
    local_doc=parsed(job(local_source),0)
    local_section=local_doc["points"][0]["nozzle"]["sections"][0]
    trace=local_section["pure_ps_local"]
    assert len(trace["probes"])==17 and trace["requested_temperature_K"]==[1000,4000]
    assert all("solver" in probe and "primary_error" in probe for probe in trace["probes"])
    assert all(probe["primary_error"] for probe in trace["probes"] if probe["solver"]=="ordinary_tp")
    manual_doc=parsed(job(local_source,"--t-min","3000","--t-max","3900"),0)
    assert abs(local_section["exit_state"]["temperature_K"]-manual_doc["points"][0]["nozzle"]["sections"][0]["exit_state"]["temperature_K"])<.05
    local_text=job(local_source,"--dos-output")
    assert local_text.returncode==0 and "Локальный P,S" in local_text.stdout.decode("utf-8") and "решатель:" in local_text.stdout.decode("utf-8")

    # The Noion EXAMPLE7 outlet needs ordinary TP on the cold probes.
    # This branch must preserve the phases, charge and element balances.
    neutral=local_source.replace("<NoSol>","<NoSol<Noion>").replace("PA=4.4","PA=.03")
    recovered=parsed(job(neutral),3)
    point=recovered["points"][0]
    assert recovered["status"]==point["status"]=="partial"
    assert any("NoSol" in w and "P,T" in w and "singular" in w for w in point["warnings"])
    section=point["nozzle"]["sections"][0]
    probes=section["pure_ps_local"]["probes"]
    assert any(p["solver"]=="ordinary_tp" and p["successful"] and p["primary_error"]=="singular" for p in probes)
    state=section["exit_state"]
    assert abs(state["temperature_K"]-2233.52)<.02 and state["max_kkt_residual"]<=1e-8
    assert {a["name"] for a in state["species"] if a["phase"]!="gas" and a["amount_mol"]>0}=={"Al2O3(L)"}
    assert abs(section["entropy_residual_J_per_K"])<1e-4

    # A pure condensed Na state has no gas volume; its true bulk volume is unknown.
    no_gas_source = "<Noion>P=.1,T=600,(100%Na);"
    condensed = parsed(job(no_gas_source), 0)
    pure_na = condensed["points"][0]["result"]
    present = {entry["name"]: entry["amount_mol"] for entry in pure_na["species"]}
    assert condensed["status"] == "complete" and present["Na(L)"] > 0
    assert all(entry["amount_mol"] == 0 for entry in pure_na["species"] if entry["phase"] == "gas")
    assert pure_na["properties"]["ideal_gas_volume_m3"] == 0
    assert any("собственный объём конденсата неизвестен" in w and "только к газу" in w for w in condensed["warnings"])
    report = job(no_gas_source, "--dos-output")
    report_text = report.stdout.decode("utf-8")
    assert report.returncode == 0 and "собственный объём конденсата неизвестен" in report_text
    assert "Нулевой объём относится только к газу" in report_text
    assert report_text.count("собственный объём конденсата неизвестен") == 1

    # Default Ion and explicit Ion must agree at the transition from
    # a pure liquid inventory to vapor with positive charge carriers.
    for mode in ("", "<Ion>"):
        source = mode + "P=.1,T=600,3000,(100%Na);"
        cold, hot = parsed(job(source), 0)["points"]
        liquid, vapor = cold["result"], hot["result"]
        assert liquid["ionized"] and liquid["charge_residual_mol"] == 0
        assert liquid["properties"] == pure_na["properties"] and liquid["volume_warning"] == pure_na["volume_warning"]
        assert {"Na+", "e-", "Na(L)"} <= set(cold["candidates"])
        assert all(x["amount_mol"] == (present["Na(L)"] if x["name"] == "Na(L)" else 0)
                   for x in liquid["species"])
        assert vapor["ionized"] and vapor["properties"]["ideal_gas_volume_m3"] > 0
        assert any(x["name"] == "e-" and x["amount_mol"] > 0 for x in vapor["species"])

    # NASA pure alkali gases and ions are available to automatic selection.
    alkali = parsed(job("<Noion>P=.1,T=1300,(100%K68.1Na31.9);"), 0)
    assert alkali["status"] == "complete" and {"K", "Na", "KNa", "K(L)", "Na(L)"}.issubset(alkali["points"][0]["candidates"])
    alkali_ions = parsed(job("<Ion>P=.1,T=4000,(100%K68.1Na31.9);"), 0)
    assert alkali_ions["status"] == "complete" and {"K+", "Na+", "K-", "Na-", "e-"}.issubset(alkali_ions["points"][0]["candidates"])

    # Alkali/H/O species are selected automatically; lower-temperature cases
    # can fail explicitly when the model cannot represent the condensed state.
    for symbol in ("Na", "K"):
        high = parsed(job(f"<Noion>P=.1,T=2000,[{symbol}]=1,[O]=1,[H]=1;"), 0)
        assert {f"{symbol}OH", f"{symbol}OH(L)"}.issubset(high["points"][0]["candidates"])
        assert any(s["name"] == f"{symbol}OH" and s["amount_mol"] > 0 for s in high["points"][0]["result"]["species"])
        if symbol == "Na":
            low_run = job("<Noion>P=.1,T=500,[Na]=1,[O]=1,[H]=1;")
            assert low_run.returncode in (0, 3)
            low = parsed(low_run, low_run.returncode)
            if low_run.returncode == 3:
                assert low["status"] == "failed" and low["points"][0]["error"]
            else:
                assert low["status"] == "complete"
                amounts = {s["name"]: s["amount_mol"] for s in low["points"][0]["result"]["species"]}
                assert abs(amounts["NaOH(a)"] / low["input"]["element_moles"]["Na"] - 1) < 1e-5

    # One DOS condensate can change its NASA identity between points.
    for constraint in ("FIX=K*Na-.25", "DEL=K*Na"):
        tail = f",[Na]=1,[Ar]=5,{constraint};"
        direct = parsed(job("<Noion>P=.1,T=350,600" + tail), 0)
        fixed = constraint.startswith("FIX")
        entry = direct["fixed_species" if fixed else "excluded_species"]
        assert len(entry) == 1 and entry[0]["phases"] == ["Na(cr)", "Na(L)"]
        for point, phase in zip(direct["points"], ("Na(cr)", "Na(L)")):
            if fixed:
                assert point["fixed_species"] == [{"input": "K*Na", "resolved": phase, "amount_mol_per_kg": .25}]
            state = point["result"]
            for axis, key in (("I", "enthalpy_J"), ("S", "entropy_J_per_K")):
                value = state["properties"][key] / 1000
                inverse = parsed(job(f"<Noion>P=.1,{axis}={value:.17g}" + tail,
                                     "--t-min", "300", "--t-max", "1500"), 3)
                plan = inverse["segment_analysis"]["points"][0]
                if fixed:
                    boundary = next(b for b in plan["boundaries"] if b["temperature_K"] == 371.01)
                    assert "ambiguous" in boundary["coverage"]["reason"] and boundary["result"] is None
                roots = [s["result"]["state"] for s in plan["segments"] if s["status"] == "root"]
                recovered = next(r for r in roots if abs(r["temperature_K"] - state["temperature_K"]) < .001)
                solids = {a["name"]: a["moles"] for a in recovered["amounts"] if a["condensed"]}
                assert solids == ({phase: .25} if fixed else {})

    # A fixed gas may already be included in the requested product list.
    mixed_tail = ",[Na]=1,[Ar]=1,FIX=K*Na-.25,Na2-.1;"
    manual = ("--candidates", "Na,Na2,Ar")
    mixed = parsed(job("<Noion>P=.1,T=400" + mixed_tail, *manual), 0)["points"][0]["result"]
    for axis, key in (("I", "enthalpy_J"), ("S", "entropy_J_per_K")):
        value = mixed["properties"][key] / 1000
        inverse = parsed(job(f"<Noion>P=.1,{axis}={value:.17g}" + mixed_tail, *manual,
                             "--t-min", "350", "--t-max", "600"), 3)
        roots = [s["result"]["state"] for s in inverse["segment_analysis"]["points"][0]["segments"]
                 if s["status"] == "root"]
        recovered = next(r for r in roots if abs(r["temperature_K"] - 400) < .001)
        amounts = {a["name"]: a["moles"] for a in recovered["amounts"]}
        assert amounts["Na(L)"] == .25 and amounts["Na2"] == .1

    # Real NASA data have different temperature coverage for Zr/O species.
    # Report the local solution separately, without claiming complete coverage.
    segmented = parsed(job("<Noion>P=.1,I=3712.332296855015,[Zr]=.1,[O]=2;", "--t-min", "2500", "--t-max", "4000"), 3)
    assert segmented["status"] == "partial"
    assert segmented["segment_analysis_range_origin"] == "user_or_default"
    segmented_default=parsed(job("<Noion>P=.1,I=3712.332296855015,[Zr]=.1,[O]=2;"),3)
    assert segmented_default["segment_analysis_range_origin"]=="user_or_default"
    ps_default_tp=parsed(job("<Noion>P=.1,T=3500,[Zr]=.1,[O]=2;"),0)["points"][0]["result"]
    ps_default_s=ps_default_tp["properties"]["entropy_J_per_K"]/1000
    ps_default=parsed(job(f"<Noion>P=.1,S={ps_default_s:.17g},[Zr]=.1,[O]=2;"),3)
    assert ps_default["segment_analysis_range_origin"]=="user_or_default"
    analysis = segmented["segment_analysis"]
    assert analysis["unverified"] is True and analysis["roots"] >= 1
    local = [s for p in analysis["points"] for s in p["segments"] if s["status"] == "root"]
    assert any(abs(s["result"]["state"]["temperature_K"]-3500) < .02 for s in local)
    assert all(b["coverage"]["unverified"] is True for p in analysis["points"] for b in p["boundaries"])
    assert any(s["coverage"]["free_unavailable"] for p in analysis["points"] for s in p["segments"])
    def check_local_prc(source, analysis, *args):
        rendered = job(source, *args, "--dos-output")
        assert rendered.returncode == 3, rendered.stderr
        report = rendered.stdout.decode("utf-8").split("СЕГМЕНТНЫЙ ПОИСК", 1)[1]
        sections = re.split(r"^Локальное решение(?: на границе)?: ", report, flags=re.M)[1:]
        roots = [r["result"]["state"] for p in analysis["points"]
                 for r in p["boundaries"] + p["segments"] if r["status"] == "root"]
        assert len(sections) == len(roots) > 0
        for state, section in zip(roots, sections):
            visible = [a for a in state["amounts"]
                       if a.get("trace") or "<PrFull" in source or a["moles"] >= 1e-6]
            unit = "газ: частиц/см³; конденсат: моль/кг" if any(a["condensed"] for a in visible) else "частиц/см³"
            assert section.splitlines()[1] == "СОСТАВ, " + unit
            lines = re.findall(r"^(\S+) \[([^\]]+)\] = (\S+)", section, re.M)
            assert len(lines) == len(visible)
            for item, (name, label, value) in zip(visible, lines):
                assert name == item["name"]
                if item.get("trace"):
                    assert value == "следы"
                    continue
                assert label == ("конденсированная, моль/кг" if item["condensed"] else "газ, 1/см³")
                expected = item["moles"]
                if not item["condensed"]:
                    expected = expected / state["ideal_gas_volume_m3"] * 6.02214076e17
                assert abs(float(value) - expected) <= 1e-9 * expected, (name, value, expected)

    # EXAMPLE5's root lies outside the default 1000–4000 K interval.
    uv_auto_source="<Ion>V=.0583,U=0,[Zr]=1,[O]=2;"
    uv_auto=parsed(job(uv_auto_source),3)
    assert uv_auto["status"]=="partial" and uv_auto["points"][0]["status"]=="error"
    assert uv_auto["segment_analysis_range_origin"]=="catalog"
    # A local solution can contain a composition even when the ordinary
    # search could not select a common set of species for the entire range.
    segment_text=job(uv_auto_source.replace("U=0,", "U=0,999999,"),"--dos-output")
    assert segment_text.returncode==3
    labels=[s for s in segment_text.stdout.decode("utf-8").splitlines() if s.startswith("Выбранные вещества и фазы")]
    assert len(labels)==3 and "Сегментный поиск" in labels[1] and "список отсутствует" in labels[2]
    uv_analysis=uv_auto["segment_analysis"]
    uv_roots=[s for p in uv_analysis["points"] for s in p["segments"] if s["status"]=="root"]
    assert uv_roots and abs(uv_roots[0]["result"]["state"]["temperature_K"]-5785.9157)<.1
    uv_state=uv_roots[0]["result"]["state"]
    assert uv_state["volume_model"]=="gas_only_condensed_volume_ignored"
    assert any(a["name"]=="ZrO2(L)" and a["moles"]>0 for a in uv_state["amounts"])
    check_local_prc(uv_auto_source.replace("<Ion>", "<Ion<PrC<PrFull>"), uv_analysis)
    assert abs(uv_roots[0]["result"]["internal_energy_residual_J"])<.1
    # The upper O2+ fit starts at exactly 6000 K. A manual retry must
    # reproduce the open-segment result without crossing that boundary.
    uv_hint=uv_auto["points"][0]["temperature_hint"]
    assert uv_hint["range_K"]==[4000,5999] and not uv_hint["nasa_fallback"]
    uv_repeat=parsed(job(uv_auto_source,"--t-min","4000","--t-max","5999"),0)["points"][0]
    assert "temperature_hint" not in uv_repeat and uv_repeat["status"]=="ok"
    assert abs(uv_repeat["result"]["tv_result"]["temperature_K"]-uv_hint["temperature_K"])<1e-5
    assert abs(uv_state["temperature_K"]-uv_hint["temperature_K"])<.001
    uv_manual=parsed(job(uv_auto_source,"--t-min","1000","--t-max","4000"),3)
    assert "temperature_hint" not in uv_manual["points"][0]
    assert "segment_analysis_range_origin" not in uv_manual or uv_manual["segment_analysis_range_origin"]=="user_or_default"
    uv_manual_species=parsed(job(uv_auto_source,"--candidates","Zr,O,O2"),3)
    assert uv_manual_species.get("segment_analysis_range_origin")!="catalog"
    uv_base=parsed(job("<Noion>P=.1,T=2000,(100%N2);"),0)["points"][0]["result"]
    uv_volume=uv_base["properties"]["ideal_gas_volume_m3"]
    uv_energy=(uv_base["properties"]["enthalpy_J"]-uv_base["pressure_Pa"]*uv_volume)/1000
    uv_success=parsed(job(f"<Noion>V={uv_volume:.17g},U={uv_energy:.17g},(100%N2);"),0)
    assert uv_success["status"]=="complete" and "segment_analysis" not in uv_success
    uv_series=parsed(job("<Ion>V=.0583,U=0,1000,[Zr]=1,[O]=2,DEL=O3,FIX=O2-.1;"),3)
    assert uv_series["status"]=="partial" and uv_series["segment_analysis_range_origin"]=="catalog"
    assert [p["index"] for p in uv_series["segment_analysis"]["points"]]==[0,1]
    for point, detail in zip(uv_series["points"],uv_series["segment_analysis"]["points"]):
        local = [s["result"]["state"] for s in detail["segments"] if s["status"]=="root"]
        assert len(local)==1 and point["status"]=="error" and not point.get("result")
        assert abs(point["temperature_hint"]["temperature_K"]-local[0]["temperature_K"])<.001
    for stop,count in [("7.875",64),("8",65),("32",257)]:
        long_uv=parsed(job(f"<Noion<Step>V=1,U=0,.125,{stop},[Ar]=1;"),3)
        assert long_uv["segment_analysis_range_origin"]=="catalog"
        analysis=long_uv["segment_analysis"]
        assert [p["index"] for p in analysis["points"]]==list(range(count))
        assert analysis["roots"]==count
        assert all(any(s["status"]=="root" for s in p["segments"]) for p in analysis["points"])
        if count == 65:  # Streamed results no longer retain the original states at render time.
            check_local_prc(f"<Noion<Step<PrC>V=1,U=0,.125,{stop},[Ar]=1;", analysis)
    assert uv_series["excluded_species"][0]["resolved"]=="O3"
    assert uv_series["fixed_species"][0]["resolved"]=="O2" and uv_series["fixed_species"][0]["amount_mol_per_kg"]==.1
    carbon_uv=job("<Noion<NoSol>V=1,U=0,(20%O2),(80%C);")
    assert carbon_uv.returncode in (0,3) and carbon_uv.stdout
    carbon_uv_doc=json.loads(carbon_uv.stdout)
    assert carbon_uv_doc.get("segment_analysis_range_origin")!="catalog"
    assert any("автоматическое расширение" in w for w in carbon_uv_doc["warnings"])
    # 2983 K is an actual Zr/O data boundary in the bundled NASA catalog.
    boundary_tp = parsed(job("<Noion>P=.1,T=2983,[Zr]=.1,[O]=2;"), 0)
    boundary_h = boundary_tp["points"][0]["result"]["properties"]["enthalpy_J"] / 1000
    boundary_dos = parsed(job(f"<Noion>P=.1,I={boundary_h:.17g},[Zr]=.1,[O]=2;", "--t-min", "2500", "--t-max", "4000"), 3)
    exact_boundary = next(b for b in boundary_dos["segment_analysis"]["points"][0]["boundaries"] if b["temperature_K"] == 2983)
    assert exact_boundary["status"] == "root" and exact_boundary["result"]["state"]["temperature_K"] == 2983
    assert abs(exact_boundary["result"]["energy_residual_J"]) < .1
    check_local_prc(f"<Noion<PrC<PrFull>P=.1,I={boundary_h:.17g},[Zr]=.1,[O]=2;",
                    boundary_dos["segment_analysis"], "--t-min", "2500", "--t-max", "4000")
    # Entropy modes also use a partial search when known species end at 6000 K.
    entropy_tp = parsed(job("<Noion>P=.1,T=5000,[Zr]=.1,[O]=2;"), 0)["points"][0]["result"]
    segment_entropy = entropy_tp["properties"]["entropy_J_per_K"] / 1000
    segment_volume = entropy_tp["properties"]["ideal_gas_volume_m3"]
    for mode, prefix in (("ps", "P=.1"), ("vs", f"V={segment_volume:.17g}")):
        candidate = parsed(job(f"<Noion>{prefix},S={segment_entropy:.17g},[Zr]=.1,[O]=2;", "--t-min", "4000", "--t-max", "8000"), 3)
        assert candidate["status"] == "partial" and candidate["segment_analysis"]["unverified"] is True
        assert candidate["segment_analysis_range_origin"]=="user_or_default"
        point = candidate["segment_analysis"]["points"][0]
        assert point["mode"] == mode
        roots = [s for s in point["segments"] if s["status"] == "root"]
        assert any(abs(s["result"]["state"]["temperature_K"]-5000) < .05 for s in roots)
        assert all("entropy_residual_J_per_K" in s["result"] for s in roots)
        # A fixed gas does not suppress the entropy of an independent
        # condensate. Its own amount must still agree with the 5000 K input.
        full_job = f"<Noion>{prefix},S={segment_entropy:.17g},[Zr]=.1,[O]=2"
        full = parsed(job(full_job+";", "--t-min", "2500", "--t-max", "6000"), 3)
        assert full["status"] == "partial" and full["segment_analysis"]["unverified"] is True
        full_roots = [s["result"] for s in full["segment_analysis"]["points"][0]["segments"]
                      if s["status"] == "root" and abs(s["result"]["state"]["temperature_K"]-5000) < .05]
        assert len(full_roots) == 1
        assert any("pure condensed phases" in w for w in full_roots[0]["warnings"])
        assert not any("Skipped" in w for w in full_roots[0]["warnings"])
        fixed_o2 = next(x["amount_mol"] for x in entropy_tp["species"] if x["name"] == "O2")
        fixed_job = full_job+f",FIX=O2-{fixed_o2:.17g};"
        recovered = parsed(job(fixed_job, "--t-min", "2500", "--t-max", "6000"), 3)
        assert recovered["status"] == "partial" and recovered["segment_analysis"]["unverified"] is True
        recovered_roots = [s for p in recovered["segment_analysis"]["points"] for s in p["segments"] if s["status"] == "root"]
        matching = [s for s in recovered_roots if abs(s["result"]["state"]["temperature_K"]-5000) < .05]
        assert matching and any("pure condensed phases" in w for s in matching for w in s["result"]["warnings"])
        for root in matching:
            fixed = [row for row in root["result"]["state"]["amounts"] if row["name"] == "O2"]
            assert len(fixed) == 1 and fixed[0]["moles"] == fixed_o2
        text_result = job(fixed_job, "--t-min", "2500", "--t-max", "6000", "--dos-output")
        text_report = text_result.stdout.decode("utf-8")
        assert text_result.returncode == 3 and "pure condensed phases" in text_report
        bad = parsed(job(f"<Noion>{prefix},S=1000,[Zr]=.1,[O]=2;", "--t-min", "2500", "--t-max", "6000"), 3)
        assert bad["status"] == "failed" and bad["segment_analysis"]["roots"] == 0

    # Recover the temperature of a one-kilogram N2 state from its entropy.
    base_ps = parsed(job("<Noion>P=.1,T=800,(100%N2);", "--candidates", "N2"), 0)
    entropy = base_ps["points"][0]["result"]["properties"]["entropy_J_per_K"] / 1000
    ps_args = ("--candidates", "N2", "--t-min", "700", "--t-max", "900")
    ps = parsed(job(f"<Noion>P=.1,S={entropy:.17g},(100%N2);", *ps_args), 0)
    assert ps["input"]["entropy_unit"] == "kJ/(kg K)"
    ps_result = ps["points"][0]["result"]
    assert abs(ps_result["tp_result"]["temperature_K"]-800) < .01
    assert abs(ps_result["entropy_residual_J_per_K"]) < .001
    assert any("unverified" in w for w in ps_result["warnings"])
    # A NASA discontinuity immediately below Tmin is outside the search.
    lower_boundary_ps = parsed(job("<Noion>P=.1,S=19.637283879441394,(100%C1H4);", "--candidates", "C2H6,H2", "--t-min", "1000", "--t-max", "4000"), 0)
    assert abs(lower_boundary_ps["points"][0]["result"]["tp_result"]["temperature_K"]-2000) < .02
    auto_base = parsed(job("<Noion>P=.1,T=800,(100%N2);"), 0)
    auto_entropy = auto_base["points"][0]["result"]["properties"]["entropy_J_per_K"] / 1000
    auto_ps = parsed(job(f"<Noion>P=.1,S={auto_entropy:.17g},(100%N2);", "--t-min", "700", "--t-max", "900"), 0)
    assert {"N2", "N"}.issubset(auto_ps["points"][0]["candidates"])
    assert abs(auto_ps["points"][0]["result"]["tp_result"]["temperature_K"]-800) < .01
    mixed_args = ("--t-min", "700", "--t-max", "900")
    fixed_tp = parsed(job("<Noion>P=.1,T=800,(100%H2O),FIX=H2O-1,DEL=H2;", *mixed_args), 0)
    fixed_entropy = fixed_tp["points"][0]["result"]["properties"]["entropy_J_per_K"] / 1000
    fixed_ps = parsed(job(f"<Noion>P=.1,S={fixed_entropy:.17g},(100%H2O),FIX=H2O-1,DEL=H2;", *mixed_args), 0)
    assert fixed_ps["fixed_species"][0]["resolved"] == "H2O" and fixed_ps["excluded_species"][0]["resolved"] == "H2"
    assert "H2" not in fixed_ps["points"][0]["candidates"]
    assert abs(fixed_ps["points"][0]["result"]["tp_result"]["temperature_K"]-800) < .01
    ps_technical = parsed(job(f"<Noion<InTE>P={100000/98066.5:.17g},S={entropy/4.184:.17g},(100%N2);", *ps_args), 0)
    assert abs(ps_technical["points"][0]["result"]["tp_result"]["temperature_K"]-800) < .01
    ps_series = parsed(job(f"<Noion<List>P=.1,.101,S={entropy-.01:.17g},{entropy+.01:.17g},(100%N2);", *ps_args), 0)
    assert len(ps_series["points"]) == 4 and all(p["status"] == "ok" for p in ps_series["points"])
    no_root = parsed(job("<Noion>P=.1,S=1000,(100%N2);", *ps_args), 3)
    assert no_root["points"][0]["status"] == "error" and no_root["points"][0]["error"]
    report_ps = job(f"<Noion>P=.1,S={entropy:.17g},(100%N2);", *ps_args, "--dos-output")
    assert report_ps.returncode == 0 and "Невязка энтропии" in report_ps.stdout.decode("utf-8")

    # V,S recovers both temperature and pressure from an independently run V,T state.
    vs_args = ("--candidates", "N2", "--t-min", "700", "--t-max", "900")
    vt_base = parsed(job("<Noion>V=2,T=800,(100%N2);", *vs_args), 0)["points"][0]["result"]
    vs_entropy = vt_base["properties"]["entropy_J_per_K"] / 1000
    vs = parsed(job(f"<Noion>V=2,S={vs_entropy:.17g},(100%N2);", *vs_args), 0)
    vs_result = vs["points"][0]["result"]
    assert vs["input"]["volume_unit"] == "m3/kg" and vs["input"]["entropy_unit"] == "kJ/(kg K)"
    assert abs(vs_result["tv_result"]["temperature_K"]-800) < .01
    assert abs(vs_result["tv_result"]["pressure_Pa"]-vt_base["pressure_Pa"]) < 1
    assert abs(vs_result["entropy_residual_J_per_K"]) < .001
    auto_vt = parsed(job("<Noion>V=2,T=800,(100%N2);"), 0)["points"][0]["result"]
    auto_vs_entropy = auto_vt["properties"]["entropy_J_per_K"] / 1000
    auto_vs = parsed(job(f"<Noion>V=2,S={auto_vs_entropy:.17g},(100%N2);", "--t-min", "700", "--t-max", "900"), 0)
    assert {"N2", "N"}.issubset(auto_vs["points"][0]["candidates"])
    assert abs(auto_vs["points"][0]["result"]["tv_result"]["temperature_K"]-800) < .01
    vs_te = parsed(job(f"<Noion<InTE>V=2,S={vs_entropy/4.184:.17g},(100%N2);", *vs_args), 0)
    assert abs(vs_te["points"][0]["result"]["tv_result"]["temperature_K"]-800) < .01
    vs_series = parsed(job(f"<Noion<List>V=2,2.001,S={vs_entropy-.01:.17g},{vs_entropy+.01:.17g},(100%N2);", *vs_args), 0)
    assert len(vs_series["points"]) == 4 and all(p["status"] == "ok" for p in vs_series["points"])
    vs_bad = parsed(job("<Noion>V=2,S=1000,(100%N2);", *vs_args), 3)
    assert vs_bad["points"][0]["status"] == "error" and vs_bad["points"][0]["error"]
    vs_report = job(f"<Noion>V=2,S={vs_entropy:.17g},(100%N2);", *vs_args, "--dos-output")
    assert vs_report.returncode == 0 and "Невязка энтропии" in vs_report.stdout.decode("utf-8")

    # First-parameter List series preserves the input order for end users.
    first_axis = parsed(job("<Noion>P=.2,.1,T=1000,[N]=2;", "--candidates", "N2"), 0)
    assert first_axis["status"] == "complete"
    assert [p["parameter"] for p in first_axis["points"]] == ["P", "P"]
    assert [p["value"] for p in first_axis["points"]] == [.2, .1]
    assert [p["result"]["pressure_Pa"] for p in first_axis["points"]] == [200000, 100000]
    assert all("parameters" not in p for p in first_axis["points"])

    grid = parsed(job("<Noion<List>P=.1,.2,T=180,300,(100%N2);", "--candidates", "N2"), 3)
    assert grid["status"] == "partial"
    assert [p["parameters"] for p in grid["points"]] == [
        {"P": .1, "T": 180}, {"P": .1, "T": 300},
        {"P": .2, "T": 180}, {"P": .2, "T": 300}]
    assert [p["status"] for p in grid["points"]] == ["error", "ok", "error", "ok"]
    assert all(p["parameter"] is None and p["value"] is None for p in grid["points"])

    step_grid = parsed(job("<Noion<Step>P=.1,.2,T=1000,100,1200,[N]=2;", "--candidates", "N2"), 0)
    assert [point["parameters"] for point in step_grid["points"]] == [
        {"P": pressure, "T": temperature} for pressure in (.1, .2) for temperature in (1000, 1100, 1200)]
    assert [point["result"]["pressure_Pa"] for point in step_grid["points"]] == [100000]*3 + [200000]*3
    partial_step = parsed(job("<Noion<Step>P=.1,.2,T=180,120,300,[N]=2;", "--candidates", "N2"), 3)
    assert [point["status"] for point in partial_step["points"]] == ["error", "ok", "error", "ok"]
    assert [point["parameters"] for point in partial_step["points"]] == [
        {"P": pressure, "T": temperature} for pressure in (.1, .2) for temperature in (180, 300)]

    # N0...N9 composition lists are paired by index, on a fresh 1 kg basis.
    spaced=parsed(job("<Noion>P=.1,T=2000,(n 1%N2),N 1=1;", "--candidates", "N2"),0)
    assert spaced["points"][0]["composition"]["variables"] == {"N1":1}
    composition = parsed(job("<Noion>P=.1,T=2000,(N0%N2),(N9%O2),N0=75,50,N9=25,50;", "--candidates", "N2,O2"), 0)
    # ASTRA 4/pc accepts the N assignments before the portions, as well
    # as ten independent columns whose He and Ar portions add by row.
    for mixture, expected in (
        ("N5=20,40,N2=80,60,(N5%He),(N2%Ar)", ((20,80),(40,60))),
        ("N0=10,20,(N0%He),N1=40,30,(N0%He),(N1%Ar),(N1%Ar)", ((20,80),(40,60))),
        ("(N0%He),(N1%He),(N2%He),(N3%He),(N4%He),\n"
         "(N5%Ar),(N6%Ar),(N7%Ar),(N8%Ar),(N9%Ar),\n"
         "N0=1,10,N1=2,9,N2=3,8,N3=4,7,N4=5,6,\n"
         "N5=6,5,N6=7,4,N7=8,3,N8=9,2,N9=10,1", ((15,40),(40,15))),
    ):
        points = parsed(job("<Noion>P=.1,T=1000,\n" + mixture + ";"), 0)["points"]
        assert len(points) == len(expected)
        for point, (he, ar) in zip(points, expected):
            assert set(point["candidates"]) == {"Ar", "He"}
            actual = {s["name"]: s["amount_mol"] for s in point["result"]["species"]}
            for name, percent, mass in (("He", he, 4.002602), ("Ar", ar, 39.948)):
                assert abs(actual[name] - 1000 * percent / ((he + ar) * mass)) < 1e-8

    # Completeness of the two bracket fields is independent. A missing
    # density does not suppress an energy, and fractions need not sum to 100.
    for state, field in (("P=.1,I=2000", "target_enthalpy_J"), ("V=1,U=2000", "target_internal_energy_J")):
        for ar_data in ("[1000$2]", "[1000$0]", "[1000]", ""):
            src = f"<Noion>{state},(N5%He[5000$1]),(N2%Ar{ar_data}),\nN5=.2,.4,N2=.8,.6;"
            points = parsed(job(src), 0)["points"]
            assert len(points) == 2
            for point, energy, density in zip(points, (1800, 2600), (5/3, 10/7)):
                assert abs(point["result"][field] - (energy if ar_data else 2000) * 1000) < 1e-6
                if ar_data == "[1000$2]":
                    assert abs(point["initial_mixture_density"] - density) < 1e-10
                else:
                    assert point["initial_mixture_density"] == 0 and point["initial_mixture_density_status"] == "incomplete"

    # Composition varies outside the temperature loop, as observed in ASTRA.
    nested_src="<Noion>P=.1,T=1000,1500,2000,(N0%N2[0$1000]),(N1%O2[0$2000]),N0=80,60,N1=20,40;"
    nested=parsed(job(nested_src,"--candidates","N2,O2"),0)["points"]
    assert len(nested)==6
    for i,point in enumerate(nested):
        n,o=((80,20) if i<3 else (60,40)); temp=(1000,1500,2000)[i%3]
        single=parsed(job(f"<Noion>P=.1,T={temp},({n}%N2[0$1000]),({o}%O2[0$2000]);","--candidates","N2,O2"),0)["points"][0]
        assert point["value"]==temp and point["composition"]["variables"]=={"N0":n,"N1":o}
        assert point["result"]==single["result"]
        assert abs(point["initial_mixture_density"]-single["initial_mixture_density"])<1e-8
    step_nested=parsed(job(nested_src.replace("<Noion>","<Noion<Step>").replace("T=1000,1500,2000","T=1000,500,2000"),"--candidates","N2,O2"),0)["points"]
    assert [p["value"] for p in step_nested]==[1000,1500,2000]*2
    technical_nested=parsed(job(nested_src.replace("<Noion>","<Noion<InTE<PrTE>").replace("P=.1,","P=1,"),"--candidates","N2,O2"),0)["points"]
    assert [p["composition"]["variables"]["N0"] for p in technical_nested]==[80]*3+[60]*3
    technical_si=parsed(job(nested_src.replace("P=.1,","P=.0980665,"),"--candidates","N2,O2"),0)["points"]
    assert all(abs(a["result"]["pressure_Pa"]-b["result"]["pressure_Pa"])<1e-8 for a,b in zip(technical_nested,technical_si))
    n_pressure="<Noion>P=.1,.2,T=2000,(N0%N2),(N1%O2),N0=80,60,N1=20,40,DEL=O3;"
    pressure_points=parsed(job(n_pressure),0)["points"]
    for i,point in enumerate(pressure_points):
        n,o=((80,20) if i<2 else (60,40)); pressure=(.1,.2)[i%2]
        one=parsed(job(f"<Noion>P={pressure},T=2000,({n}%N2),({o}%O2),DEL=O3;"),0)["points"][0]
        assert point["value"]==pressure and point["composition"]["variables"]=={"N0":n,"N1":o}
        assert point["candidates"]==one["candidates"] and "O3" not in point["candidates"]
        assert point["result"]==one["result"]
    n_zero=parsed(job(n_pressure.replace("N0=80,60,N1=20,40","N0=100,0,N1=0,100")),0)["points"]
    assert set(n_zero[0]["candidates"])!=set(n_zero[2]["candidates"])
    assert all("O3" not in p["candidates"] for p in n_zero)
    technical_pressure=job(n_pressure.replace("<Noion>","<Noion<InTE<PrTE>").replace("P=.1,.2","P=1,2"),"--candidates","N2,O2","--dos-output")
    assert technical_pressure.returncode==0
    printed=[float(v) for v in re.findall(r'P = ([0-9.]+) кгс/см²',technical_pressure.stdout.decode('utf-8'))]
    assert printed==[1,2,1,2]
    invalid_nested=parsed(job("<Noion>P=.1,T=1000,1500,2000,(N0%N2),(N1%O2),N0=0,60,N1=0,40;","--candidates","N2,O2"),3)["points"]
    assert [p["status"] for p in invalid_nested]==["error"]*3+["ok"]*3
    assert [p["composition"]["variables"]["N0"] for p in invalid_nested]==[0]*3+[60]*3

    # Original ASTRA reports for two He/Ar mixtures. The first state axis
    # varies slower, and the complete state grid repeats for each composition.
    he_ar = "(N0%He),(N1%Ar),N0=20,50,N1=80,50"
    dos_amounts = {20: {"He": 49.9675, "Ar": 20.026}, 50: {"He": 124.919, "Ar": 12.5163}}
    dos_h_kj_kg = {20: {1000: 1021.11, 1500: 1748.56}, 50: {1000: 2004.99, 1500: 3433.35}}
    # DOS V,T pressures in MPa, indexed by helium mass percent and (V, T).
    dos_pressure = {
        20: {(1, 1000): .581971, (1, 1500): .872957, (2, 1000): .290986, (2, 1500): .436478},
        50: {(1, 1000): 1.14272, (1, 1500): 1.71408, (2, 1000): .571361, (2, 1500): .857042},
    }
    for spec, coordinates in (
        ("P=.1,.2,T=1000,1500", [(p, t) for p in (.1, .2) for t in (1000, 1500)]),
        ("T=1000,1500,P=.1,.2", [(p, t) for t in (1000, 1500) for p in (.1, .2)]),
        ("V=1,2,T=1000,1500", [(v, t) for v in (1, 2) for t in (1000, 1500)]),
        ("T=1000,1500,V=1,2", [(v, t) for t in (1000, 1500) for v in (1, 2)]),
    ):
        axis, unit = ("V", "м³/кг") if "V=" in spec else ("P", "МПа")
        source = f"<Noion<List>{spec},{he_ar};"
        doc = parsed(job(source), 0)
        assert doc["input"]["composition_varies_by_point"] is True
        assert len(doc["points"]) == 8
        doubled = spec.replace("T=1000,1500", "T=1000,1000,1500,1500")
        doubled = doubled.replace("V=1,2", "V=1,1,2").replace("P=.1,.2", "P=.1,.1,.2")
        raw = f"<Noion>{doubled},{he_ar};"
        compacted = parsed(job(raw), 0)
        assert compacted["input"]["source_text"] == raw
        assert compacted["points"] == doc["points"]
        if axis == "V":
            step_spec = "V=1,2,T=1000,500,1500" if spec.startswith("V") else "T=1000,1500,V=1,1,2"
            step_doc = parsed(job(f"<Noion<Step>{step_spec},{he_ar};"), 0)
            assert step_doc["points"] == doc["points"]
            repeated = "V=1,2,T=1000,T=1500" if spec.startswith("V") else "T=1000,1500,V=1,V=2"
            assert parsed(job(f"<Noion>{repeated},{he_ar};"), 0)["points"] == doc["points"]
        report = job(source, "--dos-output")
        assert report.returncode == 0
        lines = report.stdout.decode("utf8").splitlines()
        headers = [line for line in lines if line.startswith("Точка ")]
        mixtures = [line.strip() for line in lines if line.startswith("Переменные состава:")]
        assert len(headers) == len(mixtures) == 8
        for i, point in enumerate(doc["points"]):
            he, ar = (20, 80) if i < 4 else (50, 50)
            x, t = coordinates[i % 4]
            assert point["parameters"] == {axis: x, "T": t}
            assert point["index"] == i and point["parameter"] is None and point["value"] is None
            assert point["status"] == "ok" and point["composition"]["variables"] == {"N0": he, "N1": ar}
            assert [c["normalized_percent"] for c in point["composition"]["components"]] == [he, ar]
            literal = parsed(job(f"<Noion>{axis}={x},T={t},({he}%He),({ar}%Ar);"), 0)
            one = literal["points"][0]
            assert point["result"] == one["result"] and point["candidates"] == one["candidates"]
            expected_elements = {k: v for k, v in literal["input"]["element_moles"].items() if v}
            assert point["composition"]["element_moles"] == expected_elements
            for species in point["result"]["species"]:
                assert abs(species["amount_mol"] - dos_amounts[he][species["name"]]) < .0005
            assert set(point["candidates"]) == {"He", "Ar"}
            assert abs(point["result"]["properties"]["enthalpy_J"]/1000 - dos_h_kj_kg[he][t]) < .05
            if axis == "V":
                assert abs(point["result"]["pressure_Pa"] / 1e6 / dos_pressure[he][x, t] - 1) < 3e-5
            axes = [f"{axis} = {x} {unit}", f"T = {t} K"]
            if spec.startswith("T"):
                axes.reverse()
            assert headers[i].split() == (f"Точка {i+1} " + " ".join(axes)).split()
            assert mixtures[i] == f"Переменные состава: N0 = {he} N1 = {ar}"

    # Each volume and composition must use the records for that point's temperature.
    for mode, end in (("Inbibl", "ENDEND"), ("Incomp", "END")):
        table = ("He,300,1200,40,5,0,0,0,0,0,0;"
                 "He,1200,2000,44,6,0,0,0,0,0,100;"
                 "Ar,300,2000,48,5,0,0,0,0,0,200;" + end)
        grid = parsed(job(f"<Noion<{mode}>V=1,2,T=1000,1500,{he_ar};" + table), 3)
        assert len(grid["points"]) == 8
        for i, point in enumerate(grid["points"]):
            he = 20 if i < 4 else 50
            volume, temperature = 1 + i % 4 // 2, (1000, 1500)[i % 2]
            single = f"<Noion<{mode}>V={volume},T={temperature},({he}%He),({100-he}%Ar);"
            scalar = parsed(job(single + table), 3)["points"][0]
            assert point["status"] == "ok" and point["result"] == scalar["result"]
            assert set(point["candidates"]) == {"He", "Ar"}

    listed = parsed(job(f"<Noion<List>P=.1,.2,T=1000,1250,1500,{he_ar};"), 0)
    stepped = parsed(job(f"<Noion<Step>P=.1,.2,T=1000,250,1500,{he_ar};"), 0)
    assert stepped["points"] == listed["points"] and len(stepped["points"]) == 12
    expected_order = [(he, p, t) for he in (20, 50) for p in (.1, .2) for t in (1000, 1250, 1500)]
    for point, (he, p, t) in zip(stepped["points"], expected_order):
        assert point["composition"]["variables"] == {"N0": he, "N1": 100-he}
        assert point["parameters"] == {"P": p, "T": t}
        if t == 1250:
            dos_h = 1384.84 if he == 20 else 2719.17
            assert abs(point["result"]["properties"]["enthalpy_J"]/1000 - dos_h) < .05

    # Original ASTRA He/Ar grids. Each independent pair retains input order.
    bounds = ("--t-min", "300", "--t-max", "4000")
    for axis, coords, thermal, targets, fractions in (
        ("P", (.1, .2), "I", (1000, 1500), (20, 50)),
        ("V", (1, 2), "U", (500, 1000), (20, 50)),
        ("P", (.1, .2), "S", (11.5, 11.6), (19, 20)),
        ("V", (1, 1.2), "S", (10.55, 10.65), (19, 20)),
    ):
        a, b = fractions
        mix = f"(N0%He),(N1%Ar),N0={a},{b},N1={100-a},{100-b}"
        left, right = f"{axis}={coords[0]},{coords[1]}", f"{thermal}={targets[0]},{targets[1]}"
        result_key = "tp_result" if axis == "P" else "tv_result"
        target_key = {"I":"target_enthalpy_J", "U":"target_internal_energy_J", "S":"target_entropy_J_per_K"}[thermal]
        for normal in (True, False):
            first, second = (left, right) if normal else (right, left)
            spec = f"<Noion>{first},{second},{mix};"
            pts = parsed(job(spec, *bounds), 0)["points"]
            repeat = second.replace(",", f",{second[0]}=")
            assert parsed(job(f"<Noion>{first},{repeat},{mix};", *bounds), 0)["points"] == pts
            assert len(pts) == 8
            for i, point in enumerate(pts):
                he = fractions[i//4]
                x, y = (i%4//2, i%2) if normal else (i%2, i%4//2)
                assert point["parameters"] == {axis:coords[x], thermal:targets[y]}
                assert point["composition"]["variables"] == {"N0":he, "N1":100-he}
                if thermal != "S":
                    assert point["composition"]["energy_kJ_kg"] == targets[y]
                assert point["result"][target_key] == 1000*targets[y]
                assert set(point["candidates"]) == {"He","Ar"}
                single = f"<Noion>{axis}={coords[x]},{thermal}={targets[y]},({he}%He),({100-he}%Ar);"
                state = parsed(job(single,*bounds),0)["points"][0]["result"][result_key]
                assert point["result"][result_key] == state

        if thermal == "S":
            continue
        full = mix.replace("He)", "He[900])").replace("Ar)", "Ar[800])")
        for spec in (f"{left},{right}", f"{right},{left}"):
            source = f"<Noion>{spec},{full};"
            replaced = parsed(job(source,*bounds),0)
            info = replaced["input"]["component_energy_override"]
            assert info == {"axis":thermal, "unit":"kJ/kg", "requested_values":list(targets), "effective_value":None}
            assert [pt["value"] for pt in replaced["points"]] == list(coords)*2
            for i, pt in enumerate(replaced["points"]):
                energy = (820, 850)[i//2]
                assert pt["parameter"] == axis and pt["composition"]["energy_kJ_kg"] == energy
                assert pt["result"][target_key] == energy*1000
            report = job(source,*bounds,"--dos-output")
            assert report.returncode == 0 and "по энергиям компонентов каждого состава N" in report.stdout.decode("utf8")
            partial = parsed(job(source.replace("Ar[800]", "Ar"),*bounds),0)
            assert "component_energy_override" not in partial["input"] and len(partial["points"]) == 8
            for point in partial["points"]:
                applied = point["parameters"][thermal]
                assert point["composition"]["energy_kJ_kg"] == applied
                assert point["result"][target_key] == 1000*applied
        # A missing energy keeps the explicit energy axis, including points
        # where that formula has zero mass. Check the changing gas selection.
        pure = full.replace("N0=20,50,N1=80,50", "N0=20,100,N1=80,0")
        for specified in (True, False):
            portions = pure if specified else pure.replace("Ar[800]", "Ar")
            source = f"<Noion>{left},{right},{portions};"
            pts = parsed(job(source,*bounds),0)["points"]
            assert len(pts) == (4 if specified else 8)
            for i, point in enumerate(pts):
                pure_he = i >= len(pts)//2
                expected = (900 if pure_he else 820) if specified else targets[i%2]
                assert point["composition"]["energy_kJ_kg"] == expected
                assert point["result"][target_key] == 1000*expected
                assert set(point["candidates"]) == ({"He"} if pure_he else {"He","Ar"})
        for mix_text in ("[He]=1,(100%Ar[1000])", "(0%Ar[500]),(100%Ar[1000])"):
            source = f"<Noion>{axis}={coords[0]},{right},{mix_text};"
            doc = parsed(job(source,*bounds),0)
            assert len(doc["points"]) == 1 and doc["points"][0]["result"][target_key] == 1000000

    # Ionized He/Ar inputs from ASTRA. Keep inverse states inside the default
    # search range. Reversing the axes and splitting a list must preserve results.
    for axis, coords, thermal, targets, step in (
        ("P", (.1, .2), "T", (3000, 5000), 2000),
        ("V", (1, 2), "T", (3000, 5000), 2000),
        ("P", (.1, .15), "I", (3000, 3500), 500),
        ("V", (1, 1.15), "U", (1500, 2000), 500),
        ("P", (.1, .15), "S", (12.4, 12.6), .2),
        ("V", (1, 1.15), "S", (11.15, 11.25), .1),
    ):
        fractions = (20, 50 if thermal == "T" else 21)
        mix = f"(N0%He),(N1%Ar),N0=20,{fractions[1]},N1=80,{100-fractions[1]}"
        left = f"{axis}={coords[0]},{coords[1]}"
        right = f"{thermal}={targets[0]},{targets[1]}"
        doc = parsed(job(f"<Ion>{left},{right},{mix};"), 0)
        pts = doc["points"]
        assert doc["input"]["ionized"] and len(pts) == 8
        step_job = f"<Step>{left},{thermal}={targets[0]},{step},{targets[1]},{mix};"
        assert parsed(job(step_job), 0)["points"] == pts
        reverse = f"{right},{axis}={coords[0]},{axis}={coords[1]},{mix};"
        swapped = parsed(job(reverse), 0)
        assert swapped["input"]["ionized"] and len(swapped["points"]) == 8
        for i, point in enumerate(pts):
            he = fractions[i//4]
            x, y = i%4//2, i%2
            other = swapped["points"][4*(i//4) + 2*y + x]
            assert point["parameters"] == other["parameters"] == {axis:coords[x], thermal:targets[y]}
            assert point["composition"]["variables"] == other["composition"]["variables"] == {"N0":he, "N1":100-he}
            assert set(point["candidates"]) == {"He","Ar","He+","Ar+","e-"}
            assert point["result"] == other["result"]

        state = f"{axis}={coords[0]},{thermal}={targets[0]}"
        portions = f"{state},(0%He),(10%He),(10%He),(80%Ar);"
        entered = parsed(job(portions), 0)
        assert entered["points"][0]["result"] == pts[0]["result"]
        regrouped = parsed(job(f"<Ion>{state},(0%He1Ar),(20%He),(80%Ar);"), 0)
        assert regrouped["points"][0]["result"] == pts[0]["result"]
        assert regrouped["input"]["components"][0]["formula"] == "He1Ar"
        assert [(part["formula"], part["original_percent"]) for part in entered["input"]["components"]] == [
            ("He", 0), ("He", 10), ("He", 10), ("Ar", 80)]
        absent = parsed(job(f"<Ion>{state},(0%Xe),(20%He),(80%Ar);"), 0)
        assert absent["input"]["components"][0]["formula"] == "Xe"
        assert absent["points"][0]["result"] == pts[0]["result"]
        assert absent["points"][0]["candidates"] == pts[0]["candidates"]
        if thermal == "T":
            zeros = parsed(job(f"<Ion>{state},(0%He1),(N0%He),(80%Ar),N0=20,0;"), 0)
            assert len(zeros["points"]) == 2 and zeros["points"][0]["result"] == pts[0]["result"]
            pure = parsed(job(f"<Ion>{state},(100%Ar);"), 0)["points"][0]
            assert zeros["points"][1]["result"] == pure["result"]
            assert zeros["points"][1]["candidates"] == pure["candidates"]
        clean = f"<Ion>{state},[He]=2,(20%He),(80%Ar);"
        mixed = parsed(job(clean), 0)
        assert mixed["input"]["mixed_element_moles_applied"] is True
        assert abs(mixed["input"]["mixed_input_mass_kg"] - 1.008005204) < 1e-12
        assert abs(mixed["input"]["element_moles"]["He"] - (200/4.002602+2)/1.008005204) < 1e-9
        for suffix in (" проба 2", "\x1aignored"):
            check_ordinary_tail(parsed(job(clean+suffix), 0), clean, mixed, suffix.startswith("\x1a"))

        if thermal in ("I", "U"):
            h, ar, key = ((9000, 1700, "target_enthalpy_J") if thermal == "I"
                          else (6000, 800, "target_internal_energy_J"))
            full = mix.replace("He)", f"He[{h}])").replace("Ar)", f"Ar[{ar}])")
            replaced = parsed(job(f"<Ion>{left},{right},{full};"), 0)
            info = replaced["input"]["component_energy_override"]
            assert info["requested_values"] == list(targets) and info["effective_value"] is None
            assert [pt["value"] for pt in replaced["points"]] == list(coords)*2
            for i, pt in enumerate(replaced["points"]):
                he = fractions[i//2]
                energy = (he*h + (100-he)*ar)/100
                assert pt["parameter"] == axis and abs(pt["result"][key] - 1000*energy) < 1e-6
            fixed = parsed(job(f"{left},{thermal}=1000,2000,(20%He[{h}]),(80%Ar[{ar}]);"), 0)
            expected_energy = .2*h + .8*ar
            assert fixed["input"]["component_energy_override"]["effective_value"] == expected_energy
            assert [pt["value"] for pt in fixed["points"]] == list(coords)
            assert all(pt["result"][key] == 1000*expected_energy for pt in fixed["points"])
            incomplete = full.replace(f"Ar[{ar}]", "Ar")
            partial = parsed(job(f"{left},{right},{incomplete};"), 0)
            assert "component_energy_override" not in partial["input"]
            assert [pt["result"] for pt in partial["points"]] == [pt["result"] for pt in pts]

    # A missing element in one composition changes the automatic species list.
    spec = "P=.1,.2,T=1000,1500"
    pure_series = parsed(job(f"<Noion>{spec},(N0%He),(N1%Ar),N0=100,0,N1=0,100;"), 0)
    assert len(pure_series["points"]) == 8
    for i, point in enumerate(pure_series["points"]):
        symbol = "He" if i < 4 else "Ar"
        p = (.1, .2)[(i % 4)//2]
        t = (1000, 1500)[i % 2]
        fixed = parsed(job(f"<Noion>P={p},T={t},(100%{symbol});"), 0)["points"][0]
        assert point["parameters"] == {"P": p, "T": t}
        assert point["candidates"] == fixed["candidates"] == [symbol]
        assert point["result"] == fixed["result"]
    missing_mix = parsed(job(f"<Noion>{spec},(N0%He),(N1%Ar),N0=0,50,N1=0,50;"), 3)
    assert [point["status"] for point in missing_mix["points"]] == ["error"]*4 + ["ok"]*4
    for i, point in enumerate(missing_mix["points"]):
        assert point["parameters"] == pure_series["points"][i]["parameters"]
        assert point["composition"]["variables"] == ({"N0": 0, "N1": 0} if i < 4 else {"N0": 50, "N1": 50})
    too_many="<Noion>P=.1,T="+','.join(str(1000+i) for i in range(13))+",(N0%N2),N0="+','.join(['1']*20)+";"
    assert job(too_many,"--candidates","N2").returncode==2
    limit256="<Noion>P=.1,T="+','.join(str(1000+i) for i in range(16))+",(N0%N2),N0="+','.join(['1']*16)+";"
    assert len(parsed(job(limit256,"--candidates","N2"),0)["points"])==256
    assert composition["input"]["composition_varies_by_point"] is True
    assert [p["composition"]["variables"] for p in composition["points"]] == [{"N0":75,"N9":25},{"N0":50,"N9":50}]
    for point, a, b in zip(composition["points"], (75,50), (25,50)):
        single = parsed(job(f"<Noion>P=.1,T=2000,({a}%N2),({b}%O2);", "--candidates", "N2,O2"), 0)["points"][0]
        assert point["parameter"] is None and point["value"] is None
        assert point["composition"]["percentage_sum"] == a+b
        assert point["result"]["species"] == single["result"]["species"]
    hp = parsed(job("<Noion>P=.1,I=0,(N1%N2[1000]),(N2%O2[2000]),N1=75,50,N2=25,50;", "--candidates", "N2,O2", "--t-min", "300", "--t-max", "4000"), 0)
    assert [p["composition"]["energy_kJ_kg"] for p in hp["points"]] == [1250,1500]
    for point, a, b in zip(hp["points"], (75,50), (25,50)):
        single = parsed(job(f"<Noion>P=.1,I=0,({a}%N2[1000]),({b}%O2[2000]);", "--candidates", "N2,O2", "--t-min", "300", "--t-max", "4000"),0)["points"][0]
        assert abs(point["result"]["tp_result"]["temperature_K"]-single["result"]["tp_result"]["temperature_K"]) < 1e-8
    auto_hp=parsed(job("<Noion>P=.1,I=0,(N1%N2[1000]),(N2%O2[2000]),N1=75,50,N2=25,50;", "--t-min", "1000", "--t-max", "2000"),0)
    for point,a,b in zip(auto_hp["points"],(75,50),(25,50)):
        single=parsed(job(f"<Noion>P=.1,I=0,({a}%N2[1000]),({b}%O2[2000]);", "--t-min", "1000", "--t-max", "2000"),0)["points"][0]
        assert point["candidates"]==single["candidates"]
        assert abs(point["result"]["tp_result"]["temperature_K"]-single["result"]["tp_result"]["temperature_K"])<1e-8
    uv = parsed(job("<Noion>V=1,U=0,(N1%N2[1000]),(N2%O2[2000]),N1=75,50,N2=25,50;", "--candidates", "N2,O2", "--t-min", "300", "--t-max", "4000"),0)
    assert [p["composition"]["energy_kJ_kg"] for p in uv["points"]] == [1250,1500]
    for point, a, b in zip(uv["points"], (75,50), (25,50)):
        single = parsed(job(f"<Noion>V=1,U=0,({a}%N2[1000]),({b}%O2[2000]);", "--candidates", "N2,O2", "--t-min", "300", "--t-max", "4000"),0)["points"][0]
        assert point["result"] == single["result"]
    auto_uv=parsed(job("<Noion>V=1,U=0,(N1%N2[1000]),(N2%O2[2000]),N1=75,50,N2=25,50;", "--t-min", "1000", "--t-max", "2500"),0)
    for point,a,b in zip(auto_uv["points"],(75,50),(25,50)):
        single=parsed(job(f"<Noion>V=1,U=0,({a}%N2[1000]),({b}%O2[2000]);", "--t-min", "1000", "--t-max", "2500"),0)["points"][0]
        assert point["candidates"]==single["candidates"] and point["result"]==single["result"]
    technical=parsed(job("<Noion<InTE>P=1,I=0,(N1%N2[100]),(N2%O2[200]),N1=75,50,N2=25,50;", "--candidates", "N2,O2", "--t-min", "300", "--t-max", "4000"),0)
    assert all(abs(p["composition"]["energy_kJ_kg"]-expected)<1e-10 for p,expected in zip(technical["points"],(523,627.6)))
    incomplete=parsed(job("<Noion>P=.1,I=1500,(N1%N2[1000]),(N2%O2),N1=100,50,N2=0,50;", "--candidates", "N2,O2", "--t-min", "300", "--t-max", "4000"),0)
    assert [p["composition"]["energy_kJ_kg"] for p in incomplete["points"]] == [1500,1500]
    assert any("incomplete" in warning for warning in incomplete["warnings"])
    incomplete_uv=parsed(job("<Noion>V=1,U=1000,(N1%N2[1000]),(N2%O2),N1=100,50,N2=0,50;", "--candidates", "N2,O2", "--t-min", "300", "--t-max", "4000"),0)
    assert [p["composition"]["energy_kJ_kg"] for p in incomplete_uv["points"]] == [1000,1000]
    assert any("incomplete" in warning for warning in incomplete_uv["warnings"])
    fixed_partial=parsed(job("<Noion>P=.1,T=2000,(N1%N2),(N2%O2),N1=100,50,N2=0,50,FIX=O2-1;", "--candidates", "N2,O2,O"),3)
    assert [p["status"] for p in fixed_partial["points"]] == ["error","ok"]
    assert fixed_partial["points"][0]["composition"]["variables"] == {"N1":100,"N2":0}
    ion=parsed(job("<Ion>P=.1,T=4000,(N1%N2),(N2%O2),N1=75,50,N2=25,50,FIX=+1*O-.001,e--.001,DEL=-1*O;"),0)
    assert len(ion["points"]) == 2
    for point in ion["points"]:
        amounts={x["name"]:x["amount_mol"] for x in point["result"]["species"]}
        assert amounts["O+"] == .001 and amounts["e-"] == .001 and "O-" not in point["candidates"]
        assert abs(point["result"]["charge_residual_mol"]) < 1e-9
    partial = parsed(job("<Noion>P=.1,T=2000,(N1%N2),(N2%O2),N1=0,50,N2=0,50;", "--candidates", "N2,O2"),3)
    assert [p["status"] for p in partial["points"]] == ["error","ok"]
    assert partial["points"][0]["composition"]["variables"] == {"N1":0,"N2":0}
    assert partial["points"][0]["composition"]["element_moles"] is None
    overflow=parsed(job("<Noion>P=.1,T=2000,(N1%N2),(N2%O2),(N3%H2),N1=1e308,N2=1e308,N3=40;"),3)
    over=overflow["points"][0]["composition"]
    assert over["percentage_sum"] is None and [c["original_percent"] for c in over["components"]] == [1e308,1e308,40]
    trace_feed="<Noion>P=.1,T=2000,(99.99%Ar),(.01%H2O),"
    trace_rows=parsed(job(trace_feed+"(N0%O2),N0=1e-15,2e-15;"),0)["points"]
    assert len(trace_rows)==2
    for i,point in enumerate(trace_rows,1):
        single=parsed(job(trace_feed+f"({i}e-15%O2);"),0)["points"][0]
        assert point["composition"]["percentage_sum"] is None
        assert point["composition"]["components"][-1]["normalized_percent"]>0
        assert point["candidates"]==single["candidates"] and point["result"]==single["result"]
    lost=parsed(job("<Noion>P=.1,T=2000,(N1%N2),(N2%O2),(N3%H2),N1=1e30,N2=1,N3=40;"),3)
    assert lost["points"][0]["composition"]["percentage_sum"] is None
    assert [c["original_percent"] for c in lost["points"][0]["composition"]["components"]] == [1e30,1,40]
    overflow_report=job("<Noion>P=.1,T=2000,(N1%N2),(N2%O2),(N3%H2),N1=1e308,N2=1e308,N3=40;", "--dos-output")
    assert overflow_report.returncode == 3 and "Сумма исходных долей: недоступно" in overflow_report.stdout.decode("utf-8")
    zero = parsed(job("<Noion>P=.1,T=2000,(N1%N2),(N2%O2),N1=0,50,N2=50,0;", "--candidates", "N2,O2"),0)
    assert all(p["status"] == "ok" for p in zero["points"])
    same = parsed(job("<Noion>P=.1,T=2000,(N1%N2),(N1%O2),N1=25,50;", "--candidates", "N2,O2"),0)
    assert [p["composition"]["percentage_sum"] for p in same["points"]] == [50,100]
    split_n=parsed(job("<Noion>P=.1,T=2000,(N1%N2),N1=1,2,N1=3,4;"),0)
    assert [p["composition"]["variables"]["N1"] for p in split_n["points"]]==[1,2,3,4]
    assert split_n["points"]==parsed(job("<Noion>P=.1,T=2000,(N1%N2),N1=1,2,3,4;"),0)["points"]
    # A numeric list after [element] changes one scalar. Only the explicit
    # state axes vary, both in List and in Step mode.
    for mode, axes in (("<Noion>", "P=.1,T=1000,1500,2000"),
                       ("<Ion<Step>", "V=1,T=1000,500,2000")):
        scalar = parsed(job(f"{mode}{axes},[He]=3,[Ar]=2;"), 0)
        amounts = parsed(job(f"{mode}[He]=0,1,2,3,{axes},[Ar]=4,2;"), 0)
        assert len(amounts["points"]) == 3 and amounts["points"] == scalar["points"]
        assert amounts["input"]["element_moles"] == scalar["input"]["element_moles"]
        assert sum("последнее число" in w for w in amounts["warnings"]) == 2
    # Noion already removes Ar+. DEL must still resolve and report it,
    # without changing the mixtures, coordinates or neutral products.
    ar_grid = "<Noion>P=.1,.2,T=1000,1500,(N0%He),(80%Ar),N0=20,50"
    ar_exclusion = [{"input":"+1*Ar", "resolved":"Ar+"}]
    for spec, count in (("<Noion>P=.1,T=1000,[He]=1,[Ar]=1", 1), (ar_grid, 8),
                        ("<Noion<Step>V=1,T=1000,1,1256,(N0%He),(80%Ar),N0=20,50", 514)):
        control = parsed(job(spec+";"), 0)
        excluded = parsed(job(spec+",DEL=+1*Ar;"), 0)
        assert excluded["excluded_species"] == ar_exclusion
        assert len(excluded["points"]) == count and excluded["points"] == control["points"]
        assert all({s["name"] for s in p["result"]["species"]} == {"Ar","He"} for p in excluded["points"])
        for alias in ("e-", "эл.газ"):
            no_e = parsed(job(spec+",DEL="+alias+";"), 0)
            assert no_e["excluded_species"] == [{"input":alias, "resolved":"e-"}]
            assert no_e["points"] == control["points"]
    for duplicate in ("e-,ЭЛ.ГАЗ", "эл.газ,e-"):
        once = parsed(job(ar_grid+",DEL="+duplicate.split(",")[0]+";"), 0)
        twice = parsed(job(ar_grid+",DEL="+duplicate+";"), 0)
        assert twice["points"] == once["points"] and twice["excluded_species"] == once["excluded_species"]
        assert any("Повтор DEL=" in w for w in twice["warnings"])
    fixed_base="<Noion>P=.1,T=3000,[H]=2,[O]=1,FIX=H-.1,"
    once=parsed(job(fixed_base+"O-.3;"),0)
    twice=parsed(job(fixed_base+"H01-.2,O-.3;"),0)
    assert twice["points"]==once["points"] and twice["fixed_species"]==once["fixed_species"]
    assert any("Повтор FIX=H01" in w for w in twice["warnings"])
    assert "Повтор FIX=H01" in job(fixed_base+"H01-.2,O-.3;","--dos-output").stdout.decode("utf8")
    # A name with repeated element symbols may refer to a different
    # product. Suggest the indexed spelling without changing the product.
    for repeated, formula in (("H1H", "H2"), ("O1O", "O2"), ("H1H1O", "H2O")):
        for operation, suffix in (("DEL", ""), ("FIX", "-.1")):
            prefix = f"<Noion>P=.1,T=3000,(80%{formula}),(20%Ar),{operation}="
            bad = job(prefix + repeated + suffix + ";")
            assert bad.returncode == 2 and not bad.stdout
            message = bad.stderr.decode("utf-8")
            assert f"{operation} species is unavailable: {repeated}" in message
            assert f"проверьте запись {formula} " in message
            assert job(prefix + formula + suffix + ";").returncode in (0, 3)
    # Xe2 is absent in NASA. Do not silently drop a misspelled DEL as
    # an unknown neutral gas. The indexed spelling still uses that rule.
    for field in ("DEL=XeXe","FIX=XeXe-.1"):
        bad=job("<Noion>P=.1,T=1500,(100%Xe),"+field+";")
        message=bad.stderr.decode("utf-8")
        assert bad.returncode==2 and not bad.stdout and "проверьте запись Xe2 " in message
        assert "нет газа с таким составом" in message
    xe2=parsed(job("<Noion>P=.1,T=1500,(100%Xe),DEL=Xe2;"),3)
    assert xe2["points"][0]["status"]=="ok"
    assert any("DEL=Xe2 пропущено" in w for w in xe2["warnings"])
    nonadjacent = job("<Noion>P=.1,T=3000,(100%H2O),DEL=H1O1H;")
    assert nonadjacent.returncode == 2 and "проверьте запись" not in nonadjacent.stderr.decode("utf-8")
    ion_spec = "<Ion>P=.1,T=9000,[He]=1,[Ar]=1"
    assert "Ar+" in parsed(job(ion_spec+";"),0)["points"][0]["candidates"]
    ion_del = parsed(job(ion_spec+",DEL=+1*Ar;"),0)
    assert ion_del["excluded_species"] == ar_exclusion
    assert set(ion_del["points"][0]["candidates"]) == {"Ar","He","He+","e-"}
    no_exclusion = parsed(job(ar_grid+";"),0)
    for feed in ("[Ar]=1,(100%Ar)", "(40%Ar),(60%Ar)"):
        source = "<Noion>P=.1,.2,T=1000,1200,"+feed
        reference = parsed(job(source+";"), 0)
        skipped = parsed(job(source+",DEL=+2*Ar;"), 0)
        assert skipped["points"] == reference["points"] and skipped["excluded_species"] == []
        assert skipped["warnings"] == reference["warnings"]
    for unknown in ("+1*Ar99", "+2*Ar", "-3*O"):
        skipped = parsed(job(ar_grid+",DEL="+unknown+";"),0)
        assert skipped["excluded_species"] == [] and skipped["warnings"] == no_exclusion["warnings"]
        assert skipped["points"] == no_exclusion["points"]
    # Missing atomic masses must not prevent a directory lookup for an
    # ignored gas. Unknown ions under Noion are silent, unknown gases warn.
    mole_grid = "P=.1,T=1000,[He]=N0,[Ar]=1,N0=0,1"
    for source in (mole_grid, "V=1,T=1000,(N0%He),(80%Ar),N0=20,50"):
        base = parsed(job("<Noion>"+source+";"), 0)
        for text in (source+",DEL=+2*Ru", "DEL=+2*Ru,"+source):
            skipped = parsed(job("<Noion>"+text+";"), 0)
            assert skipped["points"] == base["points"] and skipped["warnings"] == base["warnings"]
            assert skipped["excluded_species"] == []
        for mode in ("<Noion>", "<Ion>"):
            reference = parsed(job(mode+source+",DEL=+1*He;"), 0)
            mixed = parsed(job(mode+source+",DEL=Ru9,+1*He,Tc2;"), 0)
            assert mixed["points"] == reference["points"]
            assert mixed["excluded_species"] == [{"input":"+1*He", "resolved":"He+"}]
            for name in ("Ru9", "Tc2"):
                assert sum("DEL="+name in w for w in mixed["warnings"]) == 1
    fuel = "<Noion>P=.1,T=1600,FUEL=(H2),OX=(O2),ALPHA=1,2"
    assert parsed(job(fuel+",DEL=+2*Ru,Ru9;"), 0)["points"] == parsed(job(fuel+";"), 0)["points"]
    series = parsed(job("<Noion>DEL=Ru9,P=.1,T=1000,(N0%Ru),(100%Ar),N0=0,1,0;"), 3)
    assert [p["status"] for p in series["points"]] == ["ok", "error", "ok"]
    assert "Atomic mass unavailable for Ru" in series["points"][1]["error"]
    # A missing unit index can refer to an entirely different element.
    # Suggest a spelling, but require the caller to choose the composition.
    for field,hint in (("(100%NaNO3)", "NaN1O3"), ("(100%LiNO3)", "LiN1O3"),
                       ("FUEL=(H2),OX=(NO2),ALPHA=1", "N1O2"), ("[N]=1,[O]=1,FIX=NO-.1", "N1O"),
                       ("[N]=1,[O]=1,DEL=K*NO2", "N1O2"), ("(100%NaOH)", "NaO1H"),
                       ("(100%KOH)", "K1O1H"), ("(100%Na2SO4)", "Na2S1O4")):
        bad = job("<Noion>P=.1,T=1000,"+field+";")
        assert bad.returncode==2 and hint.encode() in bad.stderr, (field,bad.stderr)
    nitrate = parsed(job("<Noion>P=.1,T=1000,(N0%NaNO3),(100%Ar),N0=0,1,0;"),3)
    assert [p["status"] for p in nitrate["points"]]==["ok","error","ok"]
    assert "NaN1O3" in nitrate["points"][1]["error"]
    assert b"N1O" not in job("<Noion>P=.1,T=1000,[No]=1;").stderr
    assert job("<Noion>P=.1,T=1000,(100%NaN1O3);").returncode==0
    assert series["points"][0]["result"] == series["points"][2]["result"]
    for invalid in ("DEL=+2*Xx", "DEL=Ru0", "DEL=+2*Ru0", "DEL=Ru1e999", "DEL=Ru2Ar1e308",
                    "DEL=Ar1e308", "DEL=+0*Ru", "DEL=K*Ru", "FIX=Ru-.1"):
        assert job("<Noion>"+mole_grid+","+invalid+";").returncode == 2
    assert job("<Ion>"+mole_grid+",DEL=+1*Ru;").returncode == 2
    mixed = parsed(job(ar_grid+",DEL=+2*Ar,+1*Ar,-1*Ar99,e-;"),0)
    assert mixed["excluded_species"] == ar_exclusion + [{"input":"e-", "resolved":"e-"}]
    assert mixed["points"] == no_exclusion["points"]
    for mode in ("<Noion>", "<Ion>"):
        source = ar_grid.replace("<Noion>", mode)
        ref = parsed(job(source+",DEL=+1*Ar;"),0)
        gas = parsed(job(source+",DEL=Ar99,+1*Ar,He2,;"),0)
        assert gas["points"] == ref["points"] and gas["excluded_species"] == ar_exclusion
        for ignored in ("Ar99","He2"):
            assert sum("DEL="+ignored in w for w in gas["warnings"]) == 1
    for bad in (ar_grid+",DEL=+0*Ar;", ion_spec+",DEL=+2*Ar;",
                ion_spec+",FIX=+2*Ar-.1;"):
        bad_result=job(bad)
        assert bad_result.returncode == 2 and not bad_result.stdout and bad_result.stderr

    # Constraints apply to every N mixture and each combination of axes.
    # With Ar excluded its positive ion is still an allowed product.
    series = "(N0%He),(N1%Ar),N0=20,50,N1=80,50"
    for axis, values in (("P", ".1,.2"), ("V", "1,2")):
        spec = f"{axis}={values},T=1000,1500"
        ion = parsed(job(f"<Ion>{spec},{series},DEL=Ar;"), 0)
        assert len(ion["points"]) == 8
        for i, point in enumerate(ion["points"]):
            assert point["composition"]["variables"]["N0"] == (20, 50)[i//4]
            assert point["status"] == "ok" and "Ar" not in point["candidates"]
            n = {s["name"]:s["amount_mol"] for s in point["result"]["species"]}
            assert "Ar" not in n and abs(n["Ar+"]-point["composition"]["element_moles"]["Ar"]) < 1e-8
        # With no ions, removing Ar leaves no way to satisfy mass balance.
        neutral = parsed(job(f"<Noion>{spec if axis=='V' else 'P=.1,.2,I=1000,1500'},{series},DEL=Ar;"), 3)
        assert neutral["status"] == "failed" and len(neutral["points"]) == 8
        assert all(pt["status"] == "error" and "result" not in pt for pt in neutral["points"])
    fixed_grid = parsed(job(f"<Ion>V=1,2,U=1000,1500,{series},FIX=He-.1;"), 3)
    assert len(fixed_grid["points"]) == 8 and fixed_grid["fixed_species"][0]["resolved"] == "He"
    assert all(pt["status"] == "error" and "result" not in pt for pt in fixed_grid["points"])
    # Moles and mass percentages are different ways to specify an N series.
    # Compare every row with an ordinary single feed, including normalization.
    mole_grid = "<Noion>V=1,T=1000,2000,[He]=N0,[Ar]=N1,N0=1,2,N1=1,1;"
    mole_doc = parsed(job(mole_grid), 0)
    assert len(mole_doc["points"]) == 4
    for i, point in enumerate(mole_doc["points"]):
        x = i // 2 + 1
        reference = parsed(job(f"<Noion>V=1,T={1000*(1+i%2)},[He]={x},[Ar]=1;"), 0)
        assert point["composition"]["variables"] == {"N0": x, "N1": 1}
        assert point["composition"]["variable_unit"] == "mol"
        assert point["composition"]["percentage_sum"] is None
        assert point["result"] == reference["points"][0]["result"]
    # Each nozzle expansion uses the current row's elements, including when
    # an element disappears and later returns in a mixture.
    nozzle_moles = "[He]=N0,[Ar]=N1,N0=0,1,1,N1=1,0,1;"
    nozzle_gases = "\nHe,300,6000,35,5,0,0,0,0,0,0;\nAr,300,6000,40,5,0,0,0,0,0,0;\n"
    nozzle_ions = "+1*Ar,300,6000,35,5,0,0,0,0,0,50000;\n+1*He,300,6000,35,5,0,0,0,0,0,55000;\n"
    for inlet, table, nozzle_bounds in (
        ("<Noion>P=.2,I=1800,PA=.1,", "", ("--t-min","300","--t-max","4000")),
        ("<Ion>P=.2,T=2500,FOTH=1.2,", "", ()),
        ("<Noion<Inbibl>P=.2,T=2500,DOTH=1.1,", nozzle_gases+"ENDEND", ()),
        ("<Ion<Incomp>P=.2,T=2500,PA=.1,", nozzle_gases+nozzle_ions+"ENDEND", ()),
    ):
        code = 3 if table else 0
        points = parsed(job(inlet+nozzle_moles+table,*nozzle_bounds),code)["points"]
        assert len(points) == 3
        for point, feed in zip(points, ("[Ar]=1;", "[He]=1;", "[He]=1,[Ar]=1;")):
            single = parsed(job(inlet+feed+table,*nozzle_bounds),code)["points"][0]
            assert point["status"] == "ok" and point["composition"]["variable_unit"] == "mol"
            assert point["candidates"] == single["candidates"] and point["result"] == single["result"]
            assert point["nozzle"]["sections"] == single["nozzle"]["sections"]
        gap = nozzle_moles.replace("N0=0,1,1", "N0=0,0,1")
        recovered = parsed(job(inlet+gap+table,*nozzle_bounds),3)["points"]
        assert [p["status"] for p in recovered] == ["ok", "error", "ok"]
        assert recovered[2]["result"] == points[2]["result"]
        assert recovered[2]["nozzle"]["sections"] == points[2]["nozzle"]["sections"]
    # A one-component MX is a pure condensate. At fixed volume the
    # saturated vapor must match a feed without the solution directive.
    for charge in ("Ion","Noion"):
        for exclude in ("",",DEL=Na2"):
            pure=f"<{charge}>V=.01,T=1000,1200,[Na]=1{exclude}"
            plain=parsed(job(pure+";"),0)
            mx_only=parsed(job(pure+",MX1=K*K,K*Na;"),0)
            for original,point in zip(plain["points"],mx_only["points"]):
                ref=original["result"]
                state=point["result"]
                assert abs(state["pressure_Pa"]/ref["pressure_Pa"]-1)<1e-8
                n={x["name"]:x["amount_mol"] for x in ref["species"]}
                grouped=[x for x in state["species"] if x.get("solution_group")=="MX1"]
                assert len(grouped)==1 and grouped[0]["name"]=="Na(L)" and grouped[0]["amount_mol"]>40
                for item in state["species"]:
                    assert abs(item["amount_mol"]-n[item["name"]])<1e-8
    # Phase selection uses the normalized moles of each row. A zero K
    # row must not reject the entire series when K is fixed in the gas.
    for header,mx in (("<Noion>",",MX1=K*K,K*Na"),("<Noion<NoSol>","")):
        for fix in ("",",FIX=K-.001"):
            source=header+"P=.1,T=1000,1200,[K]=N0,[Na]=1,N0=1,0,1"+mx+fix+";"
            by_moles=parsed(job(source),3 if fix else 0)
            assert len(by_moles["points"])==6
            for i,point in enumerate(by_moles["points"]):
                k=(1,0,1)[i//2]
                assert point["composition"]["variable_unit"]=="mol"
                assert point["composition"]["variables"]=={"N0":k}
                if k==0 and fix:
                    assert point["status"]=="error" and "FIX" in point["error"]
                    continue
                single=header+f"P=.1,T={1000+200*(i%2)},"+("[K]=1," if k else "")+"[Na]=1"+mx+fix+";"
                ref=parsed(job(single),0)["points"][0]
                assert point["status"]=="ok" and point["result"]==ref["result"]
        mixed=job(header+"P=.1,T=1000,[K]=N0,(100%Na),N0=1,2"+mx+";")
        assert mixed.returncode==2 and "один способ" in mixed.stderr.decode("utf8")
    printed = job(mole_grid, "--dos-output").stdout.decode("utf8")
    assert "моль" in printed and "доли нормированы" not in printed
    for short in ("(N1%N2),(N2%O2)", "[N]=N1,[O]=N2"):
        doc = parsed(job(f"<Noion>P=.1,T=2000,{short},N1=1,2,N2=3;"), 0)
        assert len(doc["points"]) == 1
        assert doc["points"][0]["composition"]["variables"] == {"N1": 1, "N2": 3}
        assert any("N1" in w and "N2" in w and "пропущены" in w for w in doc["warnings"])
    invalid_compositions = [
        "<Noion>P=.1,T=2000,[He]=N0,[Ar]=N1,N0=1;",
        "<Noion>P=.1,T=2000,[He]=N0,(100%Ar),N0=1,2;",
        "<Noion>P=.1,T=2000,[He]=N0,(N1%Ar),N0=1,2,N1=50,40;",
        "<Noion>P=.1,T=2000,[He]=N10,N1=1;",
        "<Noion>P=.1,T=1000,[He]=1,-2,3,[Ar]=1;",
        "<Noion>P=.1,T=1000,[He]=2,0,[Ar]=1;",
        "<Noion>P=.1,T=1000,[He]=1,2,[Ar]=1,[He]=3;",
        "<Noion>P=.1,T=1000,[He]=2,1e999,[Ar]=1;",
        "<Noion>P=.1,T=1000,[He]=2,,3,[Ar]=1;",
        "<Noion>P=.1,T=2000,(N1%N2);",
        "<Noion>P=.1,T=2000,(N1%N2),N1=1,2,N1=3,-4;",
        "<Noion>P=.1,T=2000,(N1%N2),N1=1,2,N2=3,4;",
        "<Noion>P=.1,T=2000,(N10%N2),N1=1;",
        "<Noion>P=.1,T=2000,(N1%N2),N1=" + ",".join(["1"]*21) + ";",
    ]
    for text in invalid_compositions:
        bad=job(text)
        assert bad.returncode == 2 and not bad.stdout and bad.stderr, (text,bad.stderr)
    twenty=parsed(job("<Noion>P=.1,T=2000,(N1%N2),N1=" + ",".join(["1"]*20) + ";", "--candidates", "N2"),0)
    assert len(twenty["points"]) == 20
    ordinary=parsed(job("<Noion>P=.1,T=2000,(100%N2);", "--candidates", "N2"),0)
    assert "composition" not in ordinary["points"][0] and "composition_varies_by_point" not in ordinary["input"]

    # Singleton N inputs define one constant composition across all state points.
    candidates = ("--candidates", "N2,O2")
    n_mix = "(N1%N2),(N2%O2),N1=75,N2=25"
    literal_mix = "(75%N2),(25%O2)"
    one_n=parsed(job("<Noion>P=.1,T=1000,"+n_mix+";",*candidates),0)
    assert one_n["input"]["composition_varies_by_point"] is False
    repeated_n=parsed(job("<Noion>P=.1,T=1000,(N1%N2),(N2%O2),N1=75,75,N2=25,25;",*candidates),0)
    assert repeated_n["input"]["composition_varies_by_point"] is True
    state_cases = [
        ("<Noion<Step>P=.1,T=1000,100,1200,", ""),
        ("<Noion>T=1000,1200,P=.1,.2,", ""),
        ("<Noion<InTE>P=1,2,T=1000,1200,", ""),
    ]
    for prefix, _ in state_cases:
        a=parsed(job(prefix+n_mix+";",*candidates),0)
        b=parsed(job(prefix+literal_mix+";",*candidates),0)
        assert a["input"]["composition_varies_by_point"] is False
        assert len(a["points"])==len(b["points"])
        for left,right in zip(a["points"],b["points"]):
            assert left["status"]=="ok" and left["result"]==right["result"]
            assert left["parameter"]==right["parameter"] and left["value"]==right["value"]
            assert left.get("parameters")==right.get("parameters")
            assert left["composition"]["variables"]=={"N1":75,"N2":25}
            assert [x["normalized_percent"] for x in left["composition"]["components"]]==[75,25]
            state=left["result"]
            single=parsed(job(f'<Noion>P={state["pressure_Pa"]/1e6:.17g},T={state["temperature_K"]:.17g},'+literal_mix+";",*candidates),0)["points"][0]["result"]
            assert abs(state["temperature_K"]-single["temperature_K"])<1e-8
            for x,y in zip(state["species"],single["species"]):
                assert x["name"]==y["name"] and abs(x["amount_mol"]-y["amount_mol"])<1e-10
    partial_state=parsed(job("<Noion>P=.1,T=180,300,"+n_mix+";",*candidates),3)
    assert [point["status"] for point in partial_state["points"]]==["error","ok"]
    assert [point["value"] for point in partial_state["points"]]==[180,300]
    assert all(point["composition"]["variables"]=={"N1":75,"N2":25} for point in partial_state["points"])
    bad_mix=parsed(job("<Noion>P=.1,T=300,400,(N1%N2),N1=0;",*candidates),3)
    assert len(bad_mix["points"])==2 and all(point["status"]=="error" for point in bad_mix["points"])
    assert [point["value"] for point in bad_mix["points"]]==[300,400]
    for pair in (("I=1000,1500,P=.1", "enthalpy"), ("U=1000,1500,V=1", "internal_energy")):
        prefix, energy_type = pair
        opts = (*candidates,"--t-min","300","--t-max","4000")
        a=parsed(job("<Noion>"+prefix+","+n_mix+";",*opts),0)
        b=parsed(job("<Noion>"+prefix+","+literal_mix+";",*opts),0)
        assert [p["composition"]["energy_kJ_kg"] for p in a["points"]]==[1000,1500]
        assert all(p["composition"]["energy_type"]==energy_type for p in a["points"])
        assert [p["result"] for p in a["points"]]==[p["result"] for p in b["points"]]
        for point, energy in zip(a["points"], (1000,1500)):
            single_state = f"P=.1,I={energy}" if energy_type=="enthalpy" else f"V=1,U={energy}"
            single=parsed(job("<Noion>"+single_state+","+literal_mix+";",*opts),0)["points"][0]
            assert point["result"]==single["result"]
    for base, axis in (("P=.1,I=1000,1e9", "I"), ("V=1,U=1000,1e9", "U")):
        source="<Noion>"+base+","+n_mix+";"
        opts=(*candidates,"--t-min","300","--t-max","4000")
        partial_energy=parsed(job(source,*opts),3)
        assert [p["status"] for p in partial_energy["points"]]==["ok","error"]
        assert [p["composition"]["energy_kJ_kg"] for p in partial_energy["points"]]==[1000,1e9]
        report=job(source,*opts,"--dos-output")
        assert report.returncode==3
        text=report.stdout.decode("utf-8")
        assert f"{axis}, кДж/кг = 1000" in text and f"{axis}, кДж/кг = 1000000000" in text
    for prefix in ("P=.1,I=1000,1500", "V=1,U=1000,1500"):
        override_input=prefix+",(N1%N2[1000]),(N2%O2[2000]),N1=75,N2=25;"
        overridden=parsed(job("<Noion>"+override_input,*candidates,*bounds),0)
        assert len(overridden["points"])==1 and overridden["points"][0]["composition"]["energy_kJ_kg"]==1250
        assert overridden["input"]["component_energy_override"]["requested_values"]==[1000,1500]
        automatic=parsed(job("<Ion>"+override_input),0)
        assert len(automatic["points"])==1 and automatic["points"][0]["composition"]["energy_kJ_kg"]==1250
        assert automatic["input"]["component_energy_override"]==overridden["input"]["component_energy_override"]
        missing_electron=parsed(job("<Ion>"+override_input,*candidates),3)
        assert "requires candidate e-" in missing_electron["points"][0]["error"]
    h_series=parsed(job("<Noion>P=.1,.2,I=0,(N1%N2[1000]),(N2%O2[2000]),N1=75,N2=25;",*candidates,"--t-min","300","--t-max","4000"),0)
    assert [p["composition"]["energy_kJ_kg"] for p in h_series["points"]]==[1250,1250]
    u_series=parsed(job("<Noion>V=1,2,U=0,(N1%N2[1000]),(N2%O2[2000]),N1=75,N2=25;",*candidates,"--t-min","300","--t-max","4000"),0)
    assert [p["composition"]["energy_kJ_kg"] for p in u_series["points"]]==[1250,1250]
    # A one-value Step does not create an extra axis for N or ALPHA.
    n_step=parsed(job("<Noion<Step>P=.1,T=300,100,300,(N1%N2),(N2%O2),N1=0,50,N2=0,50;",*candidates),3)
    assert [p["status"] for p in n_step["points"]]==["error","ok"]
    assert all(p["parameter"] is None and p["value"] is None for p in n_step["points"])
    alpha_step=parsed(job("<Noion<Step>P=.1,T=2500,100,2500,FUEL=(H2),OX=(O2),ALPHA=.5,1;","--candidates","H2,O2,H2O,H,O,OH"),0)
    alpha_list=parsed(job("<Noion>P=.1,T=2500,FUEL=(H2),OX=(O2),ALPHA=.5,1;","--candidates","H2,O2,H2O,H,O,OH"),0)
    assert alpha_step["points"]==alpha_list["points"]
    assert alpha_list["input"]["composition_varies_by_point"] is True
    for alpha, expected in (("1", False), ("1,1", True)):
        fuel=parsed(job("<Noion>P=.1,T=2500,FUEL=(H2),OX=(O2),ALPHA="+alpha+";","--candidates","H2,O2,H2O,H,O,OH"),0)
        assert fuel["input"]["composition_varies_by_point"] is expected
    n_stepped=parsed(job("<Noion<Step>P=.1,T=300,100,400,(N1%N2),N1=1,2;","--candidates","N2"),0)
    assert [p["value"] for p in n_stepped["points"]]==[300,400,300,400]
    fuel_step_multi=parsed(job("<Noion<Step>P=.1,T=300,100,400,FUEL=(H2),OX=(O2),ALPHA=.5,1;","--candidates","H2,O2"),0)
    assert [p["parameters"] for p in fuel_step_multi["points"]]==[{"ALPHA":.5,"T":300},{"ALPHA":.5,"T":400},{"ALPHA":1,"T":300},{"ALPHA":1,"T":400}]
    ion_candidates=("--candidates","O2,O,O2+,O-")
    charged_src="<Ion>P=.1,.2,T=4000,4200,(N1%O2),N1=100,FIX=+1*O-.001,e--.001;"
    charged_literal="<Ion>P=.1,.2,T=4000,4200,(100%O2),FIX=+1*O-.001,e--.001;"
    charged_n=parsed(job(charged_src,*ion_candidates),0)
    charged_b=parsed(job(charged_literal,*ion_candidates),0)
    assert len(charged_n["points"])==4 and [p["result"] for p in charged_n["points"]]==[p["result"] for p in charged_b["points"]]
    assert all(abs(p["result"]["charge_residual_mol"])<1e-9 and p["composition"]["variables"]=={"N1":100} for p in charged_n["points"])
    max_series=parsed(job("<Noion<Step>P=.1,T=300,1,2299,(N1%N2),N1=100;","--candidates","N2"),0)
    assert len(max_series["points"])==2000
    assert all(p["status"]=="ok" and p["value"]==300+i for i,p in enumerate(max_series["points"]))
    too_many=job("<Noion<Step>P=.1,T=300,1,2300,(N1%N2),N1=100;","--candidates","N2")
    assert too_many.returncode==2 and not too_many.stdout

    # A fully fixed composition has no reactive atoms. Only the charge
    # balance can require an additional species.
    ar_moles=1000/39.948
    all_ar=f"(100%Ar),FIX=+1*Ar-{ar_moles:.17g}"
    for mode,suffix in (("P=.1", "I"), ("V=1", "U")):
        for explicit in (False,True):
            mixture=all_ar+(f",e--{ar_moles:.17g}" if explicit else "")
            state=parsed(job(f"<Ion>{mode},T=2700,{mixture};"),0)["points"][0]
            assert state["candidates"]==([] if explicit else ["e-"])
            result=state["result"]
            assert {a["name"]:a["amount_mol"] for a in result["species"]}=={"Ar+":ar_moles,"e-":ar_moles}
            assert result["charge_residual_mol"]==0 and result["iterations"]==0
            properties=result["properties"]
            pv=properties["ideal_gas_volume_m3"]*result["pressure_Pa"]
            energy=properties["enthalpy_J"]-(pv if suffix=="U" else 0)
            for key,quantity in ((suffix,energy),("S",properties["entropy_J_per_K"])):
                back=parsed(job(f"<Ion>{mode},{key}={quantity/1000:.17g},{mixture};",
                                "--t-min","2600","--t-max","2800"),0)["points"][0]["result"]
                recovered_state=back["tp_result" if mode=="P=.1" else "tv_result"]
                assert abs(recovered_state["temperature_K"]-2700)<.001
                assert recovered_state["species"]==result["species"]
    unbalanced=parsed(job(f"<Ion>P=.1,T=2700,{all_ar},e--25;"),3)
    assert "charge" in unbalanced["points"][0]["error"]
    no_electrons=parsed(job(f"<Ion>P=.1,T=2700,{all_ar},DEL=e-;"),3)
    assert "requires candidate e-" in no_electrons["points"][0]["error"]
    for electron in ("e-", "эл.газ"):
        neutral=f"(100%Ar),FIX=Ar-{ar_moles:.17g},DEL={electron}"
        continued="<Ion>P=.1,T=1000,P=.1,.2,T=1000,1500,"
        points=parsed(job(continued+neutral+";"),0)["points"]
        assert len(points)==4 and points==parsed(job(f"<Ion>P=.1,.2,T=1000,1500,{neutral};"),0)["points"]
        series=neutral.replace("(100%Ar)", "(N0%Ar),(50%Ar),N0=20,50")
        grid=parsed(job(continued+series+";"),0)["points"]
        assert len(grid)==8
        for i,p in enumerate(grid):
            assert p["candidates"]==[] and p["result"]==points[i%4]["result"]
        charged=parsed(job(continued+all_ar+f",DEL={electron};"),3)["points"]
        assert len(charged)==4 and all("requires candidate e-" in p["error"] for p in charged)

    # Argon supplies all the gas. Graphite is the only free phase after DEL.
    remainder="(3.9948%Ar),(96.0052%C),FIX=Ar-1,DEL=C,C2,C3,C4,C5"
    for mode,energy_key,nested in (("P=.1","I","tp_result"),("V=1","U","tv_result")):
        direct=parsed(job(f"<Noion>{mode},T=1100,{remainder};"),0)["points"][0]
        assert direct["candidates"]==["C(gr)"]
        state=direct["result"]
        quantities={x["name"]:x["amount_mol"] for x in state["species"]}
        assert quantities.keys()=={"Ar","C(gr)"} and quantities["Ar"]==1
        assert abs(quantities["C(gr)"]*12.0107-960.052)<1e-9
        props=state["properties"]
        pv=state["pressure_Pa"]*props["ideal_gas_volume_m3"]
        assert abs(pv-8.31446261815324*1100)<1e-7
        if mode=="V=1":
            assert state["volume_model"]=="gas_only_condensed_volume_ignored"
        energy=props["enthalpy_J"]-(pv if energy_key=="U" else 0)
        for key,target in ((energy_key,energy),("S",props["entropy_J_per_K"])):
            recovered=parsed(job(f"<Noion>{mode},{key}={target/1000:.17g},{remainder};",
                                 "--t-min","1050","--t-max","1150"),0)["points"][0]["result"][nested]
            assert abs(recovered["temperature_K"]-1100)<.001
            assert recovered["species"]==state["species"]
    missing=parsed(job(f"<Noion>P=.1,T=1100,{remainder},K*C;"),3)
    assert "No compatible species" in missing["points"][0]["error"]
    charged_remainder=remainder.replace("FIX=Ar","FIX=+1*Ar")+",+1*C,-1*C,+1*C2,-1*C2"
    ionized=parsed(job(f"<Ion>V=1,T=1100,{charged_remainder};"),0)["points"][0]
    assert set(ionized["candidates"])=={"C(gr)","e-"}
    ions={x["name"]:x["amount_mol"] for x in ionized["result"]["species"]}
    assert ions=={"Ar+":1,"e-":1,"C(gr)":quantities["C(gr)"]}
    missing_e=parsed(job(f"<Ion>V=1,T=1100,{charged_remainder},e-;"),3)
    assert "requires candidate e-" in missing_e["points"][0]["error"]

    pure_ne="(100%Ne),FIX=Ne-49.55475056616302"
    for mode,mixture,names,reason in (
            ("Noion",pure_ne,"Ar+,He","Charged candidate"),
            ("Noion",pure_ne,"Ne,Ne","Duplicate candidate"),
            ("Ion",all_ar,"e-,e-","Duplicate candidate")):
        invalid=parsed(job(f"<{mode}>P=.1,T=2700,{mixture};","--candidates",names),3)
        assert reason in invalid["points"][0]["error"]
    ne_state=parsed(job(f"<Noion>V=1,T=650,{pure_ne};"),0)["points"][0]
    assert ne_state["candidates"]==[] and len(ne_state["result"]["species"])==1
    internal=(ne_state["result"]["properties"]["enthalpy_J"]-ne_state["result"]["pressure_Pa"])/1000
    low=parsed(job(f"<Noion>V=1,U={internal:.17g},{pure_ne};"),3)
    roots=[s["result"]["state"] for s in low["segment_analysis"]["points"][0]["segments"] if s["status"]=="root"]
    assert len(roots)==1 and abs(roots[0]["temperature_K"]-650)<.001
    states=[]
    for sequence in ["H-1.4,H2-.2,H2O-.1","H2O-.1,H2-.2,H-1.4"]:
        fixed_h=parsed(job(f"<Noion>P=.1,T=1000,(1.801528%H2O),(98.198472%He),FIX={sequence};"),0)["points"][0]
        assert not any('H' in name and name!='He' for name in fixed_h["candidates"])
        states.append({row["name"]:row["amount_mol"] for row in fixed_h["result"]["species"]})
    assert states[0]==states[1]
    for mixture,gas,n in (("(3.9948%Ar),(96.0052%He),FIX=Ar-1","Ar",1),
                          ("(14.12579%Ne),(85.87421%He),FIX=Ne-7","Ne",7)):
        point=parsed(job(f"<Noion>P=.1,T=1000,{mixture};"),0)["points"][0]
        assert point["candidates"]==["He"]
        assert [x["amount_mol"] for x in point["result"]["species"] if x["name"]==gas]==[n]
    # Independent NASA9 check at 0.1 MPa. Balance the ions at each metal
    # potential, then solve the gas pressure balance capped at saturation.
    # A dilute prescribed carrier must survive both a dry and a wet state.
    for metal,cold,warm,hot,ion_hot in (
        ("Na",2.23352093e-15,39.1225683,42.79611243,42.79609004),
        ("K",2.61306468e-14,24.71571,25.37150536,25.37129376),
        ("Mg",1.53021843e-16,1.33710246e-14,41.12785515,41.12785514),
    ):
        for mode,expected in (("Noion",hot),("Ion",ion_hot)):
            vapor=(f"<{mode}>P=.1,T=1000,1300,1800,(3.9948e-14%Ar),"
                   f"(99.99999999999996%{metal}),FIX=Ar-1e-14;")
            points=parsed(job(vapor),0)["points"]
            assert len(points)==3
            for index,(point,target) in enumerate(zip(points,(cold,warm,expected))):
                amounts={a["name"]:a["amount_mol"] for a in point["result"]["species"]}
                assert amounts["Ar"]==1e-14 and "Ar" not in point["candidates"]
                assert abs(amounts[metal]/target-1)<1e-7
                wet=index==0 or (index==1 and metal=="Mg")
                assert (amounts[metal+"(L)"]>0)==wet
                if mode=="Ion":
                    positive=amounts[metal+"+"]+amounts.get(metal+"2+",0)
                    negative=amounts["e-"]+amounts.get(metal+"-",0)
                    assert positive>0 and abs(negative/positive-1)<1e-8
    # A bulk fixed carrier must keep the original condensed-phase start.
    for mode in ("Noion","Ion"):
        source=f"<{mode}>P=.1,T=500,1000,(99.889515%Ne),(0.110485%C),FIX=Ne-49.5;"
        points=parsed(job(source),0)["points"]
        assert len(points)==2
        for point in points:
            amounts={a["name"]:a["amount_mol"] for a in point["result"]["species"]}
            assert amounts["Ne"]==49.5 and abs(amounts["C(gr)"]-.09198881)<1e-8
    # A fully prescribed trace contributes to the state but is not a
    # free element of the equilibrium system, including in NoSol segments.
    for mode,gas in (("", "He"), ("<NoSol", "Na")):
        trace_feed=f"(3.9948e-13%Ar),(99.9999999999996%{gas}),FIX=Ar-1e-13;"
        for axis,energy,field in (("P=.1","I","tp_result"),("V=1","U","tv_result")):
            prefix=f"<Noion{mode}>{axis},"
            direct=parsed(job(prefix+"T=1200,"+trace_feed),0)["points"][0]
            state=direct["result"]
            h=state["properties"]["enthalpy_J"]
            u=h-state["pressure_Pa"] if energy=="U" else h
            for key,prop in ((energy,u),("S",state["properties"]["entropy_J_per_K"])):
                source=prefix+f"{key}={prop/1000:.17g},"+trace_feed
                point=parsed(job(source),0)["points"][0]
                restored=point["result"][field]
                assert abs(restored["temperature_K"]-1200)<.001
                assert direct["candidates"]==point["candidates"] and "Ar" not in point["candidates"]
                assert [a["amount_mol"] for a in restored["species"] if a["name"]=="Ar"]==[1e-13]
            # Do not silently drop a positive residual below the solver limit.
            bad=prefix+f"{energy}={u/1000:.17g},"+trace_feed.replace("Ar-1e-13","Ar-5e-14")
            assert parsed(job(bad,"--t-min","1000","--t-max","4000"),3)["points"][0]["status"]=="error"
    # The unassigned amount is known before any thermodynamic solver runs.
    for pair in ("P=.1,T=1000","V=1,T=1000","P=.1,I=2000","P=.1,S=5","V=1,U=2000","V=1,S=5"):
        source=f"<Noion>{pair},(3.9948%Ar),(96.0052%He),FIX=Ar-.1;"
        error=parsed(job(source),3)["points"][0]["error"]
        assert "Ar. Остаток 0.9 моль/кг" in error, error
    for target in ("PS=.3","WS=500"):
        prefix=f"<Noion<Shock>P=.1,I=600,V=2.5,{target},"
        source=prefix+"(N0%Ar),(N1%He),N0=7.9896,3.9948,N1=92.0104,96.0052,FIX=Ar-1;"
        bad,good=parsed(job(source),3)["points"]
        assert "Ar. Остаток 1 моль/кг" in bad["error"] and "result" not in bad
        assert good["result"]["tp_result"]["element_residuals_mol"]["Ar"]==0
        # The free Na can be assigned only below the Na(L) table ceiling.
        limited=parsed(job(prefix+"(98%Ar),(2%Na),FIX=Na-.1,DEL=Na2;"),3)["points"][0]
        state=limited["result"]["tp_result"]
        values={a["name"]:a["amount_mol"] for a in state["species"]}
        assert values["Na"]==.1 and abs(values["Na(L)"]-.76995216)<1e-7
        assert abs(state["element_residuals_mol"]["Na"])<1e-10
    # FIX supplies all gas. Only condensed species are left for selection.
    prefix="<Noion<Shock>P=.1,I=600,V=2.5,WS=500,"
    for metal,expected in (("Na",687.67),("K",1055.79)):
        source=prefix+f"(100%{metal}),FIX={metal}-1,DEL={metal}2;"
        point=parsed(job(source),3)["points"][0]
        assert point["status"]=="partial" and point["candidates"]==[metal+"(L)"]
        result=point["result"]
        state=result["tp_result"]
        values={a["name"]:a["amount_mol"] for a in state["species"]}
        assert values[metal]==1 and values[metal+"(L)"]>0
        assert abs(state["element_residuals_mol"][metal])<1e-10
        assert abs(state["temperature_K"]-expected)<.01
        gas_volume=state["properties"]["ideal_gas_volume_m3"]
        pressure=state["pressure_Pa"]
        assert abs(pressure*gas_volume-8.31446261815324*state["temperature_K"])<1e-5
        assert abs(math.sqrt((pressure-1e5)*(2.5-gas_volume))-500)<.001
        assert abs(state["properties"]["enthalpy_J"]-6e5-.5*(pressure-1e5)*(2.5+gas_volume))<.01
        assert any("Объём конденсата" in w for w in point["warnings"])
    series=prefix+"(N0%Ar),(N1%C),N0=7.9896,3.9948,N1=92.0104,96.0052,FIX=Ar-1,DEL=C,C2,C3,C4,C5;"
    bad,good=parsed(job(series),3)["points"]
    assert "Ar. Остаток 1 моль/кг" in bad["error"] and "result" not in bad
    assert good["status"]=="partial" and good["candidates"]==["C(gr)"]
    assert abs(good["result"]["tp_result"]["temperature_K"]-865.95)<.01
    # Empty catalogs fail earlier than incomplete ones. Both must identify
    # the remaining amount, including composition-specific failures.
    for pair in ("P=.1,T=1000","V=1,T=1000","P=.2,T=2000,PA=.1","P=.1,I=2000","V=1,U=2000","P=.1,S=5","V=1,S=5"):
        source=f"<Noion>{pair},(100%Ar),FIX=Ar-.1;"
        response=job(source)
        if "T=" in pair:
            error=parsed(response,3)["points"][0]["error"]
            assert error in job(source,"--dos-output").stdout.decode("utf8")
        else:
            assert response.returncode==2
            error=response.stderr.decode("utf8")
        remaining=float(re.search(r"Остаток после FIX, моль/кг — Ar = ([\d.e+-]+)\.",error)[1])
        assert abs(remaining-(1000/39.948-.1))<1e-12
    grid="<Noion>P=.1,T=1000,(N0%He),(N1%Ar),N0=100,96.0052,N1=0,3.9948,FIX=Ar-1;"
    bad,good=parsed(job(grid),3)["points"]
    assert "Элемент Ar" in bad["error"] and "Не хватает 1 моль/кг" in bad["error"]
    assert good["status"]=="ok" and good["candidates"]==["He"]
    excessive=parsed(job("<Noion>P=.1,T=1000,(3.9948%Ar),(96.0052%He),FIX=Ar-1.000000000000001;"),3)
    error=excessive["points"][0]["error"]
    assert "FIX exceeds" in error and "Элемент Ar" in error
    deficit=float(re.search(r"Не хватает ([\d.e+-]+) моль/кг",error)[1])
    assert 0<deficit<2e-15
    # Manual bounds cross the Mg melting point. There is no common
    # product list even though the cold branch contains a local root.
    local="<Noion>P=.1,I=685.56162268073012,(3.9948%Ar),(96.0052%Mg),FIX=Ar-1,DEL=Mg,Mg2;"
    partial=parsed(job(local,"--t-min","850","--t-max","950"),3)
    assert partial["segment_analysis"]["roots"]==1 and partial["candidates"]==[]
    assert not any("выбраны из доступной базы на весь" in w for w in partial["warnings"])
    for axis in ("P=.1","V=1"):
        mixture="(20.1797%Ne),(79.8203%Mg),FIX=Ne-10"
        result=parsed(job(f"<Noion>{axis},T=1000,{mixture};"),0)["points"][0]["result"]
        entropy=result["properties"]["entropy_J_per_K"]/1000
        report=parsed(job(f"<Noion>{axis},S={entropy:.17g},{mixture};","--t-min","950","--t-max","1050"),0)
        solved=report["points"][0]["result"]["tp_result" if axis=="P=.1" else "tv_result"]
        assert abs(solved["temperature_K"]-1000)<.001
        assert any(row["phase"]=="condensed" and row["amount_mol"]>0 for row in solved["species"])
        assert any(row["name"]=="Ne" and row["amount_mol"]==10 for row in solved["species"])

    # Charged FIX resolves exactly, including carriers outside manual candidates.
    charged = parsed(job("<Ion>P=.1,.2,T=4000,[O]=2,FIX=+1*O-.001,e--.001;", "--candidates", "O2,O,O2+,O-"), 0)
    assert [entry["resolved"] for entry in charged["fixed_species"]] == ["O+", "e-"]
    for point in charged["points"]:
        amounts = {entry["name"]: entry["amount_mol"] for entry in point["result"]["species"]}
        assert amounts["O+"] == .001 and amounts["e-"] == .001
        assert abs(point["result"]["charge_residual_mol"]) < 1e-9
    auto_charged = parsed(job("<Ion>P=.1,T=4000,[O]=2,FIX=+1*O-.001,e--.001;"), 0)
    assert auto_charged["status"] == "complete"
    noion = job("<Noion>P=.1,T=4000,[O]=2,FIX=e--.001;")
    assert noion.returncode == 2 and b"charged FIX" in noion.stderr

    # ASTRA's uppercase CO is cobalt. NASA distinguishes it from C1O.
    cobalt = parsed(job("<Noion>P=.1,T=3000,(100%CO);"), 0)
    assert cobalt["input"]["element_moles"]["Co"] > 0
    assert cobalt["input"]["element_moles"]["C"] == 0 and cobalt["input"]["element_moles"]["O"] == 0
    assert set(cobalt["points"][0]["candidates"])=={"Co","Co(L)"}

    result = job("<Noion>P=.1,I=-13400,[H]=2,[O]=1;", "--candidates", "H2O", "--t-min", "300", "--t-max", "1000")
    obj = parsed(result, 0)
    assert abs(obj["points"][0]["result"]["tp_result"]["temperature_K"] - 310.640096664) < 1e-5
    assert obj["points"][0]["parameter"] is None and obj["points"][0]["value"] is None

    # Ordinary NASA jobs only gain N3 and HN3 when N2 is explicitly
    # excluded. Use the same records for manual and automatic products.
    for mode in ("<Noion>", "<Ion>"):
        base = mode + "P=2,T=800,(100%N2H4)"
        direct = parsed(job(base + ",DEL=N2;"), 0)
        assert direct["thermodynamic_data"]["kind"] == "NASA9_pinned"
        point = direct["points"][0]
        names = point["candidates"]
        assert {"N3", "HN3"} <= set(names) and "N2" not in names
        assert any("N3 и HN3" in w and "DOSBox" in w for w in point["warnings"])
        assert abs(point["result"]["properties"]["enthalpy_J"]/1000 - 1569.296) < .002
        manual = parsed(job(base + ",DEL=N2;", "--candidates", ",".join(names)), 0)
        assert manual["points"][0]["result"] == point["result"]
        for excluded, remaining in (("N3", "HN3"), ("H1N3", "N3")):
            limited = parsed(job(base + ",DEL=" + excluded + ",N02;"), 0)
            products = set(limited["points"][0]["candidates"])
            assert products & {"N2", "N3", "HN3"} == {remaining}
            assert not any("пропущено" in w for w in limited["warnings"])
        fixed = parsed(job(base + ",DEL=N2,FIX=H1N3-.1;"), 0)["points"][0]
        assert next(a["amount_mol"] for a in fixed["result"]["species"] if a["name"]=="HN3") == .1
        normal = parsed(job(base + ";"), 0)["points"][0]
        assert "N2" in normal["candidates"] and not set(normal["candidates"]) & {"N3", "HN3"}
        grid = parsed(job(mode + "V=.1,T=300,6000,6001,800,[N]=1,[H]=N0,N0=0,2,DEL=N2;"), 0)
        assert len(grid["points"]) == 8
        for i, p in enumerate(grid["points"]):
            in_range = p["value"] <= 6000
            assert ("N3" in p["candidates"]) == in_range
            assert ("HN3" in p["candidates"]) == (i>=4 and in_range)
            assert any("DEL=N2" in w and "NASA" in w for w in p.get("warnings", [])) == in_range
        inverse = mode + "P=2,I=1573,(100%N2H4),DEL=N2;"
        hint = parsed(job(inverse), 3)["points"][0]["temperature_hint"]
        assert hint["range_K"] == [700, 1900] and hint["scope"] == "point"
        solved = parsed(job(inverse, "--t-min", "700", "--t-max", "1900"), 0)["points"][0]
        assert abs(solved["result"]["tp_result"]["temperature_K"]-801.48647)<.001

    # Original ASTRA FIX example, with automatic selection and default ions.
    original_fix = parsed(job("P=2,I=1573,(100%N2H4),FIX=N1H3-19.503;"), 0)
    assert original_fix["status"] == "complete" and original_fix["input"]["ionized"]
    assert original_fix["points"][0]["candidates"]
    fixed_nh3 = [s for s in original_fix["points"][0]["result"]["tp_result"]["species"] if s["name"] == "NH3"]
    assert len(fixed_nh3) == 1 and abs(fixed_nh3[0]["amount_mol"] - 19.503) < 1e-12

    # A private catalog applies to every ALPHA and both thermal axes.
    # H2 + alpha/2 O2 is the only composition satisfying these two rows.
    fuel_rows = "\nH2,300,6000,35,5,0,0,0,0,0,0;\nO2,300,6000,35,5,0,0,0,0,0,0;\n"
    fuel_grid = "P=.1,.2,T=1000,2000,FUEL=(H2),OX=(O2),ALPHA=.5,1,2;"
    private_fuel = "<Noion<Inbibl>" + fuel_grid + fuel_rows + "ENDEND"
    private_points = parsed(job(private_fuel),3)["points"]
    assert len(private_points) == 12
    assert parsed(job(private_fuel.replace("Inbibl","Incomp")),3)["points"] == private_points
    for i,point in enumerate(private_points):
        alpha = (.5,1,2)[i//4]
        assert point["parameters"] == {"ALPHA":alpha,"P":(.1,.2)[i//2%2],"T":(1000,2000)[i%2]}
        assert point["status"]=="ok" and set(point["candidates"])=={"H2","O2"}
        moles = {s["name"]:s["amount_mol"] for s in point["result"]["species"]}
        assert abs(2*moles["O2"]/moles["H2"]-alpha)<1e-10
    overlay_fuel = "<Noion<Incomp>" + fuel_grid + fuel_rows + "END"
    added = parsed(job(overlay_fuel),3)["points"]
    assert len(added)==12 and all(p["status"]=="ok" and "H2O" in p["candidates"] for p in added)
    assert all(p["incomp_base"]=="NASA9_pinned" and all(r["active"] for r in p["astra_overlays"]) for p in added)

    # Inverse calculations use the mixture energy and the same closed catalog.
    for state,energy,expected in (("P=.1,I=0","fuel_enthalpy_kJ_kg",(1915.025,2870.503)),
                                  ("V=1,U=0","fuel_internal_energy_kJ_kg",(3178.15,4763.85))):
        source = "<Noion<Inbibl>" + state + ",FUEL=(H2[5000]),OX=(O2[5000]),ALPHA=.5,1;" + fuel_rows + "ENDEND"
        recovered = parsed(job(source,"--t-min","300","--t-max","5999"),3)["points"]
        assert len(recovered)==2
        for point,temp in zip(recovered,expected):
            assert point["status"]=="ok" and abs(point[energy]-5000)<1e-10
            key = "tv_result" if state.startswith("V") else "tp_result"
            assert abs(point["result"][key]["temperature_K"]-temp)<.05

    # Verbatim fuel-keyword abbreviation from the ASTRA manual, §5.4.
    original_fu = "<Prdom>p=2,i=0,ox=(O2[0]),fu=(H2[0]),alpha=1.2;"
    full_fuel = original_fu.replace("fu=", "FUEL=")
    fu_job = parsed(job(original_fu), 0)
    fuel_job = parsed(job(full_fuel), 0)
    assert fu_job["status"] == "complete" and fu_job["points"] == fuel_job["points"]
    assert fu_job["warnings"] == fuel_job["warnings"]
    mixed_case = parsed(job(original_fu.replace("fu=", "Fu=")), 0)
    assert mixed_case["points"] == fu_job["points"]
    for fuel in ("FU","fUe","FUEL"):
        for coefficient in ("AL","alp","AlPh","ALPHA"):
            short=original_fu.replace("fu=",fuel+"=").replace("alpha=",coefficient+"=")
            assert parsed(job(short),0)["points"]==fuel_job["points"]
    for fuel,oxidizer,coefficient in (("FUN","OXIDIZER","ALTERNATE"),("fuelx","oxi","alpx")):
        source=original_fu.replace("fu=",fuel+"=").replace("ox=",oxidizer+"=").replace("alpha=",coefficient+"=")
        alias=parsed(job(source),0)
        assert alias["points"]==fuel_job["points"]
        for key in (fuel,oxidizer,coefficient):
            assert any(key.upper() in w and "по первым двум буквам" in w for w in alias["warnings"])
    for key in ("f", "foo"):
        bad = job(original_fu.replace("fu=", key + "="))
        assert bad.returncode == 2 and not bad.stdout and bad.stderr
    for pair in ("fu=(H2[0]),fuel=(H2[0])", "FUEL=(H2[0]),FU=(H2[0])", "FUE=(H2[0]),FU=(H2[0])"):
        same = parsed(job(f"<Prdom>p=2,i=0,ox=(O2[0]),{pair},alpha=1.2;"),0)
        assert same["points"]==fuel_job["points"] and any("Повтор FUEL" in w for w in same["warnings"])
    same_ox = parsed(job(original_fu.replace("ox=", "ox=(O2[0]),OX=")),0)
    assert same_ox["points"]==fuel_job["points"] and any("Повтор OX" in w for w in same_ox["warnings"])
    repeated = "<Noion<InTE>P=1,T=2500,FU=(H2[-5$1]),FUEL=(h2[-5.0$1.0]),OX=(O2),OX=(o2),AL=.8,1.2;"
    base=parsed(job(repeated.replace(",FUEL=(h2[-5.0$1.0])","").replace(",OX=(o2)","")),0)
    assert parsed(job(repeated),0)["points"]==base["points"]
    output=job(repeated,"--dos-output").stdout.decode("utf8")
    assert "Повтор FUEL" in output and "Повтор OX" in output
    for field,replacement in (("FUEL","C1H4[0]"),("FUEL","H2"),("FUEL","H2[1]"),
                              ("OX","O2[0$0]"),("OX","H2O2[0]")):
        bad=job(original_fu.replace("alpha=",f"{field}=({replacement}),alpha="))
        assert bad.returncode==2 and not bad.stdout and "Повтор "+field in bad.stderr.decode("utf-8")

    def products(point):
        state=point["result"]
        return {s["name"]:s["amount_mol"] for s in state.get("tv_result",state)["species"]}

    # Products are selected from the elements of both formulas, including
    # halogens and metals. Check the same inventory as an explicit feed.
    for fuel,oxidizer,feed,product in (("S","O2","[S]=1,[O]=2","SO2"),
                                        ("H2","F2","[H]=1,[F]=1","HF"),
                                        ("H2","Cl2","[H]=1,[Cl]=1","HCl"),
                                        ("Al","O2","[Al]=2,[O]=3","Al2O3(L)")):
        for first in ("P=.1","V=1"):
            start=f"<Noion>{first},T=3000,"
            auto=parsed(job(start+f"FUEL=({fuel}),OX=({oxidizer}),ALPHA=1;"),0)["points"][0]
            direct=parsed(job(start+feed+";"),0)["points"][0]
            assert set(auto["candidates"])==set(direct["candidates"]) and product in auto["candidates"]
            n,ref=products(auto),products(direct)
            assert n.keys()==ref.keys() and n[product]>0
            assert all(abs(n[key]-ref[key])<1e-7 for key in ref)

    # The same element inventory must admit the same products and
    # constraints whether it came from ALPHA or a direct composition.
    for mode in ("Ion","Noion"):
        for coord in ("P=.1","V=1"):
            gas=parsed(job(f"<{mode}>{coord},T=1000,FUEL=(S),OX=(F2),ALPHA=2;"),0)["points"][0]
            direct=parsed(job(f"<{mode}>{coord},T=1000,[S]=1,[F]=8;"),0)["points"][0]
            assert gas["candidates"]==direct["candidates"]
            assert any("S7" in w and "S8" in w and "следы" in w for w in gas["warnings"])
            assert products(gas)["S7"] is None and products(gas)["S8"] is None
            for name,moles in products(direct).items():
                actual=products(gas)[name]
                assert actual==moles or abs(actual-moles)<1e-8

    for header in ("<Noion>","<Noion<NoSol>"):
        for metal in ("Na","K"):
            full=parsed(job(f"{header}P=.1,T=1500,FUEL=({metal}),OX=(Cl2),ALPHA=1;"),0)
            point,=full["points"]
            assert full["status"]=="complete" and point["status"]=="ok"
            assert {metal+"Cl",metal+"2Cl2",metal+"Cl(L)"} <= set(point["candidates"])
            assert products(point)[metal+"Cl(L)"]>13
            assert any(metal+"Cl" in w and "NASA" in w and "DOSBox" in w for w in point["warnings"])
            if header=="<Noion>":
                assert any("ASTRA.BAS" in w and "NASA" in w for w in full["warnings"])
    for mode in ("Noion", "Ion"):
        xenon_feed = "P=.1,T=1500,FUEL=(H2Xe),OX=(O2),ALPHA=.5,1;"
        original = parsed(job(f"<{mode}>" + xenon_feed), 3)
        nosol = parsed(job(f"<{mode}<NoSol>" + xenon_feed), 3)
        supplemented = parsed(job(f"<{mode}<Incomp>" + xenon_feed +
                                  "\nXe02,900,1800,40,5,0,0,0,0,0,0;\nEND"), 3)
        for report in (original, nosol, supplemented):
            assert report["status"] == "partial" and len(report["points"]) == 2
        for base, transformed, added in zip(original["points"], nosol["points"], supplemented["points"]):
            assert any("Xe2" in w and "Incomp" in w and "вместо FUEL" not in w for w in base["warnings"])
            assert any("Xe2" in w and "NoSol" in w for w in transformed["warnings"])
            assert transformed["result"] == base["result"]
            assert added["status"] == "ok" and products(added)["Xe02"] > 0
            assert not any("Xe2" in w for w in added.get("warnings", []))
    omit=parsed(job("<Noion>P=.1,T=1500,FUE=(H2),OX=(O2),AL=.5,ALPH=1,DEL=H9,H;"),0)
    assert len(omit["points"])==2 and all("H" not in p["candidates"] for p in omit["points"])
    assert any("DEL=H9" in w for w in omit["warnings"])

    volume_fix="<Noion>V=1,T=1000,FUEL=(C),OX=(O2),ALPHA=.5,1,FIX=K*C-.1;"
    states=parsed(job(volume_fix),0)
    assert any("объём относится только к газу" in w for w in states["warnings"])
    assert len(states["points"])==2
    for point,pressure in zip(states["points"],(296010,188927)):
        assert abs(point["result"]["pressure_Pa"]-pressure)<10
        assert products(point)["C(gr)"]==.1
    limited=parsed(job(volume_fix.replace(".5,1,FIX=K*C-.1","1,.5,FIX=K*C-30")),3)
    assert "balance" in limited["points"][0]["error"] and products(limited["points"][1])["C(gr)"]==30
    for coord in ("P=.1","V=1"):
        for header,fix in (("<Noion<NoSol>",""),("<Noion>",""),("<Noion>",",DEL=C2"),
                           ("<Noion>",",FIX=K*C-.1"),("<Ion>",",FIX=C1O-.1")):
            feed=f"FUEL=(C),OX=(O2),ALPHA=.25{fix};"
            prefix=f"{header}{coord},"
            pt=parsed(job(prefix+"T=1200,"+feed),0)["points"][0]
            state=pt["result"]
            for key,prop in (("S","entropy_J_per_K"),("U","internal_energy_J")):
                if key=="U" and coord.startswith("P"):
                    continue
                target=state["properties"][prop]/1000
                inverse=parsed(job(prefix+f"{key}={target:.17g},"+feed,"--t-min","1150","--t-max","1250"),0)
                recovered=inverse["points"][0]["result"]["tv_result" if coord=="V=1" else "tp_result"]
                assert abs(recovered["temperature_K"]-1200)<1e-4
                if "NoSol" in header:
                    assert any(a["name"]=="C(L)" and a["amount_mol"]>0 for a in recovered["species"])
    # Out-of-range hints use the original ALPHA index and do not replace the target.
    hot="<Noion>P=.1,I=0,FUEL=(H2[30000]),OX=(O2[30000]),ALPHA=1,2;"
    first,second=parsed(job(hot),3)["points"]
    assert first["status"]=="ok" and "temperature_hint" not in first
    assert second["status"]=="error" and second["temperature_hint"]["range_K"]==[4000,6000]
    assert abs(second["temperature_hint"]["temperature_K"]-4238.053)<.001
    explicit=parsed(job(hot,"--t-min","1000","--t-max","4000"),3)
    assert all("temperature_hint" not in p for p in explicit["points"])

    # A fixed condensate removes carbon but contributes no gas pressure.
    # Check both sides of the residual C/O ratio against the same free
    # inventory normalized separately to one kg.
    for mode in ("Noion","Ion"):
        for fixed in (.1,30):
            header=f"<{mode}>V=1,T=500,550,600,"
            feed=f"FUEL=(C),OX=(O2),ALPHA=.25,FIX=K*C-{fixed};"
            points=parsed(job(header+feed),0)["points"]
            atoms=points[0]["element_moles"]
            mass=1-.0120107*fixed
            gas_input=f"[C]={atoms['C']-fixed:.17g},[O]={atoms['O']:.17g},DEL=K*C;"
            gas_only=parsed(job(header.replace("V=1",f"V={1/mass:.17g}")+gas_input),0)["points"]
            assert len(points)==len(gas_only)==3
            for total,gas in zip(points,gas_only):
                assert total["result"]["max_kkt_residual"]<1e-8
                assert abs(total["result"]["pressure_Pa"]/gas["result"]["pressure_Pa"]-1)<1e-8
                assert total["result"]["volume_model"]=="gas_only_condensed_volume_ignored"
                a,b=products(total),products(gas)
                assert a.pop("C(gr)")==fixed and a.keys()==b.keys()
                assert all(abs((a[k] or 0)-mass*(b[k] or 0))<1e-7 for k in a)
    # The C(gr) coefficients change at 600 K. Replay the suggested bounds
    # exactly and leave an explicitly requested interval unchanged.
    low="<Noion>V=1,S=7,FUEL=(C),OX=(O2),ALPHA=.25,FIX=K*C-.1;"
    problem=parsed(job(low),3)["points"][0]
    assert problem["status"]=="error" and "result" not in problem
    hint=problem["temperature_hint"]
    lo,hi=hint["range_K"]
    assert lo<hint["temperature_K"]<hi<600 and not hint["nasa_fallback"]
    retry=parsed(job(low,"--t-min",repr(lo),"--t-max",repr(hi)),0)["points"][0]
    assert abs(retry["result"]["tv_result"]["temperature_K"]-hint["temperature_K"])<1e-5
    explicit=parsed(job(low,"--t-min","300","--t-max","1000"),3)["points"][0]
    assert "temperature_hint" not in explicit and "discontinuous" in explicit["error"]

    # The formula ratio remains available when the selected catalog lacks products.
    for element in ("Li","Th"):
        unavailable=parsed(job(f"<Noion>P=.1,T=3000,FUEL=({element}),OX=(O2),ALPHA=1;"),3)["points"][0]
        assert unavailable["status"]=="error" and element in unavailable["error"] and "NASA" in unavailable["error"]
        assert unavailable["element_moles"][element]>0 and unavailable["oxidizer_fuel_mass_ratio"]>0

    # User-visible ALPHA interpretation and each mixture's 1 kg basis.
    for fuel,oxidizer,ratio in (("C2H8N2","N2O4",3.062015710256127),
                                ("N1H3","N2O4",2.026017115155615),
                                ("C2H8N2","H1N1O3",3.3551867672840103)):
        src=f"<Noion>P=1,T=2500,FUEL=({fuel}),OX=({oxidizer}),ALPHA=.5,1,2,FIX=N2-1;"
        obj=parsed(job(src,"--candidates","N2,H2,O2,H2O,CO2,CO,NH3,NO,H,O,OH"),0)
        assert any("ASTRA.4/pc" in w for w in obj["warnings"])
        for point,alpha in zip(obj["points"],(.5,1,2)):
            assert abs(point["oxidizer_fuel_mass_ratio"]-alpha*ratio)<1e-11
            assert point["status"] == "ok" and point["value"] == alpha
            assert any(a["name"]=="N2" and a["amount_mol"]==1 for a in point["result"]["species"])
    ambiguous_alpha=job("<Noion>P=.1,T=1000,FUEL=(C1H4),OX=(C1O2.0000000000000004),ALPHA=1;")
    assert ambiguous_alpha.returncode==2 and b"too close to zero" in ambiguous_alpha.stderr

    for head,joined,separate in (
        ("<Noion>P=.2,T=2000,PA=.1,(80%N2),(20%O2),","DEL=O3,N1O","DEL=O3,DEL=N1O"),
        ("<Noion>P=.1,T=2500,FUEL=(C1H4),OX=(O2),ALPHA=1,","FIX=H2-.1,O2-.1","FIX=H2-.1,FIX=O2-.1"),
    ):
        expected=parsed(job(head+joined+";"),0)
        actual=parsed(job(head+separate+";"),0)
        assert actual["points"]==expected["points"] and actual["candidates"]==expected["candidates"]

    fixed_fuel = parsed(job("<Noion>P=.1,T=2500,FUEL=(C1H4),OX=(O2),ALPHA=2,.5,FIX=H2-20;"), 3)
    assert fixed_fuel["status"] == "partial"
    assert [point["status"] for point in fixed_fuel["points"]] == ["error", "ok"]
    assert "FIX exceeds" in fixed_fuel["points"][0]["error"]
    fixed_h2 = [s for s in fixed_fuel["points"][1]["result"]["species"] if s["name"] == "H2"]
    assert len(fixed_h2) == 1 and abs(fixed_h2[0]["amount_mol"] - 20) < 1e-12

    fuel_uv = parsed(job("<Noion>V=29.054749533834844,U=11772.264330651211,FUEL=(H2),OX=(O2),ALPHA=.5,2,FIX=H2-10;",
                         "--t-min", "1000", "--t-max", "4000"), 0)
    assert fuel_uv["status"] == "complete" and len(fuel_uv["points"]) == 2
    assert [p["value"] for p in fuel_uv["points"]] == [.5, 2]
    for point in fuel_uv["points"]:
        uv = point["result"]
        assert point["parameter"] == "ALPHA" and point["candidates"]
        assert abs(uv["target_internal_energy_J"] - 11772264.330651211) < 1e-6
        assert abs(uv["tv_result"]["properties"]["ideal_gas_volume_m3"] - 29.054749533834844) < 1e-8
        assert any(s["name"] == "H2" and s["amount_mol"] == 10 for s in uv["tv_result"]["species"])
    # Component densities change the initial mixture density, never the
    # energy target or product equilibrium. Each retained ALPHA has its own ratio.
    def density_feed(fuel,oxidizer,alphas=".5,0,1,1.5"):
        a="" if fuel is None else f"${fuel}"
        b="" if oxidizer is None else f"${oxidizer}"
        return f"FUEL=(H2[-1000{a}]),OX=(O2[-4000{b}]),ALPHA={alphas};"

    for axes,energy in (("P=.1,T=2500",None),("V=1,U=0","fuel_internal_energy_kJ_kg")):
        prefix=f"<Noion>{axes},"
        fuel_reference=parsed(job(prefix+density_feed(None,None,".5,1,1.5")),0)["points"]
        assert len(fuel_reference)==3
        for fuel,oxidizer in ((1,2),(1,None),(None,2),(None,None),(0,2),(1,0)):
            source=prefix+density_feed(fuel,oxidizer)
            report=parsed(job(source),0)
            assert report["input"]["fuel"].get("input_density")==fuel
            assert report["input"]["oxidizer"].get("input_density")==oxidizer
            has_density=fuel is not None or oxidizer is not None
            assert any("Плотности FUEL" in w for w in report["warnings"])==has_density
            assert any("Заданное V" in w for w in report["warnings"])==(has_density and axes.startswith("V="))
            assert [p["value"] for p in report["points"]]==[.5,1,1.5]
            for point,ref in zip(report["points"],fuel_reference):
                ratio=.5*point["value"]*31.9988/2.01588
                expected=(1+ratio)/(1/fuel+ratio/oxidizer) if fuel and oxidizer else 0
                assert abs(point["initial_mixture_density"]-expected)<1e-10
                assert point["initial_mixture_density_status"]==("available" if expected else "incomplete")
                assert point["result"]==ref["result"] and point["candidates"]==ref["candidates"]
                if energy:
                    assert point[energy]==ref[energy]
            if not (fuel and oxidizer):
                text=job(source,"--dos-output")
                assert text.returncode==0
                assert len(re.findall(r"^Плотность исходной смеси[^=\r\n]*= 0(?:\.0+)?(?:\s|$)",text.stdout.decode("utf8"),re.M))==3
    prefix="<Noion>P=.1,T=2500,"
    kept=parsed(job(prefix+density_feed(1,2,"0,.5,1,0")),0)
    assert [p["value"] for p in kept["points"]]==[.5,1]
    assert any("ALPHA" in w for w in kept["warnings"])
    grid_density=parsed(job("<Noion<InTE>P=1,2,T=2000,2500,"+density_feed(1,2,"0,.5,1"),"--candidates","H2,O2"),0)
    assert [round(p["initial_mixture_density"],5) for p in grid_density["points"]]==[1.66490]*4+[1.79873]*4
    # Rounding the mass fractions must not push the mean outside its bounds.
    for density in ("1.7976931348623157E308","1e-300","5e-324"):
        same=parsed(job(prefix+density_feed(density,density,".5,0,1")),0)
        assert [p["initial_mixture_density"] for p in same["points"]]==[float(density)]*2
    single=parsed(job(prefix+density_feed(1,2,"0,1,0")),0)
    assert not single["input"]["composition_varies_by_point"] and len(single["points"])==1
    for alphas in ("0","0,0",".5,-1,1"):
        invalid=job(prefix+density_feed(1,2,alphas))
        assert invalid.returncode==2 and not invalid.stdout

    # Each ALPHA has its own mass-normalized U. A replaced list or Step
    # leaves the volume axis intact and retains the original energy inputs.
    uv_args=("--t-min","1000","--t-max","4000")
    uv_components=",FUEL=(H2[-1000]),OX=(O2[-4000]),ALPHA=.5,1,2;"
    direct_uv={}
    for header,requested in (("<Noion>V=1,2,U=0,-4000",[0,-4000]),
                             ("<Noion<Step>V=1,2,U=0,-2000,-4000",[0,-2000,-4000]),
                             ("<Noion<Step>U=0,-4000,V=1,1,2",[0,-4000])):
        weighted=parsed(job(header+uv_components,*uv_args),0)
        assert weighted["input"]["component_energy_override"]=={
            "axis":"U","unit":"kJ/kg","requested_values":requested,"effective_value":None}
        assert len(weighted["points"])==6
        for i,point in enumerate(weighted["points"]):
            alpha=(.5,1,2)[i//2]
            volume=1+i%2
            assert point["parameters"]=={"ALPHA":alpha,"V":volume}
            ratio=.5*alpha*31.9988/2.01588
            energy=point["fuel_internal_energy_kJ_kg"]
            assert abs(energy-(-1000-4000*ratio)/(1+ratio))<1e-10
            assert abs(point["result"]["target_internal_energy_J"]-energy*1000)<1e-6
            if (alpha,volume) not in direct_uv:
                single=f"<Noion>V={volume},U={energy:.17g},FUEL=(H2),OX=(O2),ALPHA={alpha};"
                direct_uv[alpha,volume]=parsed(job(single,*uv_args),0)["points"][0]
            direct=direct_uv[alpha,volume]
            assert point["candidates"]==direct["candidates"] and point["result"]==direct["result"]
            assert "fuel_internal_energy_kJ_kg" not in direct
    technical=parsed(job("<Noion<InTE>U=-100,-200,V=1,FUEL=(H2[-250]),OX=(O2[-1000]),ALPHA=1;",*uv_args),0)
    assert technical["input"]["component_energy_override"]["requested_values"]==[-100*4.184,-200*4.184]
    ratio=.5*31.9988/2.01588
    assert abs(technical["points"][0]["fuel_internal_energy_kJ_kg"]-4.184*(-250-1000*ratio)/(1+ratio))<1e-9
    for feed in ("FUEL=(H2[0]),OX=(O2)","FUEL=(H2),OX=(O2[0])"):
        incomplete=parsed(job(f"<Noion>V=1,U=-4000,-3500,{feed},ALPHA=1;",*uv_args),0)
        assert "component_energy_override" not in incomplete["input"]
        assert [p["result"]["target_internal_energy_J"] for p in incomplete["points"]]==[-4000000,-3500000]
        assert all("fuel_internal_energy_kJ_kg" not in p for p in incomplete["points"])
    zero=parsed(job("<Noion>V=1,U=-4000,FUEL=(H2[0]),OX=(O2[0]),ALPHA=1;",*uv_args),0)["points"][0]
    assert zero["fuel_internal_energy_kJ_kg"]==zero["result"]["target_internal_energy_J"]==0

    fixed_vt = parsed(job("<Noion>V=1,T=2500,(100%H2O),FIX=H2O-1;"), 0)
    vt_state = fixed_vt["points"][0]["result"]
    assert any(s["name"] == "H2O" and abs(s["amount_mol"] - 1) < 1e-12 for s in vt_state["species"])
    vt_u_kj = (vt_state["properties"]["enthalpy_J"] - vt_state["pressure_Pa"]) / 1000
    fixed_uv = parsed(job(f"<Noion>V=1,U={vt_u_kj:.17g},(100%H2O),FIX=H2O-1;", "--t-min", "2400", "--t-max", "2600"), 0)
    uv_state = fixed_uv["points"][0]["result"]["tv_result"]
    assert abs(uv_state["temperature_K"] - 2500) < .05
    assert any(s["name"] == "H2O" and abs(s["amount_mol"] - 1) < 1e-12 for s in uv_state["species"])

    density_job = "<Noion<PrC<PrFull>P=.1,T=2000,[H]=2,[O]=1,FIX=H2O-1;"
    density_args = ("--candidates", "H2,O2")
    density_json = parsed(job(density_job, *density_args), 0)
    density_state = density_json["points"][0]["result"]
    density_text = job(density_job, *density_args, "--dos-output")
    assert density_text.returncode == 0, density_text.stderr
    found = re.search(r"H2O \[газ, 1/см³\] = ([0-9.eE+-]+)", density_text.stdout.decode("utf-8"))
    assert found
    assert abs(float(found.group(1)) - 6.02214076e17 / density_state["properties"]["ideal_gas_volume_m3"]) < 1e-10 * float(found.group(1))
    condensed_job = "<Noion<PrC>P=.1,T=1800,[C]=1,[H]=4;"
    condensed_args = ("--candidates", "CH4,H2,H,C(gr)")
    condensed_doc = parsed(job(condensed_job, *condensed_args), 0)
    assert condensed_doc["status"] == "complete"
    condensed_state = condensed_doc["points"][0]["result"]
    condensed_text = job(condensed_job, *condensed_args, "--dos-output")
    assert condensed_text.returncode == 0, condensed_text.stderr
    output = condensed_text.stdout.decode("utf-8")
    assert "СОСТАВ, газ: частиц/см³; конденсат: моль/кг" in output
    assert "C(gr) [конденсированная, моль/кг]" in output
    for item in condensed_state["species"]:
        gas = item["phase"] == "gas"
        unit = "газ, 1/см³" if gas else "конденсированная, моль/кг"
        match = re.search(r"^" + re.escape(item["name"]) + r" \[" + unit + r"\] = (\S+)", output, re.M)
        expected = item["amount_mol"]
        if expected < 1e-6:
            assert not match
            continue
        if gas:
            expected = expected / condensed_state["properties"]["ideal_gas_volume_m3"] * 6.02214076e17
        assert match and abs(float(match.group(1))/expected - 1) < 1e-9

    # Two synthetic enthalpy fits produce distinct roots with the same fixed
    # condensate. Each gas density must use that root's own volume.
    roots_job = ("<Noion<Inbibl<PrC>P=.1,I=2100,[He]=1,[Ar]=1,FIX=K*Ar-1;\n"
                 "He,800,2300,40,5,0,0,0,0,0,0;\n"
                 "He,1700,4200,40,5,0,0,0,0,0,-2000;\n"
                 "Ar,800,4200,40,5,0,0,0,0,0,0;\n"
                 "K*Ar,800,4200,40,5,0,0,0,0,0,0;\nENDEND")
    bounds = ("--t-min","1000","--t-max","4000")
    roots = parsed(job(roots_job, *bounds), 3)["points"][0]["temperature_candidates"]
    rendered = job(roots_job, *bounds, "--dos-output")
    assert rendered.returncode == 3, rendered.stderr
    assert "Выбранные вещества и фазы: см. состав каждого варианта" in rendered.stdout.decode("utf-8")
    variants = rendered.stdout.decode("utf-8").split("СОСТАВ, газ: частиц/см³; конденсат: моль/кг")[1:]
    assert len(variants) == len(roots) == 2
    for state, text in zip(roots, variants):
        assert "Ar(c) [конденсированная, моль/кг] = 1" in text.splitlines()
        he = next(s["amount_mol"] for s in state["species"] if s["name"] == "He")
        expected = he / state["properties"]["ideal_gas_volume_m3"] * 6.02214076e17
        actual = float(re.search(r"^He \[газ, 1/см³\] = (\S+)", text, re.M).group(1))
        assert abs(actual / expected - 1) < 1e-9

    # Unlike a fixed-pressure pair of roots, these states have distinct
    # pressures. A shared pressure or mole-based condensate would be wrong.
    volume_roots = roots_job.replace("P=.1,I=2100", "V=1,U=1200")
    states = parsed(job(volume_roots, *bounds), 3)["points"][0]["temperature_candidates"]
    assert len(states) == 2 and states[0]["pressure_Pa"] != states[1]["pressure_Pa"]
    for directive, label, factor in (("PrP","МПа",1e6), ("PrTE<PrP","ата",98066.5), ("PrR","объёмная доля",None)):
        source = volume_roots.replace("PrC", directive)
        rendered = job(source, *bounds, "--dos-output")
        assert rendered.returncode == 3 and not rendered.stderr
        reports = rendered.stdout.decode("utf-8").split("СОСТАВ: газ — ")[1:]
        assert len(reports) == 2
        for state, text in zip(states, reports):
            assert "Ar(c) [конденсированная, массовая доля] = 0.039948" in text.splitlines()
            gases = {x["name"]: x["amount_mol"] for x in state["species"] if x["phase"] == "gas"}
            scale = state["pressure_Pa"]/factor if factor else 1.
            for name in ("He", "Ar"):
                match = re.search(r"^"+name+r" \[газ, "+label+r"\] = (\S+)", text, re.M)
                assert match and abs(float(match[1]) - scale*gases[name]/sum(gases.values())) < 1e-10

    close_pressures = "<Noion<List<PrSI<PrP>P=.10000000000001,.10000000000002,T=1000,[He]=1;"
    close = parsed(job(close_pressures), 0)["points"]
    rendered = job(close_pressures, "--dos-output")
    assert rendered.returncode == 0
    close_summary = rendered.stdout.decode("utf-8")
    for pattern in (r"^Точка \d+  P = (\S+)", r"^P, МПа = (\S+)", r"^He \[газ, МПа\] = (\S+)"):
        readings = [float(x) for x in re.findall(pattern, close_summary, re.M)]
        assert readings == [p["value"] for p in close] and readings[0] != readings[1]
    expected_u = [(p["result"]["properties"]["enthalpy_J"] -
                   p["result"]["pressure_Pa"]*p["result"]["properties"]["ideal_gas_volume_m3"])/1000 for p in close]
    readings = [float(x) for x in re.findall(r"^U расчётная, кДж/кг = (\S+)", close_summary, re.M)]
    assert len(readings) == 2 and all(abs(x-y) < 1e-7 for x, y in zip(expected_u, readings))

    # The first point is outside the NASA interval; following valid points must
    # still be returned instead of aborting or fabricating its composition.
    result = job("<Noion<List>P=.1,T=180,200,220,[H]=2,[O]=1;", "--candidates", "H2O")
    obj = parsed(result, 3)
    assert obj["status"] == "partial"
    assert obj["thermodynamic_data"] == provenance
    assert [point["status"] for point in obj["points"]] == ["error", "ok", "ok"]
    assert "result" not in obj["points"][0] and obj["points"][0]["error"]

    result = job("<Noion<List>P=.1,T=1000,1100,1250,[H]=2,[O]=1;")
    obj = parsed(result, 0)
    assert [point["value"] for point in obj["points"]] == [1000, 1100, 1250]

    # Read the source from a recognizable ASTRA heading even if the filename
    # has no extension. Printed results are never used as calculation inputs.
    header = "┌──────────────── Исходные данные ────────────────┐\r\n"
    input_block = "<Noion> VAR=Вода,P=.1,T=3000,[H]=2,[O]=1;"
    report_text = (header + input_block + "\r\n└" + "─"*47 + "┘\r\n"
                   "    Характеристики равновесия\r\n    1. P=8  T=1\r\n    2. P=9  T=2\r\n")
    imported = parsed(job(report_text, "--dos-report-input"), 0)
    assert parsed(job(report_text), 0) == imported
    assert imported["input"]["source_text"].strip() == input_block
    assert any("previous calculated results were not imported" in w for w in imported["warnings"])
    expected_points = parsed(job(input_block), 0)["points"]
    assert imported["points"] == expected_points and imported["points"][0]["result"]["temperature_K"] == 3000
    extensionless = path.with_name("Отчёт с пробелами")
    extensionless.write_bytes((" \r\n" + report_text.replace("1. P=8  T=1", "P=\x00.8  T=1")).encode("cp866"))
    assert parsed(invoke(extensionless), 0)["points"] == expected_points
    misleading = path.with_name("source.RES")
    named_job = input_block.replace("Вода", "Исходные данные")
    misleading.write_bytes(bom + named_job.encode("utf8"))
    raw = parsed(invoke(misleading), 0)
    assert raw["input"]["source_text"] == named_job and raw["points"] == expected_points
    assert not any("extracted" in w for w in raw["warnings"])
    for bad_text in (
        "Заметка: Исходные данные\n" + input_block,
        "┌x Исходные данные y┐\n" + input_block,
        header + input_block + "\n" + header + input_block,
        header + "\n" + input_block + "\0",
    ):
        bad = job(bad_text)
        assert bad.returncode == 2 and not bad.stdout
    for encoding in ("utf8", "cp866"):
        path.write_bytes(report_text.encode(encoding))
        for mode in (*auto_modes, ("--dos-encoding", encoding)):
            decoded_report = parsed(invoke(path, *mode), 0)
            assert decoded_report["input"]["encoding"] == encoding
            assert decoded_report["input"]["source_text"].strip() == input_block
            assert decoded_report["points"] == expected_points
    # Import preserves ASTRA's ionized default.
    no_noion = parsed(job(header + "P=.1,T=4000,[H]=2,[O]=1;\r\nresults", "--dos-report-input"), 0)
    assert no_noion["input"]["ionized"] is True
    assert any(name == "e-" for name in no_noion["points"][0]["candidates"])
    for bad_report in [input_block, header + input_block.replace(";", ""),
                       header + input_block + "\r\n" + header + input_block,
                       header + input_block + "\r\n" + input_block]:
        bad = job(bad_report, "--dos-report-input")
        assert bad.returncode == 2 and not bad.stdout, (bad_report, bad.stderr)

    # Pr0 is recognized for legacy files but does not silently select PrFull
    # or alter the computed points; the incomplete compatibility is disclosed.
    pr0_source = "<Noion<PrFull<Pr0<PrM<Pr0<PrDom>P=.1,T=180,300,(100%N2);"
    without_pr0 = "<Noion<PrFull<PrM<PrDom>P=.1,T=180,300,(100%N2);"
    legacy = parsed(job(pr0_source, "--candidates", "N2"), 3)
    ordinary = parsed(job(without_pr0, "--candidates", "N2"), 3)
    assert legacy["points"] == ordinary["points"]
    assert sum("Pr0 распознана" in warning for warning in legacy["warnings"]) == 1
    assert any("не применяется" in warning and "не гарантирована" in warning for warning in legacy["warnings"])
    text_report = job(pr0_source, "--candidates", "N2", "--dos-output")
    assert text_report.returncode == 3 and "Pr0 распознана" in text_report.stdout.decode("utf-8")
    assert "не применяется" in text_report.stdout.decode("utf-8")
    for invalid_directive in ("PrO", "Pr00", "Pr1", "Pr0x", "ZZZ"):
        bad = job(f"<Noion<{invalid_directive}>P=.1,T=300,(100%N2);")
        assert bad.returncode == 2 and not bad.stdout and bad.stderr

    # Use the actual, unchanged DOS examples when local reference materials
    # exist. They are intentionally optional in exported source archives.
    if os.name == "nt":
        original_examples = Path(__file__).resolve().parents[1] / "local-reference" / "E1-DOS" / "E1-DOS" / "DosSoft" / "Астра" / "EXAMPLES"
        for name in ("EXAMPLE4", "EXAMPLE6"):
            source = original_examples / name
            if not source.is_file():
                continue
            extra = ("--t-min", "1800", "--t-max", "2600") if name == "EXAMPLE6" else ()
            result = invoke(source, "--dos-encoding", "cp866", "--dos-report-input", *extra)
            example = parsed(result, 0)
            assert example["status"] == "complete" and len(example["points"]) == 3
            assert "<pr0" in example["input"]["source_text"].lower()
            assert any("Pr0 распознана" in warning and "не применяется" in warning for warning in example["warnings"])
            report = invoke(source, "--dos-encoding", "cp866", "--dos-report-input", "--dos-output", *extra)
            assert report.returncode == 0 and "Pr0 распознана" in report.stdout.decode("utf-8")

    switched = parsed(job("<Ion><Noion>P=.1,T=1500,2000,[H]=2,[O]=1;"), 0)
    assert switched["input"]["ionized"] is False and len(switched["points"]) == 2
    assert [point["value"] for point in switched["points"]] == [1500, 2000]

    invalid = [
        "<Noion>P=.1,T=3000,[H]=2,[O]=1",
        "<Noion>P=.1,T=3000,(1e-300%H2),(1e300%O2);",
        "<Noion>P=.1,T=300,(100%C1e300C1);",
        "<Noion>P=.1,T=300,(100%C1C1e300);",
    ]
    for text in invalid:
        result = job(text)
        assert result.returncode == 2 and not result.stdout, (text, result.returncode, result.stdout)
        assert b"line " in result.stderr and b"column " in result.stderr, result.stderr

    # Python indexes Unicode code points independently of the parser's byte
    # offsets. Tabs count as one code point; CRLF starts a new line at LF.
    def expect_bad_number_at(text, marker="bad", *args):
        result = job(text, *args)
        prefix = text[:text.index(marker)]
        line = prefix.count("\n") + 1
        column = len(prefix.rsplit("\n", 1)[-1]) + 1
        expected = f"line {line}, column {column}: expected decimal number".encode("ascii")
        assert result.returncode == 2 and not result.stdout, (result.returncode, result.stdout)
        assert expected in result.stderr, (text, expected, result.stderr)

    expect_bad_number_at("<Noion> P=bad,T=300,[H]=2;")
    expect_bad_number_at("<Noion> VAR=Я,P=bad,T=300,[H]=2;")
    expect_bad_number_at("<Noion> VAR=Я😀é,P=bad,T=300,[H]=2;")
    expect_bad_number_at("<Noion>\r\n\tVAR=Я😀,P=bad,T=300,[H]=2;")
    eof = "<Noion> VAR=Я😀,P=.1,T=300,[H]=2"
    result = job(eof)
    expected = f"line 1, column {len(eof) + 1}: expected ','".encode("ascii")
    assert result.returncode == 2 and not result.stdout and expected in result.stderr, result.stderr

    result = job("<Noion>P=.1,T=3000,(20%C1O2),(20%O2);", "--dos-output")
    assert result.returncode == 0, result.stderr
    report = result.stdout.decode("utf-8")
    assert provenance["kind"] in report and provenance["revision"] in report and provenance["upstream_sha256"] in report
    assert "Стандартное давление модели, Па = 100000" in report
    assert "40%" in report and "50%" in report and "normalized" in report
    assert "недоступно" in report and "не доказывает отсутствия сажи" in report

    result = job("<Noion>P=.1,T=3000,[H]=2,[O]=1;", "--t-min", "300")
    assert result.returncode == 2 and not result.stdout and result.stderr
    result = job("<Noion>P=.1,T=3000,[H]=2,[O]=1;", "--temperature", "3000")
    assert result.returncode == 2 and not result.stdout and result.stderr

    # The C(L) domain applies to each direct state with carbon. Neither
    # a colder nor a hotter point may hide an otherwise valid composition.
    for axis in ("P=.1", "V=.1"):
        for mode, feed, carbon_rows in (
                ("Noion", "(20%C),(80%Ar)", (True,)),
                ("Ion", "FUEL=(C),OX=(O2),ALPHA=.25,.5", (True,True)),
                ("Noion", "(N0%C),(N1%He),(80%Ar),N0=20,0,N1=0,20", (True,False)),
                ("Ion", "[C]=N0,[Ar]=1,N0=0,1,0", (False,True,False)),
                ("Noion", "(20%C),(80%Ar),DEL=K*C", (True,))):
            source = f"<{mode}<NoSol>{axis},T={{temps}},{feed};"
            mixed = parsed(job(source.format(temps="1200,6500,1500")),3)
            expected = parsed(job(source.format(temps="1200,1500")),0)
            assert mixed["status"]=="partial" and len(mixed["points"])==3*len(carbon_rows)
            for i, carbon in enumerate(carbon_rows):
                first, hot, last = mixed["points"][3*i:3*i+3]
                for point, ref in zip((first,last),expected["points"][2*i:2*i+2]):
                    assert point["status"]=="ok" and point["result"]==ref["result"]
                    assert point["candidates"]==ref["candidates"]
                if carbon:
                    assert hot["status"]=="error" and "result" not in hot
                    assert all(s in hot["error"] for s in ("C(L)","6500","200–6000"))
                else:
                    assert hot["status"]=="ok" and "C(L)" not in hot["candidates"]
    # A row containing C needs the liquid model only from 1000 K.
    # The next row has no carbon and still needs the extension to 199 K.
    for metal in ("Na", "K"):
        prefix = "<Noion<NoSol>P=.1,T=199,1000,"
        single = parsed(job(prefix + f"(100%{metal});"), 0)["points"]
        assert single[0]["candidates"] == [metal + "(L)"]
        for values, offset in (("20,0,N1=80,100", 2), ("0,20,N1=100,80", 0)):
            grid = parsed(job(prefix + f"(N0%C),(N1%{metal}),N0={values};"), 3)
            ext = next(x for x in grid["no_sol"]["extrapolations"] if x["liquid"] == metal + "(L)")
            assert ext["extrapolated_minimum_K"] == 199
            assert len(grid["points"]) == 4 and "C(L)" in grid["points"][2-offset]["error"]
            for i, ref in enumerate(single):
                point = grid["points"][offset+i]
                assert point["status"] == "ok" and point["candidates"] == ref["candidates"]
                assert point["result"] == ref["result"]
    endpoints = parsed(job("<Noion<NoSol>P=.1,T=199,200,6000,6001,(20%C),(80%Ar);"),3)["points"]
    assert [pt["status"] for pt in endpoints]==["error","ok","ok","error"]
    assert all("C(L)" in endpoints[i]["error"] for i in (0,3))
    # All uncovered elements belong to this composition only.
    missing = "В базе NASA нет подходящих газов или жидкостей с элементами As, Se."
    no_model = job("<Noion<NoSol>P=.1,T=1000,(20%Se),(20%As),(60%Ar);")
    assert no_model.returncode == 2 and missing in no_model.stderr.decode("utf-8")
    grid = parsed(job("<Noion<NoSol>P=.1,T=1000,(N0%Se),(N0%As),(N1%He),(60%Ar),N0=20,0,N1=0,40;"), 3)
    bad_row, good_row = grid["points"]
    assert bad_row["status"] == "error" and missing in bad_row["error"]
    assert good_row["status"] == "ok" and set(good_row["candidates"]) == {"He", "Ar"}
    no_cation = parsed(job("<Ion<NoSol>P=.1,T=1000,(20%Fe),(80%Ar);"), 3)
    assert "для ионизации элемента Fe" in no_cation["points"][0]["error"]
    # NoSol transforms a private catalog; the next ordinary calculation still
    # uses the original solid data. NASA has no matching C(L).
    sodium="<Noion>P=.1,T=300,(100%Na);"
    before=parsed(job(sodium),0)
    liquid=parsed(job(sodium.replace("<Noion>","<Noion<NoSol>")),0)
    after=parsed(job(sodium),0)
    assert before["points"]==after["points"]
    assert any(s["name"]=="Na(cr)" and s["amount_mol"]>1 for s in before["points"][0]["result"]["species"])
    assert any(s["name"]=="Na(L)" and s["amount_mol"]>1 for s in liquid["points"][0]["result"]["species"])
    model=liquid["no_sol"]
    assert model["minimum_K"]==300 and "constant-Cp" in model["model"]
    assert {"solid":"Na(cr)","liquid":"Na(L)"} in model["mappings"]
    assert model["extrapolations"][0]["original_minimum_K"]==371.01
    assert liquid["thermodynamic_data"]["kind"].startswith("transformed_")
    # NoSol nozzle calculations use the same transformed snapshot in every
    # section. N2 has no condensed records, so it is an exact control.
    bounds=("--t-min","1000","--t-max","2200")
    for directive,condition in (("", "PA=.1"), ("", "PA=KP"),
                                ("", "FOTH=2"), ("", "DOTH=1.2"),
                                ("<Frex", "PA=.1"), ("<Frex", "Tfr=1900,PA=KP")):
        plain=f"<Noion{directive}>P=.2,T=2000,{condition},(100%N2);"
        transformed=plain.replace(">P=","<NoSol>P=",1)
        reference=parsed(job(plain,*bounds),0)
        actual=parsed(job(transformed,*bounds),0)
        assert actual["no_sol"]["minimum_K"]==1000
        assert actual["thermodynamic_data"]["kind"].startswith("transformed_")
        assert actual["points"][0]["nozzle"]["sections"]==reference["points"][0]["nozzle"]["sections"]
    assert parsed(job(sodium),0)["points"]==before["points"]
    no_liquid=job("<Noion<NoSol>P=.2,T=2000,PA=.1,[C]=1;","--t-min","1000","--t-max","6001")
    assert no_liquid.returncode==2 and b"200" in no_liquid.stderr
    for condition in ("PA=KP", "PA=.05"):
        frozen=parsed(job(f"<Noion<NoSol<Frex>P=.1,T=300,{condition},(100%Na);", "--t-min","400","--t-max","1000"),3)
        assert frozen["status"]=="failed" and frozen["no_sol"]["minimum_K"]==300
        assert "нет газа" in frozen["points"][0]["error"]
    condensed_kp=parsed(job("<Noion<NoSol>P=.1,T=300,PA=KP,(100%Na);", "--t-min","400","--t-max","1000"),3)
    assert condensed_kp["status"]=="failed" and "positive gas phase" in condensed_kp["points"][0]["error"]
    invalid_kp=parsed(job("<Noion>P=.1,T=3500,PA=KP,[Ar]=.1,[Zr]=1,[O]=2;",
                          "--candidates","Ar,Zr,O,O2,ZrO2,ZrO2(L)","--t-min","3501","--t-max","3600"),3)
    assert invalid_kp["status"]=="failed" and "temperature interval" in invalid_kp["points"][0]["error"]
    assert invalid_kp["points"][0]["nozzle_throat_trace"]["pressure_probes"][0]["status"]=="fatal"
    serial=parsed(job("<Noion<NoSol>P=.1,T=300,350,400,(100%Na);"),0)
    assert len(serial["points"])==3 and serial["no_sol"]["minimum_K"]==300
    for mode in ("Noion","Ion"):
        header=f"<{mode}<NoSol>P=.1,.2,T=1200,1500,"
        source=header+"(N0%K),(N9%Na),N0=20,N9=80,N0=50,N9=50;"
        grid=parsed(job(source),0)
        assert grid["no_sol"]["minimum_K"]==1200 and len(grid["points"])==8
        for row,(k,na) in enumerate(((20,80),(50,50))):
            direct=parsed(job(header+f"({k}%K),({na}%Na);"),0)
            assert grid["no_sol"]==direct["no_sol"]
            for point,reference in zip(grid["points"][4*row:4*row+4],direct["points"]):
                assert point["composition"]["variables"]=={"N0":k,"N9":na}
                assert point["result"]==reference["result"]
        assert job(source,"--candidates","K,Na").returncode==2
    for coord in ("P=.1", "V=1"):
        header = f"<Noion<NoSol>{coord},T=1200,"
        for element in ("He", "Na"):
            variable = parsed(job(header+f"(N0%{element}),(80%Ar),N0=20,0,20;"), 0)
            for pt, feed in zip(variable["points"], (f"(20%{element}),", "", f"(20%{element}),")):
                direct = parsed(job(header+feed+"(80%Ar);"), 0)["points"][0]
                assert pt["candidates"] == direct["candidates"]
                assert pt["result"] == direct["result"]
        unavailable = parsed(job(header+"(N0%Ag),(80%Ar),N0=0,20,0;"), 3)
        assert [p["status"] for p in unavailable["points"]] == ["ok", "error", "ok"]
        assert unavailable["points"][0]["result"] == unavailable["points"][2]["result"]
        # A sparse first row must not reorder products in a later mixture.
        # C(L) is generated after the source records in each single run.
        for added, fixed in (("O2", "N2"), ("Ar", "C")):
            base = f"<Noion<NoSol>{coord},T=2000,"
            series = parsed(job(base+f"(N0%{added}),(80%{fixed}),N0=0,20;"), 0)
            direct = parsed(job(base+f"(20%{added}),(80%{fixed});"), 0)["points"][0]
            assert series["points"][1]["candidates"] == direct["candidates"]
            assert series["points"][1]["result"] == direct["result"]
    sparse=parsed(job("<Noion<NoSol>P=.1,T=1200,(N0%K),(N9%Na),N0=0,20,N9=0,80;"),3)
    assert [pt["status"] for pt in sparse["points"]]==["error","ok"]
    all_empty=parsed(job("<Noion<NoSol>P=.1,.2,T=1200,1500,(N0%K),(N9%Na),N0=0,0,N9=0,0;"),3)
    assert all_empty["status"]=="failed" and len(all_empty["points"])==8
    assert all(pt["status"]=="error" and "zero percentage sum" in pt["error"] for pt in all_empty["points"])
    single=parsed(job("<Noion<NoSol>P=.1,T=1200,(20%K),(80%Na);"),0)
    assert sparse["points"][1]["result"]==single["points"][0]["result"]
    for mode in ("Noion","Ion"):
        pair=f"<{mode}<NoSol>V=1,U=3000,"
        # A carbon row in the same N series must not disable the Ar search.
        reference=parsed(job(pair+"(100%Ar);"),3)["segment_analysis"]
        assert reference["roots"]==1
        # Independently solve U(T)=3 MJ/kg with NASA9 data, setting
        # n(Ar+)=n(e-) and imposing the ionization equilibrium in Ion.
        state,=(s["result"]["state"] for s in reference["points"][0]["segments"] if s["status"]=="root")
        temp,pressure=(9674.29417,2020063.94) if mode=="Ion" else (10099.19406,2101966.84)
        assert abs(state["temperature_K"]-temp)<.001 and abs(state["pressure_Pa"]-pressure)<.1
        for n0,n1,argon in (("100,0","0,100",1),("0,100","100,0",0)):
            for exclusion in ("",",DEL=K*C"):
                source=pair+f"(N0%C),(N1%Ar),N0={n0},N1={n1}{exclusion};"
                mixed=parsed(job(source),3)
                assert mixed["status"]=="partial" and mixed["segment_analysis_range_origin"]=="catalog"
                assert mixed["segment_analysis"]["roots"]==1
                checked,=mixed["segment_analysis"]["points"]
                assert checked["index"]==argon
                assert checked["segments"]==reference["points"][0]["segments"]
                assert any("C(L)" in msg for msg in mixed["points"][1-argon]["warnings"])
                assert not any("C(L)" in msg for msg in mixed["points"][argon].get("warnings",[]))
                limited=parsed(job(source,"--t-min","1000","--t-max","4000"),3)
                assert limited["status"]=="failed" and "segment_analysis" not in limited
        # A phase change in the last row must not hide the gas lists in
        # the first two, even when the target is outside the chosen range.
        for coord in ("P=.1,I=-10000","V=1,U=-10000","P=.1,S=15","V=1,S=15"):
            prefix=f"<{mode}<NoSol>{coord},"
            feed="(N0%He),(N1%Ar),(N2%Na),N0=100,0,0,N1=0,100,10,N2=0,0,90;"
            bounds=("--t-min","1000","--t-max","4000")
            rows=parsed(job(prefix+feed,*bounds),3)["points"]
            assert len(rows)==3 and all(pt["status"]=="error" for pt in rows)
            for pt,gas in zip(rows,("He","Ar")):
                alone=parsed(job(prefix+f"(100%{gas});",*bounds),3)["points"][0]
                assert pt["candidates"]==alone["candidates"] and gas in pt["candidates"]
            assert rows[2]["candidates"]==[]  # Na(L) ends at 2300 K.
        bounds=("--t-min","1000","--t-max","1800")
        series=parsed(job(pair+"(N0%K),(N9%Na),N0=20,50,N9=80,50;",*bounds),0)
        assert len(series["points"])==2 and series["no_sol"]["minimum_K"]==1000
        for pt,k in zip(series["points"],(20,50)):
            one=parsed(job(pair+f"({k}%K),({100-k}%Na);",*bounds),0)
            assert pt["result"]==one["points"][0]["result"]
    constrained=("<Noion<NoSol>P=.1,I=-10000,(N0%He),(80%Ar),(N2%Na),"
                 "N0=20,0,N2=0,20,DEL=K*Na,FIX=Ar-.1;")
    rows=parsed(job(constrained),3)["points"]
    assert [pt["candidates"] for pt in rows]==[["He"],["Na","Na2"]]
    report=job(constrained,"--dos-output").stdout.decode("utf-8")
    assert [line.split(":",1)[1].split() for line in report.splitlines()
            if line.startswith("Выбранные вещества и фазы:")][-2:]==[["He"],["Na","Na2"]]
    # K2 and Na2 change gas fits at 1000 K, even when the liquid covers
    # the whole bracket. Check the cold interval and the upper knot separately.
    for mode in ("Noion","Ion"):
        for feed in ("(40%K),(60%Ar)","(40%Na),(60%Ar)","(20%K),(30%Na),(50%Ar)"):
            for coord,energy,field,state in (("P=.1","I","enthalpy_J","tp_result"),
                                             ("V=.01","U","internal_energy_J","tv_result")):
                prefix=f"<{mode}<NoSol>{coord},"
                direct=parsed(job(prefix+f"T=500,{feed};"),0)["points"][0]["result"]
                for key,prop in ((energy,field),("S","entropy_J_per_K")):
                    source=prefix+f"{key}={direct['properties'][prop]/1000:.17g},{feed};"
                    recovered=parsed(job(source,"--t-min","300","--t-max","1000"),0)
                    assert abs(recovered["points"][0]["result"][state]["temperature_K"]-500)<1e-4
                    assert any("NoSol" in w and "по участкам" in w for w in recovered["warnings"])
    cold="<Noion<NoSol>P=.1,I=151.38165709838179,(40%K),(60%Ar);"
    hint=parsed(job(cold),3)["points"][0]["temperature_hint"]
    assert hint["range_K"]==[300,1000] and abs(hint["temperature_K"]-500)<1e-4
    outside=parsed(job(cold,"--t-min","600","--t-max","1000"),3)["points"][0]
    assert outside["status"]=="error" and "temperature_hint" not in outside
    # A failed 100–300 K retry must not hide a covered cold subrange.
    # Preserve the successful point and the independent 300–1000 K hint.
    for mode, targets, floor in (("Noion", "I=-25,11,755", 200), ("Noion", "S=3.785,3.913,4.797", 200),
                                 ("Ion", "I=.44,11,755", 298.15), ("Ion", "S=3.8777,3.913,4.797", 298.15)):
        source = f"<{mode}>P=.1,{targets},(100%Ar);"
        first, middle, last = parsed(job(source), 3)["points"]
        assert first["status"] == middle["status"] == "error" and last["status"] == "ok"
        assert middle["temperature_hint"]["range_K"] == [300, 1000] and "temperature_hint" not in last
        hint = first["temperature_hint"]
        assert hint["range_K"] == [floor, 300] and hint["scope"] == "point"
        retry = parsed(job(source, "--t-min", str(floor), "--t-max", "300"), 3)["points"]
        assert retry[0]["result"]["tp_result"]["temperature_K"] == hint["temperature_K"]
        assert all("temperature_hint" not in p for p in retry)
        explicit = parsed(job(source, "--t-min", "1000", "--t-max", "4000"), 3)["points"]
        assert all("temperature_hint" not in p for p in explicit)
        assert last["result"] == explicit[-1]["result"]
    mixed = "<Noion>P=.1,I=-25,(N0%Ar),(N1%O2),N0=100,0,100,N1=0,100,0;"
    outer, oxygen, repeated = parsed(job(mixed), 3)["points"]
    assert outer["temperature_hint"] == repeated["temperature_hint"]
    assert outer["temperature_hint"]["range_K"] == [200, 300]
    assert oxygen["temperature_hint"]["range_K"] == [200, 299]
    # At exactly 300 K O3 must be assessed. For a root just below it,
    # try the last representable temperature after the whole-kelvin band.
    for source, upper, state in (
            ("<Noion>P=.1,I=1.2395785153821528,(100%O2);", math.nextafter(300, 0), "tp_result"),
            ("<Noion>V=1,S=6.745388081749835,(100%N2);", 300, "tv_result"),
            ("<Noion<NoSol>P=.1,I=61,(99%Ar),(1%C);", 300, "tp_result")):
        hint = parsed(job(source), 3)["points"][0]["temperature_hint"]
        assert hint["range_K"] == [200, upper] and not hint["nasa_fallback"]
        retry = parsed(job(source, "--t-min", "200", "--t-max", str(upper)), 0)["points"][0]
        assert hint["temperature_K"] == retry["result"][state]["temperature_K"]
        if "NoSol" in source:
            assert hint["extrapolations"][0]["liquid"] == "C(L)"
        if upper < 300:
            assert abs(hint["temperature_K"] - 299.5) < 1e-4 and "O3" not in retry["candidates"]

    # After DEL, only ions and the liquid can carry carbon. The P,S
    # fallback must verify the bounds with that same set of candidates.
    ion_carbon = "<Ion<NoSol>P=.1,S=3.8486706780338724,4.5,(99%Ar),(1%C),DEL=C,C2,C3,C4,C5;"
    outside, inside = parsed(job(ion_carbon), 3)["points"]
    assert outside["status"] == "error" and "not bracketed" in outside["error"]
    assert inside["status"] == "ok" and abs(inside["result"]["tp_result"]["temperature_K"]-1002.4524) < .001
    hint = outside["temperature_hint"]
    assert hint["range_K"] == [298.15, 300] and hint["extrapolations"][0]["liquid"] == "C(L)"
    checked = parsed(job(ion_carbon, "--t-min", "298.15", "--t-max", "300"), 3)["points"][0]
    assert checked["candidates"] == outside["candidates"] == inside["candidates"]
    state = checked["result"]["tp_result"]
    assert state["temperature_K"] == hint["temperature_K"] and abs(hint["temperature_K"]-299) < 1e-4
    ions = {a["name"]: a["amount_mol"] for a in state["species"]}
    assert ions["C(L)"] > 0 and ions["C+"] > 0 and ions["e-"] > 0
    assert math.isclose(ions["Ar+"] + ions["C+"] + ions["C2+"],
                        ions["e-"] + ions["C-"] + ions["C2-"], rel_tol=1e-9)

    # The 100–300 K trial starts below the NASA electron data. Hints
    # must reproduce both roots on the covered part of that trial.
    ion_cold="<Ion<NoSol>P=.1,I=23.19524339636531,23.740005035901078,(40%K),(60%Ar);"
    hints=parsed(job(ion_cold),3)["points"]
    retry=parsed(job(ion_cold,"--t-min","298.15","--t-max","300"),0)["points"]
    assert len(hints)==len(retry)==2
    for point,checked,t in zip(hints,retry,(298.15,299)):
        hint=point["temperature_hint"]
        assert hint["range_K"]==[298.15,300] and not hint["nasa_fallback"]
        assert hint["temperature_K"]==checked["result"]["tp_result"]["temperature_K"]
        assert abs(hint["temperature_K"]-t)<1e-4
    # A single series can use an interval without Na2 and the exact 1000 K knot.
    sodium_knots="<Noion<NoSol>P=.1,I=43.258891512207938,992.97420688111549,(40%Na),(60%Ar);"
    low,edge=parsed(job(sodium_knots,"--t-min","298.15","--t-max","1000"),0)["points"]
    assert abs(low["result"]["tp_result"]["temperature_K"]-299)<1e-4 and "Na2" not in low["candidates"]
    assert edge["result"]["tp_result"]["temperature_K"]==1000 and "Na2" in edge["candidates"]
    # A cold UV trial must use the same liquid as a direct calculation.
    # Omitting it used to create a spurious gas-only root at 320 K and
    # lose the actual 320 K root at a different energy.
    for metal,energy,expected in (("Na",-38.129546870410678,471.074401),
                                  ("Na",-482.47559160620114,320.),
                                  ("K",-274.14189274601478,394.288328)):
        for feed in (f"(90%He),(10%{metal})",f"(N0%He),(10%{metal}),N0=90,0"):
            trial=parsed(job(f"<Noion<NoSol>V=.01,U={energy},{feed},DEL={metal}2;"),3)
            first=trial["segment_analysis"]["points"][0]
            roots=[r["result"]["state"] for r in first["segments"]+first["boundaries"] if r["status"]=="root"]
            assert len(roots)==1 and abs(roots[0]["temperature_K"]-expected)<1e-4
            assert any(a["name"]==metal+"(L)" and a["moles"]>2.5 for a in roots[0]["amounts"])
            assert abs(trial["points"][0]["temperature_hint"]["temperature_K"]-expected)<1e-4
            if metal == "Na" and "N0" not in feed:
                # The gas-phase Na amount at 471 K is below PrDom despite its large density.
                for directive in ("PrDom", "PrFull"):
                    check_local_prc(f"<Noion<NoSol<PrC<{directive}>V=.01,U={energy},{feed},DEL=Na2;",
                                    trial["segment_analysis"])
                state = roots[0]
                gas = sum(a["moles"] for a in state["amounts"] if not a["condensed"])
                for fmt, unit, scale in (("PrM", "газ", None), ("PrR", "газ, объёмная доля", 1.),
                                         ("PrP", "газ, МПа", state["pressure_Pa"]/1e6),
                                         ("PrP<PrTE", "газ, ата", state["pressure_Pa"]/98066.5)):
                    for detail in ("PrFull", "PrDom"):
                        text = job(f"<Noion<NoSol<{fmt}<{detail}>V=.01,U={energy},{feed},DEL=Na2;", "--dos-output")
                        assert text.returncode == 3, text.stderr
                        section = text.stdout.decode("utf8").split("Локальное решение: ", 1)[1]
                        lines = re.findall(r"^(\S+) \[([^\]]+)\] = (\S+)", section, re.M)
                        printed_amounts = [a for a in state["amounts"] if detail=="PrFull" or a["moles"]>=1e-6]
                        assert len(lines)==len(printed_amounts)
                        for (name, label, value), a in zip(lines, printed_amounts):
                            assert a["name"]==name
                            target = a["moles"]
                            if a["condensed"]:
                                assert label == ("конденсированная" if scale is None else "конденсированная, массовая доля")
                                if scale is not None:
                                    target *= 0.02298977
                            else:
                                assert label == unit
                                if scale is not None:
                                    target *= scale/gas
                            assert math.isclose(float(value), target, rel_tol=1e-10)
            assert trial["no_sol"]["minimum_K"]==300
            assert any(e["liquid"]==metal+"(L)" and e["extrapolated_minimum_K"]==300
                       for e in trial["no_sol"]["extrapolations"])
            assert any("NoSol V,U" in warning and "теплоёмкостью" in warning for warning in trial["warnings"])
    with_nozzle="<Noion<NoSol>P=.2,T=2000,PA=.1,(N0%N2),(N9%O2),N0=80,70,N9=20,30;"
    sections=parsed(job(with_nozzle),0)["points"]
    assert len(sections)==2
    for pt,n in zip(sections,(80,70)):
        one=parsed(job(f"<Noion<NoSol>P=.2,T=2000,PA=.1,({n}%N2),({100-n}%O2);"),0)["points"][0]
        assert pt["result"]==one["result"] and pt["nozzle"]["sections"]==one["nozzle"]["sections"]
    for mode in ("Noion","Ion"):
        for conditions in ("P=.1,T=1200","V=1,T=1200","P=.2,T=2000,PA=.1"):
            header=f"<{mode}<NoSol>{conditions},"
            plain=parsed(job(header+"(N0%N2),(N1%O2),N0=20,50,N1=80,50;"),0)
            for feed in ("(0%He),(N0%N2),(N1%O2),N0=20,50,N1=80,50;",
                         "(0%N2),(N0%N2),(N1%O2),N0=20,50,N1=80,50;",
                         "(N0%N2),(N0%N2),(N1%O2),N0=10,25,N1=80,50;"):
                series=parsed(job(header+feed),0)
                assert len(series["points"])==len(plain["points"])==2
                assert series["no_sol"]==plain["no_sol"]
                for pt,ref in zip(series["points"],plain["points"]):
                    assert pt["result"]==ref["result"]
                    if "PA=" in conditions:
                        assert pt["nozzle"]["sections"]==ref["nozzle"]["sections"]
    # Massless portions must still parse, but only positive contributions
    # require the symbol to have a known atomic mass in this installation.
    for mode in ("Ion", "Noion"):
        for coord in ("P=.1", "V=1"):
            base = f"<{mode}>{coord},T=1000,2000,"
            reference = parsed(job(base+"(100%Ar);"), 0)["points"]
            zero = parsed(job(base+"(0%Tc),(100%Ar);"), 0)["points"]
            series = parsed(job(base+"(N0%Ru),(100%Ar),N0=0,1,0;"), 3)["points"]
            assert [p["status"] for p in series] == ["ok", "ok", "error", "error", "ok", "ok"]
            for row in (zero, series[:2], series[4:]):
                assert [p["result"] for p in row] == [p["result"] for p in reference]
            for failed in series[2:4]:
                assert "Atomic mass unavailable for Ru" in failed["error"] and not failed["candidates"]

    zero_fix = "<Noion>P=.1,T=3000,(0%Tc),(100%H2),[Ar]=1,DEL=+1*Ar,FIX=H2-.1;"
    assert parsed(job(zero_fix), 0)["points"] == parsed(job(zero_fix.replace("(0%Tc),", "")), 0)["points"]
    for field, energy in (("Tc", 1000), ("Tc[0]", 800)):
        thermal = parsed(job(f"<Noion>P=.1,I=1000,(N0%{field}),(100%Ar[800]),N0=1,0,1;"), 3)
        assert [p["status"] for p in thermal["points"]] == ["error", "ok", "error"]
        assert thermal["points"][1]["result"]["target_enthalpy_J"] == energy*1000
    for bad in ("0%Xx", "0%Tc0", "1%Tc"):
        assert job(f"<Noion>P=.1,T=2000,({bad}),(100%Ar);").returncode == 2

    # The original zero portion still participates in energy completeness.
    for inverse in ("P=.1,I=1000", "V=1,U=1000", "P=.2,I=1000,PA=.1"):
        header="<Noion<NoSol>"+inverse+","
        target="target_internal_energy_J" if "U=" in inverse else "target_enthalpy_J"
        for feed,expected in (("(0%He),(100%Ar[800])",1000),("(0%He[0]),(100%Ar[800])",800),
                              ("(40%Ar[500]),(60%Ar[1000])",800)):
            current=parsed(job(header+feed+";"),0)["points"][0]
            assert current["result"][target]==expected*1000
        for feed,energies in (("(0%He),(N0%Ar[500]),(60%Ar[1000])",(1000,1000)),
                              ("(0%He[0]),(N0%Ar[500]),(60%Ar[1000])",(800,750))):
            points=parsed(job(header+feed+",N0=40,60;"),0)["points"]
            assert [pt["result"][target] for pt in points]==[x*1000 for x in energies]
    # Each liquid retains its own upper bound. An unrelated lower
    # temperature in the job must not be required for a valid gas state.
    for metal,limit in (("Na",2300),("K",2200)):
        for mode in ("Ion","Noion"):
            for coord in ("P=.1","V=1"):
                for feed in (f"[{metal}]=1",f"FUEL=({metal}),OX=(O2),ALPHA=.25"):
                    def direct_nosol(temperatures):
                        return parsed(job(f"<{mode}<NoSol>{coord},T={temperatures},{feed};"),0)

                    series=direct_nosol(f"{limit},{limit+1}")
                    assert len(series["points"])==2
                    for t,point in zip((limit,limit+1),series["points"]):
                        single=direct_nosol(t)
                        assert single["no_sol"]["minimum_K"]==t
                        only,=single["points"]
                        assert only["candidates"]==point["candidates"]
                        assert (metal+"(L)" in only["candidates"])==(t==limit)
                        assert metal in only["candidates"] and only["result"]==point["result"]
                        state=only["result"]
                        assert state["temperature_K"]==t and state["max_kkt_residual"]<=1e-8
                        assert max(map(abs,state["element_residuals_mol"].values()))<1e-7
                        if mode=="Ion":
                            assert abs(state["charge_residual_mol"])<1e-8

    # NoSol sees the full temperature range even when ALPHA occupies
    # the first output axis. Each fuel row agrees with its atomic feed.
    for coord,at in (("P",(.1,.2)),("V",(1,2))):
        for order in ("T=2500,1000,{state}","{state},T=2500,1000"):
            grid=order.format(state=f"{coord}={at[0]},{at[1]}")
            liquid=parsed(job(f"<Noion<NoSol>{grid},FUEL=(C),OX=(O2),ALPHA=.25,.5;"),0)
            assert liquid["no_sol"]["minimum_K"]==1000 and len(liquid["points"])==8
            for i,point in enumerate(liquid["points"]):
                alpha=(.25,.5)[i//4]
                t,v=divmod(i%4,2)
                if not order.startswith("T"):
                    t,v=v,t
                temp=(2500,1000)[t]
                assert point["parameters"]=={"ALPHA":alpha,"T":temp,coord:at[v]}
                ref=parsed(job(f"<Noion<NoSol>{coord}={at[v]},T={temp},[C]=1,[O]={2*alpha};"),0)["points"][0]
                assert "C(L)" in point["candidates"] and "C(gr)" not in point["candidates"]
                assert ref["candidates"]==point["candidates"]
                actual,expected=products(point),products(ref)
                assert actual.keys()==expected.keys()
                assert all(abs(n-expected[k])<1e-8 for k,n in actual.items())
                if alpha==.25:
                    assert actual["C(L)"]>20
    for limit in (199,6001):
        outside=parsed(job(f"<Noion<NoSol>T=2500,{limit},P=.1,.2,FUEL=(C),OX=(O2),ALPHA=.5,1;"),3)
        assert outside["status"]=="partial" and outside["no_sol"]["minimum_K"]==2500
        assert len(outside["points"])==8
        for pt in outside["points"]:
            if pt["parameters"]["T"]==limit:
                assert pt["status"]=="error" and "200–6000" in pt["error"] and "result" not in pt
            else:
                assert pt["status"]=="ok" and "C(L)" in pt["candidates"]
    for constraint in (",DEL=CO",",FIX=CO-.1"):
        source=f"<Noion<NoSol>P=.1,T=1000,FUEL=(C),OX=(O2),ALPHA=.5{constraint};"
        ambiguous=job(source)
        assert ambiguous.returncode==2 and b"C1O" in ambiguous.stderr
        pt=parsed(job(source.replace("=CO","=C1O")),0)["points"][0]
        assert "CO" not in pt["candidates"] and products(pt).get("CO")==(.1 if "FIX" in constraint else None)

    # Gas-only feeds keep their component energy override and nozzle exits.
    for grid,field,axis in (("P=.1,.2,I=100,200","enthalpy","I"),("V=1,2,U=100,200","internal_energy","U")):
        source=grid+",FUEL=(H2[-1000]),OX=(O2[-4000]),ALPHA=.5,1,2;"
        normal=parsed(job("<Noion>"+source),0)
        fluid=parsed(job("<Noion<NoSol>"+source),0)
        assert normal["points"]==fluid["points"] and len(fluid["points"])==6
        assert fluid["input"]["component_energy_override"]["axis"]==axis
        for pt in fluid["points"]:
            ratio=pt["oxidizer_fuel_mass_ratio"]
            energy=pt[f"fuel_{field}_kJ_kg"]
            assert abs(energy-(-1000-4000*ratio)/(1+ratio))<1e-10
            assert abs(energy*1000-pt["result"][f"target_{field}_J"])<1e-6
    nozzle_feed="P=.5,T=2500,PA=.2,FUEL=(H2),OX=(O2),ALPHA=.5,1,2;"
    plain=parsed(job("<Noion>"+nozzle_feed),0)["points"]
    assert plain==parsed(job("<Noion<NoSol>"+nozzle_feed),0)["points"]
    hot_feed="<Noion>P=.1,I=12,23,FUEL=(H2[100000]),OX=(O2[30000]),ALPHA=.5,1,2;"
    hot_points=parsed(job(hot_feed),3)["points"]
    assert any(p["status"]=="error" for p in hot_points)
    for pt in hot_points:
        ratio=pt["oxidizer_fuel_mass_ratio"]
        assert abs(pt["fuel_enthalpy_kJ_kg"]-(100000+30000*ratio)/(1+ratio))<1e-9
    assert job(hot_feed,"--dos-output").stdout.decode("utf-8").count("Энтальпия смеси FUEL/OX")==3

    carbon_source="<Noion<NoSol>P=.1,T=2000,(20%O2),(80%C);"
    carbon=parsed(job(carbon_source),0)
    cm=carbon["no_sol"]["carbon_model"]
    assert cm["anchor_K"]==5000 and cm["minimum_K"]==200 and cm["maximum_K"]==6000
    assert cm["license"]=="CC BY 4.0" and "21He" in cm["source"] and len(cm["source_sha256"])==64
    assert any(s["name"]=="C(L)" and s["amount_mol"]>0 for s in carbon["points"][0]["result"]["species"])
    for temp in (200,6000):
        edge=job(f"<Noion<NoSol>P=.1,T={temp},(20%O2),(80%C);")
        assert edge.returncode in (0,3) and edge.stdout,edge.stderr
        assert json.loads(edge.stdout)["no_sol"]["carbon_model"]["anchor_K"]==5000
    for temp in (199,6001):
        outside=job(f"<Noion<NoSol>P=.1,T={temp},(20%O2),(80%C);")
        assert outside.returncode==2 and b"200" in outside.stderr
    series=parsed(job("<Noion<NoSol>P=.1,T=2000,3000,(20%O2),(80%C);"),0)
    assert len(series["points"])==2 and series["no_sol"]["minimum_K"]==2000
    assert parsed(job(sodium),0)["points"]==before["points"]
    excluded=parsed(job("<Noion<NoSol>P=.1,T=300,(100%Na),DEL=k*Na;"),0)
    assert excluded["excluded_species"]==[{"input":"k*Na","resolved":"Na(L)"}]
    assert not excluded["no_sol"]["extrapolations"]
    assert all(not name.endswith("(L)") for name in excluded["points"][0]["candidates"])
    zero=parsed(job("<Noion<NoSol>P=.1,T=1200,(0%He),(100%Ar),DEL=Ar9,He;"),0)
    assert zero["excluded_species"]==[{"input":"He","resolved":"He"}] and any("Ar9" in w for w in zero["warnings"])
    assert zero["points"][0]["candidates"]==["Ar"]
    absent=parsed(job("<Noion<NoSol>V=1,T=1000,(80%K),DEL=K*Na;"),0)
    assert absent["excluded_species"]==[{"input":"K*Na","resolved":"Na(L)"}]
    assert "Na(L)" not in absent["points"][0]["candidates"]
    nozzle=parsed(job("<Noion>P=.2,.3,T=2000,PA=.1,(100%Ar),DEL=Ar2;"),0)
    assert len(nozzle["points"])==2 and not nozzle["excluded_species"] and any("Ar2" in w for w in nozzle["warnings"])
    for mode in ("DEL=H2O","FIX=H2O-.5"):
        gas=parsed(job(f"<Noion<NoSol>V=.1,.2,T=1000,1500,(20%H2),(80%O2),{mode};"),0)
        assert len(gas["points"])==4
        for pt in gas["points"]:
            assert "H2O" not in pt["candidates"]
            assert products(pt).get("H2O")==(.5 if mode.startswith("FIX") else None)
    result=job("<Noion<NoSol>P=.1,T=300,(100%Na);","--candidates","Na")
    assert result.returncode==2 and not result.stdout
    # Noion also disables unknown ions in equilibrium and frozen nozzles.
    # Dropping them must not misalign the names of subsequent exclusions.
    for extra,condition in (("","PA=.1"),("<NoSol","FOTH=1.1"),
                            ("<Frex","PA=.1"),("<NoSol<Frex","DOTH=1.15")):
        source=f"<Noion{extra}>P=.2,T=3000,{condition},(N0%He),(80%Ar),N0=20,0,DEL="
        reference=parsed(job(source+"+1*Ar,e-;"),0)
        data=parsed(job(source+"+2*Ar,+1*Ar,-1*Ar99,+1*Ru,e-;"),0)
        assert data["points"]==reference["points"] and data["warnings"]==reference["warnings"]
        assert data["excluded_species"]==[{"input":"+1*Ar","resolved":"Ar+"},{"input":"e-","resolved":"e-"}]
        assert job(source.replace("<Noion","<Ion")+"+2*Ar;").returncode==2
        assert job(source+"+2*Xx;").returncode==2
    # A gas-only NoSol feed keeps the NASA fits across the cold retry.
    for conditions,target in (("T=2000,PA=.02",796.2144),("T=1200,PA=KP",900.0154),
                              ("T=1200,FOTH=2",410.6896),("T=1200,DOTH=1.4142135623730951",410.6896)):
        source=f"<Noion<NoSol>P=.2,{conditions},(100%Ar),DEL=Ar2;"
        data=parsed(job(source),0)
        assert not data["excluded_species"] and any("DEL=Ar2" in w for w in data["warnings"])
        point,=data["points"]
        assert any("от 300 К" in w for w in point["warnings"])
        assert abs(point["nozzle"]["sections"][-1]["exit_state"]["temperature_K"]-target)<.01
        strict=parsed(job(source,"--t-min","1000","--t-max","4000"),3)
        assert strict["status"]=="failed"
    mixed=parsed(job("<Noion<NoSol>P=.1,T=2000,PA=.01,(N0%C),(80%Ar),N0=0,20,0,DEL=C2;"),3)
    assert [p["status"] for p in mixed["points"]]==["ok","partial","ok"]
    liquid=mixed["points"][1]
    assert abs(liquid["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-1294.773)<.01
    assert any("C(L)" in w and "NoSol" in w for w in liquid["warnings"])
    assert not any("от 300 К" in w for w in liquid["warnings"])
    for mode in ("","<Frex"):
        data=parsed(job(f"<Noion<NoSol{mode}>P=.2,T=2500,PA=.1,(80%N2),(20%O2),DEL=N,N3;"),0)
        assert data["excluded_species"]==[{"input":"N","resolved":"N"}]
        assert any("DEL=N3" in w for w in data["warnings"])
        section=data["points"][0]["nozzle"]["sections"][0]
        assert all(s["name"]!="N" for s in section["exit_state"]["species"])
    # The upper liquid fit may end below a manual nozzle interval only
    # when that exact liquid was removed. K and Na are checked separately.
    hot="<Noion<NoSol>P=.2,T=3000,PA=.18,[Na]=1,DEL=Na2,K*Na;"
    bounds=("--t-min","2400","--t-max","3500")
    data=parsed(job(hot,*bounds),0)
    assert data["points"][0]["candidates"]==["Na"]
    assert abs(data["points"][0]["nozzle"]["sections"][0]["exit_state"]["temperature_K"]-2878.675)<.01
    for bad,liquid_name in ((hot.replace(",K*Na",""),b"Na(L)"),(hot.replace("DEL=", "[K]=1,DEL="),b"K(L)")):
        result=job(bad,*bounds)
        assert result.returncode==2 and liquid_name in result.stderr
    for conditions in ("<Noion<NoSol>P=.2,T=2000,PA=.1","<Noion<NoSol<Shock>P=.1,I=600,V=2.5,PS=.3"):
        assert job(conditions+",[Ar]=1,FIX=K*Ar-1;").returncode==2
    empty=parsed(job("<Noion<NoSol>P=.2,T=2000,PA=.1,(50%Ar),(50%He),DEL=Ar,He;"),3)
    assert empty["status"]=="failed" and not empty["points"][0]["candidates"]
    ion=parsed(job("<Ion<NoSol>P=.1,T=3000,[Ar]=1;"),0)
    assert ion["points"][0]["result"]["ionized"]
    gas=parsed(job("<Noion<NoSol>P=.1,T=2000,(100%N2);"),0)
    h=gas["points"][0]["result"]["properties"]["enthalpy_J"]/1000
    hp=parsed(job(f"<Noion<NoSol>P=.1,I={h:.15g},(100%N2);"),0)
    assert abs(hp["points"][0]["result"]["tp_result"]["temperature_K"]-2000)<.01

    # Explicit UTF-8 still rejects CP866, even when automatic import accepts it.
    text = "<Noion>VAR=Привет,P=.1,T=3000,[H]=2,[O]=1;"
    path.write_bytes(text.encode("cp866"))
    invalid_utf8 = invoke(path, "--dos-encoding", "utf8")
    assert invalid_utf8.returncode == 2 and not invalid_utf8.stdout and b"UTF-8" in invalid_utf8.stderr
    decoded = parsed(invoke(path, "--dos-encoding", "cp866"), 0)
    assert decoded["input"]["encoding"] == "cp866" and "Привет" in decoded["input"]["source_text"]
    if os.name == "nt":
        # DATE is present in the original EXAMPLE5 even though its manual says DATA.
        example5_date = "<INTE<PRTE<PRFULL<PRP> DATE = 20 декабря 1990, VAR = Light, v=0.0583,U=0,[Zr]=1,[O]=2;"
        path.write_bytes(example5_date.encode("cp866"))
        source = invoke(path, "--dos-encoding", "cp866", "--candidates", "ZrO2")
        assert source.returncode in (0, 3) and source.stdout, source.stderr
        assert json.loads(source.stdout.decode("utf-8"))["input"]["source_text"] == example5_date
        repeat_labels = "<Noion>DATE=x,DATA=y,P=.1,T=300,[He]=1,VAR=;"
        repeated = parsed(job(repeat_labels), 0)
        assert repeated["input"]["source_text"] == repeat_labels
        assert repeated["points"] == parsed(job("<Noion>P=.1,T=300,[He]=1;"), 0)["points"]
        date_tp = parsed(job("<Noion>DATE=20 декабря 1990,P=.1,T=3000,(100%N2);", "--candidates", "N2"),0)
        data_tp = parsed(job("<Noion>DATA=20 декабря 1990,P=.1,T=3000,(100%N2);", "--candidates", "N2"),0)
        assert date_tp["points"] == data_tp["points"]
    # A pasted Russian letter can look identical to a Latin element or
    # phase prefix. Point to the original character without translating it.
    for field, letter, latin in (
            ("(100%Н2О)", "Н", "H"), ("[H]=2,[О]=1", "О", "O"), ("[H е]=1", "е", "e"),
            ("FUEL=(Н2),OX=(O2),ALPHA=1", "Н", "H"), ("FUEL=(H2),OX=(О2),ALPHA=1", "О", "O"),
            ("[C]=1,DEL=К*С", "К", "K"), ("[C]=1,DEL=K*С", "С", "C"),
            ("(100%H2O),FIX=H2 О-.1", "О", "O"), ("[C]=1,MX1=К*C", "К", "K"),
            ("[C]=1,MX1=K*C,К*Na", "К", "K"), ("[C]=1,DEL=Ж", "Ж", None)):
        line = "VAR=Пример, T=1000," + field + ";"
        source = "<Noion>P=.1,\r\n" + line
        column = line.index(letter, line.index(field)) + 1
        for encoding in ("utf-8-sig", "cp866"):
            path.write_bytes(source.encode(encoding))
            bad = invoke(path)
            assert bad.returncode == 2 and not bad.stdout, bad
            message = bad.stderr.decode("utf-8")
            assert f"line 2, column {column}: Кириллическая буква «{letter}»" in message, message
            assert (f"латинскую «{latin}»" if latin else "латинские буквы") in message, message
    for field, letter in (
            ("PA=КР", "К"), ("PA=кр,.1", "к"), ("PA=.1,КP", "К"),
            ("PA=KР,.1", "Р"), ("FOTH=2,K р", "р"), ("DOTH=КР,1.5", "К")):
        line = "VAR=Аргон, T=2000," + field + ",[Ar]=1;"
        column = line.index(letter, line.index(field)) + 1
        for encoding in ("utf-8-sig", "cp866"):
            path.write_bytes(("<Noion>P=.2,\r\n" + line).encode(encoding))
            bad = invoke(path)
            assert bad.returncode == 2 and not bad.stdout, bad
            message = bad.stderr.decode("utf-8")
            assert f"line 2, column {column}: Кириллическая буква «{letter}»" in message, message
            assert "KP латинскими буквами" in message, message
    for body, token, issue in (
            ("[Xe]=N0,[Ar]=N1", "N0", "Задайте значения для N0, N1."),
            ("(n9%He),(N0%Ar),(n9%He)", "n9", "Задайте значения для N0, N9."),
            ("[Ar]=n\r\n3", "n", "Задайте значения для N3."),
            ("N4=20, N4=30, [He]=1, N2=50", "N4", "Укажите в составе или уберите из задания N2, N4."),
            ("N7=50, [He]=n0, [Ar]=N8", "N7",
             "Задайте значения для N0, N8. Укажите в составе или уберите из задания N7.")):
        prefix = "VAR=Аргон, T=2000,   "
        column = len(prefix) + body.index(token) + 1
        for encoding in ("utf-8-sig", "cp866"):
            path.write_bytes(("<Noion>P=.2,\r\n" + prefix + body + ";").encode(encoding))
            bad = invoke(path)
            assert bad.returncode == 2 and not bad.stdout, bad
            message = bad.stderr.decode("utf-8")
            assert f"line 2, column {column}: {issue}" in message, message
    cp866_error = "<Noion> VAR=Я,P=bad,T=300,[H]=2;"
    path.write_bytes(cp866_error.encode("cp866"))
    expected = f"line 1, column {cp866_error.index('bad') + 1}: expected decimal number".encode("ascii")
    for mode in (*auto_modes, ("--dos-encoding", "cp866")):
        result = invoke(path, *mode)
        assert result.returncode == 2 and not result.stdout and expected in result.stderr, result.stderr

print("DOS CLI contract: PASS")
