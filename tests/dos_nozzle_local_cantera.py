"""Independent EXAMPLE7 nozzle check with Cantera/VCS; shared data, not experimental validation."""
import json, math, re, subprocess, sys, tempfile
from pathlib import Path
import cantera as ct
from scipy.optimize import brentq

def check_nozzle(exe, pa_mpa, expected_temperature):
    root=Path(__file__).resolve().parents[1]
    source=f'<NoSol>P=4.5,I=-798.27,PA={pa_mpa},(100%H23.874N14.925O24.48Cl1.277Al7.412C10.821);'
    with tempfile.TemporaryDirectory() as td:
        path=Path(td)/'case.txt'; path.write_text(source,encoding='utf-8')
        p=subprocess.run([str(exe),'--dos-file',str(path)],capture_output=True,encoding='utf-8',check=True)
    doc=json.loads(p.stdout); point=doc['points'][0]; section=point['nozzle']['sections'][0]
    assert doc['status']=='complete' and section['pure_ps_local']['requested_temperature_K']==[1000,4000]
    search = section['pure_ps_local']
    probes = search['probes']
    grid = [1000 + k * 187.5 for k in range(17)]
    assert [probe['temperature_K'] for probe in probes] == grid
    # The fallback can recover cold probes, including the one at 1187.5 K.
    recovered = [probe for probe in probes if probe['solver'] == 'ordinary_tp']
    assert recovered and all(probe['primary_error'] for probe in recovered)
    assert any('unverified' in w.lower() or 'unexamined' in w.lower() for w in section['warnings'])
    assert doc['no_sol']['carbon_model']['source_sha256']=='d59c8ca38ae9ee7e75726152d92e71935fc0c5d6aad8a1f4600a2374b490ae0e'
    chamber=point['result']['tp_result']; outlet=section['exit_state']; atoms=doc['input']['element_moles']; names=point['candidates']
    # NASA source aliases used by this input; the records themselves remain intact.
    alias={'AL(OH)2':'AlO2H2','AL(OH)3':'AlO3H3','AL(OH)2CL':'AlO2H2Cl'}
    lines=(root/'data/thermo-subset.inp').read_text(encoding='utf-8').splitlines()
    lookup={n.upper():n for n in names if n!='C(L)'}; species={}; phases={}; i=0
    while i<len(lines):
        raw=lines[i][:18].strip(); metadata=lines[i+1]; count=int(metadata[:2]); normalized=alias.get(raw,raw)
        # NASA uses both CO (carbon monoxide) and Co (cobalt). Keep
        # cobalt out of this carbon/oxygen reference calculation.
        name=None if raw in ("Co","Co+","Co-") else lookup.get(normalized.upper())
        if name:
            assert name not in species, (name,raw)
            comp={}
            for offset in range(10,50,8):
                symbol=metadata[offset:offset+2].strip(); val=float(metadata[offset+2:offset+8])
                if symbol and val: comp[symbol.capitalize()]=val
            coeff=[count]
            for k in range(count):
                row=lines[i+2+3*k]; vals=re.findall(r'[+-]?\d\.\d+D[+-]\d+',lines[i+3+3*k]+lines[i+4+3*k])
                coeff.extend([float(row[:11]),float(row[11:22])]+[float(v.replace('D','E')) for v in vals[:7]+vals[-2:]])
            sp=ct.Species(name,comp,charge=-comp.get('E',0)); sp.thermo=ct.Nasa9PolyMultiTempRegion(coeff[1],coeff[-10],1e5,coeff)
            species[name]=sp; phases[name]='gas' if metadata[51:52]=='0' else 'condensed'
        i+=2+3*count
    assert set(species)==set(names)-{'C(L)'}, set(names)-set(species)-{'C(L)'}
    # Source SGTE two-state G, numerical derivatives independent of application.
    def sgte(t):
        r=8.31451; gd=59147-49.61*t+2.9806*t*math.log(t)
        return 1.5*r*1400+3*r*t*math.log(-math.expm1(-1400/t))+63887-8.2*t-.0004185*t*t-r*t*math.log1p(math.exp(-gd/(r*t)))
    t0=5000.; step=.5; g=sgte(t0); gp=(sgte(t0-2*step)-8*sgte(t0-step)+8*sgte(t0+step)-sgte(t0+2*step))/(12*step); gpp=(-sgte(t0-2*step)+16*sgte(t0-step)-30*g+16*sgte(t0+step)-sgte(t0+2*step))/(12*step**2)
    h=g-t0*gp; s=-gp; cp=-t0*gpp; R=ct.gas_constant/1000
    coef=[0,0,cp/R,0,0,0,0,h/R-cp/R*t0,s/R-cp/R*math.log(t0)]
    c=ct.Species('C(L)',{'C':1}); c.thermo=ct.Nasa9PolyMultiTempRegion(200,6000,1e5,[1,200,6000,*coef]); species['C(L)']=c; phases['C(L)']='condensed'
    # Independently continue source liquids with Cp fixed at their source edge.
    # C(L) was already constructed from the separately documented SGTE anchor.
    for extension in doc['no_sol']['extrapolations']:
        name=extension['liquid']
        if name=='C(L)' or name not in species:
            continue
        original=species[name]
        edge=extension['original_minimum_K']; low=extension['extrapolated_minimum_K']
        cp0=original.thermo.cp(edge)/1000; h0=original.thermo.h(edge)/1000; s0=original.thermo.s(edge)/1000
        cext=[0,0,cp0/R,0,0,0,0,h0/R-cp0/R*edge,s0/R-cp0/R*math.log(edge)]
        base=list(map(float,original.thermo.coeffs)); count=int(base[0])
        assert base[1]==edge and len(base)==1+11*count and low<edge
        data=dict(original.input_data)
        modified=ct.Species.from_dict(data)
        modified.thermo=ct.Nasa9PolyMultiTempRegion(low,base[-10],original.thermo.reference_pressure,
            [count+1,low,edge,*cext,*base[1:]])
        species[name]=modified

    gases=[n for n in names if phases[n]=='gas']; liquids=[n for n in names if phases[n]=='condensed']

    def equilibrium(t,p):
        gas=ct.Solution(name='gas',thermo='ideal-gas',species=[species[n] for n in gases]); gas.TPX=t,p,{n:atoms[n] for n in atoms}
        components=[(gas,sum(atoms.values()))]
        for name in liquids:
            data=dict(species[name].input_data); data['equation-of-state']={'model':'constant-volume','molar-volume':'1e-20 m^3/kmol'}
            phase=ct.Solution(name=name,thermo='fixed-stoichiometry',species=[ct.Species.from_dict(data)]); phase.TP=t,p; components.append((phase,0))
        mix=ct.Mixture(components); mix.T=t; mix.P=p; mix.equilibrate('TP',solver='vcs',rtol=1e-11,max_steps=100000)
        a=dict(zip(mix.species_names,map(float,mix.species_moles))); ng=sum(a[n] for n in gases)
        H=sum(a[n]*species[n].thermo.h(t)/1000 for n in names); S=sum(a[n]*species[n].thermo.s(t)/1000 for n in names)-R*sum(a[n]*math.log(a[n]/ng*p/1e5) for n in gases if a[n]>0)
        return H,S,a,ng*R*t/p

    def near(a,b,rtol=2e-5,atol=1e-8):
        assert math.isfinite(a) and math.isfinite(b) and abs(a-b)<=atol+rtol*max(abs(a),abs(b)), (a,b)

    H0,S0,a0,V0=equilibrium(chamber['temperature_K'],chamber['pressure_Pa'])
    print('Cantera chamber equilibrated',flush=True)
    pressure = float(pa_mpa) * 1e6
    near(outlet['pressure_Pa'], pressure, rtol=1e-12)
    for probe in probes:
        assert probe['successful'] and not probe['error'], probe
        _, entropy, amounts, _ = equilibrium(probe['temperature_K'], pressure)
        near(probe['entropy_residual_J_per_K'], entropy - S0, rtol=1e-8, atol=1e-5)
        active = sorted(n for n in liquids if amounts[n] > 0)
        assert sorted(probe['active_condensed_phases']) == active, probe

    lo, hi = search['local_temperature_K']
    i = grid.index(lo)
    assert i + 1 < len(grid) and grid[i + 1] == hi
    left, right = probes[i:i + 2]
    assert left['entropy_residual_J_per_K'] < 0 < right['entropy_residual_J_per_K']
    assert left['active_condensed_phases'] == right['active_condensed_phases'] == ['Al2O3(L)']
    assert lo < outlet['temperature_K'] < hi
    T1 = brentq(lambda t: equilibrium(t, pressure)[1] - S0, lo, hi, xtol=1e-8)
    H1,S1,a1,V1=equilibrium(T1,pressure)
    for state,H,S,amounts,V in ((chamber,H0,S0,a0,V0),(outlet,H1,S1,a1,V1)):
        actual={x['name']:x['amount_mol'] for x in state['species']}
        for e,n in atoms.items(): near(sum(actual[k]*species[k].composition.get(e,0) for k in names),n,2e-8)
        near(sum(actual[k]*species[k].charge for k in names),0,atol=1e-8)
        near(sum(amounts[k]*species[k].charge for k in names),0,atol=1e-8)
        assert actual['e-']>0 and any(actual[k]>0 and species[k].charge>0 for k in gases)
        assert state['max_kkt_residual']<=1e-8
        near(state['properties']['enthalpy_J'],H);near(state['properties']['entropy_J_per_K'],S);near(state['properties']['ideal_gas_volume_m3'],V)
        for k in names: near(actual[k],amounts[k],rtol=5e-4,atol=2e-7)
        assert actual['Al2O3(L)']>0
        if 'internal_energy_J' in state['properties']:
            near(state['properties']['internal_energy_J'],H-state['pressure_Pa']*V)
    assert abs(outlet['temperature_K'] - expected_temperature) < 2
    near(outlet['temperature_K'],T1,2e-6)
    near(section['velocity_m_s'],math.sqrt(2*(H0-H1)),1e-3)
    print(f'EXAMPLE7 PA={pa_mpa} MPa local P,S agrees with Cantera/VCS and SciPy')


if __name__ == '__main__':
    check_nozzle(Path(sys.argv[1]).resolve(), '4.4', 3750.82)
