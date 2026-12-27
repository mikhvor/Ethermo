"""Optional: py -3.12 tests/nasa_alkali_cantera.py <ethermo.exe>. Compares algorithms using pinned NASA9; does not validate the data experimentally or test solutions."""
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import cantera as ct

root = Path(__file__).resolve().parents[1]
if len(sys.argv) != 2:
    raise SystemExit('Usage: py -3.12 tests/nasa_alkali_cantera.py <ethermo.exe>')
exe = Path(sys.argv[1]).resolve()
lines=(root/'data/thermo-subset.inp').read_text(encoding='utf-8').splitlines()
catalog=json.loads(subprocess.run([str(exe),'--catalog'],capture_output=True,encoding='utf-8',check=True).stdout)
catalog={record['id']:record for record in catalog['species']}

def load_species(names):
    found={}
    phases={}
    intervals={}
    i=0
    while i<len(lines):
        name,metadata=lines[i][:18].strip().replace('CL','Cl'),lines[i+1]
        count=int(metadata[:2])
        if name in names:
            atoms={}
            for offset in range(10,50,8):
                symbol=metadata[offset:offset+2].strip()
                value=float(metadata[offset+2:offset+8])
                if symbol and value: atoms[symbol.capitalize()]=value
            coeff=[count]
            intervals[name]=[]
            phases[name]='gas' if metadata[51:52]=='0' else 'condensed'
            for k in range(count):
                row=lines[i+2+3*k]
                intervals[name].append([float(row[:11]),float(row[11:22])])
                values=re.findall(r'[+-]?\d\.\d+D[+-]\d+',lines[i+3+3*k]+lines[i+4+3*k])
                coeff.extend([float(row[:11]),float(row[11:22])]+[float(v.replace('D','E')) for v in values[:7]+values[-2:]])
            spec=ct.Species(name,atoms,charge=-atoms.get('E',0))
            spec.thermo=ct.Nasa9PolyMultiTempRegion(coeff[1],coeff[-10],100000,coeff)
            found[name]=spec
            record=catalog[name]
            assert record['phase']==phases[name], (name,record['phase'],phases[name])
            assert record['charge']==spec.charge, (name,record['charge'],spec.charge)
            assert {k:v for k,v in record['atoms'].items() if v}=={k:v for k,v in atoms.items() if k!='E' and v}, (name,record['atoms'],atoms)
            assert record['intervals_K']==intervals[name], (name,record['intervals_K'],intervals[name])
        i+=2+3*count
    if set(found)!=set(names): raise ValueError(f'missing data {set(names)-set(found)}')
    return found,phases,intervals

def run_case(t,ion,pressure_mpa=0.1):
    with tempfile.TemporaryDirectory() as temp:
        f=Path(temp)/'job.txt'
        f.write_text(f'<{"Ion" if ion else "Noion"}>P={pressure_mpa},T={t},(100%K68.1Na31.9);',encoding='utf-8')
        p=subprocess.run([str(exe),'--dos-file',str(f)],capture_output=True,encoding='utf-8')
    if p.returncode: raise RuntimeError(f'Ethermo error {p.returncode}: {p.stderr} {p.stdout}')
    d=json.loads(p.stdout); point=d['points'][0]; result=point['result']; inp=d['input']['element_moles']
    names=point['candidates']; specs,source_phases,intervals=load_species(names)
    expected_names={'K','K2','Na','Na2','KNa'}
    if t<2200: expected_names.add('K(L)')
    if t<2300: expected_names.add('Na(L)')
    if ion:
        expected_names.update({'K+','Na+','K-','Na-','e-'})
        if t<=3000: expected_names.add('K2+')
    assert set(names)==expected_names and len(names)==len(expected_names), (t,names,expected_names)
    assert abs(inp['K']/inp['Na']-68.1/31.9)<1e-12,inp
    # Independent one-kilogram input check using pinned NASA atomic masses (kg/mol).
    assert abs(0.0390983*inp['K']+0.02298977*inp['Na']-1)<1e-12, inp
    assert all(any(low<=t<=high for low,high in intervals[n]) for n in names)
    actual={x['name']:x['amount_mol'] for x in result['species']}
    assert set(actual)==set(names) and len(actual)==len(result['species'])
    for item in result['species']:
        assert item['phase']==source_phases[item['name']], (t,item,source_phases[item['name']])
    gasnames=[n for n in names if source_phases[n]=='gas']
    liquidnames=[n for n in names if source_phases[n]=='condensed']
    pressure=pressure_mpa*1e6
    assert abs(result['pressure_Pa']-pressure)<1e-8*pressure
    gas=ct.Solution(name='gas',thermo='ideal-gas',species=[specs[n] for n in gasnames])
    gas.TPX=t,pressure,{'K':inp['K'],'Na':inp['Na']}
    phases=[(gas,inp['K']+inp['Na'])]
    for name in liquidnames:
        phase=ct.Solution(name=name,thermo='fixed-stoichiometry',species=[specs[name]])
        phase.TP=t,pressure
        phases.append((phase,0))
    mix=ct.Mixture(phases); mix.T=t; mix.P=pressure
    mix.equilibrate('TP',solver='vcs',rtol=1e-12,max_steps=10000)
    expected=dict(zip(mix.species_names,map(float,mix.species_moles)))
    for elem in ('Na','K'):
        balanced=sum(expected[n]*specs[n].composition.get(elem,0) for n in names)
        assert abs(balanced-inp[elem])<1e-8*inp[elem], (t,elem,balanced,inp[elem])
    charge=sum(expected[n]*specs[n].charge for n in names)
    assert abs(charge)<1e-8, (t,charge)
    scale=max(inp['Na'],inp['K'])
    maxdiff=max(abs(actual[n]-expected[n]) for n in names)/scale
    assert maxdiff<1e-7,(t,maxdiff,actual,expected)
    assert abs(result['max_kkt_residual'])<1e-8
    print(f'{t} K {"ion" if ion else "neutral"}: normalized max amount error={maxdiff:.3g}, charge={charge:.3g}, KNa={actual["KNa"]:.12g}, liquid='+str({n:actual[n] for n in liquidnames}))
    for n in names:
        if expected[n]>1e-10*scale:
            relative=abs(actual[n]-expected[n])/expected[n]
            assert relative<1e-5,(t,n,actual[n],expected[n],relative)
    if t==2500:
        assert actual['K2+']>0 and expected['K2+']>0
        print(f"  K2+: actual={actual['K2+']:.12g}, reference={expected['K2+']:.12g}, relative error={abs(actual['K2+']-expected['K2+'])/expected['K2+']:.3g}")
    if t==1010: assert actual['Na(L)']>1 and actual['K(L)']==0
    if ion:
        assert all(actual[n]>0 for n in ['Na+','K+','Na-','K-','e-'])
        print('  ion relative errors: '+str({n:abs(actual[n]-expected[n])/expected[n] for n in ['Na+','K+','Na-','K-','e-']}))
    return actual,expected

def run_pure_condensed(symbol, temperature):
    with tempfile.TemporaryDirectory() as temp:
        path=Path(temp)/'job.txt'
        path.write_text(f'<Noion>P=.1,T={temperature},[{symbol}]=1;',encoding='utf-8')
        proc=subprocess.run([str(exe),'--dos-file',str(path)],capture_output=True,encoding='utf-8',check=True)
    output=json.loads(proc.stdout)
    assert output['status']=='complete'
    point=output['points'][0]; result=point['result']; names=point['candidates']
    assert set(names)=={symbol,symbol+'2',symbol+'(L)'} and len(names)==3
    specs,phases,intervals=load_species(names)
    assert all(any(low<=temperature<=high for low,high in intervals[n]) for n in names)
    gas=ct.Solution(name='gas',thermo='ideal-gas',species=[specs[symbol],specs[symbol+'2']])
    gas.TPX=temperature,100000,{symbol:1}
    liquid=ct.Solution(name='liquid',thermo='fixed-stoichiometry',species=[specs[symbol+'(L)']])
    liquid.TP=temperature,100000
    mixture=ct.Mixture([(gas,1),(liquid,0)]); mixture.T=temperature; mixture.P=100000
    mixture.equilibrate('TP',solver='vcs',rtol=1e-12,max_steps=10000)
    reference=dict(zip(mixture.species_names,map(float,mixture.species_moles)))
    assert abs(sum(reference[n]*specs[n].composition.get(symbol,0) for n in names)-1)<1e-10
    assert mixture.phase_moles(0)==0 and abs(reference[symbol+'(L)']-1)<1e-10
    amount=output['input']['element_moles'][symbol]
    mass={'Na':0.02298977,'K':0.0390983}[symbol]
    assert abs(amount*mass-1)<1e-12
    actual={entry['name']:entry['amount_mol'] for entry in result['species']}
    assert set(actual)==set(names)
    for entry in result['species']:
        assert entry['phase']==phases[entry['name']]
        assert abs(entry['amount_mol']/amount-reference[entry['name']])<1e-10
    assert abs(sum(actual[n]*specs[n].composition.get(symbol,0) for n in names)-amount)<1e-10*amount
    assert result['properties']['ideal_gas_volume_m3']==0 and 'volume_warning' in result
    thermo=specs[symbol+'(L)'].thermo
    enthalpy=amount*thermo.h(temperature)/1000
    entropy=amount*thermo.s(temperature)/1000
    expected={'enthalpy_J':enthalpy,'entropy_J_per_K':entropy,
              'gibbs_energy_J':enthalpy-temperature*entropy,
              'frozen_heat_capacity_J_per_K':amount*thermo.cp(temperature)/1000}
    for key,value in expected.items():
        assert abs(result['properties'][key]-value)<1e-10*max(1,abs(value)),(symbol,temperature,key,result['properties'][key],value)
    print(f'{symbol} {temperature} K: zero gas, liquid stable, balance and H/S/G/Cp match Cantera')

def run_chlorides():
    # DEL and the exact Cl=Na+K balance leave only salts and argon.
    # For each metal, a condensed phase bounds the monomer activity.
    # The gas-only amount follows from the quadratic dimer balance.
    import math
    names={'KCl','NaCl','K2Cl2','Na2Cl2','KCl(cr)','KCl(L)','NaCl(cr)','NaCl(L)'}
    specs,_,_=load_species(names)
    temps=[500,850,1000,1200,1500,2000,2400,3000,3500,4000]
    with tempfile.TemporaryDirectory() as temp:
        path=Path(temp)/'salts.inp'
        for axis in ('P=.1','V=1'):
            for feed in ('(55%K1Cl),(35%NaCl),(10%Ar)','[K]=1,[Na]=1,[Cl]=2,[Ar]=1'):
                path.write_text(f'<Noion>{axis},T='+','.join(map(str,temps))+f',{feed},DEL=K,Na,Cl,Cl2;',encoding='ascii')
                output=json.loads(subprocess.check_output([exe,'--dos-file',path]))
                atoms=output['input']['element_moles']
                assert len(output['points'])==len(temps)
                for t,point in zip(temps,output['points']):
                    def g(name):
                        thermo=specs[name].thermo
                        return (thermo.h(t)-t*thermo.s(t))/(ct.gas_constant*t)
                    fits={}
                    for metal,switch in (('K',1044),('Na',1074)):
                        monomer=metal+'Cl'
                        dimer=metal+'2Cl2'
                        phase=monomer+('(cr)' if t<switch else '(L)')
                        fits[metal]=(monomer,dimer,phase,math.exp(g(phase)-g(monomer)),
                                     math.exp(2*g(monomer)-g(dimer)))

                    # scale = standard pressure times gas volume / RT, in mol.
                    def inventory(scale):
                        result={'Ar':atoms['Ar']}
                        for metal,(monomer,dimer,phase,saturation,beta) in fits.items():
                            total=atoms[metal]/scale
                            activity=min(saturation,2*total/(1+math.sqrt(1+8*beta*total)))
                            result[monomer]=scale*activity
                            result[dimer]=scale*beta*activity**2
                            result[phase]=max(0.,atoms[metal]-result[monomer]-2*result[dimer])
                        return result

                    def gas_moles(scale):
                        return sum(v for name,v in inventory(scale).items() if '(' not in name)
                    if axis=='V=1':
                        scale=1e5/(ct.gas_constant/1000*t)
                    else:
                        # At one bar, gas moles equal scale.
                        lo,hi=atoms['Ar'],atoms['Ar']+atoms['Na']+atoms['K']
                        for _ in range(60):
                            scale=(lo+hi)/2
                            if gas_moles(scale)>scale: lo=scale
                            else: hi=scale
                    state=point['result']
                    amounts={s['name']:s['amount_mol'] for s in state['species']}
                    expected=inventory(scale)
                    assert set(expected)<=set(amounts) and state['temperature_K']==t
                    assert abs(state['pressure_Pa']*scale/(1e5*gas_moles(scale))-1)<1e-8
                    for name,v in amounts.items():
                        assert abs(v-expected.get(name,0.))<1e-8,(axis,t,name,v,expected)
    print('KCl/NaCl: 40 TP/TV states match Cantera thermochemistry and independent vapor balances')

def run_saturation_limits():
    import math
    species,_,_=load_species({'Na','Na2','Na(L)','K','K2','K(L)'})
    def vapor(metal,temperature,dimer=True):
        # Equality of chemical potentials gives each gas partial pressure
        # directly from the liquid. Cantera uses kmol, Pa and J.
        def g(name):
            fit=species[name].thermo
            return (fit.h(temperature)/temperature-fit.s(temperature))/ct.gas_constant
        liquid=g(metal+'(L)')
        names=[metal,metal+'2'] if dimer else [metal]
        return {name:species[name].thermo.reference_pressure*math.exp(n*liquid-g(name))
                for n,name in enumerate(names,1)}

    with tempfile.TemporaryDirectory() as temp:
        path=Path(temp)/'saturation.inp'
        def run(source):
            path.write_text(source,encoding='ascii')
            result=subprocess.run([exe,'--dos-file',path],capture_output=True)
            assert result.returncode==3,(source,result.stderr)
            point,=json.loads(result.stdout)['points']
            assert point['status']=='partial'
            return point

        low=sum(vapor('Na',math.nextafter(1000.,0.)).values())
        high=sum(vapor('Na',1000.).values())
        assert low<19507.9984<high
        sodium=run('<Noion>V=2,T=1000,PA=.015,.0195079984,.01,(100%Na);')
        assert [x['status'] for x in sodium['nozzle_condition_results']]==['ok','error','ok']
        for section,p in zip(sodium['nozzle']['sections'],(15000.,10000.),strict=True):
            pressure=sum(vapor('Na',section['exit_state']['temperature_K']).values())
            assert math.isclose(pressure,p,rel_tol=1e-10)

        for dimer in (False,True):
            press=vapor('K',1000.,dimer)
            gas={k:2*p/(ct.gas_constant*1000.) for k,p in press.items()}
            liquid=1/39.0983-gas['K']-2*gas.get('K2',0)
            assert liquid>0
            def residual(t,p):
                # The gas fractions and all condensed amounts are frozen.
                change=0.
                for name,n in {**gas,'K(L)':liquid}.items():
                    fit=species[name].thermo
                    change+=n*(fit.s(t)-fit.s(1000.))
                return change-sum(gas.values())*ct.gas_constant*math.log(p/sum(press.values()))
            floor=species['K(L)'].thermo.min_temp
            assert residual(floor,1.)>0>residual(floor,3000.)
            suffix='' if dimer else ',DEL=K2'
            potassium=run(f'<Noion<Frex>V=2,T=1000,PA=.000001,.003,(100%K){suffix};')
            assert [x['status'] for x in potassium['nozzle_condition_results']]==['error','ok']
            outlet,=potassium['nozzle']['sections']
            assert abs(residual(outlet['exit_state']['temperature_K'],3000.))<1e-6
    print('Na/K: saturation pressure jump and frozen liquid limits match Cantera')


if __name__=='__main__':
    run_saturation_limits()
    run_chlorides()
    for t,ion,pressure in [(1300,False,0.1),(1010,False,0.1),(4000,True,0.1),(2500,True,0.01)]: run_case(t,ion,pressure)
    for symbol in ('Na','K'):
        for temperature in (600,900): run_pure_condensed(symbol,temperature)
