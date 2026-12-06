"""Optional: py -3.12 tests/dos_mx_ion_cantera.py <ethermo.exe>.

Checks actual DOS ionized MX output against independent Cantera/SciPy NASA9
calculations, not the experimental accuracy of the data or nonideal mixtures.
"""
from pathlib import Path
import json,sys,subprocess,tempfile
import cantera as ct
import numpy as np
from scipy.optimize import brentq, root as scipy_root
from scipy.special import logsumexp
if len(sys.argv)!=2:
    raise SystemExit('Usage: py -3.12 tests/dos_mx_ion_cantera.py <ethermo.exe>')
import nasa_alkali_cantera as nasa
exe=Path(sys.argv[1]).resolve()
gas_names=['K','Na','K2','Na2','KNa','K+','Na+','K-','Na-','K2+','e-']
liquid_names=['K(L)','Na(L)']
names=gas_names+liquid_names
species, phases, _ = nasa.load_species(names)
assert all(phases[n]=='gas' for n in gas_names)
assert all(phases[n]=='condensed' for n in liquid_names)
for name in liquid_names:
    record=dict(species[name].input_data)
    record['equation-of-state']={'model':'constant-volume','molar-density':'1.0e9 kmol/m^3'}
    species[name]=ct.Species.from_dict(record)

def reference(T,P):
    gas=ct.Solution(name='gas',thermo='ideal-gas',species=[species[n] for n in gas_names])
    liq=ct.Solution(name='solution',thermo='ideal-condensed',species=[species[n] for n in liquid_names])
    gas.TPX=T,P,{'K':.5,'Na':.5}
    liq.TPX=T,P,{'K(L)':.5,'Na(L)':.5}
    mix=ct.Mixture([(gas,1.),(liq,1.)]);mix.T=T;mix.P=P
    mix.equilibrate('TP',solver='vcs',rtol=1e-13,max_steps=50000)
    amount=dict(zip(mix.species_names,map(float,mix.species_moles)))
    balances={elem:sum(amount[n]*species[n].composition.get(elem,0) for n in names) for elem in ('K','Na')}
    pos=sum(amount[n]*max(species[n].charge,0) for n in gas_names)
    neg=sum(amount[n]*max(-species[n].charge,0) for n in gas_names)
    assert max(abs(v-1) for v in balances.values())<1e-8,balances
    ng=sum(amount[n] for n in gas_names); nl=sum(amount[n] for n in liquid_names)
    affinity=None
    if ng:
        assert pos>0 and neg>0 and abs(pos-neg)<1e-7*max(pos,neg),(pos,neg)
    else:
        assert pos==0 and neg==0 and nl>0
        lambdas={n[:-3]: (species[n].thermo.h(T)-T*species[n].thermo.s(T))/(ct.gas_constant*T)
                 + np.log(amount[n]/nl) for n in liquid_names}
        def weights(phi):
            return np.array([species[n].composition.get('K',0)*lambdas['K']
                             +species[n].composition.get('Na',0)*lambdas['Na']
                             +species[n].charge*phi
                             -(species[n].thermo.h(T)-T*species[n].thermo.s(T))/(ct.gas_constant*T)
                             for n in gas_names])
        charge=np.array([species[n].charge for n in gas_names])
        positive=charge>0; negative=charge<0
        def logcharge(phi):
            w=weights(phi)
            return logsumexp(w[positive],b=charge[positive])-logsumexp(w[negative],b=-charge[negative])
        phi=brentq(logcharge,-10000,10000)
        affinity=logsumexp(weights(phi))-np.log(P/100000)
        assert affinity < -1e-8,affinity
    h=sum(amount[n]*species[n].thermo.h(T)/1000 for n in names)
    s=sum(amount[n]*species[n].thermo.s(T)/1000 for n in names)
    for group,total in ((gas_names,ng),(liquid_names,nl)):
        if total:
            for n in group:
                if amount[n]>0:
                    s-=ct.gas_constant/1000*amount[n]*(np.log(amount[n]/total)+(np.log(P/100000) if group==gas_names else 0))
    return {'T_K':T,'P_Pa':P,'amount_mol':amount,'gas_mol':ng,'liquid_mol':nl,
            'charge_positive_mol':pos,'charge_negative_mol':neg,'relative_charge_error':abs(pos-neg)/max(pos,neg) if ng else 0,
            'H_J':h,'S_J_K':s,'G_J':h-T*s,'absent_gas_log_affinity':affinity}

def properties(n,T,P):
    h=sum(n[i]*species[name].thermo.h(T)/1000 for i,name in enumerate(names))
    s=sum(n[i]*species[name].thermo.s(T)/1000 for i,name in enumerate(names))
    ng=sum(n[:len(gas_names)]);nl=sum(n[len(gas_names):])
    for i,name in enumerate(names):
        if n[i]>0:
            gas=i<len(gas_names)
            s-=ct.gas_constant/1000*n[i]*(np.log(n[i]/(ng if gas else nl))+(np.log(P/1e5) if gas else 0))
    return {'H_J':float(h),'S_J_K':float(s),'G_J':float(h-T*s)}

def refine(r):
    """Independent chemical potential root in log amounts; zero condensed volume."""
    T,P=r['T_K'],r['P_Pa']
    initial=np.array([r['amount_mol'][n] for n in names])
    assert np.all(initial>0)
    charges=np.array([species[n].charge for n in gas_names])
    positive=charges>0;negative=charges<0
    g=np.array([(species[n].thermo.h(T)-T*species[n].thermo.s(T))/(ct.gas_constant*T) for n in names])
    def equations(logn):
        n=np.exp(logn);ng=n[:len(gas_names)].sum();nl=n[len(gas_names):].sum()
        mu=g+logn-np.r_[np.full(len(gas_names),np.log(ng)),np.full(len(liquid_names),np.log(nl))]
        mu[:len(gas_names)]+=np.log(P/1e5)
        lam_k,lam_na,phi=mu[0],mu[1],-mu[gas_names.index('e-')]
        residual=[]
        for i,name in enumerate(gas_names):
            if name in ('K','Na','e-'):continue
            sp=species[name]
            residual.append(mu[i]-sp.composition.get('K',0)*lam_k-sp.composition.get('Na',0)*lam_na-sp.charge*phi)
        k=sum(n[i]*species[name].composition.get('K',0) for i,name in enumerate(names))
        sodium=sum(n[i]*species[name].composition.get('Na',0) for i,name in enumerate(names))
        logq=logsumexp(logn[:len(gas_names)][positive],b=charges[positive])-logsumexp(logn[:len(gas_names)][negative],b=-charges[negative])
        return np.r_[k-1,sodium-1,logq,residual,mu[-2]-lam_k,mu[-1]-lam_na]
    solution=scipy_root(equations,np.log(initial),tol=1e-12)
    error=np.max(np.abs(equations(solution.x)))
    assert error<1e-11,(solution.message,error)
    return np.exp(solution.x),error

def trace_control():
    """A <-> A+ + e, q near 1e-150; balance charge independently of bulk."""
    g=300*np.log(10.)
    f=lambda y:2*y-np.log1p(-2*np.exp(y))+g
    logq=brentq(f,-1000.,-1.)
    q=np.exp(logq)
    assert abs(logq+150*np.log(10.))<1e-10 and abs(f(logq))<1e-11
    return q


for pressure in (450000.0,1000000.0):
    expected=reference(1300.0,pressure)
    if expected['gas_mol']:
        refined,error=refine(expected)
        assert error<1e-11
    else:
        refined=np.array([expected['amount_mol'][n] for n in names])
    with tempfile.TemporaryDirectory() as temp:
        path=Path(temp)/'mx.txt'
        path.write_text(f'<Ion>P={pressure/1e6},T=1300,[K]=1,[Na]=1,MX1=k*K,k*Na;',encoding='utf-8')
        proc=subprocess.run([str(exe),'--dos-file',str(path)],capture_output=True,encoding='utf-8')
    if proc.returncode:
        raise AssertionError((pressure,proc.returncode,proc.stdout,proc.stderr))
    document=json.loads(proc.stdout);point=document['points'][0]; result=point['result']
    assert document['status']=='complete' and point['status']=='ok'
    assert result['model']=='ideal-gas-ideal-solution' and result['ionized'] is True
    assert any('ion' in w.casefold() or 'ион' in w.casefold() for w in document['warnings'])
    assert any('смешиваемость' in w for w in document['warnings'])
    basis=document['input']['element_moles']['K']
    assert basis>0 and abs(document['input']['element_moles']['Na']/basis-1)<1e-12
    assert abs(basis*(.0390983+.02298977)-1)<1e-12
    actual={entry['name']:entry for entry in result['species']}
    assert set(actual)==set(names),(set(actual),set(names))
    for name in names:
        assert actual[name]['phase']==phases[name]
        assert actual[name]['charge']==species[name].charge
        assert actual[name].get('solution_group')==('MX1' if name in liquid_names else None)
    amounts=np.array([actual[name]['amount_mol']/basis for name in names])
    assert np.all(np.isfinite(amounts)) and np.all(amounts>=0)
    for elem in ('K','Na'):
        assert abs(sum(amounts[i]*species[n].composition.get(elem,0) for i,n in enumerate(names))-1)<1e-9
    charges=np.array([species[n].charge for n in names])
    positive=float(sum(amounts[i]*max(charges[i],0) for i in range(len(names))))
    negative=float(sum(amounts[i]*max(-charges[i],0) for i in range(len(names))))
    if expected['gas_mol']:
        assert positive>0 and negative>0 and abs(positive-negative)<1e-9*max(positive,negative)
        assert abs(result['charge_residual_mol']/basis-(positive-negative))<1e-9*max(positive,negative)
        for i,name in enumerate(names):
            assert refined[i]>0 and abs(amounts[i]/refined[i]-1)<2e-6,(name,amounts[i],refined[i])
    else:
        assert all(amounts[i]==0 for i in range(len(gas_names))) and positive==negative==0
        assert result['properties']['ideal_gas_volume_m3']==0
        assert any('объём конденсата неизвестен' in w for w in document['warnings'])
    assert np.max(np.abs(amounts-refined))<1e-8
    expected_props=properties(refined,1300.0,pressure)
    expected_props['Cp_J_K']=sum(refined[i]*species[name].thermo.cp(1300.0)/1000 for i,name in enumerate(names))
    for key,refkey in (('enthalpy_J','H_J'),('entropy_J_per_K','S_J_K'),('gibbs_energy_J','G_J'),('frozen_heat_capacity_J_per_K','Cp_J_K')):
        got=result['properties'][key]/basis;want=expected_props[refkey]
        assert abs(got-want)<1e-7*max(1,abs(want)),(pressure,key,got,want)
    assert result['max_kkt_residual']<1e-8
    print(f'DOS ion MX {pressure/1e6:g} MPa: species, charge, H/S/G/Cp match independent reference')

with tempfile.TemporaryDirectory() as temp:
    path=Path(temp)/'mx.txt'
    path.write_text('<Ion>P=.45,T=1300,[K]=1,[Na]=1,MX1=k*K(1$0$0$0),k*Na;',encoding='utf-8')
    proc=subprocess.run([str(exe),'--dos-file',str(path)],capture_output=True)
    assert proc.returncode==2 and not proc.stdout and b'MX1/MX2' in proc.stderr
    path.write_text('<Ion>P=.1,T=371.01,[Na]=1,MX1=k*Na;',encoding='utf-8')
    proc=subprocess.run([str(exe),'--dos-file',str(path)],capture_output=True,encoding='utf-8')
    assert proc.returncode==3 and 'ambiguous' in json.loads(proc.stdout)['points'][0]['error']
    path.write_text('<Ion>P=.1,T=1300,[Na]=1,MX1=k*Na;',encoding='utf-8')
    proc=subprocess.run([str(exe),'--dos-file',str(path),'--candidates','Na,Na2,Na(L),Na+'],capture_output=True,encoding='utf-8')
    assert proc.returncode==3 and 'e-' in json.loads(proc.stdout)['points'][0]['error']
