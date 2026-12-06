"""Independent fixed-T,V DOS checks; requires Cantera. Same data, not ASTRA validation."""
import json, math, subprocess, sys, tempfile
from pathlib import Path
import cantera as ct
import nasa_alkali_cantera as nasa

exe = Path(sys.argv[1]).resolve()
R = ct.gas_constant / 1000
T, P = 1300., 1e6
basis = 1 / (.0390983 + .02298977)

def near(actual, expected, tolerance=2e-5):
    assert math.isfinite(actual) and abs(actual-expected) <= tolerance*max(1,abs(expected)), (actual,expected)

def run(text, names, *flags):
    with tempfile.TemporaryDirectory(prefix='ethermo-tv-condensed-') as td:
        path=Path(td)/'job.txt'
        path.write_text(text,encoding='utf-8')
        candidate_args=[] if names is None else ['--candidates',','.join(names)]
        return subprocess.run([str(exe),'--dos-file',str(path),*candidate_args,*flags],capture_output=True,encoding='utf-8')

for ion in (False, True):
    gases=['K','Na','K2','Na2','KNa']
    if ion: gases += ['K+','Na+','K-','Na-','K2+','e-']
    liquids=['K(L)','Na(L)']
    names=gases+liquids
    species, phases, _=nasa.load_species(names)
    gas=ct.Solution(name='gas',thermo='ideal-gas',species=[species[n] for n in gases])
    gas.TPX=T,P,{'K':1,'Na':1}
    components=[(gas,2*basis)]
    for name in liquids:
        data=dict(species[name].input_data)
        data['equation-of-state']={'model':'constant-volume','molar-volume':'1e-20 m^3/kmol'}
        phase=ct.Solution(name=name,thermo='fixed-stoichiometry',species=[ct.Species.from_dict(data)])
        phase.TP=T,P
        components.append((phase,0.))
    mix=ct.Mixture(components);mix.T,mix.P=T,P
    mix.equilibrate('TP',solver='vcs',rtol=1e-12,max_steps=50000)
    expected=dict(zip(mix.species_names,map(float,mix.species_moles)))
    assert sum(expected[n] for n in liquids)>1e-6
    volume=sum(expected[n] for n in gases)*R*T/P
    source=f'<{"Ion" if ion else "Noion"}>V={volume:.17g},T={T},[K]=1,[Na]=1;'
    proc=run(source,names)
    assert proc.returncode==0,(proc.returncode,proc.stdout,proc.stderr)
    doc=json.loads(proc.stdout); assert doc['status']=='complete'
    state=doc['points'][0]['result']
    assert state['volume_model']=='gas_only_condensed_volume_ignored'
    assert any('конденсат' in warning.lower() for warning in doc['warnings'])
    near(state['pressure_Pa'],P);near(state['properties']['ideal_gas_volume_m3'],volume,1e-8)
    actual={x['name']:x['amount_mol'] for x in state['species']}
    assert set(actual)==set(names)
    for n in names: near(actual[n],expected[n],2e-4)
    for element in ('K','Na'):
        near(sum(actual[n]*species[n].composition.get(element,0) for n in names),basis,1e-8)
    assert abs(sum(actual[n]*species[n].charge for n in names))<1e-8
    near(sum(actual[n] for n in gases)*R*T/state['pressure_Pa'],volume,1e-8)
    assert state['max_kkt_residual']<=1e-8
    auto=run(source,None)
    assert auto.returncode==0,(auto.returncode,auto.stdout,auto.stderr)
    auto_doc=json.loads(auto.stdout)
    assert auto_doc['status']=='complete' and set(auto_doc['points'][0]['candidates'])==set(names)
    auto_state=auto_doc['points'][0]['result']
    assert auto_state['volume_model']=='gas_only_condensed_volume_ignored'
    near(auto_state['pressure_Pa'],P)
    auto_amounts={x['name']:x['amount_mol'] for x in auto_state['species']}
    assert set(auto_amounts)==set(names)
    for n in names: near(auto_amounts[n],expected[n],2e-4)
    text=run(source,names,'--dos-output')
    assert text.returncode==0 and 'объём конденсата не учитывается' in text.stdout
    print(('ionized' if ion else 'neutral')+' V,T with condensate agrees with Cantera/VCS')
