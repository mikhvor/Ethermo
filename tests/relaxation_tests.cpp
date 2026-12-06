#include "relaxation.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ethermo;
using namespace ethermo::relaxation_test;
void check(bool v,const char* m){if(!v) throw std::runtime_error(m);}
void near(double a,double b,double e,const char* m){if(!std::isfinite(a)||std::abs(a-b)>e) {std::cerr<<m<<" expected "<<b<<" got "<<a<<'\n';throw std::runtime_error(m);}}
template<class F> void reject(F f,const char* m){try{f();}catch(const std::exception&){return;}throw std::runtime_error(m);}
const std::vector<SyntheticSpecies> data={{{"H2",{0,2,0,0},false,{},true,0,"synthetic"},true},{{"H",{0,1,0,0},false,{},true,0,"synthetic"},true}};
RelaxRequest req(double tau=0.1,double rtol=1e-8,double scale=1){return {1000,100000,tau,2,rtol,{{"H2",.9*scale,1},{"H",.2*scale,1}}};}
int main(){try{
// Independent SciPy Radau and DOP853 synthetic references, not experiment.
const double ts[]={.1,1,2}, refs[][2]={{.8844749359876,.2310501280248},{.7430352010581,.5139295978839},{.6390162066634,.7219675866732}};
for(int j=0;j<3;j++){double errors[2]={};for(int m=0;m<2;m++){auto r=req(ts[j],m?1e-8:1e-6); double previous=0; double last_g=gas_constant*1000*(.9*std::log(.9/1.1)+.2*std::log(.2/1.1)); unsigned observed=0; Options o;o.accepted_observer=[&](const RelaxPoint& p){check(p.tau>previous,"observer ordering");previous=p.tau;++observed;check(p.G_J<=last_g+64*std::numeric_limits<double>::epsilon()*gas_constant*1000*std::max({1.1,std::abs(last_g/(gas_constant*1000)),std::abs(p.G_J/(gas_constant*1000))}),"observer Gibbs increase");last_g=p.G_J;check(p.amounts[0]>0&&p.amounts[1]>0,"observer positivity");near(2*p.amounts[0]+p.amounts[1],2,2.1e-9,"observer balance");for(double x:p.element_residuals_mol)check(std::abs(x)<2.1e-9,"observer all balances");};auto z=run(r,data,o);check(z.complete&&z.tau==ts[j]&&observed==z.diagnostics.accepted_steps,"complete and observer");for(int i=0;i<2;i++){double e=std::abs(z.species[i].amount_mol-refs[j][i]);check(e<(m?2e-6:2e-5),"SciPy error");errors[m]=std::max(errors[m],e);} } check(errors[1]<errors[0],"tighter tolerance convergence");}
for(double scale:{1e-20,1.,1e20}){auto q=req(.1,1e-8,scale);auto z=run(q,data);check(z.complete,"scale complete");near(z.species[0].amount_mol/scale,refs[0][0],2e-6,"scale result");near(z.element_residuals_mol[1]/scale,0,2.1e-9,"scale balance");for(int i:{0,2,3})check(z.element_residuals_mol[i]==0,"zero element balance");}
auto q=req();q.points=101;auto z=run(q,data);check(z.complete&&z.trajectory.size()==101,"101 points");for(unsigned j=0;j<101;j++){auto &p=z.trajectory[j];check(p.reached&&p.index==j&&p.tau==(j==100?q.target_tau:q.target_tau*(double(j)/100)),"exact checkpoint");}
auto slow=req(1e199);for(auto& x:slow.species)x.mobility=1e-200;auto zs=run(slow,data);check(zs.complete,"small mobility");near(zs.species[0].amount_mol,refs[0][0],2e-6,"mobility scaling");
auto zero=req(0);for(auto& x:zero.species)x.mobility=0;zero.points=3;auto zz=run(zero,data);check(zz.complete&&!zz.diagnostics.linear_residual&&zz.trajectory[2].tau==0,"zero tau");
auto singular=req();for(auto& x:singular.species)x.mobility=0;auto zi=run(singular,data);check(!zi.complete&&zi.tau==0&&zi.diagnostics.reason&&!zi.trajectory[1].reached,"singular incomplete");
auto tiny=req();tiny.species[0].amount_mol=4e-312;tiny.species[1].amount_mol=3e-312;auto zt=run(tiny,data);check(!zt.complete&&zt.tau==0&&zt.diagnostics.reason,"subnormal tolerance incomplete");
Options limit;limit.max_attempts=5;auto zl=run(req(2),data,limit);check(!zl.complete&&zl.diagnostics.reason&&!zl.trajectory.back().reached&&zl.tau>0&&zl.tau<2&&zl.trajectory[0].reached,"attempt limit and last internal point");
Options rejected;rejected.reject_stage=[](){return true;};auto zr=run(req(),data,rejected);check(!zr.complete&&zr.diagnostics.rejected_steps>0,"stage refusal");
std::vector<SyntheticSpecies> rankdata={{{"CH4",{1,4,0,0},false,{},true,0,"synthetic"},true},{{"CO2",{1,0,2,0},false,{},true,0,"synthetic"},true}};
RelaxRequest badrank{1000,100000,.1,2,1e-8,{{"CH4",1,1e-20},{"CO2",1,1}}};auto zb=run(badrank,rankdata);check(!zb.complete&&zb.diagnostics.reason,"ill-conditioned rank incomplete");
auto invalidneutral=data;invalidneutral[0].neutral=false;reject([&]{run(req(),invalidneutral);},"ion/unknown neutral accepted");auto invalidphase=data;invalidphase[0].species.condensed=true;reject([&]{run(req(),invalidphase);},"condensate accepted");
auto mislabeled_charge=data;mislabeled_charge[0].species.charge=1;reject([&]{run(req(),mislabeled_charge);},"charged species marked neutral accepted");
auto fixed=req();fixed.species[1].mobility=0;auto zf=run(fixed,data);check(zf.complete,"zero mobility partial");near(zf.species[0].amount_mol,.9,1e-14,"fixed H2");near(zf.species[1].amount_mol,.2,1e-14,"fixed H");
auto rev=req();std::reverse(rev.species.begin(),rev.species.end());auto zv=run(rev,data);check(zv.complete,"reversed");near(zv.species[1].amount_mol,refs[0][0],2e-6,"permutation");
auto ex=req();ex.species[0].amount_mol=1e-300;ex.species[1].amount_mol=1e100;ex.species[0].mobility=1e300;ex.species[1].mobility=1e-100;auto de=derivative(ex,data);for(double v:de.values)check(std::isfinite(v),"finite extreme derivative");
std::vector<SyntheticSpecies> ch={{ {"CH4",{1,4,0,0},false,{},true,0,"synthetic"},true},{{"CO2",{1,0,2,0},false,{},true,0,"synthetic"},true}};RelaxRequest cq{1000,100000,1,2,1e-8,{{"CH4",1,1},{"CO2",1,1}}};auto dc=derivative(cq,ch);check(dc.independent_rows.size()==2,"dependent rank");auto zc=run(cq,ch);check(zc.complete,"rank N complete");near(zc.species[0].amount_mol,1,1e-12,"rank N stationary");near(zc.species[1].amount_mol,1,1e-12,"rank N stationary 2");
// All dependent CHO rows remain conserved at every accepted step for each scale.
for(double scale:{1e-20,1.,1e20}){RelaxRequest r{1000,100000,.2,3,1e-8,{{"CH4",scale,1},{"CO2",scale,1}}};unsigned seen=0;Options o;o.accepted_observer=[&](const RelaxPoint& p){++seen;check(p.amounts.size()==2,"CHO observer size");const double expected[]={2*scale,4*scale,2*scale};for(int i=0;i<3;i++){check(std::abs(p.element_residuals_mol[i])/expected[i]<=1e-9+128*std::numeric_limits<double>::epsilon(),"dependent CHO balance");}check(p.element_residuals_mol[3]==0,"zero nitrogen balance");};auto z=run(r,ch,o);check(z.complete&&seen>0&&seen==z.diagnostics.accepted_steps,"dependent CHO scale");}
// Stop after a reached checkpoint and one later internal accepted state.
auto partial=req(.1);partial.points=3;bool stop=false;Options stalled;stalled.accepted_observer=[&](const RelaxPoint& p){if(p.tau>.055)stop=true;};stalled.reject_stage=[&](){return stop;};auto zp=run(partial,data,stalled);check(!zp.complete&&zp.trajectory[0].reached&&zp.trajectory[1].reached&&!zp.trajectory[2].reached&&zp.tau>zp.trajectory[1].tau&&zp.tau<zp.trajectory[2].tau,"incomplete after checkpoint");check(zp.diagnostics.reason->find("minimum step")!=std::string::npos,"minimum step diagnostic");
// Positive D lost to underflow must be diagnosed, not silently zeroed.
auto du=req();du.species[1].mobility=std::numeric_limits<double>::denorm_min();auto zd=run(du,data);check(!zd.complete&&zd.tau==0&&zd.diagnostics.reason&&zd.diagnostics.reason->find("Mobility times amount is unrepresentable")!=std::string::npos,"positive D underflow");
// Finite inputs whose total amount overflows must be rejected explicitly.
auto ov=req();ov.species[0].amount_mol=1e308;ov.species[1].amount_mol=1e308;reject([&]{run(ov,data);},"initial amount overflow accepted");
for(int bad=0;bad<6;bad++){auto b=req();if(bad==0)b.species[0].amount_mol=0;if(bad==1)b.species[0].mobility=-1;if(bad==2)b.temperature_K=0;if(bad==3)b.pressure_Pa=0;if(bad==4)b.species[1].name="H2";if(bad==5)b.points=1;reject([&]{run(b,data);},"invalid input accepted");}
std::cout<<"relaxation numerical checks passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
