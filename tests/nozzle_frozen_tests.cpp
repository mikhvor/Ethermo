#include "nozzle_frozen.hpp"
#include "command.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
void check(bool v,const char* msg){if(!v)throw std::runtime_error(msg);}
template<class F> void reject(F f){bool caught=false;try{f();}catch(const std::runtime_error&){caught=true;}check(caught,"invalid frozen request accepted");}

void check_overlay_joins(NozzleRequest q,const Species& h) {
 auto n=h;
 n.name="N";n.atoms={};n.atoms[3]=1;
 auto low=h.intervals[0],high=low;
 low.maximum_K=1600;high.minimum_K=1600;
 low.coefficients[7]=10;low.coefficients[8]=.05;
 n.intervals={low,high};
 q.chamber.candidates.push_back("N");
 q.chamber.element_moles[1]=1000;
 q.chamber.element_moles[3]=1e-12;
 q.basis_kg=*element_basis_kg(q.chamber.element_moles);
 std::vector<std::string> warnings;
 FrozenSearch search{warnings};
 const FrozenFlowOptions opts{false,false,&search};
 const auto reject_join=[&](const std::vector<Species>& data,const char* expected="discontinuous") {
  try { (void)solve_nozzle_frozen_chamber(q,data,opts); }
  catch(const std::runtime_error& error) {
   if(std::string(error.what()).find(expected)==std::string::npos)throw;
   return;
  }
  throw std::runtime_error("invalid frozen join accepted");
 };
 reject_join({h,n});
 search.incomp_overlay=true;
 auto reference=n;reference.intervals=h.intervals;
 const auto continuous=solve_nozzle_frozen_chamber(q,{h,reference},opts);
 check(warnings.empty(),"continuous join warning");
 const auto frozen=solve_nozzle_frozen_chamber(q,{h,n},opts);
 check(frozen.exit.temperature_K<1600 && std::abs(frozen.exit.temperature_K-continuous.exit.temperature_K)<1e-6,
       "negligible join changed exit temperature");
 check(warnings.size()==1 && warnings[0].find("N.")!=std::string::npos,"missing frozen mixture warning");
 check(frozen.chamber.amounts.size()==2 && frozen.exit.amounts.size()==2,"trace species removed");
 for(size_t i=0;i<2;++i) {
  const auto& a=frozen.exit.amounts[i];
  check(a.name==frozen.chamber.amounts[i].name && a.moles==frozen.chamber.amounts[i].moles && a.moles>0,
        "frozen amount lost at join");
 }
 auto bad=n;
 bad.intervals[0].coefficients[7]=1e6;
 reject_join({h,bad},"1600 К у N скачок энтальпии");
 // The same discontinuity is outside the path to a warmer outlet.
 auto warm=q;warm.exit_pressure_Pa=150000;
 warnings.clear();
 const auto valid=solve_nozzle_frozen_chamber(warm,{h,bad},opts);
 check(std::abs(valid.exit.temperature_K-2000*std::pow(.75,.4))<1e-6,
       "inaccessible cold interval changed a warm outlet");
 check(warnings.size()==1 && warnings[0].find("1600 К у N скачок энтальпии")!=std::string::npos,
       "missing discontinuity warning above a frozen limit");
 bad=n;bad.intervals[0].coefficients[8]=1e3;
 reject_join({h,bad},"1600 К у N скачок энтропии");
 bad=n;bad.intervals[0].maximum_K=1599;
 reject_join({h,bad},"gap");
 bad=n;bad.intervals[0].maximum_K=1601;
 reject_join({h,bad},"overlap");
 bad=n;bad.intervals[0].minimum_K=1600;
 reject_join({h,bad},"bounds invalid");
 // Two opposite jumps are each below one epsilon of the mixture
 // entropy. Their sum of absolute contributions is not.
 n.intervals[0].coefficients[8]=2.75;
 (void)solve_nozzle_frozen_chamber(q,{h,n},opts);
 auto o=n;o.name="O";o.atoms={};o.atoms[2]=1;
 o.intervals[0].coefficients[8]=-2.75;
 q.chamber.element_moles[2]=1e-12;
 q.chamber.candidates.push_back("O");
 q.basis_kg=*element_basis_kg(q.chamber.element_moles);
 reject_join({h,n,o},"скачок энтропии");
}

int main(){try{
 Interval interval{500,3000,{}};interval.coefficients[2]=2.5;
 Species h{"H",{0,1,0,0},false,{interval},false,0,"analytic"};std::vector<Species> data{h};
 NozzleRequest req;req.chamber={2000,200000,{}, {"H"},false};req.chamber.element_moles[1]=1;
 req.exit_pressure_Pa=100000;req.minimum_K=1000;req.maximum_K=2200;req.basis_kg=*element_basis_kg(req.chamber.element_moles);
 check_overlay_joins(req,h);
 auto result=solve_nozzle_frozen_chamber(req,data);const double t=2000*std::pow(.5,.4);
 check(std::abs(result.exit.temperature_K-t)<1e-6,"analytic temperature");
 check(std::abs(result.velocity_m_s/std::sqrt(2*2.5*gas_constant*(2000-t)/req.basis_kg)-1)<1e-8,"analytic speed");
 check(result.exit.amounts.size()==result.chamber.amounts.size()&&result.exit.amounts[0].moles==result.chamber.amounts[0].moles,"composition not frozen");
 check(std::abs(result.entropy_residual_J_per_K)<1e-8&&result.temperature_bracket_K[0]<=result.exit.temperature_K&&result.exit.temperature_K<=result.temperature_bracket_K[1],"entropy or bracket");
 auto bad=req;bad.exit_pressure_Pa=req.chamber.pressure_Pa;reject([&]{solve_nozzle_frozen_chamber(bad,data);});
 bad=req;bad.basis_kg*=2;reject([&]{solve_nozzle_frozen_chamber(bad,data);});
 bad=req;bad.minimum_K=1800;reject([&]{solve_nozzle_frozen_chamber(bad,data);});
 bad=req;bad.exit_pressure_Pa=req.chamber.pressure_Pa*(1-1e-10);reject([&]{solve_nozzle_frozen_chamber(bad,data);});
 CalculationBudget budget;budget.cancel();bad=req;bad.budget=&budget;bool cancelled=false;try{solve_nozzle_frozen_chamber(bad,data);}catch(const CalculationCancelled&){cancelled=true;}check(cancelled,"cancellation");
 auto solid=h;solid.name="H(s)";solid.condensed=true;solid.intervals[0].coefficients[7]=-100000;data.push_back(solid);bad=req;bad.chamber.candidates.push_back("H(s)");reject([&]{solve_nozzle_frozen_chamber(bad,data);});
 auto broken=h;broken.intervals[0].maximum_K=1500;auto upper=interval;upper.minimum_K=1500;upper.coefficients[8]=10;broken.intervals.push_back(upper);data={broken};reject([&]{solve_nozzle_frozen_chamber(req,data);});
 // The second interval wins inside overlaps in nasa_properties. Reject the
 // overlap itself rather than checking continuity at an unrelated endpoint.
 auto overlap=h;overlap.intervals[0].maximum_K=1800;auto overlapping=interval;overlapping.minimum_K=1500;overlapping.coefficients[8]=10;overlap.intervals.push_back(overlapping);data={overlap};
 bool overlap_rejected=false;try{(void)solve_nozzle_frozen_chamber(req,data);}catch(const std::runtime_error& e){overlap_rejected=std::string(e.what()).find("overlap or are out of order")!=std::string::npos;}check(overlap_rejected,"overlapping NASA intervals accepted");
 auto reversed=h;auto first=interval;first.maximum_K=1500;auto second=interval;second.minimum_K=1500;reversed.intervals={second,first};data={reversed};
 bool reversed_rejected=false;try{(void)solve_nozzle_frozen_chamber(req,data);}catch(const std::runtime_error& e){reversed_rejected=std::string(e.what()).find("overlap or are out of order")!=std::string::npos;}check(reversed_rejected,"out-of-order NASA intervals accepted");
 auto adjacent=h;adjacent.intervals={first,second};data={adjacent};auto continuous=solve_nozzle_frozen_chamber(req,data);check(std::abs(continuous.exit.temperature_K-t)<1e-6,"valid adjacent NASA intervals rejected");
 // At the chamber boundary the chamber uses the upper interval, but frozen
 // expansion immediately below uses the lower interval.
 auto below=interval;below.maximum_K=req.chamber.temperature_K;auto above=interval;above.minimum_K=req.chamber.temperature_K;
 auto chamber_boundary=h;chamber_boundary.intervals={below,above};data={chamber_boundary};
 auto boundary_ok=solve_nozzle_frozen_chamber(req,data);check(std::abs(boundary_ok.exit.temperature_K-t)<1e-6,"continuous chamber-temperature boundary rejected");
 above.coefficients[8]=10;chamber_boundary.intervals={below,above};data={chamber_boundary};
 bool chamber_jump_rejected=false;try{(void)solve_nozzle_frozen_chamber(req,data);}catch(const std::runtime_error& e){chamber_jump_rejected=std::string(e.what()).find("intervals are discontinuous")!=std::string::npos;}check(chamber_jump_rejected,"discontinuous chamber-temperature boundary accepted");
 data={h};auto plus=h;plus.name="H+";plus.charge=1;Species electron{"e-",{},false,{interval},false,0,"analytic",-1};data.push_back(plus);data.push_back(electron);
 bad=req;bad.chamber.ionized=true;bad.chamber.candidates={"H","H+","e-"};auto ion=solve_nozzle_frozen_chamber(bad,data);
 check(ion.chamber.ionized&&std::abs(ion.entropy_residual_J_per_K)<1e-8,"ionized frozen entropy");
 double charge=0;for(const auto& a:ion.exit.amounts)charge+=a.moles*a.charge;check(std::abs(charge)<1e-9,"frozen charge");
 auto nitrogen=req;nitrogen.chamber.element_moles={};nitrogen.chamber.element_moles[3]=2;nitrogen.chamber.candidates={"N2"};nitrogen.basis_kg=*element_basis_kg(nitrogen.chamber.element_moles);
 auto actual=solve_nozzle_frozen_chamber(nitrogen,nasa_species());check(actual.exit.temperature_K<2000&&actual.velocity_m_s>0,"NASA9 N2");
 std::cout<<"Frozen nozzle tests passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
