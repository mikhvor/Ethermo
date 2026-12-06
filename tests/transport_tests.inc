// NASA transport references in plan overview; no experimental validation claimed.
void transport_tests() {
  using P = TransportPairPolicy;
  const std::vector<Amount> o2{{"O2",false,1}}, mix{{"H2",false,1},{"O2",false,1}};
  auto pure=calculate_transport(300,o2,P::strict);
  near(*pure.viscosity.value,2.07429854163e-5,2.1e-13,"NASA O2 viscosity");
  near(*pure.frozen_thermal_conductivity.value,0.0265963673235,2.7e-10,"NASA O2 conductivity");
  auto binary=calculate_transport(300,mix,P::strict);
  near(*binary.viscosity.value,1.969155800699374e-5,2e-13,"NASA H2/O2 viscosity");
  near(*binary.frozen_thermal_conductivity.value,0.07627579202151027,8e-10,"NASA H2/O2 conductivity");
  check(binary.sources.size()==5 && binary.estimated_pairs.empty(),"tabulated pair provenance");
  // Expected metadata transcribed independently from the pinned NASA trans.inp.
  auto verify_source=[&](const std::vector<std::string>& names,const std::string& prop,const std::string& ref,const std::string& unit,double low,double high) {
    auto it=std::find_if(binary.sources.begin(),binary.sources.end(),[&](const TransportSource& item){return item.species==names && item.property==prop;});
    check(it!=binary.sources.end(),"expected NASA source missing");
    check(it->reference==ref && it->input_unit==unit,"NASA reference or unit differs");
    check(it->source_url=="https://raw.githubusercontent.com/nasa/cea/2f79a647e85737742fb08a127da00d1ea1d069da/data/trans.inp", "NASA source URL differs");
    check(it->revision=="2f79a647e85737742fb08a127da00d1ea1d069da" && it->sha256=="379c514a7f7638371d8d9254a1d653cd078084a9371061aa0b45c5a5c3334d41", "NASA source revision/hash differs");
    check(it->license=="NASA CEA Apache-2.0; see data/LICENSE-NASA.txt and data/NOTICE-NASA.txt", "NASA source license differs");
    check(it->temperature_range_K==std::array<double,2>{low,high},"NASA source interval differs");
  };
  verify_source({"H2"},"V","ASSAEL ET AL (1986)  SVEHLA (1994)","microP",200,1000);
  verify_source({"H2"},"C","ASSAEL ET AL (1986)  SVEHLA (1994)","microW/(cm K)",200,1000);
  verify_source({"O2"},"V","BOUSHEHRI ET AL (1987)  SVEHLA (1994)","microP",200,1000);
  verify_source({"O2"},"C","BOUSHEHRI ET AL (1987)  SVEHLA (1994)","microW/(cm K)",200,1000);
  verify_source({"H2","O2"},"V_pair","SVEHLA (1994)","microP",300,1000);
  for(const auto& source:binary.sources) {
    check(source.revision==transport_revision && source.sha256==transport_sha256 && source.source_url==transport_source_url,"source identity");
    check(!source.reference.empty() && !source.license.empty(),"source reference and license");
    check(source.temperature_range_K[0]<=300 && source.temperature_range_K[1]>=300,"source range");
    check(source.input_unit==(source.property=="C"?"microW/(cm K)":"microP"),"source units");
    if(source.property=="V_pair") check(source.species==std::vector<std::string>({"H2","O2"}),"source pair order");
  }
  for(auto p:{P::strict,P::estimate}) {
    auto b=calculate_transport(250,mix,p);
    check(b.viscosity.status=="unavailable" && b.frozen_thermal_conductivity.status=="unavailable", "pair out of range");
    check(b.estimated_pairs.empty() && b.viscosity.reason.find("out_of_range")!=std::string::npos,"out of range is not estimated");
  }
  auto reversed=calculate_transport(300,{{"O2",false,1e200},{"H2",false,1e200}},P::strict);
  near(*reversed.viscosity.value,*binary.viscosity.value,1e-18,"scale and order viscosity");
  near(*reversed.frozen_thermal_conductivity.value,*binary.frozen_thermal_conductivity.value,1e-15,"scale and order conductivity");
  auto duplicate=calculate_transport(300,{{"H2",false,0.5},{"H2",false,0.5},{"O2",false,1},{"HNO3",false,0}},P::strict);
  near(*duplicate.viscosity.value,*binary.viscosity.value,1e-18,"duplicate and zero");
  auto with_solid=calculate_transport(300,{{"O2",false,1},{"C(gr)",true,1}},P::strict);
  near(*with_solid.viscosity.value,*pure.viscosity.value,1e-18,"condensate exclusion");
  check(!with_solid.warnings.empty(),"condensate warning");
  rejects([&]{calculate_transport(300,{{"O2",true,1}},P::strict);},"phase mismatch accepted");
  auto charged_catalog=nasa_species();
  Species charged=find_species(charged_catalog,"O2"); charged.name="O2_test_plus"; charged.charge=1;
  charged_catalog.push_back(charged);
  rejects([&]{calculate_transport(300,{{"O2_test_plus",false,1}},P::strict,nasa_transport_data(),charged_catalog);},"charged transport accepted");
  rejects([&]{calculate_transport(300,{{"O2",false,1e308},{"O2",false,1e308}},P::strict);},"duplicate overflow accepted");
  rejects([&]{calculate_transport(300,{{"H2",false,1e-300},{"O2",false,1e300}},P::strict);},"trace underflow ignored");
  auto trace=calculate_transport(1000,{{"O2",false,1},{"HNO3",false,1e-20}},P::strict);
  check(trace.viscosity.status=="unavailable" && trace.viscosity.reason.find("HNO3")!=std::string::npos,"positive trace omitted");
  auto rec=[](const char* name,const char* prop,double raw) { return TransportRecord{{name},prop,"synthetic",std::string(prop)=="C"?"microW/(cm K)":"microP",{{200,1000,{0,0,0,std::log(raw)}}}}; };
  TransportDataset s{{{"H2",2.01588},{"O2",31.9988}}, {rec("H2","V",8.973834778e-6/1e-7),rec("O2","V",2.074298542e-5/1e-7),rec("H2","C",0.1878087492/1e-4),rec("O2","C",0.02659636732/1e-4)}};
  auto strict=calculate_transport(300,mix,P::strict,s);
  check(strict.viscosity.status=="unavailable" && strict.frozen_thermal_conductivity.status=="unavailable","strict missing pair");
  auto estimate=calculate_transport(300,mix,P::estimate,s);
  near(*estimate.viscosity.value,1.953618488364927e-5,2e-13,"Wilke viscosity");
  near(*estimate.frozen_thermal_conductivity.value,0.07492530532112243,8e-10,"Wilke conductivity");
  check(estimate.estimated_pairs.size()==2 && estimate.estimated_pairs[0].species==std::array<std::string,2>{"H2","O2"} && estimate.estimated_pairs[1].species==std::array<std::string,2>{"O2","H2"},"directed Wilke markers");
  for(const auto& e:estimate.estimated_pairs) check(e.method=="Wilke" && e.reason=="missing_pair","estimate metadata");
  for(const auto& source:estimate.sources) check(source.property!="V_pair","estimated pair claims table source");
  auto later_failure=s; later_failure.species.push_back({"N2",28.0134});
  later_failure.records.push_back(rec("N2","V",120)); later_failure.records.push_back(rec("N2","C",250));
  later_failure.records.push_back({{"H2","O2"},"V_pair","synthetic","microP",{{500,1000,{0,0,0,0}}}});
  auto partial=calculate_transport(300,{{"H2",false,1},{"N2",false,1},{"O2",false,1}},P::estimate,later_failure);
  check(partial.viscosity.status=="unavailable" && partial.frozen_thermal_conductivity.status=="unavailable" && partial.sources.empty(),"later missing pair provenance");
  check(partial.estimated_pairs.size()>=2 && partial.estimated_pairs[0].species==std::array<std::string,2>{"H2","N2"} && partial.estimated_pairs[1].species==std::array<std::string,2>{"N2","H2"},"directed attempted estimates lost after failure");
  auto ij=transport_wilke_interaction(8.973834778e-6,2.074298542e-5,2.01588,31.9988);
  auto ji=transport_wilke_interaction(2.074298542e-5,8.973834778e-6,31.9988,2.01588);
  near(ij.phi,1.8343824736052168,2e-8,"Wilke phi12"); near(ji.phi,0.2671247134757125,3e-9,"Wilke phi21");
  near(ij.psi,2.1239944336062386,3e-8,"Wilke psi12"); near(ji.psi,0.7961827986241565,8e-9,"Wilke psi21");
  auto c_only=s; c_only.records.erase(c_only.records.begin(),c_only.records.begin()+2);
  auto c=calculate_transport(300,{{"H2",false,1}},P::strict,c_only);
  check(c.viscosity.status=="unavailable" && c.frozen_thermal_conductivity.status=="ok", "C-only pure gas statuses");
  near(*c.frozen_thermal_conductivity.value,0.1878087492,2e-9,"C-only diagonal");
  auto cb=calculate_transport(300,mix,P::estimate,c_only);
  check(cb.viscosity.status=="unavailable" && cb.frozen_thermal_conductivity.status=="unavailable" && cb.sources.empty(),"C-only mixture");
  auto no_c=s; no_c.records.pop_back();
  auto no_c_e=calculate_transport(300,mix,P::estimate,no_c);
  check(no_c_e.viscosity.status=="ok" && no_c_e.frozen_thermal_conductivity.status=="unavailable" && no_c_e.estimated_pairs.size()==2,"estimate without C");
  for(const auto& source:no_c_e.sources) check(source.property=="V","unavailable conductivity source retained");
  auto no_c_s=calculate_transport(300,mix,P::strict,no_c);
  check(no_c_s.viscosity.status=="unavailable" && no_c_s.frozen_thermal_conductivity.status=="unavailable","strict without C or pair");
  auto malformed=s; malformed.records[0].input_unit="bad";
  rejects([&]{calculate_transport(300,mix,P::strict,malformed);},"malformed data hidden");
  TransportRecord ranges{{"O2"},"V","synthetic","microP",{{200,300,{0,0,0,0}},{300,400,{0,0,0,1}}}};
  check(find_transport_interval(ranges,199)==nullptr && find_transport_interval(ranges,200)==&ranges.intervals[0] && find_transport_interval(ranges,300)==&ranges.intervals[1] && find_transport_interval(ranges,400)==&ranges.intervals[1] && find_transport_interval(ranges,401)==nullptr,"record boundaries");
  auto separate=s; separate.records[0].intervals[0].maximum_K=700; separate.records[2].intervals[0].minimum_K=250;
  auto separate_result=calculate_transport(300,{{"H2",false,1}},P::strict,separate);
  check(separate_result.sources.size()==2,"separate V/C sources");
  for(const auto& item:separate_result.sources) {
    if(item.property=="V") check(item.temperature_range_K==std::array<double,2>{200,700},"separate V range");
    if(item.property=="C") check(item.temperature_range_K==std::array<double,2>{250,1000},"separate C range");
  }
  auto carbon_catalog=nasa_species(); carbon_catalog.push_back({"C",{1,0,0,0},false,{},true,0,"synthetic"});
  auto carbon_data=s; carbon_data.species.push_back({"C",12.0107});
  carbon_data.records.push_back(rec("C","V",100)); carbon_data.records.push_back(rec("C","C",200));
  auto carbon=calculate_transport(300,{{"C",false,1},{"C(gr)",true,1}},P::strict,carbon_data,carbon_catalog);
  check(carbon.viscosity.status=="ok" && carbon.frozen_thermal_conductivity.status=="ok" && carbon.gas_total_mol==1 && !carbon.warnings.empty(),"gas C and solid C(gr) not distinguished");
  for(const auto& item:carbon.sources) check(item.species==std::vector<std::string>{"C"},"solid C(gr) leaked into gas provenance");
}
