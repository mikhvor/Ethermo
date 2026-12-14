#include "segment_report.hpp"
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace ethermo {
namespace {
class Writer {
 std::string out_; std::size_t limit_;
public:
 explicit Writer(std::size_t limit):limit_(limit) {}
 void add(std::string_view s) {if(s.size()>limit_-out_.size())throw std::length_error("Segment JSON output limit exceeded");out_.append(s.data(),s.size());}
 void string(const std::string& s) {
  static const char h[]="0123456789abcdef";add("\"");
  for(std::size_t i=0;i<s.size();++i) {
   const auto c=static_cast<unsigned char>(s[i]);
   if(c>=0x80) {
    std::size_t n=0;unsigned code=0,min=0;
    if(c>=0xc2&&c<=0xdf){n=2;code=c&31;min=0x80;}
    else if(c>=0xe0&&c<=0xef){n=3;code=c&15;min=0x800;}
    else if(c>=0xf0&&c<=0xf4){n=4;code=c&7;min=0x10000;}
    else throw std::invalid_argument("Invalid UTF-8 in segment report");
    if(n>s.size()-i)throw std::invalid_argument("Invalid UTF-8 in segment report");
    for(std::size_t j=1;j<n;++j){const auto b=static_cast<unsigned char>(s[i+j]);if((b&0xc0)!=0x80)throw std::invalid_argument("Invalid UTF-8 in segment report");code=(code<<6)|(b&63);}
    if(code<min||code>0x10ffff||(code>=0xd800&&code<=0xdfff))throw std::invalid_argument("Invalid UTF-8 in segment report");
    add(std::string_view(s.data()+i,n));i+=n-1;continue;
   }
   if(c=='\"')add("\\\"");else if(c=='\\')add("\\\\");
   else if(c<0x20){char escaped[6]={'\\','u','0','0',h[c>>4],h[c&15]};add(std::string_view(escaped,6));}
   else {const char v=static_cast<char>(c);add(std::string_view(&v,1));}
  }
  add("\"");
 }
 void number(double x) {if(!std::isfinite(x))throw std::invalid_argument("Non-finite segment result");std::ostringstream s;s.imbue(std::locale::classic());s<<std::setprecision(std::numeric_limits<double>::max_digits10)<<x;add(s.str());}
 void integer(std::size_t x){add(std::to_string(x));}
 std::string finish(){return std::move(out_);}
};
void names(Writer& w,const SegmentPointPlan& p,const std::vector<std::size_t>& ids) {
 w.add("[");bool first=true;for(auto id:ids){if(id>=p.species.size())throw std::invalid_argument("Invalid segment species index");if(!first)w.add(",");first=false;const auto& species=p.species[id];w.add("{\"name\":");w.string(species.name);w.add(",\"condensed\":");w.add(species.condensed?"true":"false");w.add(",\"charge\":");w.add(std::to_string(species.charge));w.add("}");}w.add("]");
}
void coverage(Writer& w,const SegmentPointPlan& p,const SegmentCoverage& c) {
 if(!c.unverified)throw std::invalid_argument("Verified coverage cannot be reported");
 w.add("{\"unverified\":true,\"reason\":");w.string(c.reason);
 w.add(",\"free_available\":");names(w,p,c.free_available);w.add(",\"free_unavailable\":");names(w,p,c.free_unavailable);
 w.add(",\"fixed_available\":");names(w,p,c.fixed_available);w.add(",\"fixed_unavailable\":");names(w,p,c.fixed_unavailable);w.add("}");
}
void warnings(Writer& w,const std::vector<std::string>& values,bool traces) {
 w.add(",\"warnings\":[");
 for(std::size_t i=0;i<values.size();++i) {
  if(i)w.add(",");
  w.string(values[i]);
 }
 if(traces) {
  if(!values.empty())w.add(",");
  w.string("Отметка trace означает следы вещества. Мольная доля или количество ниже численного диапазона. Вклад в баланс пренебрежимо мал.");
 }
 w.add("]");
}
bool result(Writer& w,const Result& r) {
 w.add("{\"temperature_K\":");w.number(r.temperature_K);w.add(",\"pressure_Pa\":");w.number(r.pressure_Pa);
 w.add(",\"ionized\":");w.add(r.ionized?"true":"false");w.add(",\"charge_residual_mol\":");w.number(r.charge_residual_mol);
 w.add(",\"max_kkt_residual\":");w.number(r.max_kkt_residual);w.add(",\"iterations\":");w.integer(r.iterations);
 w.add(",\"enthalpy_J\":");w.number(r.properties.enthalpy_J);w.add(",\"entropy_J_per_K\":");w.number(r.properties.entropy_J_per_K);
 w.add(",\"gibbs_energy_J\":");w.number(r.properties.gibbs_energy_J);w.add(",\"frozen_heat_capacity_J_per_K\":");w.number(r.properties.frozen_heat_capacity_J_per_K);
 w.add(",\"ideal_gas_volume_m3\":");w.number(r.properties.ideal_gas_volume_m3);if(r.gas_only_condensed_volume_ignored)w.add(",\"volume_model\":\"gas_only_condensed_volume_ignored\"");w.add(",\"amounts\":[");bool first=true;
 bool traces=false;
 for(const auto& a:r.amounts) {
  if(!first)w.add(",");
  first=false;
  w.add("{\"name\":");w.string(a.name);w.add(",\"moles\":");
  if(a.trace) {
   if(!std::isfinite(a.moles))throw std::invalid_argument("Non-finite segment result");
   w.add("null,\"trace\":true");
   traces=true;
  } else w.number(a.moles);
  w.add(",\"charge\":");w.add(std::to_string(a.charge));
  w.add(",\"condensed\":");w.add(a.condensed?"true}":"false}");
 }
 w.add("]}");
 return traces;
}
void hp(Writer& w,const HPResult& h){w.add("{\"state\":");const bool traces=result(w,h.tp_result);w.add(",\"target_enthalpy_J\":");w.number(h.target_enthalpy_J);w.add(",\"enthalpy_residual_J\":");w.number(h.enthalpy_residual_J);w.add(",\"energy_scale_J\":");w.number(h.energy_scale_J);w.add(",\"bracket_K\":[");w.number(h.temperature_bracket_K[0]);w.add(",");w.number(h.temperature_bracket_K[1]);w.add("],\"iterations\":");w.integer(h.hp_iterations);w.add(",\"enthalpy_provenance\":");w.string(h.enthalpy_provenance);warnings(w,h.warnings,traces);w.add("}");}
void uv(Writer& w,const UVResult& u){w.add("{\"state\":");const bool traces=result(w,u.tv_result);w.add(",\"target_internal_energy_J\":");w.number(u.target_internal_energy_J);w.add(",\"internal_energy_residual_J\":");w.number(u.internal_energy_residual_J);w.add(",\"energy_scale_J\":");w.number(u.energy_scale_J);w.add(",\"bracket_K\":[");w.number(u.temperature_bracket_K[0]);w.add(",");w.number(u.temperature_bracket_K[1]);w.add("],\"iterations\":");w.integer(u.uv_iterations);warnings(w,u.warnings,traces);w.add("}");}
void ps(Writer& w,const PSResult& p){w.add("{\"state\":");const bool traces=result(w,p.tp_result);w.add(",\"target_entropy_J_per_K\":");w.number(p.target_entropy_J_per_K);w.add(",\"entropy_residual_J_per_K\":");w.number(p.entropy_residual_J_per_K);w.add(",\"entropy_scale_J_per_K\":");w.number(p.entropy_scale_J_per_K);w.add(",\"bracket_K\":[");w.number(p.temperature_bracket_K[0]);w.add(",");w.number(p.temperature_bracket_K[1]);w.add("],\"iterations\":");w.integer(p.iterations);warnings(w,p.warnings,traces);w.add("}");}
void vs(Writer& w,const VSResult& v){w.add("{\"state\":");const bool traces=result(w,v.tv_result);w.add(",\"target_entropy_J_per_K\":");w.number(v.target_entropy_J_per_K);w.add(",\"entropy_residual_J_per_K\":");w.number(v.entropy_residual_J_per_K);w.add(",\"entropy_scale_J_per_K\":");w.number(v.entropy_scale_J_per_K);w.add(",\"bracket_K\":[");w.number(v.temperature_bracket_K[0]);w.add(",");w.number(v.temperature_bracket_K[1]);w.add("],\"iterations\":");w.integer(v.iterations);warnings(w,v.warnings,traces);w.add("}");}
}
static void write_header(Writer& w,const SegmentExecution& e) {
 w.add("{\"schema\":\"ethermo.segment-report.v1\",\"unverified\":true,\"warning\":\"Only catalog species were considered. The catalog can be incomplete; unavailable species lists contain only known catalog species. Unexamined boundaries, other roots and overall physical completeness remain unverified. Adjacent interval and boundary results may represent the same state.\",\"stop_reason\":");w.string(e.stop_reason);
 w.add(",\"probes\":");w.integer(e.probes);w.add(",\"roots\":");w.integer(e.roots);w.add(",\"requested_temperature_K\":[");w.number(e.plan.minimum_K);w.add(",");w.number(e.plan.maximum_K);w.add("],\"points\":[");
}

static void write_points(Writer& w,const SegmentExecution& e) {
 if(!e.unverified||!e.plan.unverified||e.points.size()!=e.plan.points.size())throw std::invalid_argument("Inconsistent segment execution");
 std::size_t roots=0;
 for(std::size_t i=0;i<e.points.size();++i){if(i)w.add(",");const auto& p=e.plan.points[i];const auto& execution=e.points[i];if(p.segments.size()!=execution.segments.size() || p.boundaries.size()!=execution.boundaries.size())throw std::invalid_argument("Segment or boundary attempt count mismatch");if(p.input.mode!=SegmentMode::hp&&p.input.mode!=SegmentMode::uv&&p.input.mode!=SegmentMode::ps&&p.input.mode!=SegmentMode::vs)throw std::invalid_argument("Invalid segment mode");
  const bool entropy=p.input.mode==SegmentMode::ps||p.input.mode==SegmentMode::vs;
  w.add("{\"index\":");w.integer(p.input.index);w.add(",\"mode\":");w.string(p.input.mode==SegmentMode::hp?"hp":p.input.mode==SegmentMode::uv?"uv":p.input.mode==SegmentMode::ps?"ps":"vs");w.add(",\"coordinates\":[");
  for(std::size_t c=0;c<p.input.coordinates.size();++c){if(c)w.add(",");w.add("{\"name\":");w.string(p.input.coordinates[c].first);w.add(",\"value\":");w.number(p.input.coordinates[c].second);w.add("}");}
  w.add("],\"error\":");w.string(p.error);
  if(p.input.temperature_range_K && !p.boundaries.empty()) {
   w.add(",\"requested_temperature_K\":[");w.number(p.boundaries.front().temperature_K);
   w.add(",");w.number(p.boundaries.back().temperature_K);w.add("]");
  }
  w.add(",\"boundaries\":[");
  for(std::size_t b=0;b<p.boundaries.size();++b){if(b)w.add(",");const auto& a=execution.boundaries[b];const bool root=a.status==SegmentAttemptStatus::root;if(a.status!=SegmentAttemptStatus::root && a.status!=SegmentAttemptStatus::failed && a.status!=SegmentAttemptStatus::unverified)throw std::invalid_argument("Invalid boundary status");if(root){++roots;if(!a.state || a.state->temperature_K!=p.boundaries[b].temperature_K || !((entropy?a.entropy_scale_J_per_K:a.energy_scale_J)>0))throw std::invalid_argument("Invalid boundary root");}else if(a.state)throw std::invalid_argument("Non-root boundary has result");w.add("{\"temperature_K\":");w.number(p.boundaries[b].temperature_K);w.add(",\"coverage\":");coverage(w,p,p.boundaries[b].coverage);w.add(",\"status\":");w.string(root?"root":a.status==SegmentAttemptStatus::failed?"failed":"unverified");w.add(",\"reason\":");w.string(a.reason);w.add(",\"result\":");if(root){w.add("{\"state\":");const bool traces=result(w,*a.state);if(entropy){w.add(",\"entropy_residual_J_per_K\":");w.number(a.entropy_residual_J_per_K);w.add(",\"entropy_scale_J_per_K\":");w.number(a.entropy_scale_J_per_K);}else{w.add(",\"energy_residual_J\":");w.number(a.residual_J);w.add(",\"energy_scale_J\":");w.number(a.energy_scale_J);}if(traces)warnings(w,{},true);w.add("}");}else w.add("null");w.add("}");}
  w.add("],\"segments\":[");
  for(std::size_t j=0;j<p.segments.size();++j){if(j)w.add(",");const auto& s=p.segments[j];const auto& a=execution.segments[j];
   bool root=a.status==SegmentAttemptStatus::root;const unsigned count=static_cast<unsigned>(bool(a.hp))+static_cast<unsigned>(bool(a.uv))+static_cast<unsigned>(bool(a.ps))+static_cast<unsigned>(bool(a.vs));if(root){++roots;if(count!=1 || (p.input.mode==SegmentMode::hp && !a.hp)||(p.input.mode==SegmentMode::uv && !a.uv)||(p.input.mode==SegmentMode::ps && !a.ps)||(p.input.mode==SegmentMode::vs && !a.vs))throw std::invalid_argument("Invalid segment root");}else if(count)throw std::invalid_argument("Non-root has result");
   if(a.status!=SegmentAttemptStatus::root && a.status!=SegmentAttemptStatus::failed && a.status!=SegmentAttemptStatus::unverified)throw std::invalid_argument("Invalid segment status");
   w.add("{\"open_interval_K\":[");w.number(s.lower_K);w.add(",");w.number(s.upper_K);w.add("],\"interior_K\":[");w.number(s.first_interior_K);w.add(",");w.number(s.last_interior_K);w.add("],\"has_search_interval\":");w.add(s.has_search_interval?"true":"false");w.add(",\"coverage\":");coverage(w,p,s.coverage);
   w.add(",\"status\":");w.string(root?"root":a.status==SegmentAttemptStatus::failed?"failed":"unverified");w.add(",\"reason\":");w.string(a.reason);w.add(",\"result\":");if(a.hp)hp(w,*a.hp);else if(a.uv)uv(w,*a.uv);else if(a.ps)ps(w,*a.ps);else if(a.vs)vs(w,*a.vs);else w.add("null");w.add("}");
  }w.add("]}");
 }
 if(roots!=e.roots)throw std::invalid_argument("Segment root count mismatch");
}

std::string segment_report_json(const SegmentExecution& e,std::size_t max_bytes) {
 Writer w(max_bytes);
 write_header(w,e);
 write_points(w,e);
 w.add("]}");
 return w.finish();
}

void SegmentReportSeries::append(const SegmentExecution& part) {
 if(part.plan.minimum_K!=totals_.plan.minimum_K || part.plan.maximum_K!=totals_.plan.maximum_K)
     throw std::invalid_argument("Inconsistent segment series envelope");
 if(part.points.empty())throw std::invalid_argument("Missing segment series points");
 Writer w(limit_-points_.size());
 if(!points_.empty())w.add(",");
 write_points(w,part);
 points_+=w.finish();
 totals_.probes+=part.probes;
 totals_.roots+=part.roots;
}

std::string SegmentReportSeries::finish(const std::string& reason) {
 totals_.stop_reason=reason;
 Writer w(limit_+4096); // Reserve the header separately from the point budget.
 write_header(w,totals_);
 w.add(points_);
 w.add("]}");
 return w.finish();
}
}
