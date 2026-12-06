// Standalone test-only diagnostic executable; implementation deliberately
// included to expose exact values for comparison against an external oracle.
#include "../src/exact_trace_balance.cpp"
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
using namespace ethermo::exact_trace_balance;
std::string hex(const UInt& v) {
 std::ostringstream o;o<<std::hex<<std::setfill('0');bool started=false;
 for(size_t i=LIMBS;i-->0;) {if(!started && v.a[i]==0)continue;if(!started){o<<v.a[i];started=true;}else o<<std::setw(8)<<v.a[i];}
 return started?o.str():"0";
}
double number(){std::string s;if(!(std::cin>>s))throw std::runtime_error("input");size_t used=0;double v=std::stod(s,&used);if(used!=s.size())throw std::runtime_error("input");return v;}
int main() {
 try {
  size_t count;if(!(std::cin>>count) || count==0 || count>128){std::cout<<"INVALID count\n";return 0;}
  std::array<double,3> b;for(auto& x:b)x=number();std::vector<Gas> gs(count);
  for(auto& g:gs){g.amount=number();for(auto& a:g.atoms)a=number();}
  bool invalid=false;for(double x:b)if(!std::isfinite(x)||x<0)invalid=true;
  for(const auto& g:gs) {if(!std::isfinite(g.amount)||g.amount<std::numeric_limits<double>::min())invalid=true;for(double a:g.atoms)if(!std::isfinite(a)||a<0)invalid=true;}
  if(invalid){try {auto r=verify(b,gs,{});std::cout << "INVALID_RESULT " << (r.status==Status::indeterminate?"INDETERMINATE":"OTHER") << "\n";}catch(const std::invalid_argument&){std::cout<<"INVALID_THROWS invalid_argument\n";}return 0;}
  const std::function<void()> ck=[]{};std::array<Decoded,3> bd;for(size_t i=0;i<3;++i)bd[i]=decode(b[i]);
  std::vector<std::array<Decoded,3>> a(count);std::vector<Decoded> n(count);
  for(size_t i=0;i<count;++i){n[i]=decode(gs[i].amount);for(size_t j=0;j<3;++j)a[i][j]=decode(gs[i].atoms[j]);}
  for(size_t j=0;j<count;++j) {
   UInt P,N;bool direction=false;
   for(size_t i=0;i<count;++i){const auto d=determinant(bd,a[j],a[i],ck);std::cout<<"D "<<j<<" "<<i<<" "<<d.sign<<" "<<hex(d.magnitude)<<"\n";if(!d.sign)continue;direction=true;const auto t=shift(mul(d.magnitude,from64(n[i].mantissa),ck),unsigned(n[i].exponent+1074));if(d.sign>0)P=add(P,t);else N=add(N,t);}
   const auto sum=add(P,N);const auto diff=cmp(P,N)>=0?sub(P,N):sub(N,P);
   const char* status=!direction?"RANK_ZERO":P.zero()||N.zero()?"FAIL":classify_sum_difference(sum,diff,ck)==Status::pass?"PASS":classify_sum_difference(sum,diff,ck)==Status::fail?"FAIL":"INDETERMINATE";
   std::cout<<"A "<<j<<" "<<hex(P)<<" "<<hex(N)<<" "<<status<<"\n";
  }
  auto r=verify(b,gs,ck);std::cout<<"RESULT "<<(r.status==Status::pass?"PASS":r.status==Status::fail?"FAIL":"INDETERMINATE")<<"\n";
 } catch(const std::exception& e){std::cout<<"ERROR "<<e.what()<<"\n";return 1;}
}