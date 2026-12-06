// Standalone test target: includes implementation to exercise internal overflow and boundaries.
#include "../src/exact_trace_balance.cpp"
#include "../src/calculation_budget.hpp"
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <cassert>
#include <iostream>
using namespace ethermo::exact_trace_balance;
int main(int argc, char** argv) {
 if (argc > 1 && std::string(argv[1]) == "--oracle") {
  size_t count; std::array<double,3> b;
  if (!(std::cin >> count >> b[0] >> b[1] >> b[2])) return 2;
  std::vector<Gas> g(count);
  for (auto& x : g) if (!(std::cin >> x.amount >> x.atoms[0] >> x.atoms[1] >> x.atoms[2])) return 2;
  auto r = verify(b, g, {});
  std::cout << (r.status == Status::pass ? "PASS" : r.status == Status::fail ? "FAIL" : "INDETERMINATE") << "\n";
  return 0;
 }
 const std::function<void()> ck=[]{};const auto x=decode(1e-8/2);const unsigned E=unsigned(-x.exponent);
 const UInt M=from64(x.mantissa),two=from64(2),S=shift(two,3*E);
 const UInt Q=shift(mul(two,M,ck),2*E),cube=mul(mul(M,M,ck),M,ck);
 const UInt low=sub(Q,mul(two,cube,ck)),middle=sub(Q,two);
 assert(classify_sum_difference(S,low,ck)==Status::pass);
 assert(classify_sum_difference(S,middle,ck)==Status::indeterminate);
 assert(classify_sum_difference(S,Q,ck)==Status::fail);
 std::cout << "boundary PASS INDETERMINATE FAIL\n";
 UInt longcarry;for(size_t i=0;i<LIMBS-1;++i)longcarry.a[i]=0xffffffffu;
 auto after=add(longcarry,from64(1));assert(after.a[LIMBS-1]==1);for(size_t i=0;i<LIMBS-1;++i)assert(after.a[i]==0);
 bool overflow=false;for(auto& u:longcarry.a)u=0xffffffffu;try{(void)add(longcarry,from64(1));}catch(const ExactOverflow&){overflow=true;}assert(overflow);
 overflow=false;try{(void)shift(from64(1),unsigned(32*LIMBS));}catch(const ExactOverflow&){overflow=true;}assert(overflow);
 std::cout << "limbs carry and overflow PASS\n";
 const double max=(std::numeric_limits<double>::max)();const auto big=decode(max),small=decode(1.0);
 std::array<Decoded,3> a{big,big,small}, b{big,big,small},v{small,big,big};
 assert(determinant(b,a,v,ck).sign==0);std::cout << "exact determinant cancellation PASS\n";
 std::vector<Gas> gases(128,Gas{{1.,1.,1.},1.});size_t calls=0;bool caught=false;
 try {(void)verify({1.,1.,1.},gases,[&](){if(++calls==200)throw std::runtime_error("interrupt");});}catch(const std::runtime_error& e){caught=std::string(e.what())=="interrupt";}
 assert(caught && calls==200);std::cout << "checkpoint propagation PASS\n";
 for (double bad : {-1., std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
  assert(verify({bad,1.,1.},gases,{}).status==Status::indeterminate);
  auto invalid=gases; invalid[0].atoms[0]=bad;
  assert(verify({1.,1.,1.},invalid,{}).status==Status::indeterminate);
  invalid=gases; invalid[0].amount=bad;
  assert(verify({1.,1.,1.},invalid,{}).status==Status::indeterminate);
 }
 using Budget=ethermo::CalculationBudget;using Cancel=ethermo::CalculationCancelled;using Clock=Budget::Clock;
 for(int mode=0;mode<2;++mode) {
  auto token=std::make_shared<ethermo::CancellationState>();size_t checks=0;
  Budget budget(Clock::time_point{}+std::chrono::seconds(1),[&](){++checks;if(mode==0 && checks==200)token->cancel();return Clock::time_point{}+std::chrono::seconds(mode==1 && checks>=200?2:0);},token);
  bool propagated=false;try {(void)verify({1.,1.,1.},gases,[&](){budget.checkpoint();});}catch(const Cancel& e){propagated=e.reason()==(mode==0?Cancel::Reason::cancelled:Cancel::Reason::deadline);}
  assert(propagated && checks==200);std::cout << (mode==0?"cancel":"deadline") << " PASS checkpoint=" << checks << "\n";
 }
}