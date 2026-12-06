#pragma once
#ifndef ETHERMO_EMPIRICAL_MX_INVERSE_TESTING
#error This header is only available to the empirical inverse test target.
#endif
#include <cstddef>
#include <functional>
#include <string>
#include <utility>
#include <vector>
namespace ethermo::testing {
void set_empirical_inverse_probe_hook(std::function<void(std::size_t,double&,bool&,std::vector<std::string>&)>);
struct ScopedEmpiricalInverseHook {
 explicit ScopedEmpiricalInverseHook(std::function<void(std::size_t,double&,bool&,std::vector<std::string>&)> f){set_empirical_inverse_probe_hook(std::move(f));}
 ~ScopedEmpiricalInverseHook(){set_empirical_inverse_probe_hook({});}
 ScopedEmpiricalInverseHook(const ScopedEmpiricalInverseHook&)=delete;
 ScopedEmpiricalInverseHook& operator=(const ScopedEmpiricalInverseHook&)=delete;
};
}
