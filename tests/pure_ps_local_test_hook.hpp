#pragma once
#include "thermo.hpp"
#include <functional>
#include <utility>
namespace ethermo::testing {
void set_pure_ps_local_probe_hook(std::function<void(double,Result*)>);
void set_pure_ps_local_before_inverse_hook(std::function<void()>);
class ScopedPurePSLocalProbe {
public:
    explicit ScopedPurePSLocalProbe(std::function<void(double,Result*)> f){set_pure_ps_local_probe_hook(std::move(f));}
    ~ScopedPurePSLocalProbe(){set_pure_ps_local_probe_hook({});}
    ScopedPurePSLocalProbe(const ScopedPurePSLocalProbe&)=delete;
    ScopedPurePSLocalProbe& operator=(const ScopedPurePSLocalProbe&)=delete;
};
class ScopedPurePSLocalBeforeInverse {
public:
    explicit ScopedPurePSLocalBeforeInverse(std::function<void()> f){set_pure_ps_local_before_inverse_hook(std::move(f));}
    ~ScopedPurePSLocalBeforeInverse(){set_pure_ps_local_before_inverse_hook({});}
    ScopedPurePSLocalBeforeInverse(const ScopedPurePSLocalBeforeInverse&)=delete;
    ScopedPurePSLocalBeforeInverse& operator=(const ScopedPurePSLocalBeforeInverse&)=delete;
};
}
