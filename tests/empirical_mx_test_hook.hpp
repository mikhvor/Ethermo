#pragma once
#ifndef ETHERMO_EMPIRICAL_MX_TESTING
#error This header is only available to the empirical MX test target.
#endif
#include <functional>
#include <utility>
namespace ethermo::testing {
void set_empirical_mx_unavailable_hook(std::function<int(double)>);
void set_empirical_mx_residual_hook(std::function<void(double,double&)>);
struct ScopedEmpiricalMXResidual {
    explicit ScopedEmpiricalMXResidual(std::function<void(double,double&)> f){set_empirical_mx_residual_hook(std::move(f));}
    ~ScopedEmpiricalMXResidual(){set_empirical_mx_residual_hook({});}
    ScopedEmpiricalMXResidual(const ScopedEmpiricalMXResidual&)=delete;
    ScopedEmpiricalMXResidual& operator=(const ScopedEmpiricalMXResidual&)=delete;
};
struct ScopedEmpiricalMXUnavailable {
    explicit ScopedEmpiricalMXUnavailable(std::function<int(double)> f){set_empirical_mx_unavailable_hook(std::move(f));}
    ~ScopedEmpiricalMXUnavailable(){set_empirical_mx_unavailable_hook({});}
    ScopedEmpiricalMXUnavailable(const ScopedEmpiricalMXUnavailable&)=delete;
    ScopedEmpiricalMXUnavailable& operator=(const ScopedEmpiricalMXUnavailable&)=delete;
};
}
