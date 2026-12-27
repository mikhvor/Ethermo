#include "mx_resolver.hpp"
#include "ideal_equilibrium.hpp"
#include "phase_balances.hpp"
#include "astra_thermo.hpp"
#include <algorithm>
#include "formula_spelling.hpp"
#include <cmath>
#include <iomanip>
#include <iterator>
#include <locale>
#include <set>
#include <sstream>
#include <stdexcept>

namespace ethermo {
namespace {
std::string source_formula(const std::string& name) {
    const auto prefix=astra_condensed_prefix(name);
    if(!prefix || prefix==name.size())throw std::runtime_error("Invalid condensed MX component: "+name);
    return name.substr(prefix);
}
bool mx_component_matches(const Species& row,const DosMixtureComponent& component,const std::string& formula) {
    return !row.synthetic && row.condensed && !row.charge && row.atoms==component.atoms &&
           row.name.find('(')!=std::string::npos && dos_product_name_matches(row,formula);
}
// A component absent from every source will be dropped with a warning
// by resolve_dos_mixtures. Changing the base cannot supply it. Check the
// original rows too: a missing fit at this temperature is a different case.
bool unknown_ideal_component(const DosJob& job,const DosMixtureComponent& component,
                             const CalculationBudget* budget) {
    if(has_nonideal_mx(job))return false;
    const auto formula=source_formula(component.source_name);
    const auto known=[&](const std::vector<Species>& rows) {
        return std::any_of(rows.begin(),rows.end(),[&](const Species& row) {
            if(budget)budget->checkpoint();
            return mx_component_matches(row,component,formula);
        });
    };
    return !(job.mx_catalog && known(job.mx_catalog->species)) &&
           !(job.astra_user_species && known(*job.astra_user_species)) &&
           !(job.incomp_base && known(job.incomp_base->rows)) && !known(nasa_species());
}
bool covers(const Species& s,double t,const CalculationBudget* budget) {
    return std::any_of(s.intervals.begin(),s.intervals.end(),[&](const Interval& v){if(budget)budget->checkpoint();return t>=v.minimum_K&&t<=v.maximum_K;});
}
std::string phase_kind(const std::string& name,bool pinned) {
    // NASA uses separate identifiers for known solid polymorphs. In
    // other databases "(c)" alone is not evidence that a phase is solid.
    static const std::set<std::string> nasa_solids{
        "(gr)","(a)","(b)","(c)","(I)","(II)","(III)","(IV)","(V)"};
    const auto suffix=name.substr(name.rfind('('));
    if(suffix=="(L)")return "liquid";
    return suffix=="(cr)" || (pinned && nasa_solids.count(suffix)) ? "solid" : "";
}

// BAS describes a condensate without distinguishing solid and liquid.
// Consult only the identity and temperature range of the pinned phases.
std::string bas_phase(const Species& row,double lo,double hi,const CalculationBudget* budget,
                      std::string* missing_detail=nullptr) {
    const auto formula=formula_spelling(row.name.substr(0,row.name.find('(')));
    // The full pinned NASA file has contiguous solid records up to
    // melting, including the solid/solid joins of Fe, Mn and Ni. Both
    // phases include the melting point. See data/PROVENANCE.md.
    struct ElementPhase {
        const char* formula;
        const char* symbol;
        double minimum_K,melting_K,maximum_K;
    };
    static constexpr ElementPhase limits[]{
#include "nasa_element_phases.inc"
    };
    for(const auto& ref:limits) {
        if(formula!=ref.formula)continue;
        ElementVector atoms{};
        atoms[element_index(ref.symbol).value()]=1;
        if(row.atoms!=atoms)continue; // Co and C1O have the same normalized spelling.
        if(lo>=ref.minimum_K && hi<ref.melting_K)return "solid";
        if(lo>ref.melting_K && hi<=ref.maximum_K)return "liquid";
        return {};
    }
    struct Atom { const char* symbol; unsigned count; };
    struct CompoundPhase {
        const char* formula;
        Atom atoms[3];
        double solid_min,solid_max,liquid_min,liquid_max;
    };
    static constexpr CompoundPhase compounds[]{
#include "nasa_compound_phases.inc"
    };
    const auto match=std::lower_bound(std::begin(compounds),std::end(compounds),formula,
        [](const auto& ref,const std::string& key){return ref.formula<key;});
    if(match!=std::end(compounds) && formula==match->formula) {
        ElementVector atoms{};
        for(const auto& atom:match->atoms)
            if(atom.count)atoms[element_index(atom.symbol).value()]=atom.count;
        if(row.atoms==atoms) {
            // A solid and liquid can overlap by more than just the
            // melting point. Reject the entire ambiguous intersection.
            const auto touches=[&](double first,double last){return first>0 && lo<=last && hi>=first;};
            const auto covers_range=[&](double first,double last){return first>0 && lo>=first && hi<=last;};
            if(covers_range(match->solid_min,match->solid_max) &&
               !touches(match->liquid_min,match->liquid_max))return "solid";
            if(covers_range(match->liquid_min,match->liquid_max) &&
               !touches(match->solid_min,match->solid_max))return "liquid";
            return {};
        }
    }
    std::string phase;
    bool known_condensate=false;
    for(const auto& ref:nasa_species()){
        if(budget)budget->checkpoint();
        if(!ref.condensed || ref.charge || ref.atoms!=row.atoms ||
           formula_spelling(ref.name.substr(0,ref.name.find('(')))!=formula)continue;
        known_condensate=true;
        if(std::none_of(ref.intervals.begin(),ref.intervals.end(),[&](const auto& range){
            return range.maximum_K>=lo && range.minimum_K<=hi;
        }))continue;
        if(!phase.empty() || !covers(ref,lo,budget) || !covers(ref,hi,budget))return {};
        phase=phase_kind(ref.name,true);
        if(phase.empty())return {};
    }
    if(missing_detail && !known_condensate) {
        *missing_detail=". В справочнике NASA нет конденсата с такой формулой и составом";
        if(formula=="FEO")*missing_detail+=". У Fe.947O другой состав";
    }
    return phase;
}
// A singleton has no mixing term. Above the last known liquid
// temperature BAS can test its stability as a pure phase, but the
// phase identity is unknown and a positive amount cannot be accepted.
bool requires_absence(const Species& row,double t) {
    const auto formula=formula_spelling(row.name.substr(0,row.name.find('(')));
    if(formula!="K" && formula!="NA")return false;
    const auto& liquid=find_species(nasa_species(),formula=="K"?"K(L)":"Na(L)");
    return row.atoms==liquid.atoms && t>liquid.intervals.back().maximum_K;
}
template<class Constraint>
bool conflict(const DosMixtureComponent& component,const Constraint& entry) {
    return entry.condensed && !entry.charge && !entry.electron && component.atoms==entry.atoms &&
           astra_formula_identity(source_formula(component.source_name))==astra_formula_identity(source_formula(entry.source_name));
}
const DosExclusion* excluded_component(const DosJob& job,const DosMixtureComponent& component,
                                      const CalculationBudget* budget) {
    for(const auto& item:job.exclusions) {
        if(budget)budget->checkpoint();
        if(conflict(component,item))return &item;
    }
    return nullptr;
}

// Exceptions checked against DOS ASTRA for intact, explicitly given
// oxide groups. Do not infer the phase of a pure compound from a group.
bool oxide_group_allowed(const DosJob& job,const DosMixture& group,const std::vector<Species>& catalog,
                         const ElementVector& feed,const std::string& name,double t,const CalculationBudget* budget) {
    const bool iron=name=="FeO(c)" && group.components.size()==2;
    const bool calcium=name=="CaO(c)" && group.components.size()==3;
    if((!iron && !calcium) || job.hp || job.uv || job.ps || job.vs || has_nonideal_mx(job) ||
       job.astra_overlay_database || !job.mx_catalog || &catalog!=&job.mx_catalog->species ||
       job.mx_catalog->sha256!="681f7627879414639ce22877c412fc2dbab8df792b6c4619fad5b312a7fd5f28")return false;
    // The caller already matched FeO or CaO. Verify every partner against
    // both the original row and the free inventory for this composition.
    const auto partner=[&](const std::string& id) {
        const auto row=std::find_if(catalog.begin(),catalog.end(),[&](const Species& item) {
            if(budget)budget->checkpoint();
            return item.name==id;
        });
        if(row==catalog.end() || !covers(*row,t,budget) || !dos_species_compatible(row->atoms,feed))return false;
        const auto phase=bas_phase(*row,t,t,budget);
        if(phase.empty() || (calcium && phase!="liquid"))return false;
        return std::any_of(group.components.begin(),group.components.end(),[&](const auto& c) {
            return mx_component_matches(*row,c,source_formula(c.source_name)) && !excluded_component(job,c,budget);
        });
    };
    return partner("SiO2(c)") && (!calcium || partner("Al2O3(c)"));
}
}

// In a positive gas partition even a very negative chemical potential
// cannot represent a gas that must be exactly absent. After DEL, for
// example, only nonnegative terms can remain in O - Mg - Ca. If the
// feed has exactly zero excess every nonzero term is impossible.
std::vector<std::pair<std::size_t,Amount>> detail::reduce_mx_gases(IdealTPRequest& input,
        const std::vector<Species>& data) {
    if(input.gas_species.empty())return {};
    std::vector<int> active;
    for(std::size_t i=0;i<element_count;++i)if(input.element_moles[i]>0)active.push_back(static_cast<int>(i));
    if(active.size()<5)return {};
    std::vector<std::size_t> components;
    std::vector<const Species*> gases,solids;
    std::size_t groups=0;
    for(const auto& group:input.condensed_groups) {
        if(group.size()>1)++groups;
        for(const auto& name:group) {
            if(input.budget)input.budget->checkpoint();
            if(group.size()>1)components.push_back(solids.size());
            solids.push_back(&find_species(data,name));
        }
    }
    if(groups!=2 || components.size()>=active.size())return {};
    for(const auto& name:input.gas_species) {
        if(input.budget)input.budget->checkpoint();
        gases.push_back(&find_species(data,name));
    }
    Request remainder{input.temperature_K,input.pressure_Pa,input.element_moles,{}};
    remainder.budget=input.budget;
    try {
        const auto basis=phase_balances(remainder,active,{gases,{}},{solids,{}},components,{},
                                        PhaseBalanceMode::solve,input.pinned_feed);
        // Gas-only elements such as Ar leave additional balance rows.
        // Each one-sided zero balance independently rules out its terms.
        std::vector<bool> excluded(gases.size());
        for(const auto& row:basis.vapor) {
            if(input.budget)input.budget->checkpoint();
            bool positive=false,negative=false;
            for(const auto* values:{&row.difference,&row.solid_difference})for(double d:*values) {
                positive|=d>0;
                negative|=d<0;
            }
            if(positive && negative)continue;
            if((row.target>0 && !positive) || (row.target<0 && !negative))
                throw std::runtime_error("MX: после DEL или FIX оставшиеся вещества не позволяют соблюсти баланс элементов.");
            if(row.target!=0)continue;
            for(std::size_t i=0;i<gases.size();++i)
                if(row.difference[i]!=0)excluded[i]=true;
        }
        if(std::none_of(excluded.begin(),excluded.end(),[](bool v){return v;}))return {};
        std::vector<std::pair<std::size_t,Amount>> absent;
        std::vector<std::string> kept;
        for(std::size_t i=0;i<gases.size();++i) {
            if(excluded[i])absent.emplace_back(i,Amount{gases[i]->name,false,0,gases[i]->charge});
            else kept.push_back(gases[i]->name);
        }
        input.gas_species=std::move(kept);
        return absent;
    } catch(const TPNumericalError&) {
        // Dependent components or nonintegral stoichiometry provide no
        // certificate. The unrestricted equilibrium solver remains valid.
        return {};
    }
}

std::unique_ptr<DosJob> filter_binary_mx(const DosJob& job,const CalculationBudget& budget) {
    if((job.mixtures.size()==1 && job.mixtures.front().components.size()==2) ||
       job.hp || job.uv || job.ps || job.vs || job.ionized || job.shock || job.no_sol ||
       !job.fixed_species.empty() || job.astra_user_species || !job.composition_points.empty() ||
       !job.fuel_points.empty() || !has_nonideal_mx(job))return {};
    // In Noion a disabled ion may already have been removed while
    // loading BAS. Keep remaining ion names for normal DEL resolution.
    if(std::any_of(job.exclusions.begin(),job.exclusions.end(),[](const auto& item) {
        return item.condensed || !item.charge;
    }))return {};

    // A missing fit at the requested T or a different spelling of a known
    // phase is not an absent condensate. BAS is filtered by feed, so only
    // consider components whose elements are all present in this feed.
    const auto known=[&](const auto& rows,const ElementVector& atoms) {
        return std::any_of(rows.begin(),rows.end(),[&](const Species& row){
            budget.checkpoint();
            return row.condensed && row.atoms==atoms;
        });
    };
    auto selected=std::make_unique<DosJob>(job);
    std::set<AstraFormulaIdentity> names;
    std::set<unsigned> ids;
    for(auto& group:selected->mixtures) {
        if((group.id!=1 && group.id!=2) || !ids.insert(group.id).second || group.components.empty())return {};
        const auto missing=[&](const DosMixtureComponent& c) {
            budget.checkpoint();
            const auto formula=source_formula(c.source_name);
            if(!names.insert(astra_formula_identity(formula)).second)
                throw std::runtime_error("Duplicate MX component: "+c.source_name);
            if(c.coefficients || !dos_species_compatible(c.atoms,job.elements) ||
               known(nasa_species(),c.atoms) || (job.mx_catalog && known(job.mx_catalog->species,c.atoms)))return false;
            selected->warnings.push_back("Компонент MX отсутствует в базе и исключён: "+c.source_name);
            return true;
        };
        auto& members=group.components;
        members.erase(std::remove_if(members.begin(),members.end(),missing),members.end());
    }
    auto& groups=selected->mixtures;
    groups.erase(std::remove_if(groups.begin(),groups.end(),[](const auto& group) {
        return group.components.empty();
    }),groups.end());
    if(groups.size()!=1 || groups.front().components.size()!=2)return {};
    return selected;
}

std::string missing_mx_overlay_component(const DosJob& job,const ElementVector& feed,double t,
                                         const CalculationBudget* budget) {
    for(const auto& group:job.mixtures)for(const auto& c:group.components) {
        if(!dos_species_compatible(c.atoms,feed))continue;
        const auto formula=source_formula(c.source_name);
        if(excluded_component(job,c,budget) && !has_nonideal_mx(job))continue;
        const auto matches=[&](const Species& row){
            if(budget)budget->checkpoint();
            return mx_component_matches(row,c,formula) && covers(row,t,budget);
        };
        const auto locate=[&](const auto& rows)->const Species* {
            const auto found=std::find_if(rows.begin(),rows.end(),matches);
            return found==rows.end()?nullptr:&*found;
        };
        // A user row keeps priority even when NASA cannot certify its
        // phase. The point must report that ambiguity on either base.
        if(locate(*job.astra_user_species))continue;
        const auto* row=locate(job.incomp_base->rows);
        if(!row && unknown_ideal_component(job,c,budget))continue;
        std::string detail;
        if(!row || bas_phase(*row,t,t,budget,&detail).empty())
            return "компонента MX "+c.source_name+" или его фазы"+detail;
    }
    return {};
}

std::string mx_catalog_gap(const DosJob& job,const DosOptions& opts,const MXCatalogScope& scope,
                           const CalculationBudget* budget,std::optional<double> direct_temperature) {
    const auto& catalog=scope.overlay ? *scope.overlay : job.mx_catalog->species;
    const auto checkpoint=[&](){if(budget)budget->checkpoint();};
    const bool inverse=job.hp || job.uv || job.ps || job.vs;
    std::vector<std::pair<double,double>> ranges;
    const bool empirical=inverse && has_nonideal_mx(job);
    const auto in_feed=[&](const DosMixtureComponent& c) {
        checkpoint();
        return std::any_of(scope.free_feeds.begin(),scope.free_feeds.end(),[&](const auto& feed){
            return dos_species_compatible(c.atoms,feed);
        });
    };
    if(inverse){
        ranges.emplace_back(empirical?std::max(1100.,opts.t_min):opts.t_min,empirical?std::min(1300.,opts.t_max):opts.t_max);
    } else if(direct_temperature) {
        ranges.emplace_back(*direct_temperature,*direct_temperature);
    } else if(job.fuel_thermal_axis=="T"){
        // ALPHA occupies the primary axis even when a temperature list follows.
        for(double t:job.fuel_thermal_values)ranges.emplace_back(t,t);
    } else if(job.axis=="T" || job.axis2=="T"){
        for(double t:job.axis=="T"?job.values:job.values2)ranges.emplace_back(t,t);
    } else ranges.emplace_back(job.temperature_K,job.temperature_K);
    for(const auto& group:job.mixtures)for(const auto& c:group.components) {
        if(!in_feed(c))continue;
        const auto formula=source_formula(c.source_name);
        if(excluded_component(job,c,budget) && !has_nonideal_mx(job))continue;
        const auto found=std::find_if(catalog.begin(),catalog.end(),[&](const Species& row){
            checkpoint();
            return mx_component_matches(row,c,formula);
        });
        if(found==catalog.end()) {
            if(unknown_ideal_component(job,c,budget))continue;
            return "В ASTRA.BAS отсутствует компонент "+c.source_name+".";
        }
        for(const auto& [lo,hi]:ranges){
            checkpoint();
            if(!covers(*found,lo,budget) || !covers(*found,hi,budget))
                return "В ASTRA.BAS нет данных для "+c.source_name+" при заданной температуре.";
            if(!inverse && !scope.overlay && !job.astra_overlay_database &&
               !has_nonideal_mx(job) && requires_absence(*found,lo) &&
               std::none_of(group.components.begin(),group.components.end(),[&](const auto& other) {
                   return &other!=&c && in_feed(other) && !excluded_component(job,other,budget) &&
                          !unknown_ideal_component(job,other,budget);
               }))continue;
            std::string detail;
            if(bas_phase(*found,lo,hi,budget,&detail).empty() &&
               (scope.overlay || scope.free_feeds.size()!=1 ||
                !oxide_group_allowed(job,group,catalog,scope.free_feeds.front(),found->name,lo,budget)))
                return "Для "+c.source_name+" из ASTRA.BAS не удалось однозначно определить фазу"+detail+".";
        }
    }
    for(const auto& row:catalog) {
        checkpoint();
        if(scope.inactive.count(row.name))continue;
        for(const auto& [lo,hi]:ranges){
            checkpoint();
            double covered=lo;
            for(const auto& r:row.intervals){
                // The ideal solver searches each BAS interval separately.
                // Only members of a solution need a NASA phase identity.
                if(inverse && empirical && row.condensed && r.minimum_K>lo && r.minimum_K<hi)
                    return "Поиск пересекает границу таблиц ASTRA.BAS для "+row.name+".";
                if(r.minimum_K<=covered)covered=std::max(covered,r.maximum_K);
            }
            if(!covers(row,lo,budget) || covered<hi)
                return "В ASTRA.BAS не хватает температурных данных для "+row.name+".";
        }
    }
    return {};
}

std::optional<MXSearchRange> mx_alkali_search_limit(const DosJob& job,const DosOptions& opts,
        const MXCatalogScope& scope,const CalculationBudget* budget) {
    if(!(job.hp || job.uv || job.ps || job.vs) || opts.temperature_bounds_explicit ||
       opts.t_min!=DosOptions{}.t_min || opts.t_max!=DosOptions{}.t_max)return {};
    if(has_nonideal_mx(job))return {};
    double lower=opts.t_min,upper=opts.t_max;
    bool alkali=false;
    for(const auto& group:job.mixtures)for(const auto& component:group.components) {
        if(budget)budget->checkpoint();
        if(std::none_of(scope.free_feeds.begin(),scope.free_feeds.end(),[&](const auto& feed){
            return dos_species_compatible(component.atoms,feed);
        }))continue;
        const auto formula=formula_spelling(source_formula(component.source_name));
        if(excluded_component(job,component,budget))continue;
        if(formula=="NAF") {
            // Na is liquid throughout this part of the default interval.
            // A joint Na/NaF solution requires liquid NaF as well. At
            // melting both phases include the endpoint, so leave it out.
            const auto& solid=find_species(nasa_species(),"NaF(cr)");
            const auto& liquid=find_species(nasa_species(),"NaF(L)");
            if(component.atoms!=liquid.atoms || solid.atoms!=liquid.atoms ||
               std::none_of(group.components.begin(),group.components.end(),[&](const auto& other) {
                   return formula_spelling(source_formula(other.source_name))=="NA" &&
                          other.atoms==find_species(nasa_species(),"Na(L)").atoms &&
                          !excluded_component(job,other,budget);
               }))return {};
            // Do not truncate a distinct composition with no fluoride.
            if(std::any_of(scope.free_feeds.begin(),scope.free_feeds.end(),[&](const auto& feed){
                return !dos_species_compatible(component.atoms,feed);
            }))return {};
            const double last_solid=solid.intervals.back().maximum_K;
            lower=std::max({lower,liquid.intervals.front().minimum_K,std::nextafter(last_solid,opts.t_max)});
            upper=std::min(upper,liquid.intervals.back().maximum_K);
            continue;
        }
        if(formula!="K" && formula!="NA") {
            if(unknown_ideal_component(job,component,budget))continue;
            return {};
        }
        // Only the pinned liquid range identifies the phase. The BAS
        // condensate polynomial alone can extend beyond that range.
        const auto& liquid=find_species(nasa_species(),formula=="K"?"K(L)":"Na(L)");
        if(liquid.atoms!=component.atoms || !covers(liquid,opts.t_min,budget))return {};
        upper=std::min(upper,liquid.intervals.back().maximum_K);
        alkali=true;
    }
    if(!alkali)return {};
    const auto& catalog=scope.overlay ? *scope.overlay : job.mx_catalog->species;
    for(const auto& row:catalog) {
        if(budget)budget->checkpoint();
        if(scope.inactive.count(row.name))continue;
        if(row.intervals.empty())return {};
        upper=std::min(upper,row.intervals.back().maximum_K);
    }
    // Require the same ordinary catalog and phase checks on the whole
    // retained interval. Never search across an internal data gap.
    if(!(lower<upper && (lower>opts.t_min || upper<opts.t_max)))return {};
    DosOptions limited=opts;
    limited.t_min=lower;
    limited.t_max=upper;
    if(!mx_catalog_gap(job,limited,scope,budget).empty())return {};
    return MXSearchRange{lower,upper};
}

ResolvedDosMixtures resolve_dos_mixtures(const DosJob& job,double t,const ElementVector& active_elements,const std::vector<std::string>& candidates,const std::vector<Species>& data,const CalculationBudget* budget,bool allow_nonideal,std::optional<double> phase_maximum_K) {
    const auto checkpoint=[&](){if(budget)budget->checkpoint();};checkpoint();
    if(!std::isfinite(t)||t<=0)throw std::runtime_error("Invalid MX temperature");
    for(double n:active_elements)if(!std::isfinite(n)||n<0)throw std::runtime_error("Invalid MX element inventory");
    ResolvedDosMixtures result;result.pure_candidates=candidates;
    std::set<AstraFormulaIdentity> source_names;
    std::set<std::string> resolved_names;
    std::set<unsigned> group_ids;
    for(const auto& group:job.mixtures) {
        checkpoint();
        if((group.id!=1&&group.id!=2)||!group_ids.insert(group.id).second)throw std::runtime_error("Invalid or duplicate MX group");
        ResolvedDosMixture resolved;resolved.id=group.id;
        for(const auto& component:group.components) {
            checkpoint();
            if(component.coefficients && std::any_of(component.coefficients->begin(),component.coefficients->end(),
                [&](double value){return !std::isfinite(value) || (!allow_nonideal && value!=0);}))
                throw std::runtime_error("Nonideal MX coefficients are not supported");
            const auto formula=source_formula(component.source_name);
            bool incompatible=false,has_atoms=false;
            for(size_t e=0;e<element_count;++e) {
                if(!std::isfinite(component.atoms[e])||component.atoms[e]<0)throw std::runtime_error("Invalid MX component composition");
                if(component.atoms[e]>0)has_atoms=true;
                if(component.atoms[e]>0 && active_elements[e]==0)incompatible=true;
            }
            if(!has_atoms)throw std::runtime_error("Empty MX component composition");
            if(!source_names.insert(astra_formula_identity(formula)).second)throw std::runtime_error("Duplicate MX component: "+component.source_name);
            for(const auto& fixed:job.fixed_species) {
                checkpoint();
                if(conflict(component,fixed))throw std::runtime_error("MX component conflicts with FIX: "+component.source_name);
            }
            if(const auto* excluded=excluded_component(job,component,budget)) {
                if(has_nonideal_mx(job))throw std::runtime_error("MX component conflicts with DEL: "+component.source_name);
                result.warnings.push_back("DEL="+excluded->source_name+" исключает компонент "+component.source_name+
                                          " из раствора MX"+std::to_string(group.id)+".");
                // DEL excludes the condensate in every phase. It must not
                // reappear as a pure phase when its solution group is empty.
                for(const auto& s:data) {
                    checkpoint();
                    if(s.synthetic || !s.condensed || s.charge || s.atoms!=component.atoms ||
                       !dos_product_name_matches(s,formula))continue;
                    auto& pure=result.pure_candidates;
                    pure.erase(std::remove(pure.begin(),pure.end(),s.name),pure.end());
                }
                continue;
            }
            if(incompatible) {
                const bool exhausted=std::any_of(job.fixed_species.begin(),job.fixed_species.end(),[&](const auto& fixed){
                    for(size_t e=0;e<element_count;++e)
                        if(component.atoms[e]>0 && active_elements[e]==0 && fixed.atoms[e]>0)return true;
                    return false;
                });
                result.warnings.push_back(exhausted ?
                    "Компонент MX исключён после FIX. Для него не осталось свободных атомов: "+component.source_name :
                    "Компонент MX исключён: входной состав не содержит его элементов: "+component.source_name);
                continue;
            }
            std::vector<const Species*> matches,at_temperature;
            for(const auto& s:data) {
                checkpoint();
                if(!mx_component_matches(s,component,formula))continue;
                matches.push_back(&s);if(covers(s,t,budget))at_temperature.push_back(&s);
            }
            if(matches.empty()) {result.warnings.push_back("Компонент MX отсутствует в базе и исключён: "+component.source_name);continue;}
            if(at_temperature.empty())throw std::runtime_error("MX component has no data at requested temperature: "+component.source_name);
            if(at_temperature.size()!=1)throw std::runtime_error("MX component has ambiguous phases at requested temperature: "+component.source_name);
            const auto& chosen=*at_temperature.front();
            if(job.astra_overlay_database && chosen.reference==astra_text_reference &&
               bas_phase(chosen,t,phase_maximum_K.value_or(t),budget).empty())
                throw std::runtime_error("MX Incomp: по NASA не удалось однозначно определить фазу "+component.source_name+".");
            if(!resolved_names.insert(chosen.name).second)throw std::runtime_error("Duplicate resolved MX species: "+chosen.name);
            resolved.species.push_back(chosen.name);
            result.source_to_catalog.emplace_back(component.source_name,chosen.name);
            result.pure_candidates.erase(std::remove_if(result.pure_candidates.begin(),result.pure_candidates.end(),[&](const std::string& n){checkpoint();return n==chosen.name;}),result.pure_candidates.end());
        }
        // A feed change, FIX or DEL can leave a pure phase in a group
        // originally declared with multiple components.
        if(resolved.species.size()==1 && job.mx_catalog && &data==&job.mx_catalog->species &&
           !job.astra_overlay_database && !job.hp && !job.uv && !job.ps && !job.vs && !has_nonideal_mx(job)) {
            const auto& only=find_species(data,resolved.species.front());
            if(requires_absence(only,t))result.require_absent.push_back(only.name);
        }
        if(resolved.species.size()>1) {
            std::string kind;
            const auto group_start=result.source_to_catalog.size()-resolved.species.size();
            for(size_t i=0;i<resolved.species.size();++i) {
                checkpoint();
                const auto& name=resolved.species[i];
                // The merged catalog may contain a BAS condensate or a
                // single name combining several NASA temperature ranges.
                // Neither spelling alone distinguishes a liquid from a solid.
                const bool lookup=job.astra_overlay_database || (job.mx_catalog && &data==&job.mx_catalog->species);
                const std::string current=lookup ?
                    bas_phase(find_species(data,name),t,t,budget) : phase_kind(name,&data==&nasa_species());
                if((current.empty() || (name=="CaO(c)" && current=="solid")) && !allow_nonideal &&
                   !phase_maximum_K && resolved.species.size()==group.components.size() &&
                   oxide_group_allowed(job,group,data,active_elements,name,t,budget)) {
                    result.phase_warning="MX"+std::to_string(group.id)+
                        (name=="FeO(c)" ? ". Для SiO2 и FeO из оригинальной ASTRA.BAS принята указанная пользователем группа. "
                            "NASA не подтверждает фазу FeO. У Fe.947O другой состав." :
                            ". По заданию CaO включён в жидкий раствор с SiO2 и Al2O3. Свойства взяты из оригинальной ASTRA.BAS. "
                            "При этой температуре NASA не подтверждает однозначно жидкую фазу чистого CaO.");
                    continue;
                }
                if(current.empty())throw std::runtime_error("MX component phase state is unknown: "+name);
                if(!kind.empty() && kind!=current) {
                    std::ostringstream message;
                    message.imbue(std::locale::classic());
                    message<<"MX mixes liquid and solid phases. В MX"<<group.id<<" при T="<<std::setprecision(12)
                           <<t<<" К несовместимы ";
                    for(size_t j=0;j<=i;++j) {
                        if(j)message<<(j==i ? " и " : ", ");
                        message<<result.source_to_catalog[group_start+j].first
                               <<((j==i ? current : kind)=="liquid" ? " (жидкость)" : " (твёрдая фаза)");
                    }
                    throw std::runtime_error(message.str()+".");
                }
                kind=current;
            }
            result.warnings.push_back(allow_nonideal ? "Физическая смешиваемость компонентов MX не подтверждена; модель экспериментальная." : "Физическая смешиваемость компонентов MX не подтверждена; предполагается идеальный раствор.");
        }
        if(!resolved.species.empty())result.mixtures.push_back(std::move(resolved));
        else result.warnings.push_back("Раствор MX"+std::to_string(group.id)+" исключён: не осталось доступных компонентов.");
    }
    return result;
}
}
