#include "local_astra_catalog.hpp"

#include "astra_bas.hpp"
#include "astra_thermo.hpp"
#include "dos_report.hpp"
#include "formula_spelling.hpp"
#include "species_catalog.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iterator>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <system_error>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif

namespace ethermo {
namespace fs = std::filesystem;

fs::path local_astra_catalog_path() {
    fs::path executable;
#ifdef _WIN32
    std::wstring name(32768, L'\0');
    const auto length = GetModuleFileNameW(nullptr, name.data(), static_cast<DWORD>(name.size()));
    if (length == 0 || length == name.size())
        throw std::runtime_error("data/astra-incomp.txt: cannot locate the executable");
    name.resize(length);
    executable = name;
#elif defined(__linux__)
    executable = fs::read_symlink("/proc/self/exe");
#else
    return {};
#endif
    if (!executable.is_absolute())
        throw std::runtime_error("data/astra-incomp.txt: cannot locate the executable directory");
    return executable.parent_path() / "data" / "astra-incomp.txt";
}

namespace {
bool catalog_exists(const fs::path& path) {
    std::error_code error;
    const auto status = fs::symlink_status(path, error);
    if (error == std::errc::no_such_file_or_directory || (!error && !fs::exists(status))) return false;
    if (error || !fs::is_regular_file(path)) throw std::runtime_error("cannot access a regular catalog file");
    return true;
}

std::string read_catalog(const fs::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot open catalog file");
    constexpr std::size_t limit = 1024 * 1024;
    std::string bytes(limit + 1, '\0');
    input.read(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    if (input.bad() || (input.fail() && !input.eof())) throw std::runtime_error("cannot read catalog file");
    bytes.resize(static_cast<std::size_t>(input.gcount()));
    if (bytes.size() > limit) throw std::runtime_error("catalog exceeds 1 MiB");
    return bytes;
}

bool valid_bas_composition(const ElementVector& amounts) {
    bool present=false;
    for (std::size_t i = 0; i < amounts.size(); ++i) {
        if(!std::isfinite(amounts[i]) || amounts[i]<0)return false;
        if(amounts[i]>0) {
            if(!atomic_mass_g_mol(i))return false;
            present=true;
        }
    }
    return present;
}

// Disjoint N mixtures must not invent cross-compounds from their combined elements.
std::vector<ElementVector> bas_inventories(const DosJob& job) {
    std::vector<ElementVector> inventories;
    if(!job.fuel_points.empty()) {
        // Positive ALPHAs share the same elements, but a FIX can exhaust
        // one of them in just one composition during an inverse search.
        inventories.reserve(job.fuel_points.size());
        for(const auto& point:job.fuel_points) {
            if(!valid_bas_composition(point.elements))return {};
            inventories.push_back(point.elements);
        }
        return inventories;
    }
    if (job.composition_points.empty()) {
        if (valid_bas_composition(job.elements)) inventories.push_back(job.elements);
        return inventories;
    }
    inventories.reserve(job.composition_points.size());
    for (const auto& point : job.composition_points) {
        // An invalid N mixture keeps its own error and position in the
        // report. Only mixtures that can be solved need catalog rows.
        if (!point.error.empty() && !point.elements) continue;
        if (!point.error.empty() || !point.elements || !valid_bas_composition(*point.elements)) return {};
        inventories.push_back(*point.elements);
    }
    return inventories;
}

// The low-level readers also serve MX. Choose the electron for a DOS
// equilibrium only after we know which cations the installed file supplies.
void select_bas_electron(const DosJob& job,std::vector<Species>& rows,AstraBasIndex* index=nullptr) {
    if(!job.ionized ||
       std::none_of(rows.begin(),rows.end(),[](const auto& s){return s.charge>0;}))return;
    for(auto& row:rows)if(row.name=="e-") {
        row=astra_default_electron();
        if(index)index->intervals.at(row.name)=row.intervals.size();
        return;
    }
}

std::vector<Species> select_bas_rows(DosJob& job,std::string_view bytes,
        const std::vector<ElementVector>& inventories,bool grouped) {
    // Keep the independently checked subsets usable with older or partial
    // installations. Other mixtures need the complete ASTRA.4/pc directory.
    const bool subset=std::all_of(inventories.begin(),inventories.end(),astra_bas_supports_inventory);
    const bool hydrogen_oxygen=std::any_of(inventories.begin(),inventories.end(),[](const auto& mix){
        return mix[*element_index("H")]>0 && mix[*element_index("O")]>0;
    });
    const bool complete=(!subset || hydrogen_oxygen) && matches_astra_bas_index(bytes);
    if(subset && !complete) {
        if(job.ionized) {
            auto rows=read_astra_bas_ionized_mixtures(bytes,inventories);
            select_bas_electron(job,rows);
            return rows;
        }
        if(grouped)return read_astra_bas_grouped_neutral_mixtures(bytes,inventories);
        return read_astra_bas_neutral_mixtures(bytes,inventories);
    }
    if(!complete) {
        job.warnings.push_back("Для этого состава нужна полная таблица веществ ASTRA.4/pc. Структура установленной ASTRA.BAS отличается. Используется встроенная база NASA.");
        return {};
    }
    // Apply the same exclusions to a single feed and to each N series.
    // Do this before decoding properties, even if a fit contains NaNs.
    std::vector<std::string> omitted;
    if(hydrogen_oxygen) {
        if(!matches_astra_bas_peroxide_fit(bytes))omitted.emplace_back("H2O2(c)");
        if(!matches_astra_bas_nitrate_fits(bytes) &&
           std::any_of(inventories.begin(),inventories.end(),[](const auto& mix){
               return mix[*element_index("N")]>0 && mix[*element_index("H")]>0 && mix[*element_index("O")]>0;
           }))omitted.emplace_back("N2H4O3(c)");
    }
    auto catalog=decode_astra_bas_index(bytes,inventories,job.ionized,grouped,omitted);
    // Incomp can supply the only cation (e.g. Ag+). Retain the grouped
    // base and let each composition validate its own active carriers.
    const auto overlay_has_cation=[&] {
        return job.astra_overlay_database && job.astra_user_species &&
            std::any_of(job.astra_user_species->begin(),job.astra_user_species->end(),[&](const Species& row){
                return row.charge>0 && std::any_of(inventories.begin(),inventories.end(),[&](const auto& feed){
                    return dos_species_compatible(row.atoms,feed);
                });
            });
    };
    // Keep the grouped BAS snapshot when Incomp replaces a pure phase
    // without any gas (Lu). Changing the trial to Noion here would discard
    // the whole base before V,T can report the tabulated properties.
    const auto phase_or_electron=[](const Species& row){return row.condensed || row.name=="e-";};
    const bool phase_only=job.tv && job.astra_overlay_database && job.astra_user_species &&
        job.fixed_species.empty() && job.exclusions.empty() &&
        std::all_of(catalog.species.begin(),catalog.species.end(),phase_or_electron) &&
        std::all_of(job.astra_user_species->begin(),job.astra_user_species->end(),[&](const Species& row) {
            return phase_or_electron(row) || std::none_of(inventories.begin(),inventories.end(),
                [&](const auto& feed){return dos_species_compatible(row.atoms,feed);});
        });
    // A completely prescribed neutral Shock composition has no free
    // carriers. Keep the grouped fits even when no other row supplies a
    // cation. Resolve the names and validate each row again in the solver.
    const auto fixed_shock=[&] {
        return job.shock && !job.fixed_species.empty() && neutral_gas_fixes(job) &&
            std::any_of(inventories.begin(),inventories.end(),[&](const auto& feed) {
                try {return dos_fixed_inventory(feed,job.fixed_species).specified();}
                catch(const std::runtime_error&) {return false;}
            });
    };
    if(job.ionized && std::none_of(catalog.species.begin(),catalog.species.end(),
                                [](const Species& row){return row.charge>0;}) &&
       !phase_only && !overlay_has_cation() && !fixed_shock() &&
       std::none_of(job.fixed_species.begin(),job.fixed_species.end(),[](const DosFixed& f){return f.charge!=0;})) {
        // In a neutral feed without any compatible cations all negative
        // carriers must be absent as well. DOS treats Ag this way even
        // with Ion. Preserve grouped intervals only for inverse searches.
        const bool inverse=job.hp || job.uv || job.ps || job.vs;
        catalog=decode_astra_bas_index(bytes,inventories,false,inverse,omitted);
        job.ionized=false;
        job.warnings.push_back("В ASTRA.BAS нет положительных ионов для этого состава. Расчёт проведён без ионов и электронов.");
    }
    for(const auto& name:omitted)
        job.warnings.push_back("Конденсат "+name+" пропущен. Свойства этой записи ASTRA.BAS не проверены.");
    select_bas_electron(job,catalog.species,&catalog.index);
    job.local_astra_index=std::make_shared<const AstraBasIndex>(std::move(catalog.index));
    job.warnings.push_back("Из ASTRA.BAS прочитаны записи по кодам состава, фазы и заряда. Не все сочетания проверены в DOSBox.");
    return std::move(catalog.species);
}

bool neutral_gas_matches(const Species& row,const ElementVector& atoms,const std::string& spelling) {
    return !row.synthetic && !row.condensed && !row.charge && row.atoms==atoms &&
           catalog_formula_matches(row.name,false,0,spelling);
}

bool neutral_gas_matches(const Species& row,const DosExclusion& entry) {
    return !entry.charge && !entry.electron && !entry.condensed && !row.synthetic &&
           !row.condensed && !row.charge && row.atoms==entry.atoms && dos_product_name_matches(row,entry.source_name);
}

// An older subset catalog can use slots reserved for directory control
// in ASTRA.4/pc. Check a missing gas against the same reader as the
// calculation, without letting unrelated fit errors select a new source.
std::vector<Species> exclusion_identities(const DosJob& job,std::string_view bytes,
                                          const std::vector<ElementVector>& formulas) {
    auto identities=astra_bas_exclusion_identities(bytes,formulas);
    if((job.astra_overlay_database && !job.installed_astra_overlay) ||
       (!ordinary_dos_mode(job) && !direct_fuel_state(job)) || matches_astra_bas_index(bytes))return identities;
    for(const auto& item:job.exclusions) {
        if(item.condensed || item.charge || !astra_bas_supports_inventory(item.atoms) ||
           std::find(formulas.begin(),formulas.end(),item.atoms)==formulas.end())continue;
        const auto spelling=formula_spelling(item.source_name);
        const auto matches=[&](const auto& row){return neutral_gas_matches(row,item.atoms,spelling);};
        if(std::any_of(identities.begin(),identities.end(),matches))continue;
        std::vector<Species> rows;
        try {rows=read_astra_bas_grouped_neutral_mixtures(bytes,{item.atoms});}
        catch(const std::runtime_error&) {continue;}
        for(const auto& row:rows)if(matches(row)) {
            Species id{};
            id.name=row.name;
            id.atoms=row.atoms;
            identities.push_back(std::move(id));
        }
    }
    return identities;
}

// DEL can name a species outside the feeds or an omitted phase. Read
// just the identity. Never shadow an Incomp row with a directory entry.
void load_inactive_exclusions(DosJob& job,std::string_view bytes,const std::vector<ElementVector>& inventories,
                              const std::vector<Species>& active,bool neutral_only) {
    std::vector<ElementVector> absent;
    std::vector<const DosExclusion*> requested;
    for(const auto& entry:job.exclusions) {
        // Shock still resolves DEL against the installed directory in
        // Noion. A disabled ion cannot occur in the neutral fit selection,
        // even when all of its elements are present.
        if(entry.electron)continue;
        const bool disabled_ion=neutral_only && entry.charge;
        if(disabled_ion && !job.shock)continue;
        if(job.astra_overlay_database && job.astra_user_species &&
           std::any_of(job.astra_user_species->begin(),job.astra_user_species->end(),[&](const auto& row){
               return row.atoms==entry.atoms && row.condensed==entry.condensed && row.charge==entry.charge;
           }))continue;
        if(entry.condensed) {
            if(std::any_of(active.begin(),active.end(),[&](const auto& row){
                // Retain these BAS-only identities across a switch to NASA.
                return row.condensed && row.atoms==entry.atoms && row.name!="H2O2(c)" && row.name!="N2H4O3(c)";
            }))continue;
        } else if(!disabled_ion && std::any_of(inventories.begin(),inventories.end(),[&](const auto& feed){
            return dos_species_compatible(entry.atoms,feed);
        }))continue;
        absent.push_back(entry.atoms);
        requested.push_back(&entry);
    }
    if(!absent.empty()) {
        // The directory lookup includes every phase and charge. Keep
        // only those requested above, even for an overlapping gas and
        // condensate with the same formula.
        for(auto& row:exclusion_identities(job,bytes,absent)) {
            if(std::any_of(requested.begin(),requested.end(),[&](const auto* e){
                return e->atoms==row.atoms && e->condensed==row.condensed && e->charge==row.charge;
            }))
                job.inactive_bas_exclusions.push_back(std::move(row));
        }
    }
}

// The same atoms may describe a different phase, charge or isomer.
// Only a matching name in NASA can justify replacing the BAS catalog.
bool neutral_fix_needs_nasa(const DosFixed& fixed,const std::vector<Species>& active,
                            const std::vector<Species>& nasa,const std::vector<ElementVector>& inventories) {
    // A FIX outside the feed is absent from the selected rows by construction.
    if(fixed.charge || std::none_of(inventories.begin(),inventories.end(),[&](const auto& feed){
        return dos_species_compatible(fixed.atoms,feed);
    }))return false;
    const auto formula=fixed.condensed ? fixed.source_name.substr(fixed.source_name.find('*')+1)
                                       : fixed.source_name;
    const auto matches=[&](const Species& row){
        return !row.synthetic && !row.charge && row.condensed==fixed.condensed &&
               row.atoms==fixed.atoms && dos_product_name_matches(row,formula);
    };
    return std::none_of(active.begin(),active.end(),matches) &&
           std::any_of(nasa.begin(),nasa.end(),matches);
}

std::vector<Species> load_bas_rows(DosJob& job,std::string_view bytes,
        const std::vector<ElementVector>& inventories,bool grouped) {
    const bool noion=!job.ionized;
    const auto warning_count=job.warnings.size();
    auto active=select_bas_rows(job,bytes,inventories,grouped);
    if(active.empty())return active;
    // Keep a NASA-only constraint usable without mixing catalogs.
    for(const auto& fixed:job.fixed_species) {
        if(!fixed.charge) {
            if(!direct_fuel_state(job) || !neutral_fix_needs_nasa(fixed,active,dos_nasa_species(job),inventories))continue;
            // Discard the BAS-only diagnostics and any downgrade to Noion.
            job.ionized=!noion;
            job.warnings.resize(warning_count);
            job.local_astra_index.reset();
            job.warnings.push_back("В ASTRA.BAS нет записи "+fixed.source_name+" для FIX. Для всего задания используется встроенная база NASA.");
            return {};
        }
        if(std::none_of(active.begin(),active.end(),[](const Species& row){return row.charge>0;})) {
            job.local_astra_index.reset();
            job.warnings.push_back("В ASTRA.BAS нет положительных ионов для FIX в данной смеси. Для всего задания используется встроенная база NASA.");
            return {};
        }
        const auto matches=[&](const Species& row){
            return !row.synthetic && !row.condensed && row.charge==fixed.charge && row.atoms==fixed.atoms;
        };
        const auto& nasa=nasa_species();
        if(std::none_of(active.begin(),active.end(),matches) && std::any_of(nasa.begin(),nasa.end(),matches)) {
            job.local_astra_index.reset();
            job.warnings.push_back("В ASTRA.BAS отсутствует ион FIX "+fixed.source_name+". Для всего задания используется встроенная база NASA.");
            return {};
        }
    }
    load_inactive_exclusions(job,bytes,inventories,active,noion);
    return active;
}

bool matches_ion(const Species& row,const DosExclusion& entry,const std::string& spelling) {
    return !row.synthetic && !row.condensed && row.charge==entry.charge && row.atoms==entry.atoms &&
           catalog_formula_matches(row.name,false,row.charge,spelling);
}

// Resolve disabled ions before choosing a data source. Unknown DEL
// entries cannot mask a text supplement. A NASA calculation can retain
// BAS identities in its report without using their thermodynamic data.
bool prepare_noion_exclusions(DosJob& job,const fs::path& file,std::optional<std::string>& snapshot) {
    if(job.ionized || (!ordinary_dos_mode(job) && !direct_fuel_state(job) && job.mixtures.empty()) || job.exclusions.empty())return false;
    std::vector<ElementVector> formulas;
    bool electron=false;
    for(const auto& entry:job.exclusions) {
        if(entry.electron)electron=true;
        else if(entry.charge)formulas.push_back(entry.atoms);
    }
    if(formulas.empty())return electron;
    std::vector<Species> identities;
    const auto path=dos_io_path(file.parent_path().parent_path()/"ASTRA.BAS");
    if(catalog_exists(path)) {
        snapshot=read_catalog(path);
        identities=astra_bas_exclusion_identities(*snapshot,formulas);
    }
    const auto& nasa=nasa_species();
    std::string nasa_only;
    std::vector<DosExclusion> effective;
    for(const auto& entry:job.exclusions) {
        if(entry.charge && !entry.electron) {
            const auto spelling=formula_spelling(entry.source_name.substr(entry.source_name.find('*')+1));
            const auto matches=[&](const Species& row){return matches_ion(row,entry,spelling);};
            const auto found=std::find_if(identities.begin(),identities.end(),matches);
            if(found!=identities.end()) {
                auto& inactive=job.inactive_bas_exclusions;
                if(std::none_of(inactive.begin(),inactive.end(),matches))inactive.push_back(*found);
            } else {
                if(std::none_of(nasa.begin(),nasa.end(),matches))continue;
                if(snapshot && nasa_only.empty())nasa_only=entry.source_name;
            }
        }
        effective.push_back(entry);
    }
    job.exclusions=std::move(effective);
    if(electron)return true;
    if(nasa_only.empty())return false;
    job.warnings.push_back("В ASTRA.BAS нет записи "+nasa_only+" для DEL. Для всего задания используется встроенная база NASA.");
    return true;
}

std::vector<Species> neutral_supplement(const std::string& bytes,std::vector<std::string>& warnings) {
    auto block=parse_astra_thermo_block(decode_dos_file(bytes).text,AstraRecordTerminator::end,&warnings);
    if(block.terminator!=AstraRecordTerminator::end)
        throw std::runtime_error("local supplement requires END, found ENDEND");
    if(std::any_of(block.species.begin(),block.species.end(),[](const Species& row){return row.charge!=0;}))
        throw std::runtime_error("local supplement requires neutral rows");
    validate_astra_overlay(block.species);
    return std::move(block.species);
}

// A mixed DEL must see both directories at once. Keep the original DEL
// order and all intervals until the merged catalog has resolved each name.
bool mixed_supplement(DosJob& job,DosJob* filtered,const fs::path& file,const std::vector<Species>& identities) {
    if(std::any_of(job.exclusions.begin(),job.exclusions.end(),[](const auto& item){return item.condensed;}))return false;
    const auto path=dos_io_path(file);
    if(!catalog_exists(path))return false;
    std::string bytes;
    std::vector<Species> rows;
    std::vector<std::string> warnings;
    try {
        bytes=read_catalog(path);
        rows=neutral_supplement(bytes,warnings);
    } catch(const std::runtime_error& e) {
        (filtered ? *filtered : job).warnings.push_back(std::string("Не удалось проверить дополнительные имена DEL в data/astra-incomp.txt. ")+e.what());
        return false;
    }
    DosJob merged=job;
    merged.warnings.insert(merged.warnings.end(),warnings.begin(),warnings.end());
    merged.astra_user_species=std::make_shared<const std::vector<Species>>(std::move(rows));
    if(auto valid=skip_missing_gases(merged,nasa_species(),nullptr,identities))merged=std::move(*valid);
    if(!filtered || merged.exclusions.size()==filtered->exclusions.size()) {
        // DEL can refer only to a base gas or to a disabled ion. A
        // compatible user replacement still has priority in those cases.
        const auto feeds=bas_inventories(job);
        if(std::none_of(merged.astra_user_species->begin(),merged.astra_user_species->end(),[&](const auto& row){
            return std::any_of(feeds.begin(),feeds.end(),[&](const auto& feed){
                return dos_species_compatible(row.atoms,feed);
            });
        }))return false;
    }
    merged.installed_astra_overlay=merged.astra_overlay_database=true;
    merged.local_astra_catalog_source="data/astra-incomp.txt";
#ifdef _WIN32
    merged.local_astra_catalog_sha256=catalog_sha256(bytes);
#endif
    merged.warnings.push_back("DEL применяется к основной базе и к дополнению data/astra-incomp.txt. Остальные строки дополнения сохраняются. Значения пользователя не проверены.");
    job=std::move(merged);
    return true;
}

// Choose one basis for all compositions and temperatures. A missing
// neutral gas must not turn a plain job into a constrained one and hide
// an installed supplement. Do not mix properties from two databases.
bool prepare_gas_exclusions(DosJob& job,const fs::path& file,std::optional<std::string>& snapshot,
                            bool use_nasa,std::vector<DosExclusion>* pending,std::vector<Species>& identities) {
    if(job.exclusions.empty() || (!ordinary_dos_mode(job) && !direct_fuel_state(job)))return use_nasa;
    std::vector<ElementVector> formulas;
    for(const auto& entry:job.exclusions)if(!entry.condensed && !entry.charge && !entry.electron) {
        formulas.push_back(entry.atoms);
        // Keep the spelling hint available even on a switch to NASA.
        const auto spelling=formula_spelling(entry.source_name);
        if(spelling=="KRB" && detail::krb_del_misspelling(spelling,entry.atoms))
            formulas.push_back(astra_formula_atoms("K1Rb"));
    }
    // A constraint or incomplete coverage can select NASA before we
    // load any BAS products. Keep only the requested BAS identities.
    if(job.ionized)
        for(const auto& entry:job.exclusions)
            if(entry.charge && !entry.electron && !entry.condensed)formulas.push_back(entry.atoms);
    if(formulas.empty()) {
        if(pending)mixed_supplement(job,nullptr,file,identities);
        return use_nasa;
    }
    const auto path=dos_io_path(file.parent_path().parent_path()/"ASTRA.BAS");
    if(!snapshot && catalog_exists(path))snapshot=read_catalog(path);
    if(snapshot) {
        try {identities=exclusion_identities(job,*snapshot,formulas);}
        catch(const std::runtime_error&) {
            // Let the usual reader handle a malformed installation.
            return use_nasa;
        }
    }
    const auto& nasa=dos_nasa_species(job);
    if(auto filtered=skip_missing_gases(job,nasa,nullptr,identities)) {
        // If every DEL was absent, the ordinary supplement can still
        // supply one of the gases. Defer warnings until it has been read.
        if(pending && filtered->exclusions.empty() && !use_nasa) {
            pending->swap(job.exclusions);
            return false;
        }
        if(!pending || !mixed_supplement(job,filtered.get(),file,identities))job=std::move(*filtered);
    } else if(pending)mixed_supplement(job,nullptr,file,identities);
    if(!snapshot)return use_nasa;
    for(const auto& entry:job.exclusions) {
        if(entry.condensed || entry.charge || entry.electron)continue;
        const auto spelling=formula_spelling(entry.source_name);
        const auto matches=[&](const auto& row){return neutral_gas_matches(row,entry.atoms,spelling);};
        if(std::none_of(identities.begin(),identities.end(),matches) && std::any_of(nasa.begin(),nasa.end(),matches)) {
            job.warnings.push_back("В ASTRA.BAS нет записи "+entry.source_name+" для DEL. Для всего задания используется встроенная база NASA.");
            use_nasa=true;
            break;
        }
    }
    return use_nasa;
}

void warn_gas_only_hydrogen(DosJob& job,const std::vector<ElementVector>& inventories,
        const std::vector<Species>& rows) {
    const auto hydrogen=*element_index("H");
    if (std::any_of(inventories.begin(),inventories.end(),[&](const auto& mix){return mix[hydrogen]>0;}) &&
        std::none_of(rows.begin(),rows.end(),[](const auto& s){return s.condensed;}))
        job.warnings.push_back("Для водородсодержащих смесей выбираются совместимые нейтральные газы из поддерживаемого набора. Конденсированные вещества из ASTRA.BAS не читались.");
}

// Select by input atoms once, before traversing the temperature grid.
// The usual case needs one read and one decode for the whole series.
void prepare_neutral_series(DosJob& job,const std::vector<Species>& supplement,
        const fs::path& file,std::optional<std::string>& bytes,bool force_nasa=false) {
    using Catalog=DosPointCatalog;
    const bool overlay=job.installed_astra_overlay || !supplement.empty();
    std::vector<Catalog> sources(job.composition_points.size(),Catalog::common);
    std::vector<ElementVector> feeds;
    for(std::size_t i=0;i<sources.size();++i) {
        const auto& cp=job.composition_points[i];
        if(!cp.elements || !cp.error.empty() || !valid_bas_composition(*cp.elements))continue;
        if(std::any_of(supplement.begin(),supplement.end(),
                [&](const Species& row){return dos_species_compatible(row.atoms,*cp.elements);}))
            sources[i]=Catalog::supplement;
        else if(force_nasa)sources[i]=Catalog::nasa;
        else {
            feeds.push_back(*cp.elements);
            sources[i]=Catalog::bas;
        }
    }
    if(feeds.empty()) {
        if(force_nasa)job.composition_catalogs=std::move(sources);
        return;
    }
    const auto path=dos_io_path(file.parent_path().parent_path()/"ASTRA.BAS");
    try {
        if(!bytes && catalog_exists(path))bytes=read_catalog(path);
    } catch(const std::runtime_error& e) {
        job.warnings.push_back(std::string("Не удалось прочитать ASTRA.BAS. Используется NASA. ")+e.what());
    }
    auto bas=std::make_shared<DosOverlayFallback>();
    if(bytes) {
        const auto decode=[&](const std::vector<ElementVector>& inventories,bool probe=false) {
            DosJob neutral;
            neutral.ionized=false;
            try {
                auto rows=select_bas_rows(neutral,*bytes,inventories,false);
                if(rows.empty())return false;
                (void)group_astra_records(rows,false,{},neutral.local_astra_index.get());
                if(!probe) {
                    bas->rows=std::move(rows);
                    bas->index=std::move(neutral.local_astra_index);
                    job.warnings.insert(job.warnings.end(),neutral.warnings.begin(),neutral.warnings.end());
                    warn_gas_only_hydrogen(job,inventories,bas->rows);
                }
                return true;
            } catch(const std::runtime_error& e) {
                if(!probe)job.warnings.push_back(std::string("Ошибка чтения записей ASTRA.BAS. ")+e.what());
                return false;
            }
        };
        if(!decode(feeds)) {
            // A partial installation may still contain all records of one
            // mixture. Never join inventories to form new cross-compounds.
            feeds.clear();
            for(std::size_t i=0;i<sources.size();++i)if(sources[i]==Catalog::bas) {
                const auto& atoms=*job.composition_points[i].elements;
                if(decode({atoms},true))feeds.push_back(atoms);
                else sources[i]=Catalog::nasa;
            }
            if(!feeds.empty())decode(feeds);
            job.warnings.push_back("Для составов без полного набора записей в ASTRA.BAS используется встроенная база NASA.");
        }
    }
    if(bas->rows.empty()) {
        if(!overlay)return;
        std::replace(sources.begin(),sources.end(),Catalog::bas,Catalog::nasa);
    } else {
#ifdef _WIN32
        bas->sha256=catalog_sha256(*bytes);
#endif
        if(overlay)job.overlay_fallback=std::move(bas);
        else {
            job.astra_user_species=std::make_shared<const std::vector<Species>>(std::move(bas->rows));
            job.local_astra_index=std::move(bas->index);
            job.local_astra_catalog_sha256=std::move(bas->sha256);
            job.local_astra_catalog_source="ASTRA.BAS";
            job.astra_user_database=true;
            if(std::find(sources.begin(),sources.end(),Catalog::nasa)==sources.end())return;
        }
    }
    job.composition_catalogs=std::move(sources);
}

std::vector<Species> read_text_overlay(const std::string& bytes,DosJob& job,std::vector<DosExclusion>& pending) {
    auto rows=neutral_supplement(bytes,job.warnings);
    // Resolve every spelling before removing any fit. A repeated name
    // or an isomer must not become an unknown gas by changing DEL order.
    std::set<std::string> excluded;
    for(auto it=pending.begin();it!=pending.end();) {
        const auto matches=[&](const auto& row){return neutral_gas_matches(row,*it);};
        const auto first=std::find_if(rows.begin(),rows.end(),matches);
        if(first==rows.end()) {
            if(std::any_of(rows.begin(),rows.end(),[&](const auto& row){
                return !row.synthetic && !row.condensed && !row.charge && row.atoms==it->atoms;
            }))throw std::runtime_error("DEL species is unavailable: "+it->source_name);
            ++it;
            continue;
        }
        if(std::any_of(std::next(first),rows.end(),[&](const auto& row){
            return matches(row) && !same_astra_table_gas(*first,row);
        }))throw std::runtime_error("DEL species is ambiguous in the available catalog: "+it->source_name);
        if(!excluded.insert(first->name).second)
            throw std::runtime_error("Duplicate resolved DEL species: "+it->source_name);
        for(const auto& row:rows)if(same_astra_table_gas(*first,row))excluded.insert(row.name);
        job.supplement_exclusions.emplace_back(*it,first->name);
        job.warnings.push_back("DEL="+it->source_name+" применено к дополнению data/astra-incomp.txt. Газ исключён во всех интервалах.");
        it=pending.erase(it);
    }
    rows.erase(std::remove_if(rows.begin(), rows.end(), [&](const Species& row) {
        if(!row.condensed && excluded.count(row.name))return true;
        if (job.composition_points.empty()) return !dos_species_compatible(row.atoms,job.elements);
        return std::none_of(job.composition_points.begin(),job.composition_points.end(),[&](const DosCompositionPoint& point) {
            return point.error.empty() && point.elements && dos_species_compatible(row.atoms,*point.elements);
        });
    }), rows.end());
    if (rows.empty()) return {};

    if (job.values.empty() && job.composition_points.empty()) (void)select_astra_records(rows, job.temperature_K, true);
    return rows;
}
}


std::vector<ElementVector> ionized_bas_inventories(const DosJob& job) {
    if (!job.ionized || job.hp || job.uv || job.ps || job.vs ||
        (!ordinary_dos_temperature_state(job) && !direct_fuel_state(job) && !supports_constrained_bas(job))) return {};
    return bas_inventories(job);
}

std::vector<ElementVector> inverse_bas_inventories(const DosJob& job) {
    if ((!ordinary_dos_conditions(job) && !supports_constrained_bas(job)) || job.tv ||
        (int(job.hp)+int(job.uv)+int(job.ps)+int(job.vs))!=1) return {};
    return bas_inventories(job);
}

std::vector<ElementVector> mx_bas_inventories(const DosJob& job) {
    if(job.mixtures.empty() || job.shock || job.no_sol ||
       !job.nozzle_conditions_MPa.empty() || !job.nozzle_exit_pressures_MPa.empty() ||
       job.nozzle_ratio_kind)return {};
    if(job.fuel || job.oxidizer || !job.fuel_points.empty()) {
        if(!job.fuel || !job.oxidizer || job.fuel_points.empty() || !job.composition_points.empty())return {};
    }
    return bas_inventories(job);
}

bool nosol_alkali_feed(const ElementVector& feed) {
    const auto k=*element_index("K"),na=*element_index("Na");
    for(std::size_t e=0;e<feed.size();++e)
        if(feed[e]>0 && e!=k && e!=na)return false;
    return feed[k]>0 || feed[na]>0;
}

std::vector<ElementVector> nosol_bas_inventories(const DosJob& job) {
    if(!job.no_sol || job.shock || job.shock_final_pressure_MPa || job.shock_velocity_m_s ||
       job.frozen_nozzle || !job.nozzle_conditions_MPa.empty() || !job.nozzle_exit_pressures_MPa.empty() ||
       job.nozzle_ratio_kind || !job.nozzle_ratio_conditions.empty() || job.fuel || job.oxidizer ||
       !job.fuel_points.empty() || !job.fuel_thermal_axis.empty() || !job.fuel_thermal_values.empty() ||
       !job.mixtures.empty() || job.astra_user_database || job.astra_overlay_database || job.astra_user_species ||
       job.installed_astra_overlay || job.ionized_bas_species || job.inverse_bas_species || job.mx_catalog)return {};
    // A non-alkali FIX makes every alkali-only row infeasible. Keep
    // the NASA rows available to resolve the name and check each balance.
    for(const auto& fixed:job.fixed_species)
        if(!fixed.electron && !nosol_alkali_feed(fixed.atoms))return {};
    auto feeds=bas_inventories(job);
    const auto other=[](const auto& feed){return !nosol_alkali_feed(feed);};
    // A metal in FIX can be present only in a mixed NASA row. In that
    // case no alkali-only row can satisfy the balance, and its limited
    // BAS directory cannot resolve the fixed name for the mixed row.
    const auto compatible=[&](const auto& feed) {
        return std::all_of(job.fixed_species.begin(),job.fixed_species.end(),[&](const auto& fixed) {
            return fixed.electron || dos_species_compatible(fixed.atoms,feed);
        });
    };
    if(!job.fixed_species.empty() &&
       std::any_of(feeds.begin(),feeds.end(),[&](const auto& feed){return other(feed) && compatible(feed);}) &&
       std::none_of(feeds.begin(),feeds.end(),[&](const auto& feed){return !other(feed) && compatible(feed);}))
        return {};
    feeds.erase(std::remove_if(feeds.begin(),feeds.end(),other),feeds.end());
    return feeds;
}

static std::shared_ptr<const DosPhaseCatalog> phase_catalog(DosJob& trial,std::vector<Species> rows,
                                                            [[maybe_unused]] const std::string& bytes) {
    auto catalog=std::make_shared<DosPhaseCatalog>();
    catalog->species=std::move(rows);
    catalog->index=std::move(trial.local_astra_index);
    catalog->inactive_exclusions=std::move(trial.inactive_bas_exclusions);
    catalog->warnings=std::move(trial.warnings);
#ifdef _WIN32
    catalog->sha256=catalog_sha256(bytes);
#endif
    return catalog;
}

std::vector<ElementVector> shock_bas_inventories(const DosJob& job) {
    if(!supports_shock_grid(job) || job.no_sol || job.astra_user_database || job.astra_overlay_database ||
       job.astra_user_species || job.installed_astra_overlay || job.ionized_bas_species || job.inverse_bas_species ||
       job.nosol_catalog || job.mx_catalog || !job.mixtures.empty() || !neutral_gas_fixes(job))return {};
    return bas_inventories(job);
}

static void load_shock_catalog(DosJob& job,const fs::path& file) {
    const auto feeds=shock_bas_inventories(job);
    if(feeds.empty())return;
    const auto fallback=[&](const std::string& reason) {
        job.warnings.push_back("Shock. "+reason+" Используется встроенная база NASA. Результаты могут отличаться от DOSBox.");
    };
    try {
        const auto path=dos_io_path(file.parent_path().parent_path()/"ASTRA.BAS");
        if(!catalog_exists(path))return fallback("Рядом с программой нет ASTRA.BAS.");
        const auto bytes=read_catalog(path);
        DosJob trial=job;
        trial.warnings.clear();
        auto rows=load_bas_rows(trial,bytes,feeds,true);
        if(rows.empty() || trial.ionized!=job.ionized)
            return fallback("В ASTRA.BAS нет подходящего набора веществ для заданного режима.");
        job.shock_catalog=phase_catalog(trial,std::move(rows),bytes);
    } catch(const std::runtime_error& e) {
        fallback(std::string("Не удалось загрузить данные ASTRA.BAS. ")+e.what());
    }
}

static void load_nosol_catalog(DosJob& job,const fs::path& file,const std::vector<ElementVector>& feeds) {
    const auto fallback=[&](const std::string& reason) {
        job.warnings.push_back("NoSol K/Na: "+reason+" Используется встроенная база NASA. Возможны отличия от DOSBox.");
    };
    try {
        if(file.empty())return fallback("Путь к ASTRA.BAS недоступен.");
        const auto path=dos_io_path(file.parent_path().parent_path() / "ASTRA.BAS");
        if(!catalog_exists(path))return fallback("Рядом с программой нет ASTRA.BAS.");
        // Resolve DEL against both directories before the liquid snapshot
        // narrows the species list to the actual feeds. No text supplement.
        DosJob trial;
        trial.ionized=job.ionized;
        trial.exclusions=job.exclusions;
        trial.fixed_species=job.fixed_species;
        std::optional<std::string> snapshot;
        std::vector<Species> identities;
        const bool ion_nasa=prepare_noion_exclusions(trial,file,snapshot);
        if(prepare_gas_exclusions(trial,file,snapshot,ion_nasa,nullptr,identities))
            return fallback("Для ограничений DEL нужны данные NASA.");
        // A whole-range NASA fallback still reports skipped DEL names.
        job.exclusions=trial.exclusions;
        job.warnings.insert(job.warnings.end(),trial.warnings.begin(),trial.warnings.end());
        trial.warnings.clear();
        if(!snapshot)snapshot=read_catalog(path);
        const auto& bytes=*snapshot;
        auto rows=load_bas_rows(trial,bytes,feeds,true);
        if(rows.empty() || trial.ionized!=job.ionized)
            return fallback("В ASTRA.BAS нет полного набора веществ для выбранного режима.");
        // FIX is mandatory in every composition. A NASA-only gas such
        // as K2 must be resolved before selecting the BAS liquid model.
        for(const auto& fixed:job.fixed_species)
            if(neutral_fix_needs_nasa(fixed,rows,nasa_species(),feeds))
                return fallback("В ASTRA.BAS нет записи "+fixed.source_name+" для FIX.");
        for(const auto* metal:{"K","Na"}) {
            const auto e=*element_index(metal);
            if(std::none_of(feeds.begin(),feeds.end(),[&](const auto& feed){return feed[e]>0;}))continue;
            const auto name=std::string(metal)+"(c)";
            const auto& row=find_species(rows,name);
            // The checked slot ends at 6000 K. The grouped reader enforces
            // consecutive fits, so a later substituted row would end above it.
            if(!matches_astra_bas_nosol_fit(bytes,name) || !row.condensed || row.intervals.empty() ||
               row.intervals.back().maximum_K!=6000)
                return fallback("Верхняя таблица "+name+" в ASTRA.BAS не совпадает с проверенной.");
        }
        job.nosol_catalog=phase_catalog(trial,std::move(rows),bytes);
    } catch(const std::runtime_error& e) {
        fallback(std::string("Не удалось прочитать данные ASTRA.BAS. ")+e.what());
    }
}

static void load_mx_catalog(DosJob& job,const fs::path& file) {
    const auto fallback=[&](const std::string& reason) {
        job.warnings.push_back("MX: "+reason+" Для всего задания используется встроенная база NASA.");
    };
    try {
        const auto path=dos_io_path(file.parent_path().parent_path() / "ASTRA.BAS");
        if(!catalog_exists(path))return fallback("Рядом с программой нет ASTRA.BAS.");
        const auto feeds=mx_bas_inventories(job);
        if(feeds.empty())return fallback("Для этого задания подбор из ASTRA.BAS недоступен.");
        DosJob trial=job;
        trial.warnings.clear();
        std::optional<std::string> snapshot;
        if(prepare_noion_exclusions(trial,file,snapshot))
            return fallback("Для записи DEL нужны данные вне ASTRA.BAS.");
        const auto bytes=snapshot ? std::move(*snapshot) : read_catalog(path);
        auto rows=load_bas_rows(trial,bytes,feeds,true);
        if(rows.empty() || job.ionized!=trial.ionized)
            return fallback("В ASTRA.BAS нет полного набора веществ для выбранного режима.");
        job.mx_catalog=phase_catalog(trial,std::move(rows),bytes);
        job.exclusions=std::move(trial.exclusions);
    } catch(const std::runtime_error& e) {
        fallback(std::string("Не удалось прочитать данные ASTRA.BAS. ")+e.what());
    }
}

std::vector<ElementVector> incomp_bas_inventories(const DosJob& job) {
    if(!job.astra_overlay_database || !job.astra_user_species)return {};
    if(!job.mixtures.empty())return mx_bas_inventories(job);
    if(!ordinary_or_fuel_equilibrium(job) && !job.shock && !astra_table_nozzle(job))return {};
    if(job.composition_points.empty())return bas_inventories(job);
    std::vector<ElementVector> feeds;
    for(std::size_t i=0;i<job.composition_points.size();++i) {
        const auto& cp=job.composition_points[i];
        if(!cp.elements || !cp.error.empty() || !valid_bas_composition(*cp.elements))continue;
        // Mixed DEL names are resolved once, including gases that are
        // present only in a feed with no surviving supplement rows.
        if(job.exclusions.empty() && !job.composition_catalogs.empty() &&
           job.composition_catalogs.at(i)!=DosPointCatalog::supplement)continue;
        if(job.incomp_base && !job.incomp_base->supported_compositions.empty() &&
           !job.incomp_base->supported_compositions.at(i))continue;
        feeds.push_back(*cp.elements);
    }
    return feeds;
}

static void load_incomp_base(DosJob& job,const fs::path& file,std::optional<std::string> snapshot={}) {
    auto feeds=incomp_bas_inventories(job);
    if(feeds.empty() || job.incomp_base)return;
    try {
        const auto path=dos_io_path(file.parent_path().parent_path()/"ASTRA.BAS");
        if(!snapshot && !catalog_exists(path))return;
        const auto bytes=snapshot ? std::move(*snapshot) : read_catalog(path);
        // A user row can supply a charged or fixed species absent from
        // the base. Resolve constraints only after applying the overlay.
        DosJob trial=job;
        trial.warnings.clear();
        auto base=std::make_shared<DosOverlayFallback>();
        std::vector<Species> rows;
        const bool flow=astra_table_nozzle(job) || job.shock;
        const bool per_composition=job.composition_points.size()>1 && feeds.size()>1 &&
            (flow || (!job.ionized && !job.hp && !job.uv && !job.ps && !job.vs));
        try {rows=select_bas_rows(trial,bytes,feeds,true);}
        catch(const std::runtime_error&) {if(feeds.size()<2 || (job.ionized && !flow))throw;}
        if(rows.empty() && per_composition) {
            // A partial BAS may cover some N rows. Keep this decision
            // independent of both the order of mixtures and the TXT rows.
            base->supported_compositions.resize(job.composition_points.size());
            feeds.clear();
            for(std::size_t i=0;i<job.composition_points.size();++i) {
                const auto& cp=job.composition_points[i];
                if(!cp.elements || !cp.error.empty() || !valid_bas_composition(*cp.elements))continue;
                if(job.exclusions.empty() && !job.composition_catalogs.empty() &&
                   job.composition_catalogs.at(i)!=DosPointCatalog::supplement)continue;
                DosJob probe;
                probe.ionized=job.ionized;
                // A fully fixed neutral Shock row needs no free cation.
                probe.shock=job.shock;
                if(job.shock)probe.fixed_species=job.fixed_species;
                // The user table may supply the only cation for this feed.
                probe.astra_overlay_database=job.astra_overlay_database;
                probe.astra_user_species=job.astra_user_species;
                try {
                    if(select_bas_rows(probe,bytes,{*cp.elements},true).empty() || probe.ionized!=job.ionized)continue;
                } catch(const std::runtime_error&) {continue;}
                feeds.push_back(*cp.elements);
                base->supported_compositions[i]=true;
            }
            trial.warnings.clear();
            trial.local_astra_index.reset();
            trial.ionized=job.ionized;
            if(!feeds.empty())rows=select_bas_rows(trial,bytes,feeds,true);
        }
        if(rows.empty() || trial.ionized!=job.ionized) {
            job.warnings.push_back("Incomp: в ASTRA.BAS нет подходящего набора веществ для заданного режима.");
            return;
        }
        base->rows=std::move(rows);
        base->index=std::move(trial.local_astra_index);
#ifdef _WIN32
        base->sha256=catalog_sha256(bytes);
#endif
        if(!job.exclusions.empty()) {
            // Only supported compositions contributed BAS rows. A gas
            // confined to a NASA composition still needs its BAS identity.
            load_inactive_exclusions(trial,bytes,feeds,base->rows,!trial.ionized);
            job.inactive_bas_exclusions=std::move(trial.inactive_bas_exclusions);
        }
        job.incomp_base=std::move(base);
        job.warnings.insert(job.warnings.end(),trial.warnings.begin(),trial.warnings.end());
    } catch(const std::runtime_error& e) {
        job.warnings.push_back(std::string("Incomp: не удалось прочитать ASTRA.BAS. ")+e.what());
    }
}

static bool install_neutral_bas(DosJob& job,const std::string& bytes,const std::vector<ElementVector>& feeds) {
    auto rows=load_bas_rows(job,bytes,feeds,false);
    if(rows.empty())return false;
    (void)group_astra_records(rows,false,{},job.local_astra_index.get());
    warn_gas_only_hydrogen(job,feeds,rows);
#ifdef _WIN32
    job.local_astra_catalog_sha256=catalog_sha256(bytes);
#endif
    job.local_astra_catalog_source="ASTRA.BAS";
    job.astra_user_species=std::make_shared<const std::vector<Species>>(std::move(rows));
    job.astra_user_database=true;
    return true;
}

// All positive ALPHAs share the same elements. Load one BAS snapshot
// for the grid, then check the temperature coverage at each point.
static void load_direct_fuel_catalog(DosJob& job,const fs::path& file,std::optional<std::string>& snapshot) {
    const auto fallback=[&](const std::string& reason) {
        job.warnings.push_back("FUEL/OX: "+reason+" Для задания выбрана встроенная база NASA. Результаты могут отличаться от DOSBox.");
    };
    try {
        const auto path=dos_io_path(file.parent_path().parent_path() / "ASTRA.BAS");
        if(!catalog_exists(path))return fallback("Рядом с программой нет ASTRA.BAS.");
        const auto bytes=snapshot ? std::move(*snapshot) : read_catalog(path);
        DosJob trial=job;
        const auto feeds=bas_inventories(trial);
        if(feeds.empty() || !install_neutral_bas(trial,bytes,feeds))
            return fallback("В ASTRA.BAS не хватает данных для состава.");
        job=std::move(trial);
    } catch(const std::runtime_error& e) {
        fallback(std::string("Не удалось прочитать данные ASTRA.BAS. ")+e.what());
    }
}

static void load_selected_catalog(DosJob& job,const fs::path& file,bool inverse,
                                  std::optional<std::string>& snapshot_bytes,std::vector<DosExclusion>& pending) {
    const bool constrained=supports_constrained_bas(job);
    if (!inverse && !ordinary_dos_temperature_state(job) && !constrained && !(job.ionized && direct_fuel_state(job))) return;
    std::string source = (job.ionized || inverse || constrained) ? "ASTRA.BAS" : "data/astra-incomp.txt";
    try {
        if (inverse) {
            const auto inventories=inverse_bas_inventories(job);
            if (inventories.empty()) return;
            if (!job.ionized && catalog_exists(dos_io_path(file)))
                job.warnings.push_back("При поиске температуры дополнение data/astra-incomp.txt не применяется. При сравнении с прямым расчётом проверьте источник свойств.");
            const auto path=dos_io_path(file.parent_path().parent_path() / source);
            if (!catalog_exists(path)) return;
            const auto bytes=snapshot_bytes ? std::move(*snapshot_bytes) : read_catalog(path);
            std::vector<Species> rows;
            try {
                rows=load_bas_rows(job,bytes,inventories,true);
                if(rows.empty())return;
            } catch (const std::runtime_error& e) {
                job.warnings.push_back(std::string("Для поиска температуры не удалось загрузить полный набор ASTRA.BAS. Используется встроенная база NASA. ")+e.what());
                return;
            }
#ifdef _WIN32
            job.local_astra_catalog_sha256=catalog_sha256(bytes);
#endif
            job.local_astra_catalog_source=source;
            job.inverse_bas_species=std::make_shared<const std::vector<Species>>(std::move(rows));
            return;
        }
        if (job.ionized) {
            const auto inventories = ionized_bas_inventories(job);
            if (inventories.empty()) return;
            const auto path = dos_io_path(file.parent_path().parent_path() / source);
            if (!catalog_exists(path)) return;
            const auto bytes=snapshot_bytes ? std::move(*snapshot_bytes) : read_catalog(path);
            std::vector<Species> rows;
            try {
                rows = load_bas_rows(job,bytes,inventories,true);
                if(rows.empty())return;
            } catch (const std::runtime_error& e) {
                // Noble-gas P,T already required a complete installed BAS. Other
                // ionized jobs used NASA even with a neutral-only file installed.
                const bool noble_only = std::all_of(inventories.begin(), inventories.end(), [](const ElementVector& amounts) {
                    for(std::size_t i=0;i<amounts.size();++i) if(amounts[i]>0) {
                        const unsigned z=astra_bas_atomic_number(element_symbols[i]);
                        if(z!=2 && z!=10 && z!=18 && z!=36 && z!=54)return false;
                    }
                    return true;
                });
                if (!job.tv && noble_only) throw;
                job.warnings.push_back(std::string("Для ионного расчёта не удалось загрузить полный набор ASTRA.BAS. Используется встроенная база NASA. ") + e.what());
                return;
            }
            auto snapshot = std::make_shared<const std::vector<Species>>(std::move(rows));
#ifdef _WIN32
            job.local_astra_catalog_sha256 = catalog_sha256(bytes);
#endif
            job.local_astra_catalog_source = source;
            if(job.ionized)job.ionized_bas_species = std::move(snapshot);
            else {
                job.astra_user_species=std::move(snapshot);
                job.astra_user_database=true;
            }
            return;
        }
        std::string bytes;
        std::vector<Species> rows;
        const auto text_path = dos_io_path(file);
        if (!constrained && catalog_exists(text_path)) {
            bytes = read_catalog(text_path);
            rows=read_text_overlay(bytes,job,pending);
        }
        if(!pending.empty()) {
            job.exclusions=std::move(pending);
            if(auto filtered=skip_missing_gases(job,nasa_species(),nullptr))job=std::move(*filtered);
        }
        const bool overlay = !rows.empty();
        if(!constrained && !job.composition_points.empty()) {
            source="ASTRA.BAS";
            prepare_neutral_series(job,rows,file,snapshot_bytes);
            if(!overlay)return;
            source="data/astra-incomp.txt";
        }
        if (!overlay) {
            source = "ASTRA.BAS";
            const auto bas_path = dos_io_path(file.parent_path().parent_path() / source);
            if (!catalog_exists(bas_path)) return;
            const auto inventories=bas_inventories(job);
            if (inventories.empty()) {
                job.warnings.push_back("Не удалось определить состав для ASTRA.BAS. Используется встроенная база NASA.");
                return;
            }
            bytes = snapshot_bytes ? std::move(*snapshot_bytes) : read_catalog(bas_path);
            if(install_neutral_bas(job,bytes,inventories) && constrained && catalog_exists(text_path))
                job.warnings.push_back("Названия в DEL и FIX проверяются по ASTRA.BAS. Дополнение data/astra-incomp.txt не применяется.");
            return;
        }
        job.warnings.push_back("Загружено дополнение data/astra-incomp.txt. В отчёте указано, какие записи применились при температуре расчёта. Значения пользователя не проверены.");
        auto snapshot = std::make_shared<const std::vector<Species>>(std::move(rows));
#ifdef _WIN32
        job.local_astra_catalog_sha256 = catalog_sha256(bytes);
#endif
        job.local_astra_catalog_source = source;
        job.astra_user_species = std::move(snapshot);
        job.astra_overlay_database = true;
        job.installed_astra_overlay = true;
        load_incomp_base(job,file,std::move(snapshot_bytes));
    } catch (const std::runtime_error& e) {
        const std::string prefix = source + ": ";
        if (std::string_view(e.what()).substr(0, prefix.size()) == prefix) throw;
        throw std::runtime_error(prefix + e.what());
    }
}

// A DEL spanning both directories needs the original names for validation,
// but only surviving, compatible rows can make a feed use the supplement.
static void load_mixed_supplement(DosJob& job,const fs::path& file,std::optional<std::string>& bytes,
                                  const std::vector<Species>& identities,bool force_nasa) {
    const auto feeds=bas_inventories(job);
    std::vector<Species> live,excluded;
    for(const auto& row:*job.astra_user_species) {
        const auto removes=[&](const auto& entry) {
            return neutral_gas_matches(row,entry);
        };
        if(std::any_of(job.exclusions.begin(),job.exclusions.end(),removes)) {
            const auto spelling=formula_spelling(row.name);
            const auto matches=[&](const auto& s){return neutral_gas_matches(s,row.atoms,spelling);};
            if(std::none_of(identities.begin(),identities.end(),matches) &&
               std::none_of(excluded.begin(),excluded.end(),[&](const auto& s){return s.name==row.name;}))
                excluded.push_back(row);
        } else if(std::any_of(feeds.begin(),feeds.end(),[&](const auto& feed){
            return dos_species_compatible(row.atoms,feed);
        }))live.push_back(row);
    }
    if(!force_nasa && live.empty() && bytes && !feeds.empty()) {
        // With no remaining overlay use the ordinary constrained reader,
        // including its low-temperature monatomic extension. Keep one
        // identity per text-only gas even when it had several intervals.
        DosJob plain=job;
        plain.installed_astra_overlay=plain.astra_overlay_database=false;
        plain.astra_user_species.reset();
        plain.local_astra_catalog_source.clear();
        plain.local_astra_catalog_sha256.reset();
        plain.inactive_bas_exclusions.insert(plain.inactive_bas_exclusions.end(),excluded.begin(),excluded.end());
        try {
            if(install_neutral_bas(plain,*bytes,feeds)) {
                job=std::move(plain);
                return;
            }
        } catch(const std::runtime_error&) {
            // Let the merged reader report a partial or malformed installation.
        }
    }
    if(!job.composition_points.empty())prepare_neutral_series(job,live,file,bytes,force_nasa);
    if(!force_nasa)load_incomp_base(job,file,std::move(bytes));
}

void prepare_dos_products(DosJob& job,const std::vector<std::string>& requested) {
    if(requested.empty() || job.astra_overlay_database)
        return apply_local_astra_catalog(job,local_astra_catalog_path());
    if(job.astra_user_database)return; // Closed user table validated after parsing.
    const auto& builtin=dos_nasa_species(job);
    // An existing manual NASA list must give the same answer when a BAS
    // file appears. Only a name outside NASA can opt an ideal MX list in.
    if(!job.mixtures.empty() && !has_nonideal_mx(job) &&
       std::any_of(requested.begin(),requested.end(),[&](const auto& name){
           return std::none_of(builtin.begin(),builtin.end(),[&](const auto& row){return row.name==name;});
       })) {
        apply_local_astra_catalog(job,local_astra_catalog_path());
        if(job.mx_catalog)return; // Validate all names against the same snapshot in execute_dos.
    }
    for(const auto& name:requested)(void)find_species(builtin,name);
}

void apply_local_astra_catalog(DosJob& job, const fs::path& file) {
    if(!file.empty() && job.astra_overlay_database && !job.installed_astra_overlay)
        return load_incomp_base(job,file);
    if (job.astra_user_database || job.astra_overlay_database || job.astra_user_species ||
        job.ionized_bas_species || job.inverse_bas_species || job.mx_catalog || job.nosol_catalog || job.shock_catalog) return;
    if(job.no_sol) {
        const auto feeds=nosol_bas_inventories(job);
        if(!feeds.empty())return load_nosol_catalog(job,file,feeds);
    }
    if(file.empty())return;
    if(job.shock && !job.no_sol)return load_shock_catalog(job,file);
    if(!job.mixtures.empty())return load_mx_catalog(job,file);

    const bool inverse=job.hp || job.uv || job.ps || job.vs;
    std::optional<std::string> snapshot_bytes;
    const bool nasa=prepare_noion_exclusions(job,file,snapshot_bytes);
    std::vector<DosExclusion> pending;
    const bool allow_supplement=!job.fuel && !job.ionized && !inverse && job.fixed_species.empty();
    std::vector<Species> identities;
    const bool force_nasa=prepare_gas_exclusions(job,file,snapshot_bytes,nasa,allow_supplement?&pending:nullptr,identities);
    if(job.installed_astra_overlay)load_mixed_supplement(job,file,snapshot_bytes,identities,force_nasa);
    else if(!force_nasa) {
        if(direct_noion_fuel(job))return load_direct_fuel_catalog(job,file,snapshot_bytes);
        load_selected_catalog(job,file,inverse,snapshot_bytes,pending);
    }
    if(direct_fuel_state(job) && job.local_astra_catalog_source.empty())
        job.warnings.push_back("FUEL/OX: для заданного состава и ограничений не удалось применить ASTRA.BAS. Используется встроенная база NASA. Результаты могут отличаться от DOSBox.");
    // FIX or incomplete coverage can still select NASA during loading.
    // Keep BAS-only gas names for DEL, without mixing thermodynamic data.
    if(identities.empty() || job.incomp_base || job.local_astra_catalog_source=="ASTRA.BAS")return;
    const auto& builtin=dos_nasa_species(job);
    if(job.ionized)for(const auto& entry:job.exclusions) {
        if(!entry.charge || entry.electron || entry.condensed)continue;
        const auto spelling=formula_spelling(entry.source_name.substr(entry.source_name.find('*')+1));
        const auto matches=[&](const Species& row){return matches_ion(row,entry,spelling);};
        auto& inactive=job.inactive_bas_exclusions;
        if(std::any_of(builtin.begin(),builtin.end(),matches) || std::any_of(inactive.begin(),inactive.end(),matches))continue;
        for(const auto& row:identities)if(matches(row))inactive.push_back(row);
    }
    for(auto& row:identities)if(!row.condensed && !row.charge) {
        const auto spelling=formula_spelling(row.name);
        const auto matches=[&](const auto& gas){return neutral_gas_matches(gas,row.atoms,spelling);};
        auto& inactive=job.inactive_bas_exclusions;
        if(std::none_of(builtin.begin(),builtin.end(),matches) && std::none_of(inactive.begin(),inactive.end(),matches))
            inactive.push_back(std::move(row));
    }
}
}
