#include "dos_parser.hpp"
#include "dos_report.hpp"
#include "json_test.hpp"
#include "test_sandbox.hpp"

#include <cmath>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <filesystem>
#include <fstream>

using namespace ethermo;

namespace {
void check(bool value, const std::string& message) {
    if (!value) throw std::runtime_error(message);
}
void near(double value, double expected, double tolerance, const std::string& message) {
    if (!std::isfinite(value) || std::abs(value - expected) > tolerance)
        throw std::runtime_error(message + ": expected " + std::to_string(expected) + ", got " + std::to_string(value));
}
void rejected(const std::string& input, const std::string& message) {
    try { (void)parse_dos(input); }
    catch (const std::exception& e) {
        const std::string diagnostic = e.what();
        check(diagnostic.find("line ") != std::string::npos && diagnostic.find("column ") != std::string::npos,
              message + ": no position in " + diagnostic);
        return;
    }
    throw std::runtime_error(message + ": accepted");
}
double report_number(const std::string& report, const std::string& prefix) {
    const auto offset = report.find(prefix);
    check(offset != std::string::npos, "report field missing: " + prefix);
    size_t read = 0;
    const auto value = std::stod(report.substr(offset + prefix.size()), &read);
    check(read != 0 && std::isfinite(value), "invalid report value: " + prefix);
    return value;
}
}

int main() {
    try {
        const auto& data = nasa_species();

        // Mass-normalisation reference calculated independently from atomic weights
        // 1.00794 and 15.9994 g/mol, for one kilogram of H2O elements.
        const auto water = parse_dos("<Noion> P=.1,T=3000,[H]=2,[O]=1;");
        near(water.elements[1], 111.01687012358397, 1e-8, "water H atoms per kg");
        near(water.elements[2], 55.508435061791985, 1e-8, "water O atoms per kg");
        near(water.pressure_MPa, 0.1, 0, "input pressure MPa");

        // Percentages are by mass, not moles. Source-style EXAMPLE1 has a
        // descending temperature axis and explicitly opts out of ions here.
        const auto series = parse_dos("<Noion<Step> VAR=Gas properties, P=.01,T=4000,-500,3000,(20%CO2),(80%O2);");
        near(series.elements[0], 4.54447335234438, 1e-8, "CO2/O2 C per kg");
        near(series.elements[2], 59.090821775003896, 1e-8, "CO2/O2 O per kg");
        check(series.axis == "T" && series.values == std::vector<double>({4000, 3500, 3000}), "descending input order");
        int calls = 0;
        CommandSolvers solvers{[&](const Request& request, const std::vector<Species>& species) {
            ++calls;
            return solve(request, species);
        }, solve_hp};
        const auto result = execute_dos(series, DosOptions{}, data, solvers);
        check(calls == 3 && result.status == "complete" && result.points.size() == 3, "series calculation and count");
        for (size_t i = 0; i < result.points.size(); ++i) {
            const auto& point = result.points[i];
            check(point.output && point.error.empty(), "expected successful node");
            const auto& single = std::get<SingleSnapshot>(point.output->snapshot->result);
            const auto& tp = *single.tp_result;
            near(tp.temperature_K, series.values[i], 1e-9, "series T order");
            near(tp.pressure_Pa, 10000, 1e-6, "MPa converted to Pa");
            const Request direct{series.values[i], 10000, series.elements, result.options.candidates};
            check(comparable(parse(point.output->text), parse(json(solve(direct, data)))), "DOS point differs from direct API");
        }
        const auto report = dos_report(result);
        const auto json_result = parse(dos_json(result));
        check(calls == 3, "rendering performed another solve");
        check(json_result.object.at("points").array.size() == 3, "JSON point count");
        check(json_result.object.at("points").array[1].object.at("status").text == "ok", "JSON node status");
        near(report_number(report, "P, МПа = "), 0.01, 1e-12, "report pressure units");
        near(report_number(report, "T, K = "), 4000, 1e-9, "report T");
        const auto& first = std::get<SingleSnapshot>(result.points[0].output->snapshot->result).tp_result.value();
        const auto& first_json = json_result.object.at("points").array[0].object.at("result").object;
        const auto& properties_json = first_json.at("properties").object;
        auto compare_specific = [&](const std::string& prefix, const char* json_key, double extensive) {
            const double printed = report_number(report, prefix);
            near(properties_json.at(json_key).number, extensive, std::abs(extensive) * 1e-12 + 1e-9, "typed versus JSON " + prefix);
            // Every job above uses 1 kg; J→kJ still requires the 1000 factor.
            const double expected = extensive / 1000;
            near(printed, expected, std::abs(expected) * 1e-10 + 1e-9, "report versus typed " + prefix);
            check(std::abs(printed - extensive) > std::abs(expected) * 0.1, "unit-error negative control " + prefix);
        };
        compare_specific("H, кДж/кг = ", "enthalpy_J", first.properties.enthalpy_J);
        compare_specific("S, кДж/(кг K) = ", "entropy_J_per_K", first.properties.entropy_J_per_K);
        compare_specific("G, кДж/кг = ", "gibbs_energy_J", first.properties.gibbs_energy_J);
        compare_specific("Cp замороженная, кДж/(кг K) = ", "frozen_heat_capacity_J_per_K", first.properties.frozen_heat_capacity_J_per_K);
        near(report_number(report, "Объём идеального газа без объёма конденсированных фаз, м3/кг = "),
             first.properties.ideal_gas_volume_m3, 1e-9, "report gas volume");
        bool compared_co2 = false;
        for (const auto& species : first.amounts) if (species.name == "CO2") {
            near(report_number(report, "CO2 [газ] = "), species.moles, std::abs(species.moles) * 1e-10 + 1e-12, "report CO2 mol/kg");
            for (const auto& entry : first_json.at("species").array) if (entry.object.at("name").text == "CO2") {
                near(entry.object.at("amount_mol").number, species.moles, std::abs(species.moles) * 1e-12 + 1e-12, "typed versus JSON CO2");
                compared_co2 = true;
            }
        }
        check(compared_co2, "CO2 missing from typed or JSON composition");
        check(report.find("Cp замороженная") != std::string::npos && report.find("недоступно") != std::string::npos &&
              report.find("Невязки элементов") != std::string::npos && report.find("не доказывает отсутствия сажи") != std::string::npos,
              "report omissions/limitations");

        // Controlled failure is injected once; other requested nodes still run.
        calls = 0;
        solvers.tp = [&](const Request& request, const std::vector<Species>& species) {
            ++calls;
            if (request.temperature_K == 3500) throw std::runtime_error("controlled middle failure");
            return solve(request, species);
        };
        const auto partial = execute_dos(series, DosOptions{}, data, solvers);
        const auto partial_json = parse(dos_json(partial));
        check(calls == 3 && partial.status == "partial" && partial.points[1].error == "controlled middle failure", "partial result");
        check(partial_json.object.at("points").array[1].object.at("status").text == "error" &&
              partial_json.object.at("points").array[1].object.count("result") == 0 &&
              dos_report(partial).find("controlled middle failure") != std::string::npos, "partial JSON/report");

        // Provenance is associated with the caller's original data vector, not
        // a per-point copy; even all-failed series must keep that provenance.
        const auto copied_data = data;
        auto synthetic_data = data;
        synthetic_data[0].synthetic = true;
        synthetic_data[0].synthetic_g_rt = 0;
        const std::string nasa_revision = "2f79a647e85737742fb08a127da00d1ea1d069da";
        const std::string nasa_sha = "fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363";
        auto check_provenance = [&](const std::vector<Species>& input_data, bool pinned, int failure_mode) {
            int point_calls = 0;
            CommandSolvers provenance_solvers{[&](const Request& request, const std::vector<Species>&) {
                ++point_calls;
                if (failure_mode == 2 || (failure_mode == 1 && request.temperature_K == 3500))
                    throw std::runtime_error("provenance controlled failure");
                // This seam exercises DOS result handling independently of the
                // fixture's numerical model, not synthetic-data physics.
                return solve(request, data);
            }, solve_hp};
            const auto checked = execute_dos(series, DosOptions{}, input_data, provenance_solvers);
            const std::string expected_status = failure_mode == 0 ? "complete" : failure_mode == 1 ? "partial" : "failed";
            check(checked.status == expected_status && checked.points.size() == 3 && point_calls == 3,
                  "provenance case status or solver count");
            const auto& provenance = checked.thermodynamic_data;
            check(provenance.kind == (pinned ? "NASA9_pinned" : "caller_supplied"), "typed provenance kind");
            check(pinned ? provenance.revision == nasa_revision : !provenance.revision, "typed provenance revision");
            check(pinned ? provenance.upstream_sha256 == nasa_sha : !provenance.upstream_sha256, "typed provenance SHA");
            near(provenance.standard_pressure_Pa, 100000, 0, "typed model standard pressure");

            const auto rendered_json = parse(dos_json(checked));
            const auto text = dos_report(checked);
            check(point_calls == 3, "provenance renderer re-solved");
            const auto& source = rendered_json.object.at("thermodynamic_data").object;
            check(source.at("kind").text == provenance.kind, "JSON provenance kind");
            near(source.at("standard_pressure_Pa").number, provenance.standard_pressure_Pa, 0, "JSON model standard pressure");
            for (const auto& entry : {std::make_pair("revision", provenance.revision),
                                      std::make_pair("upstream_sha256", provenance.upstream_sha256)}) {
                const auto& value = source.at(entry.first);
                check(entry.second ? value.type == 's' && value.text == *entry.second : value.type == 'n',
                      std::string("JSON provenance optional ") + entry.first);
            }
            check(text.find("Термодинамические данные: " + provenance.kind) != std::string::npos,
                  "report provenance kind");
            check(text.find("Редакция: " + (provenance.revision ? *provenance.revision : "неизвестно")) != std::string::npos,
                  "report provenance revision");
            check(text.find("SHA-256 исходных данных: " + (provenance.upstream_sha256 ? *provenance.upstream_sha256 : "неизвестно")) != std::string::npos,
                  "report provenance SHA");
            near(report_number(text, "Стандартное давление модели, Па = "), 100000, 0, "report model standard pressure");
            near(checked.job.pressure_MPa * 1e6, 10000, 0, "working pressure differs from model standard");
            if (failure_mode != 2)
                near(report_number(text, "P, МПа = "), 0.01, 1e-12, "report working pressure differs from model standard");
            const auto& points = rendered_json.object.at("points").array;
            check(points.size() == 3, "provenance case JSON points");
            for (size_t i = 0; i < points.size(); ++i) {
                const bool should_fail = failure_mode == 2 || (failure_mode == 1 && i == 1);
                check(points[i].object.at("status").text == (should_fail ? "error" : "ok"), "point status retained");
                if (should_fail) {
                    check(points[i].object.at("error").text == "provenance controlled failure" &&
                          !points[i].object.count("result") &&
                          text.find("provenance controlled failure") != std::string::npos,
                          "point failure retained in JSON and report");
                }
            }
        };
        for (int failure_mode = 0; failure_mode < 3; ++failure_mode) {
            check_provenance(data, true, failure_mode);
            check_provenance(copied_data, false, failure_mode);
            check_provenance(synthetic_data, false, failure_mode);
        }

        const auto hp_job = parse_dos("<Noion> P=.1,I=-13400,[H]=2,[O]=1;");
        DosOptions hp_options; hp_options.candidates = {"H2O"}; hp_options.t_min = 300; hp_options.t_max = 1000;
        const auto hp = execute_dos(hp_job, hp_options, data);
        check(hp.status == "complete" && hp.points[0].output, "HP job failed");
        const auto& hp_single = std::get<SingleSnapshot>(hp.points[0].output->snapshot->result);
        near(hp_single.hp_result->tp_result.temperature_K, 310.640096664, 1e-5, "HP unit conversion example");
        near(hp_single.hp_result->target_enthalpy_J, -13400000, 1e-8, "kJ/kg to J on 1kg basis");
        check(std::abs(hp_single.hp_result->enthalpy_residual_J) <= 0.1 &&
              dos_report(hp).find("Невязка энтальпии") != std::string::npos, "HP residual and report");

        const auto acid = parse_dos("<Noion>P=.1,T=3000,(70%HNO3),(30%N2O4);");
        const double acid_mol = 700.0 / (1.00794 + 14.0067 + 3 * 15.9994);
        const double n2o4_mol = 300.0 / (2 * 14.0067 + 4 * 15.9994);
        near(acid.elements[1], acid_mol, 1e-8, "70/30 H by mass");
        near(acid.elements[3], acid_mol + 2 * n2o4_mol, 1e-8, "70/30 N by mass");
        const auto normalized = parse_dos("<Noion>P=.1,T=3000,(20%CO2),(20%O2);");
        check(!normalized.warnings.empty() && normalized.percentage_sum == 40 &&
              normalized.components[0].normalized_percent == 50 && normalized.components[1].normalized_percent == 50,
              "normalization warning and fractions");

        // All catalog provenance fields must survive the typed bridge and agree
        // with the public JSON, including every individual temperature range.
        const auto catalog = execute_command({"--catalog"}, data);
        check(catalog.exit_code == 0 && catalog.snapshot.has_value(), "catalog snapshot unavailable");
        const auto& entries = std::get<SpeciesCatalogResult>(catalog.snapshot->result).entries;
        const auto catalog_json = parse(catalog.text).object.at("species").array;
        check(entries.size() == catalog_json.size() && !entries.empty(), "catalog entry count");
        for (size_t i = 0; i < entries.size(); ++i) {
            const auto& e = entries[i]; const auto& j = catalog_json[i].object;
            check(j.at("id").text == e.id && j.at("source").text == e.source &&
                  e.source_url && j.at("source_url").text == *e.source_url &&
                  e.revision && j.at("revision").text == *e.revision &&
                  j.at("license").text == e.license && j.at("reference_state").text == e.reference_state &&
                  j.at("units").object.at("enthalpy").text == e.units.enthalpy &&
                  j.at("p0_Pa").number == e.p0_Pa, "catalog provenance mismatch");
            const auto& ranges = j.at("intervals_K").array;
            check(ranges.size() == e.intervals_K.size(), "catalog range count");
            for (size_t k = 0; k < ranges.size(); ++k)
                check(ranges[k].array[0].number == e.intervals_K[k][0] && ranges[k].array[1].number == e.intervals_K[k][1], "catalog range mismatch");
        }
        const auto failed_hp = execute_command({"--series-axis","hp-pressure","--series-start","101325","--series-end","110000",
            "--series-count","2","--enthalpy-j","0","--t-min","2500","--t-max","3500",
            "--species","H2=2","--species","O2=1","--candidates","H2,O2,H2O,C(gr)"}, data);
        check(failed_hp.snapshot.has_value() && failed_hp.snapshot->status == "failed", "failed HP series missing snapshot");
        const auto hp_warnings = parse(failed_hp.text).object.at("request").object.at("warnings").array;
        check(!hp_warnings.empty() && hp_warnings.size() == failed_hp.snapshot->warnings.size(), "failed HP warnings lost");
        for (size_t i = 0; i < hp_warnings.size(); ++i)
            check(hp_warnings[i].text == failed_hp.snapshot->warnings[i], "HP warning mismatch");

        // Synthetic user records: compare the report with the actual captured
        // provenance rather than a duplicated hash or inferred source.
        TestSandbox sandbox;
        const auto path=sandbox.path()/"ethermo_c3_import_fixture.txt";
        sandbox.reserve_file(path);
        { std::ofstream f(path,std::ios::binary); f<<"ETHERMO_NASA9 1\n";
          for(const auto& id:{"TEST_H2","UNUSED_H2"}) f<<"species="<<id<<"\nphase=gas\nneutral=true\ncharge=0\natoms=C:0,H:2,O:0,N:0\np0_pa=100000\nsource=synthetic fixture only\nlicense=unknown\nreference_state=unknown\ninterval=200,1000,0,0,3.5,0,0,0,0,0,0\nend\n"; }
        const auto imported=import_catalog(path);
        const auto target=solve(Request{500,100000,{0,2,0,0},{"TEST_H2"}},imported.species()).properties.enthalpy_J;
        auto verify_import=[&](std::vector<std::string> args) {
            args.insert(args.begin(),{"--thermo-file",path.string()});
            const auto v=execute_command(args,data); const auto txt=command_report(v);
            check(v.text.find(imported.sha256())!=std::string::npos && txt.find(imported.sha256())!=std::string::npos,"import SHA lost");
            const auto imported_json=parse(v.text).object.at("thermo_import").object;
            check(imported_json.at("sha256").text==imported.sha256() && imported_json.at("records").array.size()==imported.imports().size(),"import JSON snapshot mismatch");
            size_t record_index=0; for(const auto& entry:imported.imports()) {
                const auto& j=imported_json.at("records").array[record_index++].object;
                check(j.at("id").text==entry.id && j.at("source").text==entry.source && j.at("license").text==entry.license && j.at("reference_state").text==entry.reference_state && j.at("intervals_K").array.size()==entry.intervals_K.size(),"import JSON metadata mismatch");
                check(txt.find(entry.id)!=std::string::npos && txt.find(entry.source)!=std::string::npos && txt.find(entry.license)!=std::string::npos && txt.find(entry.reference_state)!=std::string::npos,"import metadata lost");
                size_t interval_index=0; for(const auto& interval:entry.intervals_K) {const auto& range=j.at("intervals_K").array[interval_index++].array;check(range[0].number==interval[0]&&range[1].number==interval[1],"import JSON interval mismatch");check(txt.find("["+std::to_string(int(interval[0]))+", "+std::to_string(int(interval[1]))+"]")!=std::string::npos,"import interval lost");}
            }
            check(txt.find("TEST_H2; выбран кандидат: да")!=std::string::npos && txt.find("UNUSED_H2; выбран кандидат: нет")!=std::string::npos,"selected import labels");
        };
        verify_import({"--temperature","500","--pressure-pa","100000","--species","TEST_H2=1","--candidates","TEST_H2"});
        verify_import({"--pressure-pa","100000","--enthalpy-j",std::to_string(target),"--t-min","300","--t-max","700","--species","TEST_H2=1","--candidates","TEST_H2"});
        std::filesystem::remove(path);
        auto mass_cmd=execute_command({"--temperature","2500","--pressure-pa","100000","--mass","H2=0.00403176","--mass","O2=0.032","--candidates","H2,O2,H,O,OH,H2O"},data);
        const auto mass_txt=command_report(mass_cmd); const auto& mass_snapshot=std::get<SingleSnapshot>(mass_cmd.snapshot->result);
        for(const auto& c:mass_snapshot.request.mass.components) check(mass_txt.find(c.component)!=std::string::npos&&mass_txt.find(c.phase)!=std::string::npos&&mass_txt.find(c.source)!=std::string::npos&&mass_txt.find("пользовательская энтальпия: нет")!=std::string::npos,"mass provenance lost");
        auto hp_series=execute_command({"--series-axis","hp-pressure","--series-start","101325","--series-end","110000","--series-count","2","--enthalpy-j","0","--t-min","2500","--t-max","3500","--species","H2=2","--species","O2=1","--candidates","H2,O2,H,O,OH,H2O"},data);
        const auto hp_series_text=command_report(hp_series); const auto& hp_points=std::get<AnalysisSnapshot>(hp_series.snapshot->result).result.points;
        check(hp_series_text.find("Целевая энтальпия, Дж")!=std::string::npos&&hp_series_text.find("Невязка энтальпии, Дж")!=std::string::npos,"HP series diagnostics missing");
        for(const auto& p:hp_points) if(p.hp_result) for(const auto& w:p.hp_result->warnings) check(hp_series_text.find(w)!=std::string::npos,"HP series warning missing");
        auto simulated_partial=hp_series; auto& partial_points=std::get<AnalysisSnapshot>(simulated_partial.snapshot->result).result.points;
        partial_points[1].hp_result.reset();partial_points[1].tp_result.reset();partial_points[1].error="synthetic point failure";
        const auto partial_text=command_report(simulated_partial);const auto failed_offset=partial_text.find("Точка 2");
        check(failed_offset!=std::string::npos&&partial_text.substr(failed_offset).find("synthetic point failure")!=std::string::npos&&partial_text.substr(failed_offset).find("Невязка энтальпии")==std::string::npos,"partial point fabricated HP values");
        const auto failed_report=command_report(failed_hp);check(failed_report.find("Статус: error")!=std::string::npos&&failed_report.find("Невязка энтальпии, Дж")==std::string::npos,"failed point fabricated HP values");

        // A series report must retain the typed and JSON input provenance rather
        // than reconstructing the original input from the element balance.
        const auto mixed = execute_command({"--series-axis","tp-temperature","--series-start","2000","--series-end","2500",
            "--series-count","2","--pressure-pa","100000","--mass","H2=0.00403176","--mass","O2=0.032",
            "--species","H2=1","--element","O=1","--candidates","H2,O2,H2O"},data);
        check(mixed.exit_code == 0 && mixed.snapshot, "mixed series execution");
        const auto& mixed_typed=std::get<AnalysisSnapshot>(mixed.snapshot->result);
        const auto mixed_json=parse(mixed.text);
        const auto& input_entries=mixed_json.object.at("request").object.at("input_entries").array;
        const auto mixed_report=command_report(mixed);
        check(mixed_typed.request.mass.components.size()==2 && input_entries.size()==4, "mixed input sizes");
        const auto& json_components=mixed_json.object.at("request").object.at("mass_input").object.at("components").array;
        for(size_t i=0;i<json_components.size();++i) {
            const auto& c=mixed_typed.request.mass.components[i]; const auto& j=json_components[i].object;
            check(j.at("component").text==c.component && j.at("phase").text==c.phase && j.at("composition_source").text==c.source,
                  "typed/JSON mass metadata mismatch");
            near(j.at("mass_kg").number,c.mass_kg,1e-14,"typed/JSON component mass");
            const auto pos=mixed_report.find("Исходный материал: "+c.component+";");
            check(pos!=std::string::npos,"series material missing");
            const auto end=mixed_report.find('\n',pos); const auto line=mixed_report.substr(pos,end-pos);
            check(line.find(c.phase)!=std::string::npos && line.find(c.source)!=std::string::npos &&
                  line.find("пользовательская энтальпия: нет")!=std::string::npos,"series material metadata missing");
            near(report_number(line,"масса, кг = "),c.mass_kg,1e-12,"report component mass");
        }
        size_t last=0;
        for(const auto& item:input_entries) {
            const auto& e=item.object; const auto prefix="Исходный ввод: "+e.at("kind").text+"; "+e.at("name").text+" = ";
            const auto pos=mixed_report.find(prefix,last); check(pos!=std::string::npos,"series input missing or out of order");
            const auto end=mixed_report.find('\n',pos);const auto line=mixed_report.substr(pos,end-pos);
            near(report_number(line,prefix),e.at("amount").number,1e-12,"input amount");
            check(line.find(e.at("unit").text=="kg"?"кг":"моль")!=std::string::npos,"input unit missing");
            check(line.find("не проверено")!=std::string::npos,"input provenance missing"); last=end;
        }
        check(mixed_report.find("Выбранные вещества и фазы: H2 O2 H2O")!=std::string::npos,"series candidates missing");
        check(mixed_report.find("Исходный ввод неполон")==std::string::npos,"complete input incorrectly marked incomplete");
        check(mixed_json.object.at("axis_unit").text=="K", "JSON T unit");
        near(report_number(mixed_report,"Точка 1  T, K = "),mixed_typed.result.points[0].axis_value,1e-12,"series T point");
        // An argument value resembling a flag must never be treated as an option;
        // standalone options must not shift subsequent input entries.
        auto flagged=mixed;
        flagged.snapshot->input_args={"--use-user-enthalpies","--species","H2=1","--assume-additive-acid","--element","O=1"};
        const auto flagged_report=command_report(flagged);
        check(flagged_report.find("Исходный ввод: species; H2 = 1 моль")!=std::string::npos &&
              flagged_report.find("Исходный ввод: element; O = 1 моль")!=std::string::npos,"standalone flag shifted inputs");
        auto hidden_metadata=mixed;
        auto& hidden_components=std::get<AnalysisSnapshot>(hidden_metadata.snapshot->result).request.mass.components;
        hidden_components[0].phase.clear();hidden_components[0].source.clear();
        const auto hidden_report=command_report(hidden_metadata);
        const auto hidden_pos=hidden_report.find("Исходный материал: H2;");
        check(hidden_pos!=std::string::npos && hidden_report.substr(hidden_pos,hidden_report.find('\n',hidden_pos)-hidden_pos).find("фаза: неизвестно; источник: неизвестно")!=std::string::npos,
              "missing component metadata not marked unknown");
        auto missing_args=mixed;missing_args.snapshot->input_args.clear();
        check(command_report(missing_args).find("Исходный ввод недоступен")!=std::string::npos,"unavailable input not marked");
        auto incomplete_args=mixed;incomplete_args.snapshot->input_args={"--species"};
        check(command_report(incomplete_args).find("Исходный ввод неполон")!=std::string::npos,"incomplete input not marked");
        incomplete_args.snapshot->input_args={"--candidates","--species","--element","O=1"};
        const auto incomplete_report=command_report(incomplete_args);
        check(incomplete_report.find("Исходный ввод неполон")!=std::string::npos &&
              incomplete_report.find("Исходный ввод: element; O = 1 моль")!=std::string::npos &&
              incomplete_report.find("Исходный ввод: species;")==std::string::npos,
              "option value was reinterpreted as a flag or truncated input was not marked");
        // Exercise the real HP parser, including both standalone switches and
        // the user's acid mixture, rather than only modifying a saved snapshot.
        const auto hp_mass=execute_command({"--series-axis","hp-pressure","--series-start","100000","--series-end","120000",
            "--series-count","2","--mass","HNO3_70_N2O4_30=1","--mass","H2=0.1","--use-user-enthalpies",
            "--assume-additive-acid","--t-min","1000","--t-max","3500",
            "--candidates","H2,O2,N2,NO,NO2,H2O,H,O,OH,N,NH3"},data);
        check(hp_mass.exit_code==0 && hp_mass.snapshot && hp_mass.snapshot->status=="complete","HP mixture series execution");
        const auto& hp_mass_typed=std::get<AnalysisSnapshot>(hp_mass.snapshot->result);
        const auto hp_mass_json=parse(hp_mass.text); const auto hp_mass_report=command_report(hp_mass);
        const auto& hp_request=hp_mass_json.object.at("request").object;
        const auto& hp_components=hp_request.at("mass_input").object.at("components").array;
        check(hp_request.at("enthalpy_provenance").text==hp_mass_typed.request.hp_request.enthalpy_provenance &&
              hp_mass_typed.request.mass.components.size()==2 && hp_components.size()==2,"HP mass provenance");
        for(size_t i=0;i<hp_components.size();++i) {
            const auto& c=hp_mass_typed.request.mass.components[i];const auto& j=hp_components[i].object;
            check(c.user_enthalpy_used && j.at("component").text==c.component && j.at("phase").text==c.phase &&
                  j.at("composition_source").text==c.source,"HP typed/JSON component metadata");
            near(j.at("mass_kg").number,c.mass_kg,1e-14,"HP typed/JSON component mass");
            const auto pos=hp_mass_report.find("Исходный материал: "+c.component+";");
            check(pos!=std::string::npos,"HP material missing");const auto end=hp_mass_report.find('\n',pos);
            const auto line=hp_mass_report.substr(pos,end-pos);
            near(report_number(line,"масса, кг = "),c.mass_kg,1e-12,"HP report component mass");
            check(line.find(c.phase)!=std::string::npos && line.find(c.source)!=std::string::npos &&
                  line.find(c.mixture?"смесь: да":"смесь: нет")!=std::string::npos &&
                  line.find("пользовательская энтальпия: да")!=std::string::npos,"HP report metadata");
            check((j.at("mixture_mass_fractions").array.empty())!=c.mixture,"HP JSON mixture state");
        }
        for(const auto& warning:hp_mass.snapshot->warnings)
            check(hp_mass_report.find(warning)!=std::string::npos,"HP mass warning lost");
        check(hp_mass_report.find("Исходный ввод неполон")==std::string::npos &&
              hp_mass_report.find("Исходный ввод: mass; HNO3_70_N2O4_30 = 1 кг")!=std::string::npos &&
              hp_mass_report.find("Исходный ввод: mass; H2 = 0.1 кг")!=std::string::npos,"HP real inputs lost");
        auto pressure_series=execute_command({"--series-axis","tp-pressure","--series-start","100000","--series-end","200000",
            "--series-count","2","--temperature","2500","--species","H2=2","--species","O2=1","--candidates","H2,O2,H2O"},data);
        check(pressure_series.snapshot.has_value(),"pressure snapshot");
        check(parse(pressure_series.text).object.at("axis_unit").text=="Pa","JSON P unit");
        near(report_number(command_report(pressure_series),"Точка 1  P, Па = "),
            std::get<AnalysisSnapshot>(pressure_series.snapshot->result).result.points[0].axis_value,1e-8,"series TP pressure");
        near(report_number(hp_series_text,"Точка 1  P, Па = "),hp_points[0].axis_value,1e-8,"series HP pressure");
        auto map_test=execute_command({"--binary-map","--map-a","0,0,2,0","--map-b","1,4,0,0","--map-x-start","0.1",
            "--map-x-end","0.9","--map-count","2","--phase-threshold-mol","0","--temperature","1800","--pressure-pa","100000",
            "--candidates","CH4,O2,H2,H,O,OH,H2O,CO,CO2,C(gr)"},data);
        check(map_test.snapshot.has_value(),"map snapshot");
        near(report_number(command_report(map_test),"Точка 1  x (безразмерная доля) = "),
            std::get<AnalysisSnapshot>(map_test.snapshot->result).result.points[0].axis_value,1e-12,"dimensionless map axis");

        // Repeated element coefficients must never lose a nonzero addend.
        for (const auto& formula : {"C1e300C1", "C1C1e300", "C1e308C1e308"}) {
            try { (void)formula_atoms(formula); throw std::runtime_error(std::string("accepted repeated formula ") + formula); }
            catch (const std::exception& e) { check(std::string(e.what()).find("accepted repeated") == std::string::npos, e.what()); }
            rejected(std::string("<Noion>P=.1,T=300,(100%") + formula + ");", "repeated formula input");
            try { (void)fuel_request(formula, 1, 0, "O2", 1, 0, .1, 1000, 4000, {"CO2"}); throw std::runtime_error("fuel accepted unrepresentable formula"); }
            catch (const std::exception& e) { check(std::string(e.what()) != "fuel accepted unrepresentable formula", e.what()); }
        }
        check(formula_atoms("C1C1")[0] == 2, "representable repeated carbon");
        check(formula_atoms("CH3CH3")[0] == 2 && formula_atoms("CH3CH3")[1] == 6, "representable repeated ethane");
        check(formula_atoms("C1e-300")[0] == 1e-300, "single small representable coefficient");

        for (const auto& bad : std::vector<std::string>{
            "<Ion>P=.1,T=3000,[H]=2,[O]=1;", "P=.1,T=3000,[H]=2,[O]=1;",
            "<Noion>P=.1,T=3000,[H]=2,[O]=1", "<Noion>P=.1,T=3000,[H]=2,[O]=1; garbage",
            "<Noion><Noion>P=.1,T=3000,[H]=2,[O]=1;", "<Noion><PrP>P=.1,T=3000,[H]=2,[O]=1;",
            "<Noion<List>P=.1,T=1000,1100,1250,[H]=2,[O]=1;",
            "<Noion<Step>P=.1,T=1000,0,1200,[H]=2,[O]=1;",
            "<Noion<Step>P=.1,T=1000,1,1256,[H]=2,[O]=1;",
            "<Noion>P=.1,T=3000,(1e-300%H2),(1e300%O2);",
            "<Noion>P=.1,T=3000,[H]=1e-300,[O]=1e300;",
            "<Noion>P=.1,T=3000,[H]=2,(20%O2);",
            "<Noion>P=.1,T=nan,[H]=2,[O]=1;"}) rejected(bad, "invalid DOS input");

        check(decode_dos("ASCII", "utf8") == "ASCII", "UTF-8 decode");
        try { (void)decode_dos(std::string("\xc0\x80", 2), "utf8"); throw std::runtime_error("overlong UTF-8 accepted"); }
        catch (const std::runtime_error& e) { check(std::string(e.what()) != "overlong UTF-8 accepted", "invalid UTF-8 accepted"); }
#ifdef _WIN32
        check(decode_dos(std::string("\x8f\xe0\xa8\xa2\xa5\xe2", 6), "cp866") == "Привет", "CP866 decode");
#endif
        std::cout << "DOS parser, units, series, HP and reports: PASS\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
