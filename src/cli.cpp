#include "command.hpp"
#include "dos_report.hpp"
#include "local_astra_catalog.hpp"
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <cmath>
#include <iostream>
#include <charconv>
#ifdef _WIN32
#include <windows.h>
#endif

static int run_dos(const std::vector<std::string>& args) {
    std::string path, encoding="auto", names; bool output=false, report_input=false, tmin=false, tmax=false;
    ethermo::DosOptions options;
    std::size_t report_job = 0;
    std::set<std::string> seen;
    for(size_t i=0;i<args.size();++i) {
        const auto key=args[i]; if(!seen.insert(key).second) throw std::runtime_error("Duplicate DOS option: "+key);
        if(key=="--dos-output") {output=true; continue;}
        if(key=="--dos-report-input") {report_input=true; continue;}
        if(key!="--dos-file" && key!="--dos-encoding" && key!="--candidates" && key!="--t-min" && key!="--t-max" && key!="--dos-report-job") throw std::runtime_error("DOS mode excludes option: "+key);
        if(++i==args.size()) throw std::runtime_error("Missing value for "+key);
        const auto& value=args[i];
        if(key=="--dos-file") path=value; else if(key=="--dos-encoding") encoding=value; else if(key=="--candidates") names=value;
        else if(key=="--dos-report-job") {
            const auto parsed=std::from_chars(value.data(),value.data()+value.size(),report_job);
            if(value.empty() || value.find_first_not_of("0123456789")!=value.npos ||
                parsed.ec!=std::errc{} || parsed.ptr!=value.data()+value.size() || report_job==0)
                throw std::runtime_error("--dos-report-job must be a positive integer");
        }
        else { size_t used=0; double v=std::stod(value,&used); if(used!=value.size()||!std::isfinite(v)) throw std::runtime_error("Invalid temperature bound"); if(key=="--t-min"){tmin=true;options.t_min=v;}else{tmax=true;options.t_max=v;} }
    }
    if(path.empty()) throw std::runtime_error("--dos-file is required");
    if(tmin!=tmax||options.t_min<=0||options.t_max<=options.t_min) throw std::runtime_error("--t-min and --t-max must be a valid pair");
    options.temperature_bounds_explicit=tmin;
    if(seen.count("--candidates")) {options.candidates.clear(); std::istringstream ss(names); std::string s; while(std::getline(ss,s,',')){if(s.empty())throw std::runtime_error("Empty candidate");options.candidates.push_back(s);} if(names.empty()||names.back()==',')throw std::runtime_error("Empty candidate");}
    std::ifstream input(ethermo::dos_io_path(std::filesystem::u8path(path)),std::ios::binary); if(!input) throw std::runtime_error("Cannot open DOS input file");
    const auto bytes=ethermo::read_dos_document_bytes(input);
    ethermo::DosDecodedText decoded;
    if(report_job) {
        auto inputs=ethermo::decode_dos_documents(bytes,encoding,true);
        if(report_job>inputs.size())
            throw std::runtime_error("--dos-report-job exceeds the report input count ("+std::to_string(inputs.size())+")");
        decoded=std::move(inputs[report_job-1]);
        if(!decoded.error.empty())
            throw std::runtime_error("ASTRA report input "+std::to_string(report_job)+": "+decoded.error);
    } else decoded=report_input ? ethermo::decode_dos_report_file(bytes,encoding) : ethermo::decode_dos_document(bytes,encoding);
    auto job=ethermo::parse_dos(decoded.text);
    if(!job.astra_user_database && !job.astra_overlay_database)
        for(const auto& name:options.candidates) (void)ethermo::find_species(ethermo::nasa_species(),name);
    options.shock_temperature_auto=job.shock && job.shock_velocity_m_s && !tmin && options.candidates.empty();
    options.uv_temperature_auto=job.uv && !job.shock && !tmin &&
        (options.candidates.empty() || ((job.astra_overlay_database || job.astra_user_database) && job.mixtures.empty()));
    if (options.candidates.empty() || job.astra_overlay_database)
        ethermo::apply_local_astra_catalog(job, ethermo::local_astra_catalog_path());
    if(decoded.from_report) job.warnings.push_back("Input extracted from ASTRA report; its previous calculated results were not imported.");
    if(decoded.ignored_after_eof) job.warnings.emplace_back(ethermo::dos_eof_tail_warning);
    auto result=ethermo::execute_dos(job,options,ethermo::nasa_species()); result.encoding=decoded.encoding;
    result.report_input_index=decoded.report_input_index;
    result.report_input_count=decoded.report_input_count;
    auto text=output ? ethermo::dos_report(result) : ethermo::dos_json(result);
#ifdef _WIN32
    // stdout in text mode adds CR before every LF. A quoted DOS input
    // may already contain CRLF. Preserve single CRs and empty lines.
    if(output && text.find('\r')!=std::string::npos) {
        size_t written=0;
        for(size_t i=0;i<text.size();++i) {
            if(text[i]=='\r' && i+1<text.size() && text[i+1]=='\n')continue;
            text[written++]=text[i];
        }
        text.resize(written);
    }
#endif
    std::cout << text << '\n';
    return result.status=="complete"?0:3;
}
static int run(const std::vector<std::string>& args) {
    try {
        if(args.size()==1 && args[0]=="--help") { std::cout << ethermo::usage() << "DOS: --dos-file PATH [--dos-encoding auto|utf8|cp866] [--dos-report-input] [--dos-report-job N] [--dos-output].\nDetects DOS jobs and ASTRA reports by their contents (UTF-8 or CP866). --dos-report-input requires a report. --dos-report-job selects its input by a one-based index.\n"; return 0; }
        for(const auto& arg:args) if(arg=="--dos-file"||arg=="--dos-output"||arg=="--dos-encoding"||arg=="--dos-report-input"||arg=="--dos-report-job") return run_dos(args);
        const auto output=ethermo::execute_command(args,ethermo::nasa_species());
        std::cout << output.text << '\n'; return output.exit_code;
    } catch(const std::exception& e) { std::cerr << "Error: " << e.what() << '\n'; return 2; }
}
#ifdef _WIN32
int wmain(int argc, wchar_t** argv) {
    try {
        std::vector<std::string> args;
        for(int i=1;i<argc;++i) {
            int n=WideCharToMultiByte(CP_UTF8,WC_ERR_INVALID_CHARS,argv[i],-1,nullptr,0,nullptr,nullptr);
            if(!n) throw std::runtime_error("Invalid UTF-16 argument");
            std::string s(static_cast<size_t>(n),'\0');
            if(!WideCharToMultiByte(CP_UTF8,WC_ERR_INVALID_CHARS,argv[i],-1,&s[0],n,nullptr,nullptr)) throw std::runtime_error("UTF-16 conversion failed");
            s.pop_back(); args.push_back(std::move(s));
        } return run(args);
    } catch(const std::exception& e) { std::cerr << "Error: " << e.what() << '\n'; return 2; }
}
#else
int main(int argc,char** argv) { return run(std::vector<std::string>(argv+1,argv+argc)); }
#endif
