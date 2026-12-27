#include "formula_spelling.hpp"
#include "dos_report.hpp"
#include "flow_fixed.hpp"
#include "dos_coordinate.hpp"
#include "trace_probes.hpp"
#include "local_astra_catalog.hpp"
#include "astra_bas.hpp"
#include "astra_thermo.hpp"
#include "segment_report.hpp"
#include "calculation_budget.hpp"
#include "fixed_charge_check.hpp"
#include "ideal_equilibrium.hpp"
#include "ion_ideal_equilibrium.hpp"
#include "mx_resolver.hpp"
#include "mx_tv.hpp"
#include "mx_fixed_gas.hpp"
#include "phase_balances.hpp"
#include "mx_binary_activity.hpp"
#include "mx_ps.hpp"
#include "mx_volume_inverse.hpp"
#include "ion_mx_inverse.hpp"
#include "pure_ps.hpp"
#include "ps.hpp"
#include "nozzle_condensed.hpp"
#include "nozzle_condensed_throat.hpp"
#include <chrono>
#include <functional>
#include <cmath>
#include <iomanip>
#include <locale>
#include <map>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <algorithm>
#include <charconv>
namespace ethermo {
namespace testing {
#ifdef ETHERMO_DOS_SHOCK_TESTING
thread_local std::function<void(DosPoint&)> before_mx_publish;
thread_local CalculationBudget::Now mx_now;
void set_before_mx_publish(std::function<void(DosPoint&)> callback,CalculationBudget::Now now) {
    before_mx_publish=std::move(callback);
    mx_now=std::move(now);
}
thread_local std::function<void(const CalculationBudget*)> before_nozzle;
void set_before_nozzle(std::function<void(const CalculationBudget*)> callback) { before_nozzle=std::move(callback); }
thread_local std::function<void(std::size_t,const CalculationBudget*)> after_nozzle_section;
void set_after_nozzle_section(std::function<void(std::size_t,const CalculationBudget*)> callback) { after_nozzle_section=std::move(callback); }
thread_local std::function<ShockSegmentSearch()> shock_segment_override;
void set_shock_segment_override(std::function<ShockSegmentSearch()> callback) { shock_segment_override=std::move(callback); }
#endif
}
namespace {
// Printed frames in INSTR.DOC sections 5.4 and 6 have a distinct
// 60-column layout. Keep the two border styles paired when reading a file
// that contains both kinds of source block.
constexpr std::string_view manual_heading="_____________________ Исходные данные ______________________";
constexpr std::string_view manual_border="____________________________________________________________";
bool report_bottom_border(std::string_view line,bool manual) {
    if(manual)return line==manual_border;
    constexpr std::string_view left = "└", bar = "─", right = "┘";
    if (line.substr(0,left.size()) != left) return false;
    line.remove_prefix(left.size());
    if (line.substr(0,bar.size()) != bar) return false;
    do { line.remove_prefix(bar.size()); } while (line.substr(0,bar.size()) == bar);
    return line == right;
}
std::string_view trim_report_line(std::string_view line) {
    const auto first = line.find_first_not_of(" \t\r");
    if (first == line.npos) return {};
    return line.substr(first, line.find_last_not_of(" \t\r") + 1 - first);
}
// In some original SI tables a NUL replaces the first character of U, k" or Z.
// Validate the surrounding printed fields without reconstructing that value.
bool padded_equilibrium_row(std::string_view report, std::size_t input_end, std::size_t start, std::string_view line) {
    if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
    if ((line.size() != 77 && line.size() != 49) || line[8] != '\0') return false;
    constexpr std::string_view si_title="Характеристики равновесия - СИ";
    constexpr std::string_view te_title="Характеристики равновесия - техн";
    constexpr std::string_view throat_title="Характеристики равновесия - СИ       (кp.ceчeниe)";
    // The SI heading for a nozzle carries a fixed mixed-script suffix.
    const auto si_heading=[&](std::string_view row) {
        const auto title=trim_report_line(row);
        return title==si_title || title==throat_title ||
               title=="Характеристики равновесия - СИ       (выx.ceчeниe)";
    };
    const auto number = [](std::string_view row, std::size_t at, std::size_t limit, std::string_view label,
                           bool allow_exponent=false) {
        if (row.substr(at,label.size()) != label) return false;
        auto value = row.substr(at+label.size(),limit-at-label.size());
        while (!value.empty() && value.back() == ' ') value.remove_suffix(1);
        // Small pressures and viscosities in some DOS tables fill nine
        // characters in ASTRA.RES, e.g. 0.1235e-5 or 0.107e-14.
        if (const auto e = value.find('e'); (label=="P=" || label=="Bm=" || (allow_exponent && label=="Mu=")) && e!=value.npos) {
            return value.size()==9 && (e==6 || e==5) && value.substr(0,2)=="0." &&
                   value[2]!='0' && value.find_first_not_of("0123456789",2)==e &&
                   value[e+1]=='-' && value[e+2]!='0' &&
                   value.find_first_not_of("0123456789",e+2)==value.npos;
        }
        if (!value.empty() && value.front() == '-') value.remove_prefix(1);
        const auto exponent = value.find('e');
        if (exponent != value.npos) {
            const auto part = value.substr(exponent+1);
            // In the same nine columns ASTRA also prints -0.164e+8.
            const bool short_exponent=part.size()==2 && part[1]!='0' && exponent==5 &&
                value.substr(0,2)=="0." && value[2]!='0' && value.find_first_not_of("0123456789",2)==exponent;
            if(allow_exponent && label=="k\"=" && value.substr(0,2)=="0." &&
               (exponent==4 || exponent==5) && value[2]!='0' && value.find_first_not_of("0123456789",2)==exponent &&
               part.size()==3 && part.front()=='+' && part[1]!='0')
                return part.find_first_not_of("0123456789",1)==part.npos;
            const bool transport_exponent=label=="Lt\"=" && short_exponent &&
                (part.front()=='+' || (allow_exponent && part.front()=='-'));
            if ((label != "Cp\"=" && !transport_exponent) || (part.size()!=3 && !short_exponent) || (part.front()!='+' && part.front()!='-') ||
                part.find_first_not_of("0123456789",1)!=part.npos) return false;
            value = value.substr(0,exponent);
        }
        const auto dot = value.find_first_not_of("0123456789");
        return !value.empty() && (dot == value.npos ||
            (dot > 0 && value[dot] == '.' && dot+1 < value.size() && value.find_first_not_of("0123456789",dot+1) == value.npos));
    };
    const auto pressure_row=[&](std::string_view row) {
        return row.size()==77 && row.substr(0,6)=="      " &&
               number(row,6,21,"P=") && number(row,21,36,"T=") && number(row,36,51,"V=") &&
               number(row,51,66,"S=") && number(row,66,77,"I=");
    };
    // The leading character of k" may be missing alongside that of U.
    // Validate the surviving digits, padding and exponent in both passes.
    const auto padded_ratio=[](std::string_view row) {
        if(row.size()!=77 || row.substr(0,8)!="     k\"=" || row[8]!='\0')return false;
        const auto dot=row.find_first_not_of("0123456789",9);
        if(dot>12 || row[dot]!='.')return false;
        const auto end=row.find_first_not_of("0123456789",dot+1);
        if(end<=dot+1 || end>15)return false;
        const bool scientific=end==13 && (dot==9 || (dot==10 && row[9]=='0')) &&
            row[dot+1]!='0' && row.substr(13,2)=="e+" && row[15]!='0' && row.find_first_not_of("0123456789",15)==17;
        return row.find_first_not_of(' ',scientific?17:end)==21;
    };
    const auto transport_row=[&](std::string_view row,bool technical,bool nozzle=false) {
        return row.size()==77 && row.substr(0,5)=="     " &&
               (row[8]=='\0' ? padded_ratio(row) : number(row,5,21,"k\"=",nozzle)) &&
               number(row,21,35,"A=") && number(row,35,50,"Mu=",technical || nozzle) &&
               number(row,50,64,"Lt=") && number(row,64,77,"Lt\"=",nozzle);
    };
    const auto gas_row=[&](std::string_view row) {
        return row.size()==81 && row.substr(0,5)=="     " && number(row,5,18,"MM=") &&
               number(row,18,35,"Cp.г=") && number(row,35,50,"k.г=") &&
               number(row,50,67,"MM.г=") && number(row,67,81,"R.г=");
    };
    const auto energy_tail=[&](std::string_view row) {
        return row.size()==77 && number(row,21,35,"M=") && number(row,35,51,"Cp=") &&
               number(row,51,64,"k=") && number(row,64,77,"Cp\"=");
    };
    const auto read=[](std::string_view field,double& value) {
        while(!field.empty() && field.back()==' ')field.remove_suffix(1);
        const auto last=field.data()+field.size();
        const auto parsed=std::from_chars(field.data(),last,value,std::chars_format::general);
        return parsed.ec==std::errc{} && parsed.ptr==last && std::isfinite(value);
    };
    const auto previous = [&]() -> std::string_view {
        if (start <= input_end || start < 2) return {};
        const auto end = start-1;
        const auto preceding = report.rfind('\n',end-1);
        if (preceding == report.npos || preceding < input_end) return {};
        start = preceding+1;
        auto row=report.substr(start,end-start);
        if (!row.empty() && row.back()=='\r') row.remove_suffix(1);
        return row;
    };
    if (line.size()==49) {
        // The DOS Z row is 47 columns. UTF-8 adds two bytes for Пл and
        // four for the gas-property labels in the preceding 77 columns.
        const auto end=line.find_first_not_of("0123456789",10);
        const bool one_decimal=end==11 && line[10]!='0' && line.substr(11,4)=="    ";
        if(line.substr(0,8)!="      Z=" || line[9]!='.' || (end!=15 && !one_decimal) ||
           line.substr(15,28)!="     Пл=0           Bm=-0." ||
           line[43]=='0' || line.find_first_not_of("0123456789",43)!=45 || line.substr(45,2)!="e-" ||
           line[47]=='0' || line.find_first_not_of("0123456789",47)!=line.npos)return false;
        // The DOS heading spells the o in мoль with an ASCII character.
        const auto next=report.find('\n',start);
        if(next==report.npos || trim_report_line(report.substr(next+1,report.find('\n',next+1)-next-1))
                !="Содержание компонентов - мoль/кг")return false;
        const auto gas=previous(), transport=previous(), energy=previous(), pressure=previous(), heading=previous();
        const bool technical=trim_report_line(heading)==te_title;
        const bool valid=(technical || trim_report_line(heading)==si_title) && pressure_row(pressure) &&
               energy_tail(energy) && energy.substr(0,6)=="      " && number(energy,6,21,"U=") &&
               transport_row(transport,technical) && gas_row(gas);
        if(!valid || !one_decimal)return valid;
        if(technical)return false;
        // A truncated Z can also leave a single digit. Check the condensed
        // mass fraction against the gas volume, allowing for printed SI data.
        double p{},t{},v{},r{};
        if(!read(pressure.substr(8,13),p) || !read(pressure.substr(23,13),t) ||
           !read(pressure.substr(38,13),v) || !read(gas.substr(72,9),r) ||
           p<=0 || t<=0 || v<=0 || r<=0)return false;
        const double condensed=1-1e6*p*v/(r*t);
        return std::abs(condensed-(line[10]-'0')/10.)<=1e-4;
    }
    if (line.substr(0,8) == "      U=") {
        const auto dot=line.find_first_not_of("0123456789",9);
        if(dot>14)return false;
        const bool decimal=line[dot]=='.';
        const auto end=decimal ? line.find_first_not_of("0123456789",dot+1) : dot;
        const bool subunit=dot==10 && end==17 && line[9]=='0' && line[11]!='0';
        if(end<=9 || (decimal && end==dot+1) || (end>16 && !subunit) ||
           line.find_first_not_of(' ',end)!=21)return false;
        const auto energy_start=start;
        const auto pressure=previous(), heading=previous();
        const bool technical=trim_report_line(heading)==te_title;
        if((!technical && !si_heading(heading)) || !pressure_row(pressure) || !energy_tail(line))
            return false;
        if(technical && (!decimal || dot<10 || !((end==14 && (dot==10 || dot==11)) ||
           (end==15 && dot<=12) || (end==16 && (dot==12 || dot==13)))))return false;

        // Only a unique match to I - PV can validate a damaged U. The
        // result table never supplies a value to the imported job.
        double p{},v{},h{},suffix{};
        if(!read(pressure.substr(8,13),p) || !read(pressure.substr(38,13),v) ||
           !read(pressure.substr(68,9),h) || !read(line.substr(9,end-9),suffix) || p<=0 || v<=0)return false;
        const double factor=technical ? 98.0665/4.184 : 1000.;
        const double u=std::fma(-factor*p,v,h);
        if(!std::isfinite(u))return false;
        // ASTRA prints at most six significant digits, sometimes
        // dropping trailing zeroes. Small fixed-point P stops at 1e-7.
        const auto half_unit=[](double x) {
            return x==0 ? 0. : .5*std::pow(10.,std::floor(std::log10(std::abs(x)))-5);
        };
        const double uncertainty=half_unit(h)+factor*(v*std::max(5e-8,half_unit(p))+p*half_unit(v));
        const auto matches=[&](double printed) {
            // The original three-digit SI suffix with one decimal is
            // rounded to tenths, including when its minus sign is lost.
            if(!technical && dot==12 && end==14)
                return std::round(u*10)==std::round(printed*10);
            const double tolerance=uncertainty+half_unit(printed);
            return std::abs(u-printed)<=tolerance;
        };
        const double place=std::pow(10.,static_cast<int>(dot)-9);
        const bool can_be_negative=decimal && dot>9 && (subunit || suffix>=place/10.);
        const auto count_matches=[&](const auto& accept) {
            int count=can_be_negative && accept(-suffix) ? 1 : 0;
            // Six surviving significant digits leave room for a sign only.
            if(technical || (decimal ? end<=15 : end<=14))
                for(int digit=dot==9 ? 0 : 1;digit<=9;++digit)
                    if(accept(digit*place+suffix))++count;
            return count;
        };
        const auto count=count_matches(matches);
        if(count || technical)return count==1;
        const auto title=trim_report_line(heading);
        const bool nozzle=title!=si_title; // The SI heading was checked above.

        // Some SI tables with condensate print a slightly different V.
        // Use the independent gas fields only in the complete DOS layout.
        // They are cross-checks, never inputs to the new calculation.
        auto pos=energy_start;
        const auto next_row=[&]() -> std::string_view {
            if(pos==report.npos)return {};
            pos=report.find('\n',pos);
            if(pos==report.npos)return {};
            ++pos;
            auto view=report.substr(pos,report.find('\n',pos)-pos);
            if(!view.empty() && view.back()=='\r')view.remove_suffix(1);
            return view;
        };
        const auto transport=next_row(),gas=next_row(),fraction=next_row();
        if(!transport_row(transport,false,nozzle) || !gas_row(gas) ||
           fraction.size()!=(nozzle ? 79 : 49) || fraction.substr(0,6)!="      " ||
           !number(fraction,6,20,"Z=") || fraction.substr(20,17)!="Пл=0           " ||
           !number(fraction,37,nozzle ? 53 : 49,"Bm="))return false;
        std::string_view flow;
        if(nozzle) {
            flow=next_row();
            const bool throat=title==throat_title;
            if(!number(fraction,53,68,"n=") || !number(fraction,68,79,"W=") ||
               flow.size()!=(throat ? 80 : 65) || flow.substr(0,4)!="    " ||
               !number(flow,4,18,"W/A=") || !number(flow,18,35,"F/F*=") ||
               !number(flow,35,48,"F\"=") || !number(flow,48,throat ? 69 : 65,"Iудп=") ||
               (throat && !number(flow,69,80,"B=")))return false;
            // Each rounded exit must agree independently with both the
            // printed Mach number and the gas volume. ASTRA prints at
            // most seven decimal places for the specific area F".
            double w{},a{},mach{},ratio{},area{};
            if(!read(fraction.substr(70),w) || !read(transport.substr(23,12),a) ||
               !read(flow.substr(8,10),mach) || !read(flow.substr(23,12),ratio) ||
               !read(flow.substr(38,10),area) || w<=0 || a<=0 || mach<=0 || area<=0 ||
               ratio<1 || (throat && ratio!=1))return false;
            const auto agrees=[&](double x,double y,double product,double dy) {
                const double dx=half_unit(x);
                return std::abs(x*y-product)<=half_unit(product)+dx*y+dy*x+dx*dy;
            };
            if(!agrees(a,mach,w,half_unit(mach)) ||
               !agrees(w,area,v,std::max(5e-8,half_unit(area))))return false;
        }
        if(trim_report_line(next_row())!="Содержание компонентов - мoль/кг")return false;
        // In this layout a numeric field occupies at most nine columns.
        // Padding up to the next label cannot supply extra digits.
        for(auto row:{pressure,line.substr(21),transport,gas,fraction,flow}) {
            for(auto at=row.find('=');at!=row.npos;at=row.find('=',at+1)) {
                auto field=row.substr(at+1);
                field=field.substr(0,field.find(' '));
                if(field.empty() || field.size()>9)return false;
                if(field.front()=='-')field.remove_prefix(1);
                if(field.size()>1 && field.front()=='0' && field[1]!='.')return false;
                const auto digits=field.substr(0,field.find('e'));
                const auto first=digits.find_first_not_of("0.");
                if(first!=digits.npos && digits.size()-first>std::size_t{6}+(digits.find('.',first)!=digits.npos))return false;
            }
        }
        double t{},r{},z{};
        if(!read(pressure.substr(23,13),t) || !read(gas.substr(72,9),r) || !read(fraction.substr(8,12),z) ||
           t<=0 || r<=0 || z<=0 || z>=1)return false;
        // Check the gas volume relatively, even for an almost all-solid state.
        if(std::abs(1e6*p*v/(r*t)-(1-z))>1e-4*(1-z))return false;
        const double dr=half_unit(r),dt=half_unit(t),dz=half_unit(z);
        const double lo=h-half_unit(h)-(r+dr)*(t+dt)*(1-z+dz)/1000.;
        const double hi=h+half_unit(h)-(r-dr)*(t-dt)*(1-z-dz)/1000.;
        if(!std::isfinite(lo) || !std::isfinite(hi))return false;
        return count_matches([&](double candidate){
            return candidate+half_unit(candidate)>=lo && candidate-half_unit(candidate)<=hi;
        })==1;
    }
    const auto energy = previous(), pressure = previous(), heading = previous();
    const auto title=trim_report_line(heading);
    const bool technical=title==te_title;
    const bool nozzle_si=title!=si_title && si_heading(heading);
    if(!transport_row(line,technical,nozzle_si))return false;
    // A preceding NUL in U was already checked by validate_report_padding.
    if(!pressure_row(pressure) || !energy_tail(energy) ||
       (energy[8]!='\0' && !number(energy,6,21,"U=")))return false;
    // EXAMPLE3 uses this exact mix of Latin and Cyrillic letters on
    // all five rows with a missing first character in k" (NUL + dd.ddd).
    return energy.substr(0,8) == "      U=" && energy.find("M=") == 21 &&
           pressure.substr(0,8) == "      P=" && pressure.find("T=") == 21 &&
           (technical || si_heading(heading) || (line[11]=='.' && line[14]!=' ' && line[15]==' ' && title=="Xapaктepиcтики paвновесия - СИ"));
}
void validate_report_padding(std::string_view report, std::size_t input_end) {
    for (auto pos = report.find('\0'); pos != report.npos; pos = report.find('\0',pos+1)) {
        const auto previous_line = report.rfind('\n',pos);
        const auto start = previous_line == report.npos ? 0 : previous_line+1;
        const auto end = report.find('\n',pos);
        const auto before = report.substr(start,pos-start);
        const auto after = report.substr(pos+1,end-pos-1);
        if (start >= input_end && pos-start == 8 && padded_equilibrium_row(report,input_end,start,report.substr(start,end-start)))
            continue;
        const auto invalid=[&]() {
            const auto line=1+std::count(report.begin(),report.begin()+start,'\n');
            const bool empty_ratio=start>=input_end && before=="     k\"=" &&
                after.substr(0,14)=="            A=";
            const std::string cause=empty_ratio ? "В поле k″ после NUL не осталось цифр." :
                                                  "Обнаружен неожиданный байт NUL.";
            return std::runtime_error("ASTRA, строка "+std::to_string(line)+" отчёта. "+cause+
                                      " Откройте исходное задание INP.");
        };
        // Some original result tables print a NUL in place of the leading
        // zero in a pressure such as "P=0.1          T=300".
        if (pos < input_end || before.size() < 2 || before.substr(before.size()-2) != "P=" ||
            before.find_first_not_of(" \t") != before.size()-2 || after.empty() || after.front() != '.')
            throw invalid();
        const auto separator = after.find_first_not_of("0123456789",1);
        const auto temperature = after.find_first_not_of(" \t",separator);
        if (separator <= 1 || temperature == after.npos || temperature == separator || after.substr(temperature,2) != "T=" ||
            temperature+2 >= after.size() || after[temperature+2] < '0' || after[temperature+2] > '9')
            throw invalid();
    }
}
bool report_top_border(std::string_view line, std::string_view title) {
    if(line==manual_heading)return true;
    constexpr std::string_view left = "┌", bar = "─", right = "┐";
    if (line.size() < left.size() + right.size() || line.substr(0,left.size()) != left ||
        line.substr(line.size()-right.size()) != right) return false;
    line.remove_prefix(left.size());
    line.remove_suffix(right.size());
    while (line.substr(0,bar.size()) == bar) line.remove_prefix(bar.size());
    while (line.size() >= bar.size() && line.substr(line.size()-bar.size()) == bar) line.remove_suffix(bar.size());
    return trim_report_line(line) == title;
}
struct ReportInputStart {
    std::size_t offset;
    std::size_t preceding_lines;
};
std::vector<ReportInputStart> report_input_starts(std::string_view report) {
    std::vector<ReportInputStart> starts{{0,0}};
    const auto first = report.find_first_not_of(" \t\r\n");
    const auto header_end = report.find('\n',first);
    if (header_end == report.npos) return starts;
    constexpr std::string_view title = "Исходные данные";
    const auto heading=trim_report_line(report.substr(first,header_end-first));
    bool inside_frame=report_top_border(heading,title);
    bool manual=heading==manual_heading;
    bool inside_flat_source = !inside_frame;
    auto source_start = header_end+1;
    auto source_end = report.find(';',source_start);
    bool validated_source = false;
    auto preceding_lines = static_cast<std::size_t>(
        std::count(report.begin(),report.begin()+header_end,'\n'))+1;
    for (auto start = header_end+1; start < report.size(); ++preceding_lines) {
        const auto next = report.find('\n',start);
        const auto line = trim_report_line(report.substr(start,next-start));
        const bool frame = report_top_border(line,title);
        bool continues_source = false;
        if (line == title && (inside_frame || inside_flat_source) &&
            source_end != report.npos && source_end >= start) {
            // The heading can be a line of VAR or DATA. Validate the main
            // conditions once, even when the catalog rows follow the frame.
            if (!validated_source)
                validated_source = valid_dos_report_conditions(report.substr(source_start,source_end+1-source_start));
            continues_source = validated_source;
        }
        if (frame || (line == title && !continues_source)) {
            starts.push_back({start,preceding_lines});
            inside_frame = frame;
            manual = line==manual_heading;
            inside_flat_source = !frame;
            source_start = next == report.npos ? report.size() : next+1;
            validated_source = false;
            if (source_end < source_start) source_end = report.find(';',source_start);
        } else if (inside_frame && report_bottom_border(line,manual)) {
            inside_frame = false;
        } else if (inside_flat_source && line.find(';') != line.npos) {
            inside_flat_source = false;
        }
        if (next == report.npos) break;
        start = next+1;
    }
    return starts;
}
// ASTRA can print a diagnostic and repeat just the failing row inside
// the frame. The echo may omit earlier rows or a thermodynamic table.
bool repeated_error_row(std::string_view report, std::size_t row_end) {
    if (row_end == report.npos) return false;
    constexpr std::string_view error = "Ошибка:";
    const auto message_end = report.find('\n',row_end+1);
    if (message_end == report.npos) return false;
    const auto message = trim_report_line(report.substr(row_end+1,message_end-row_end-1));
    if (message.substr(0,error.size()) != error) return false;
    const auto echo = report.substr(message_end+1,report.find('\n',message_end+1)-message_end-1);
    return echo.find(';') != echo.npos;
}
bool matches_temperature_report(const DosJob& job,std::string_view table);
std::string extract_dos_report_block(const std::string& decoded,
                                    std::size_t preceding_lines, bool require_closed_frame,
                                    bool* ignored_after_eof = nullptr) {
    const std::string title="Исходные данные";
    const auto first=decoded.find_first_not_of(" \t\r\n");
    if(first==std::string::npos) throw std::runtime_error("ASTRA report is empty");
    const auto line_end=decoded.find('\n',first);
    if(line_end==std::string::npos) throw std::runtime_error("ASTRA report input header has no following line");
    const auto heading=decoded.find(title,first);
    if(heading==std::string::npos || heading>=line_end) throw std::runtime_error("ASTRA report must start with an Исходные данные header");
    const std::string_view report(decoded);
    if (report_input_starts(report).size() > 1)
        throw std::runtime_error("ASTRA report contains multiple input blocks; select one with --dos-report-job N");
    const auto header = trim_report_line(report.substr(first,line_end-first));
    const bool manual=header==manual_heading;
    if(!manual && header.front()=='_')
        throw std::runtime_error("ASTRA report has an incomplete input frame heading");
    const auto closes_frame=[&](std::string_view line) {
        return report_bottom_border(trim_report_line(line),manual);
    };
    auto end=decoded.find(';',line_end+1);
    std::size_t ambiguous_line = 0;
    std::vector<std::pair<std::size_t,std::size_t>> padded_numbers;
    if (report_top_border(header,title)) {
        std::size_t number = preceding_lines + 2 + static_cast<std::size_t>(
            std::count(decoded.begin(),decoded.begin()+line_end,'\n'));
        for (auto start = line_end+1; start < report.size(); ++number) {
            const auto next = report.find('\n',start);
            auto line = report.substr(start,next-start);
            if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
            if (closes_frame(line)) {
                // A semicolon in the result tables cannot complete the source.
                end = report.npos;
                break;
            }
            if (line.find(';') != line.npos) {
                if (!ambiguous_line && repeated_error_row(report,next))
                    throw std::runtime_error("ASTRA сообщила об ошибке ввода и повторила строку внутри рамки. "
                        "Задание может быть неполным. Откройте исходный файл .INP или .DAT.");
                break;
            }
            // The original frame echoes four spaces and only 75 of the 76
            // source columns. Count decoded characters, including CP866 text.
            const auto columns = std::count_if(line.begin(),line.end(),[](unsigned char c) {
                return (c & 0xc0) != 0x80;
            });
            if (columns == 79 && line.substr(0,4) == "    ") {
                const auto last = line.find_last_not_of(" \t");
                if (!ambiguous_line && last == line.size()-1) ambiguous_line = number;
                // Column 75 may be a space even when a comma or digit
                // in column 76 was lost. Check actual tokens below so a
                // number in a title is not mistaken for a split value.
                if (next != report.npos && last != line.npos && last < line.size()-1) {
                    const auto following=report.find_first_not_of(" \t\r\n",next+1);
                    constexpr std::string_view numeric="0123456789.+-";
                    const bool letter=(line[last]>='a' && line[last]<='z') || (line[last]>='A' && line[last]<='Z');
                    if (letter || numeric.find(line[last])!=numeric.npos ||
                        (following!=report.npos && numeric.find(report[following])!=numeric.npos))
                        padded_numbers.emplace_back(next-(line_end+1),number);
                }
            }
            if (next == report.npos) break;
            start = next+1;
        }
    }
    const auto ambiguity = [&] {
        return "ASTRA report: строка отчёта " + std::to_string(ambiguous_line) +
            " заполняет последний видимый исходный столбец. Рамка могла скрыть 76-й символ, "
            "поэтому полноту задания установить нельзя. Откройте исходный файл .INP или .DAT.";
    };
    if(end==std::string::npos) {
        if (ambiguous_line)
            throw std::runtime_error("ASTRA report input block has no terminating semicolon; "
                "завершающий ';' мог быть обрезан. " + ambiguity());
        throw std::runtime_error("ASTRA report input block has no terminating semicolon");
    }
    if(end-line_end>dos_source_limit) throw std::runtime_error("Extracted DOS input exceeds 1 MiB");
    // The main input frame has the same 75-column limit with or without
    // an Inbibl/Incomp table. The records that follow lie outside it.
    if(ambiguous_line)throw std::runtime_error(ambiguity());
    auto input = decoded.substr(line_end+1,end-line_end);
    const auto terminator = dos_record_terminator(input);
    const auto check_number_breaks = [&](bool parse_required,std::size_t table_start) {
        if (padded_numbers.empty() && !parse_required) return;
        std::vector<std::size_t> breaks,temperatures;
        const auto job=parse_dos(input,DosFormulaSyntax::astra,&breaks,&temperatures);
        for (const auto& [offset,number]:padded_numbers)
            if (std::binary_search(breaks.begin(),breaks.end(),offset))
                throw std::runtime_error("ASTRA report: строка отчёта "+std::to_string(number)+
                    ". Число у переноса допускает разные прочтения. В 76-м столбце могла быть запятая, точка "
                    "или цифра. Откройте исходный файл .INP или .DAT.");
        for (const auto& [offset,number]:padded_numbers) {
            if (!std::binary_search(temperatures.begin(),temperatures.end(),offset)) continue;
            if (!matches_temperature_report(job,report.substr(table_start)))
                throw std::runtime_error("ASTRA report: строка отчёта "+std::to_string(number)+
                    ". В 76-м столбце могла быть потеряна часть температуры. Таблица результатов неполна "
                    "или не подтверждает заданные точки. Откройте исходный файл .INP или .DAT.");
            break;
        }
    };
    // ASTRA can echo an input file's Ctrl+Z inside the final source row.
    // It is not the end of the report. Keep all later result and job checks.
    const auto eof = report.find('\x1a');
    if (eof != report.npos) {
        const auto row_end = report.find('\n',end+1);
        if (terminator || !report_top_border(header,title) || eof <= end ||
            row_end == report.npos || eof >= row_end || report.find('\x1a',eof+1) != report.npos ||
            !supports_dos_job_tail(parse_dos(input)))
            throw std::runtime_error("Unexpected DOS Ctrl+Z in ASTRA report");
        if (ignored_after_eof) *ignored_after_eof = true;
    }
    if (manual || (require_closed_frame && report_top_border(header,title))) {
        const auto row_end = report.find('\n',end+1);
        const auto bottom = row_end == report.npos ? report.npos :
            report.find_first_not_of(" \t\r\n",row_end+1);
        if (bottom == report.npos || !closes_frame(report.substr(bottom,report.find('\n',bottom)-bottom)))
            throw std::runtime_error("ASTRA report input frame has no closing border after the final input row");
    }
    if (!terminator) {
        auto echo_end = end + 1;
        const auto row_end = report.find('\n',echo_end);
        if (report_top_border(header,title) && row_end != report.npos) {
            const auto tail = report.substr(echo_end,row_end-echo_end);
            const auto last = tail.find_last_not_of(" \t\r");
            if (last != tail.npos) {
                // ASTRA echoes the entire physical row even after the job ends.
                const auto bottom = report.find_first_not_of(" \t\r\n",row_end+1);
                if (bottom == report.npos || !closes_frame(report.substr(bottom,report.find('\n',bottom)-bottom)))
                    throw std::runtime_error("ASTRA report input frame has no closing border after the final input row");
                input.append(tail.substr(0,eof == report.npos ? last+1 : eof-echo_end));
                echo_end = row_end;
            }
        }
        if (report.find(';',echo_end) != report.npos)
            throw std::runtime_error("ASTRA report contains an additional semicolon; multiple inputs are not supported");
        validate_report_padding(report,echo_end);
        check_number_breaks(false,echo_end);
        return input;
    }

    std::size_t records_start = end+1;
    if (header != title) {
        const auto row_end = report.find('\n',records_start);
        if (!report_top_border(header,title) || row_end == report.npos)
            throw std::runtime_error("Inbibl/Incomp: incomplete ASTRA report input frame");
        const auto border = report.find_first_not_of(" \t\r\n",row_end+1);
        const auto border_end = report.find('\n',border);
        if (border_end == report.npos)
            throw std::runtime_error("Inbibl/Incomp: incomplete ASTRA report input frame");
        const auto tail = report.substr(records_start,row_end-records_start);
        const auto last = tail.find_last_not_of(" \t\r");
        if (!closes_frame(report.substr(border,border_end-border)) ||
            (last != tail.npos && !is_astra_catalog_header_comment(tail)))
            throw std::runtime_error("Inbibl/Incomp: unexpected data after main semicolon inside ASTRA report frame or missing bottom border");
        if (last != tail.npos) input.append(tail.substr(0,last+1));
        records_start = border_end+1;
        input.push_back('\n');
    }

    // The marker follows the final semicolon-delimited row. Anything before
    // it must parse as source data. A second job or row after the marker also
    // prevents the reconstructed block from satisfying this grammar.
    const auto last_row = report.rfind(';');
    if (last_row < records_start) throw std::runtime_error("Inbibl/Incomp: missing echoed records");
    const auto marker = report.find_first_not_of(" \t\r\n",last_row+1);
    if (marker == report.npos) throw std::runtime_error("Inbibl/Incomp: missing report terminator");
    const auto marker_end = report.find('\n',marker);
    const auto token = trim_report_line(report.substr(marker,marker_end-marker));
    if (!read_astra_terminator(token,*terminator))
        throw std::runtime_error("Inbibl/Incomp: missing or incorrect report terminator");
    for (auto next = marker_end; next != report.npos;) {
        const auto start = next + 1;
        next = report.find('\n',start);
        const auto line = trim_report_line(report.substr(start,next-start));
        if (read_astra_terminator(line,AstraRecordTerminator::end))
            throw std::runtime_error("Inbibl/Incomp: duplicate report terminator");
    }
    validate_report_padding(report,marker+token.size());
    const auto records = report.substr(records_start,marker+token.size()-records_start);
    if (astra_job_catalog_extent(records,*terminator) != records.size())
        throw std::runtime_error("Inbibl/Incomp: additional data after echoed catalog terminator");
    input.append(records);
    check_number_breaks(true,marker+token.size());
    return input;
}
}
std::string extract_dos_report_input(const std::string& decoded) {
    return extract_dos_report_block(decoded,0,false);
}
namespace {
// Verify the gas-volume model before serializing a V,T state with condensate.
// Keep this separate from a solved TV state. No pressure or density is
// available for a pure phase without any gas in the indexed catalog.
std::optional<DosCondensateTV> pure_condensate_tv(const DosJob& job,const DosPoint& point,
        const ElementVector& atoms,const std::vector<Species>& data,double t,double volume) {
    const auto* index=point.incomp_bas && job.incomp_base ? job.incomp_base->index.get() :
        point.catalog==DosPoint::Catalog::bas && job.overlay_fallback ? job.overlay_fallback->index.get() :
        job.local_astra_catalog_source=="ASTRA.BAS" ? job.local_astra_index.get() : nullptr;
    if(!index ||
       !job.fixed_species.empty() || !job.exclusions.empty() ||
       point.candidates.size()!=1)return std::nullopt;
    const auto& row=find_species(data,point.candidates.front());
    if(!row.condensed || row.charge || !index->condensed_intervals(row.name))
        return std::nullopt;
    const auto first=std::find_if(atoms.begin(),atoms.end(),[](double n){return n>0;});
    if(first==atoms.end())return std::nullopt;
    const auto e=static_cast<std::size_t>(first-atoms.begin());
    const std::string symbol(element_symbols[e]);
    if(row.name!=symbol+"(c)" || index->intervals.count(symbol))return std::nullopt;
    // The catalog entry must consume every atom on the original 1 kg basis.
    for(std::size_t i=0;i<element_count;++i)
        if(row.atoms[i]!=(i==e ? 1. : 0.) || row.atoms[i]*(*first)!=atoms[i])return std::nullopt;
    const auto basis=element_basis_kg(atoms);
    if(!std::isfinite(volume) || volume<=0 || !std::isfinite(t) || t<=0 ||
       !std::isfinite(*first) || !basis || !std::isfinite(*basis) || std::abs(*basis-1)>1e-9)
        throw std::runtime_error("V,T: неверные условия для чистого конденсата.");
    validate_astra_properties(row,t);
    const auto p=nasa_properties(row,t);
    const double h=p.h_J_mol*(*first),s=p.s_J_mol_K*(*first),cp=p.cp_J_mol_K*(*first);
    const double g=h-t*s;
    if(!std::isfinite(h) || !std::isfinite(s) || !std::isfinite(g) || !std::isfinite(cp))
        throw std::runtime_error("V,T: свойства конденсата вне числового диапазона.");
    return DosCondensateTV{row.name,symbol,t,volume,*first,{h,s,g,cp,0}};
}

void verify_condensed_tv(Result& state,const Request& request,const std::vector<Species>& data) {
    if(!std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return a.condensed && a.moles>0;}))return;
    const auto check=[&]{if(request.budget)request.budget->checkpoint();};check();
    if(!request.volume_m3 || !std::isfinite(*request.volume_m3) || *request.volume_m3<=0 ||
       state.temperature_K!=request.temperature_K || !std::isfinite(state.pressure_Pa) || state.pressure_Pa<=0 || state.ionized!=request.ionized ||
       !std::isfinite(state.max_kkt_residual) || state.max_kkt_residual<0 || state.max_kkt_residual>1e-8 ||
       !std::isfinite(state.properties.enthalpy_J) || !std::isfinite(state.properties.entropy_J_per_K) ||
       !std::isfinite(state.properties.gibbs_energy_J) || !std::isfinite(state.properties.frozen_heat_capacity_J_per_K) ||
       !std::isfinite(state.pressure_Pa*(*request.volume_m3)) ||
       !std::isfinite(state.properties.enthalpy_J-state.pressure_Pa*(*request.volume_m3)) ||
       !std::isfinite(state.properties.ideal_gas_volume_m3) || std::abs(state.properties.ideal_gas_volume_m3-*request.volume_m3)>1e-9*(*request.volume_m3))
        throw std::runtime_error("Invalid condensed V,T equilibrium state");
    ElementVector atoms{},remaining=request.element_moles;std::set<std::string> seen;double gas=0,pos=0,neg=0;
    for(const auto& f:request.fixed_species) {
        const auto& species=find_species(data,f.first);
        for(size_t e=0;e<element_count;++e)remaining[e]-=f.second*species.atoms[e];
    }
    for(const auto& a:state.amounts) {
        check();const auto& species=find_species(data,a.name);
        const auto fixed=std::find_if(request.fixed_species.begin(),request.fixed_species.end(),[&](const auto& f){return f.first==a.name;});
        if(!seen.insert(a.name).second || (std::find(request.candidates.begin(),request.candidates.end(),a.name)==request.candidates.end() && fixed==request.fixed_species.end()) ||
           species.condensed!=a.condensed || species.charge!=a.charge || !std::isfinite(a.moles) || a.moles<0 || (!request.ionized && a.charge))
            throw std::runtime_error("Invalid condensed V,T species");
        if(fixed!=request.fixed_species.end() && fixed->second!=a.moles)throw std::runtime_error("Condensed V,T fixed amount mismatch");
        for(size_t e=0;e<element_count;++e)atoms[e]+=a.moles*species.atoms[e];
        if(!a.condensed)gas+=a.moles;
        const double charge=a.moles*a.charge;if(charge>0)pos+=charge;else neg-=charge;
    }
    for(const auto& f:request.fixed_species)if(!seen.count(f.first))throw std::runtime_error("Condensed V,T omitted fixed species");
    for(const auto& name:request.candidates) {
        check();const auto& species=find_species(data,name);bool compatible=true;
        for(size_t e=0;e<element_count;++e)if(species.atoms[e]>0 && remaining[e]<=0)compatible=false;
        if(compatible && !seen.count(name))throw std::runtime_error("Condensed V,T omitted compatible candidate");
    }
    for(size_t e=0;e<element_count;++e)if(!std::isfinite(atoms[e]) || !std::isfinite(request.element_moles[e]) || request.element_moles[e]<0 ||
        std::abs(atoms[e]-request.element_moles[e])>(request.element_moles[e]>0?1e-9*request.element_moles[e]:1e-15))
        throw std::runtime_error("Condensed V,T element balance failed");
    if(!std::isfinite(gas) || gas<=0)throw std::runtime_error("Condensed V,T requires positive gas amount");
    const double volume=std::exp(std::log(gas)+std::log(gas_constant)+std::log(request.temperature_K)-std::log(state.pressure_Pa));
    if(!std::isfinite(volume) || volume<=0 || std::abs(volume-*request.volume_m3)>1e-9*(*request.volume_m3))throw std::runtime_error("Condensed V,T equation of state failed");
    if(request.ionized) {
        const double tolerance=1e-9*(std::max)(pos,neg);
        if(!(pos>0) || !(neg>0) || !std::isfinite(pos) || !std::isfinite(neg) || !std::isfinite(state.charge_residual_mol) ||
           std::abs(pos-neg)>tolerance || std::abs(state.charge_residual_mol-(pos-neg))>tolerance)
            throw std::runtime_error("Condensed V,T charge balance failed");
        detail::verify_remaining_charge(state.amounts,request.fixed_species);
    }
    check();state.gas_only_condensed_volume_ignored=true;
}

// With at most one member per group all condensates are independent
// pure phases (the mixing entropy is zero). Keep the chosen catalog and
// the gas-first layout used to verify every MX inverse probe.
static IdealTPResult solve_mx_pure_phases(const IdealTPRequest& input,bool ionized,
                                          std::optional<double> volume,const std::vector<Species>& data,
                                          bool allow_traces) {
    const auto& gas=input.gas_species;
    const auto& phases=input.condensed_groups;
    const auto& atoms=input.element_moles;
    const double scale=*std::max_element(atoms.begin(),atoms.end());
    if(!(scale>0) || phases.size()>(gas.empty()?200u:199u))
        throw std::invalid_argument("Invalid ideal TP phase count or inventory");
    if(gas.size()>512)throw std::invalid_argument("Invalid ideal phase size");
    for(double n:atoms)if(n>0 && n/scale<=1e-12)throw std::runtime_error("inventory outside numerical range");
    if(volume && gas.empty())throw std::invalid_argument("Ideal V,T requires positive temperature and gas volume, and gas candidates");

    Request request{input.temperature_K,volume?0.:input.pressure_Pa,atoms,gas,ionized,volume};
    request.budget=input.budget;
    request.allow_negligible_traces=allow_traces;
    IdealTPResult out;
    out.phase_indices.resize(gas.size(),0);
    for(size_t i=0;i<phases.size();++i) {
        if(phases[i].size()!=1)throw std::runtime_error("Invalid MX pure phase");
        request.candidates.push_back(phases[i].front());
        out.phase_indices.push_back(i+1);
    }
    out.result=solve(request,data);
    const auto& amounts=out.result.amounts;
    if(amounts.size()!=request.candidates.size())throw std::runtime_error("Invalid MX phase mapping");
    double gas_moles=0;
    for(size_t i=0;i<amounts.size();++i) {
        if(input.budget)input.budget->checkpoint();
        if(amounts[i].name!=request.candidates[i])throw std::runtime_error("Invalid MX phase identity");
        if(!amounts[i].condensed)gas_moles+=amounts[i].moles;
    }
    if(volume) {
        verify_condensed_tv(out.result,request,data);
        const double eos=std::log(gas_moles)+std::log(gas_constant)+std::log(input.temperature_K)-std::log(*volume);
        const double residual=std::log(out.result.properties.ideal_gas_volume_m3)-std::log(*volume);
        if(!std::isfinite(residual) || std::abs(residual)>1e-10)
            throw TPNumericalError("Ideal V,T gas volume balance failed");
        if(!std::isfinite(eos) || std::abs(eos-std::log(out.result.pressure_Pa))>1e-10)
            throw TPNumericalError("Ideal V,T equation of state failed");
    }
    return out;
}

// When an ideal binary solution is absent, solving with its two pure
// components is sufficient only if the resulting gas excludes the
// solution as well. Test its full partition sum, not just each component.
static std::optional<IdealTPResult> retry_mx_binary(const IdealTPRequest& input,bool ionized,
        std::optional<double> volume,const std::vector<Species>& data,bool use_bas) {
    auto pure=input;
    pure.condensed_groups.clear();
    const auto& groups=input.condensed_groups;
    size_t binary=groups.size(),offset=0;
    bool paired=false;
    for(size_t k=0;k<groups.size();++k) {
        if(groups[k].size()!=1) {
            if(groups[k].empty() || paired)return {};
            paired=binary!=groups.size();
            binary=k;
            offset=pure.gas_species.size()+pure.condensed_groups.size();
        }
        for(const auto& name:groups[k])pure.condensed_groups.push_back({name});
    }
    if(binary==groups.size() || (!paired && groups[binary].size()!=2) ||
       pure.gas_species.empty() || pure.condensed_groups.size()>199)return {};
    const auto& left=find_species(data,groups[binary][0]);
    const auto& right=find_species(data,groups[binary][1]);
    if(left.atoms==right.atoms)return {};
    const auto atom=[](const Species& row){
        return !row.charge && std::count(row.atoms.begin(),row.atoms.end(),1.)==1 &&
            std::count_if(row.atoms.begin(),row.atoms.end(),[](double n){return n!=0;})==1;
    };
    // Compound members and two solutions always require a fresh solve with
    // all mixing terms. The pure state can only seed a pressure probe.
    const bool seed_only=paired || !atom(left) || !atom(right);
    if(seed_only && volume)return {};
    IdealTPResult out;
    try {
        out=solve_mx_pure_phases(pure,ionized,volume,data,true);
    } catch(const TPNumericalError&) {
        // This was only an alternative start. Preserve the original
        // singularity and never publish an unverified pure-phase state.
        return {};
    }
    // With NASA the pure state only supplies a seed. Recheck the
    // complete solution model, even when both components disappeared.
    if(seed_only || !use_bas || !detail::stable_without_binary(out.result,offset,data,input.budget)) {
        if(volume)return {};
        try {
            return ionized ? detail::retry_ion_ideal_tp(input,data,out.result) :
                             detail::retry_ideal_tp(input,data,out.result);
        } catch(const PhaseRefinementError&) {throw;}
          catch(const std::runtime_error&) {return {};}
    }
    // Merge the two zero amounts into their original group. Mixing does
    // not contribute to any extensive property when the group is absent.
    for(size_t i=offset+1;i<out.phase_indices.size();++i)--out.phase_indices[i];
    return out;
}

void print_elements(std::ostream& out,const ElementVector& atoms,const ElementVector* input=nullptr) {
    for(size_t i=0;i<atoms.size();++i) if(i<4 || atoms[i]!=0 || (input && (*input)[i]!=0)) out<<element_symbols[i]<<'='<<atoms[i]<<' ';
}
std::string q(const std::string& s) {
    std::ostringstream o; o << '"';
    for(unsigned char c:s) { switch(c) { case '"': o << "\\\""; break; case '\\': o << "\\\\"; break; case '\n': o << "\\n"; break; case '\r': o << "\\r"; break; case '\t': o << "\\t"; break; default: if(c<32) o << "\\u00" << std::hex << std::setw(2) << std::setfill('0') << int(c) << std::dec; else o << char(c); } }
    return o.str()+'"';
}
}
namespace {
bool valid_utf8(std::string_view bytes) {
    for (std::size_t i = 0; i < bytes.size();) {
        const auto first = static_cast<unsigned char>(bytes[i++]);
        if (first < 0x80) continue;

        unsigned code;
        std::size_t following;
        if (first >= 0xc2 && first <= 0xdf) {
            code = first & 0x1f;
            following = 1;
        } else if (first >= 0xe0 && first <= 0xef) {
            code = first & 0x0f;
            following = 2;
        } else if (first >= 0xf0 && first <= 0xf4) {
            code = first & 0x07;
            following = 3;
        } else {
            return false;
        }
        if (following > bytes.size() - i) return false;
        for (std::size_t n = 0; n < following; ++n) {
            const auto part = static_cast<unsigned char>(bytes[i++]);
            if ((part & 0xc0) != 0x80) return false;
            code = (code << 6) | (part & 0x3f);
        }
        if ((following == 2 && code < 0x800) || (following == 3 && code < 0x10000) ||
            (code >= 0xd800 && code <= 0xdfff) || code > 0x10ffff) return false;
    }
    return true;
}

std::string cp866_to_utf8(std::string_view bytes) {
    // IBM866 maps bytes 0x80..0xff to these Unicode code points.
    static constexpr char16_t upper[] = {
        0x0410, 0x0411, 0x0412, 0x0413, 0x0414, 0x0415, 0x0416, 0x0417,
        0x0418, 0x0419, 0x041a, 0x041b, 0x041c, 0x041d, 0x041e, 0x041f,
        0x0420, 0x0421, 0x0422, 0x0423, 0x0424, 0x0425, 0x0426, 0x0427,
        0x0428, 0x0429, 0x042a, 0x042b, 0x042c, 0x042d, 0x042e, 0x042f,
        0x0430, 0x0431, 0x0432, 0x0433, 0x0434, 0x0435, 0x0436, 0x0437,
        0x0438, 0x0439, 0x043a, 0x043b, 0x043c, 0x043d, 0x043e, 0x043f,
        0x2591, 0x2592, 0x2593, 0x2502, 0x2524, 0x2561, 0x2562, 0x2556,
        0x2555, 0x2563, 0x2551, 0x2557, 0x255d, 0x255c, 0x255b, 0x2510,
        0x2514, 0x2534, 0x252c, 0x251c, 0x2500, 0x253c, 0x255e, 0x255f,
        0x255a, 0x2554, 0x2569, 0x2566, 0x2560, 0x2550, 0x256c, 0x2567,
        0x2568, 0x2564, 0x2565, 0x2559, 0x2558, 0x2552, 0x2553, 0x256b,
        0x256a, 0x2518, 0x250c, 0x2588, 0x2584, 0x258c, 0x2590, 0x2580,
        0x0440, 0x0441, 0x0442, 0x0443, 0x0444, 0x0445, 0x0446, 0x0447,
        0x0448, 0x0449, 0x044a, 0x044b, 0x044c, 0x044d, 0x044e, 0x044f,
        0x0401, 0x0451, 0x0404, 0x0454, 0x0407, 0x0457, 0x040e, 0x045e,
        0x00b0, 0x2219, 0x00b7, 0x221a, 0x2116, 0x00a4, 0x25a0, 0x00a0,
    };
    static_assert(sizeof(upper) / sizeof(upper[0]) == 128);
    std::string result;
    result.reserve(bytes.size());
    for (const unsigned char byte : bytes) {
        if (byte < 0x80) {
            result.push_back(static_cast<char>(byte));
            continue;
        }
        const unsigned code = upper[byte - 0x80];
        if (code < 0x800) {
            result.push_back(static_cast<char>(0xc0 | (code >> 6)));
        } else {
            result.push_back(static_cast<char>(0xe0 | (code >> 12)));
            result.push_back(static_cast<char>(0x80 | ((code >> 6) & 0x3f)));
        }
        result.push_back(static_cast<char>(0x80 | (code & 0x3f)));
    }
    return result;
}

constexpr std::size_t dos_report_limit=16*dos_source_limit;

DosDecodedText decode_dos_bytes(const std::string& bytes, const std::string& encoding, bool report = false) {
    if (bytes.size() > dos_report_limit) throw std::runtime_error("ASTRA report exceeds 16 MiB");
    if (!report && bytes.size() > dos_source_limit) throw std::runtime_error("DOS input exceeds 1 MiB");
    if (encoding != "auto" && encoding != "utf8" && encoding != "cp866")
        throw std::runtime_error("DOS encoding must be auto, utf8 or cp866");
    std::string_view payload(bytes);
    if (!payload.empty() && payload.back() == '\x1a') payload.remove_suffix(1);
    const bool automatic = encoding == "auto";
    if (automatic && (payload.substr(0,2) == "\xff\xfe" || payload.substr(0,2) == "\xfe\xff"))
        throw std::runtime_error("UTF-16 DOS input is unsupported");
    if (!report && payload.find('\x1a') != payload.npos) throw std::runtime_error("DOS Ctrl+Z must be the final byte of the file");
    if (!report && payload.find('\0') != payload.npos) throw std::runtime_error("DOS input contains a NUL byte");
    if (encoding == "cp866") return {cp866_to_utf8(payload), "cp866"};

    constexpr std::string_view bom = "\xef\xbb\xbf";
    if (automatic && !payload.empty() && payload.size() < bom.size() && payload == bom.substr(0,payload.size()))
        throw std::runtime_error("Truncated UTF-8 BOM");
    const bool marked = payload.substr(0,bom.size()) == bom;
    if (marked) {
        payload.remove_prefix(bom.size());
        if (payload.substr(0,bom.size()) == bom) throw std::runtime_error("Repeated UTF-8 BOM");
    }
    if (valid_utf8(payload)) return {std::string(payload), "utf8"};
    if (marked || !automatic) throw std::runtime_error("Invalid UTF-8 input");
    return {cp866_to_utf8(payload), "cp866"};
}
}

std::filesystem::path dos_io_path(const std::filesystem::path& path) {
#ifdef _WIN32
    // Verbatim and device paths already have caller-defined path semantics.
    const auto& input = path.native();
    if (input.rfind(LR"(\\?\)", 0) != 0 && input.rfind(LR"(\\.\)", 0) != 0) {
        std::error_code error;
        auto absolute = std::filesystem::absolute(path, error);
        constexpr std::size_t legacy_path_limit = 260; // Win32 MAX_PATH includes the terminating NUL.
        if (!error && (input.size() >= legacy_path_limit || absolute.native().size() >= legacy_path_limit)) {
            // The extended namespace requires an absolute path without "." or "..".
            const auto full = absolute.lexically_normal().make_preferred().wstring();
            const auto extended = full.rfind(LR"(\\)", 0) == 0 ? LR"(\\?\UNC\)" + full.substr(2) : LR"(\\?\)" + full;
            return std::filesystem::path(extended);
        }
    }
#endif
    return path;
}

std::string read_dos_document_bytes(std::istream& input) {
    std::string bytes;
    char buffer[8192];
    while(input.read(buffer,sizeof buffer) || input.gcount()) {
        const auto count=static_cast<std::size_t>(input.gcount());
        if(count>dos_report_limit-bytes.size())throw std::runtime_error("ASTRA report exceeds 16 MiB");
        bytes.append(buffer,count);
    }
    if(input.bad() || !input.eof())throw std::runtime_error("DOS input read failed");
    return bytes;
}

DosDecodedText decode_dos_file(const std::string& bytes, const std::string& encoding) {
    auto decoded = decode_dos_bytes(bytes,encoding);
    if (decoded.text.empty()) throw std::runtime_error("DOS input is empty");
    return decoded;
}

std::vector<DosDecodedText> decode_dos_documents(const std::string& bytes,
                                               const std::string& encoding, bool require_report) {
    if (bytes.size() > dos_report_limit) throw std::runtime_error("ASTRA report exceeds 16 MiB");
    const auto eof = bytes.find('\x1a');
    constexpr std::string_view title = "Исходные данные";
    if (!require_report && eof != bytes.npos && eof + 1 < bytes.size()) {
        // Detect a framed report before discarding bytes after the marker.
        // For a plain file, the trailer may contain arbitrary non-text bytes.
        auto prefix = decode_dos_bytes(bytes.substr(0,eof),encoding,true);
        const std::string_view content(prefix.text);
        const auto begin = content.find_first_not_of(" \t\r\n");
        if (begin == content.npos) throw std::runtime_error("DOS input is empty");
        const auto header = trim_report_line(content.substr(begin,content.find('\n',begin)-begin));
        if (!report_top_border(header,title)) {
            if (bytes.size() > dos_source_limit) throw std::runtime_error("DOS input exceeds 1 MiB");
            if (content.find('\0') != content.npos) throw std::runtime_error("DOS input contains a NUL byte");
            if (dos_record_terminator(prefix.text) || !supports_dos_job_tail(parse_dos(prefix.text)))
                throw std::runtime_error("Data after DOS Ctrl+Z requires a complete ordinary job");
            prefix.ignored_after_eof = true;
            return {std::move(prefix)};
        }
    }
    // Printed examples begin with underscores. Other CP866 and UTF-8
    // report headings begin with a non-ASCII byte.
    // Plain DOS jobs keep their strict source checks, including NUL rejection.
    const auto first = bytes.find_first_not_of(" \t\r\n");
    if (!require_report && (first == bytes.npos ||
        (bytes[first]!='_' && static_cast<unsigned char>(bytes[first]) < 0x80)))
        return {decode_dos_file(bytes,encoding)};

    auto decoded = decode_dos_bytes(bytes,encoding,true);
    const std::string_view text(decoded.text);
    const auto start = text.find_first_not_of(" \t\r\n");
    if (start == text.npos) {
        if (require_report) throw std::runtime_error("ASTRA report is empty");
        if (bytes.size() > dos_source_limit) throw std::runtime_error("DOS input exceeds 1 MiB");
        if (text.empty()) throw std::runtime_error("DOS input is empty");
        return {std::move(decoded)};
    }
    const auto end = text.find('\n',start);
    const auto heading = trim_report_line(text.substr(start,end-start));
    if (!require_report && heading != title && !report_top_border(heading,title)) {
        if (bytes.size() > dos_source_limit) throw std::runtime_error("DOS input exceeds 1 MiB");
        if (text.find('\x1a') != text.npos) throw std::runtime_error("Unexpected DOS Ctrl+Z in input");
        if (text.find('\0') != text.npos) throw std::runtime_error("DOS input contains a NUL byte");
        return {std::move(decoded)};
    }
    if (heading.find(title) == heading.npos)
        throw std::runtime_error("ASTRA report must start with an Исходные данные header");
    const auto starts = report_input_starts(text);
    std::vector<DosDecodedText> inputs;
    inputs.reserve(starts.size());
    for (std::size_t i = 0; i < starts.size(); ++i) {
        DosDecodedText input;
        input.encoding = decoded.encoding;
        input.from_report = true;
        input.report_input_index = i+1;
        input.report_input_count = starts.size();
        const auto limit = i+1 < starts.size() ? starts[i+1].offset : text.size();
        try {
            input.text = extract_dos_report_block(
                std::string(text.substr(starts[i].offset,limit-starts[i].offset)),
                starts[i].preceding_lines,starts.size()>1,&input.ignored_after_eof);
            if (starts.size()>1) (void)parse_dos(input.text);
        } catch (const std::runtime_error& error) {
            input.error = error.what();
        }
        inputs.push_back(std::move(input));
    }
    return inputs;
}
namespace {
DosDecodedText single_dos_document(std::vector<DosDecodedText> inputs) {
    if (inputs.size()>1)
        throw std::runtime_error("ASTRA report contains multiple input blocks (" +
            std::to_string(inputs.size()) + "); select one with --dos-report-job N");
    if (!inputs.front().error.empty()) throw std::runtime_error(inputs.front().error);
    return std::move(inputs.front());
}
}
DosDecodedText decode_dos_report_file(const std::string& bytes, const std::string& encoding) {
    return single_dos_document(decode_dos_documents(bytes,encoding,true));
}
DosDecodedText decode_dos_document(const std::string& bytes, const std::string& encoding) {
    return single_dos_document(decode_dos_documents(bytes,encoding));
}

std::string decode_dos(const std::string& bytes, const std::string& encoding) {
    if (encoding != "utf8" && encoding != "cp866") throw std::runtime_error("DOS encoding must be utf8 or cp866");
    return decode_dos_bytes(bytes,encoding).text;
}
namespace {
// The built-in catalog can split one DOS condensate into successive phases.
// Do not infer this relation from spelling in arbitrary or user catalogs.
bool consecutive_phases(std::vector<std::string>& names,const std::vector<Species>& data) {
    const auto base=names.front().substr(0,names.front().find('('));
    for(const auto& name:names) {
        const auto& row=find_species(data,name);
        if(row.intervals.empty() || name.find(base+"(")!=0)return false;
    }
    const auto start=[&](const std::string& name){return find_species(data,name).intervals.front().minimum_K;};
    std::sort(names.begin(),names.end(),[&](const auto& a,const auto& b){return start(a)<start(b);});
    double previous=0;
    for(const auto& name:names) {
        for(const auto& fit:find_species(data,name).intervals) {
            if(!(fit.minimum_K>=previous && fit.maximum_K>fit.minimum_K))return false;
            previous=fit.maximum_K;
        }
    }
    return true;
}

struct BasFallback {
    const ElementVector* feed;
    const std::vector<Species>& identities;
    bool nosol_liquids{};
    bool select_fixed_phase{};
};

}

static bool has_nozzle_conditions(const DosJob& job) {
    return job.nozzle_ratio_kind || !job.nozzle_conditions_MPa.empty() || !job.nozzle_exit_pressures_MPa.empty();
}

// Remove absent neutral gases (also missing ions for Shock) before selecting equilibrium
// points and matching names. Keep the original text for export and retain
// the order of every effective DEL for the text and JSON reports.
std::unique_ptr<DosJob> skip_missing_gases(const DosJob& job,const std::vector<Species>& supplied,
                                           const CalculationBudget* budget,const std::vector<Species>& identities) {
    const bool shock=job.shock && !job.no_sol;
    // ENDEND replaces NASA. END keeps the base identities too, including
    // BAS-only gases that did not enter the current temperature selection.
    const bool explicit_table=job.astra_user_species && !job.installed_astra_overlay &&
        job.local_astra_catalog_source.empty();
    const bool private_table=explicit_table && job.astra_user_database && !job.astra_overlay_database;
    const bool nozzle=!job.shock && !job.no_sol && job.mixtures.empty() && has_nozzle_conditions(job);
    if(job.exclusions.empty() || (!shock && !nozzle && job.mixtures.empty() && !ordinary_or_fuel_equilibrium(job)) ||
       (job.astra_overlay_database && !explicit_table) ||
       (job.astra_user_database && !private_table && job.local_astra_catalog_source!="ASTRA.BAS") ||
       !is_nasa_catalog(supplied))return {};
    const auto& builtin=dos_nasa_species(job);
    std::unique_ptr<DosJob> filtered;
    for(size_t i=0;i<job.exclusions.size();++i) {
        const auto& item=job.exclusions[i];
        if(!item.condensed && (!item.charge || shock) && !item.electron) {
            // A different spelling of a known formula can identify an
            // isomer. Let the usual resolver validate such entries.
            const auto known=[&](const std::vector<Species>& rows) {
                return std::any_of(rows.begin(),rows.end(),[&](const auto& row){
                    if(budget)budget->checkpoint();
                    return !row.synthetic && !row.condensed && row.charge==item.charge && row.atoms==item.atoms;
                });
            };
            const auto spelling=item.charge ? std::string{} : formula_spelling(item.source_name);
            const bool krb=detail::krb_del_misspelling(spelling,item.atoms);
            // Keep a repeated symbol for the resolver even when the
            // indexed spelling is also absent (e.g. XeXe without BAS).
            const bool repeated=!item.charge && !grouped_astra_formula(item.source_name).empty();
            if(!krb && !repeated && (private_table || !known(builtin)) && !known(identities) && !known(job.inactive_bas_exclusions) &&
               (!job.incomp_base || !known(job.incomp_base->rows)) &&
               (!job.astra_user_species || !known(*job.astra_user_species)) &&
               (!job.ionized_bas_species || !known(*job.ionized_bas_species)) &&
               (!job.inverse_bas_species || !known(*job.inverse_bas_species)) &&
               (!job.mx_catalog || (!known(job.mx_catalog->species) && !known(job.mx_catalog->inactive_exclusions)))) {
                if(!filtered) {
                    filtered=std::make_unique<DosJob>(job);
                    filtered->exclusions.resize(i);
                }
                filtered->warnings.push_back("DEL="+item.source_name+(private_table
                    ? (shock ? " пропущено. В частной таблице Shock нет такого газа или иона."
                             : " пропущено. В частной таблице нет такого нейтрального газа.") : item.charge
                    ? " пропущено. В базе для Shock нет такого иона."
                    : " пропущено. В доступных базах нет такого нейтрального газа."));
                continue;
            }
        }
        if(filtered)filtered->exclusions.push_back(item);
    }
    return filtered;
}

namespace {
std::array<bool,element_count> candidate_coverage(const std::vector<std::string>& names,
        const std::vector<Species>& data,const CalculationBudget& budget) {
    const std::set<std::string> candidates(names.begin(),names.end());
    std::array<bool,element_count> covered{};
    for(const auto& row:data) {
        budget.checkpoint();
        if(!candidates.count(row.name))continue;
        for(std::size_t e=0;e<covered.size();++e)if(row.atoms[e]>0)covered[e]=true;
    }
    return covered;
}

std::string unassigned_element(std::size_t e,double amount) {
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text<<element_symbols[e]<<". Остаток "<<std::setprecision(12)<<amount<<" моль/кг.";
    return text.str();
}

std::string remaining_after_fix(const ElementVector& atoms) {
    std::string text;
    for(std::size_t e=0;e<atoms.size();++e)if(atoms[e]>0) {
        text+=text.empty() ? ". Остаток после FIX, моль/кг — " : ", ";
        text+=element_symbols[e];
        text+=" = "+report_coordinate(atoms[e]);
    }
    return text.empty() ? text : text+".";
}

bool any_compatible_feed(const DosJob& job,const ElementVector& atoms) {
    if(job.composition_points.empty())return dos_species_compatible(atoms,job.elements);
    return std::any_of(job.composition_points.begin(),job.composition_points.end(),[&](const auto& point){
        return point.elements && dos_species_compatible(atoms,*point.elements);
    });
}

bool nasa_contains_element(std::size_t e) {
    const auto& builtin=nasa_species();
    return std::any_of(builtin.begin(),builtin.end(),[e](const auto& row){return row.atoms[e]>0;});
}

bool nasa_with_bas_ions(const DosJob& job) {
    return job.ionized && !job.inactive_bas_exclusions.empty() && job.local_astra_catalog_source.empty() &&
           !job.astra_user_database && !job.astra_overlay_database && (ordinary_dos_mode(job) || direct_fuel_state(job));
}

bool del_matches(const Species& row,const DosExclusion& excluded,bool check_spelling) {
    if(row.atoms!=excluded.atoms || row.condensed!=excluded.condensed || row.charge!=excluded.charge)return false;
    if(!check_spelling)return true;
    const auto& name=excluded.source_name;
    const auto star=name.find('*');
    return dos_product_name_matches(row,star==std::string::npos ? name : name.substr(star+1));
}

bool inactive_del(const DosJob& job,const DosExclusion& excluded,bool check_spelling) {
    return std::any_of(job.inactive_bas_exclusions.begin(),job.inactive_bas_exclusions.end(),
        [&](const auto& row){return del_matches(row,excluded,check_spelling);});
}

// Use the same identity checks for direct calculations and segmented searches.
void resolve_dos_species(const DosJob& job,const std::vector<Species>& data,DosResult& result,
                         const CalculationBudget* budget=nullptr,const BasFallback* fallback=nullptr) {
    const auto checkpoint=[&](){if(budget)budget->checkpoint();};checkpoint();
    const auto resolve_species=[&](const DosExclusion& excluded,const char* operation,const std::vector<Species>& catalog,
                                   bool inactive_ion=false) {
        std::vector<std::string> matches;
        const auto star=excluded.source_name.find('*');
        if(!excluded.electron && (excluded.condensed || excluded.charge!=0) && star==std::string::npos)throw std::runtime_error("Invalid DEL species name: "+excluded.source_name);
        const auto input_name=(excluded.condensed||excluded.charge!=0) && !excluded.electron?excluded.source_name.substr(star+1):excluded.source_name;
        const auto spelling=excluded.electron?std::string{}:formula_spelling(input_name);
        for(const auto& species:catalog) {
            checkpoint();
            if(species.synthetic || species.charge!=excluded.charge || species.condensed!=excluded.condensed || species.atoms!=excluded.atoms)continue;
            if(excluded.electron) {if(species.name=="e-" && species.charge==-1 && !species.condensed)matches.push_back(species.name);continue;}
            if(dos_product_name_matches(species,input_name))matches.push_back(species.name);
        }
        if(matches.empty() && inactive_ion)return std::string{};
        if(matches.empty()) {
            std::string message=std::string(operation)+" species is unavailable: "+excluded.source_name;
            // ASTRA reads KRb as Kr+B, while RbK reverses the catalog order.
            // Only suggest a correction. Atom counts alone cannot identify isomers.
            if(std::string_view(operation)=="DEL" && !excluded.condensed && !excluded.charge &&
               detail::krb_del_misspelling(spelling,excluded.atoms)) {
                const auto krb=astra_formula_atoms("K1Rb");
                const bool present=any_compatible_feed(job,krb);
                const auto krb_row=[&](const Species& row){
                    checkpoint();
                    return !row.synthetic && !row.condensed && !row.charge && row.atoms==krb &&
                           catalog_formula_matches(row.name,false,0,"KRB");
                };
                if(present && (std::count_if(data.begin(),data.end(),krb_row)==1 ||
                    std::count_if(job.inactive_bas_exclusions.begin(),job.inactive_bas_exclusions.end(),krb_row)==1))
                    message+=". Для исключения молекулы калия и рубидия укажите DEL=K1Rb.";
            } else if(!excluded.condensed && !excluded.charge && !excluded.electron) {
                const auto grouped=grouped_astra_formula(input_name);
                if(!grouped.empty()) {
                    const auto known=[&](const Species& row){
                        checkpoint();
                        return !row.synthetic && !row.condensed && !row.charge && row.atoms==excluded.atoms &&
                               dos_product_name_matches(row,grouped);
                    };
                    const bool absent=std::none_of(catalog.begin(),catalog.end(),[&](const Species& row){
                        checkpoint();
                        return !row.synthetic && !row.condensed && !row.charge && row.atoms==excluded.atoms;
                    });
                    if(absent || std::count_if(catalog.begin(),catalog.end(),known)==1)
                        message+=". Для "+std::string(operation)+" проверьте запись "+grouped+
                                 " с числовым индексом вместо повтора элемента.";
                    if(absent)message+=" В выбранной базе нет газа с таким составом.";
                }
            }
            if(std::string_view(operation)=="FIX" && is_nasa_catalog(catalog) &&
               job.local_astra_catalog_source.empty() && !fallback && !job.inverse_bas_species &&
               result.options.candidates.empty() && supports_constrained_bas(job) &&
               std::none_of(catalog.begin(),catalog.end(),[&](const auto& species){
                   return species.charge==excluded.charge && species.condensed==excluded.condensed &&
                          species.atoms==excluded.atoms;
               })) {
                message+=". Во встроенной базе NASA нет такой записи. Проверьте обозначение вещества и установку ASTRA.BAS рядом с программой.";
            }
            throw std::runtime_error(message);
        }
        const bool nasa_phases=fallback && is_nasa_catalog(catalog) &&
            (std::string_view(operation)=="DEL" || fallback->select_fixed_phase);
        if(matches.size()>1 && excluded.condensed && !excluded.charge &&
           (is_nasa_catalog(catalog) || job.astra_overlay_database) &&
           (ordinary_or_fuel_equilibrium(job) || !job.mixtures.empty()) &&
           (nasa_phases || (!job.astra_user_database && !job.ionized_bas_species)) && consecutive_phases(matches,catalog)) {
            result.condensed_phases.emplace(matches.front(),matches);
            return matches.front();
        }
        if(matches.size()!=1) throw std::runtime_error(std::string(operation)+" species is ambiguous in the available catalog: "+excluded.source_name);
        return matches[0];
    };
    // BAS jobs have already checked both directories. With standalone
    // NASA keep the report's input names aligned with accepted DEL names.
    const bool noion=!job.ionized && !job.shock &&
                     (ordinary_or_fuel_equilibrium(job) || !job.mixtures.empty() || has_nozzle_conditions(job)) &&
                     job.local_astra_catalog_source.empty() &&
                     !job.astra_user_database && !job.astra_overlay_database;
    if(noion)result.job.exclusions.clear();
    for(const auto& excluded:job.exclusions) {
        checkpoint();
        const auto& inactive=job.inactive_bas_exclusions;
        const bool inactive_ion=noion && excluded.charge!=0 && !excluded.electron;
        const bool inactive_incomp=job.incomp_base && !excluded.electron;
        const bool bas_ion=excluded.charge && !excluded.electron && nasa_with_bas_ions(job) && is_nasa_catalog(data);
        const bool absent=(job.local_astra_catalog_source=="ASTRA.BAS" || inactive_ion || inactive_incomp || bas_ion) &&
                          inactive_del(job,excluded,inactive_ion || inactive_incomp || bas_ion);
        // A DEL verified in BAS may only apply to another N composition.
        // Keep its name for this row without requiring a NASA counterpart.
        const bool absent_here=fallback && fallback->feed && !excluded.electron &&
                               !dos_species_compatible(excluded.atoms,*fallback->feed);
        const auto* catalog=absent ? &inactive : absent_here ? &fallback->identities : &data;
        // An inactive BAS identity for an alkali-only feed can be an
        // active NASA liquid in another composition, e.g. Na(c) -> Na(L).
        if(absent && fallback && fallback->nosol_liquids && !absent_here && excluded.condensed &&
           std::any_of(data.begin(),data.end(),[&](const auto& row) {
               checkpoint();
               return !row.synthetic && del_matches(row,excluded,true);
           }))catalog=&data;
        // An excluded BAS gas need not exist in NASA. Keep its verified
        // identity in the common report, without requiring a NASA fit.
        const bool nasa=is_nasa_catalog(data) || (job.installed_astra_overlay && !job.incomp_base);
        const bool partial_base=absent && inactive_incomp && fallback && fallback->feed;
        const bool regular=ordinary_dos_mode(job) || direct_fuel_state(job);
        const bool ion_switch=excluded.charge && job.ionized && regular && is_nasa_catalog(data) &&
                              !job.astra_user_database && !job.astra_overlay_database;
        if((!absent || partial_base || bas_ion) && !absent_here && !excluded.condensed && !excluded.electron &&
           (!excluded.charge || ion_switch) &&
           (fallback || (nasa && regular && (job.inverse_bas_species || !inactive.empty())))) {
            // A different spelling of the same atoms and charge is not
            // proof of absence. Leave ambiguous names to the resolver.
            const auto gas=[&](const Species& row) {
                checkpoint();
                return !row.synthetic && !row.condensed && row.charge==excluded.charge && row.atoms==excluded.atoms;
            };
            if(partial_base)catalog=&data;
            const auto& original=partial_base ? inactive : fallback ? fallback->identities :
                job.inverse_bas_species ? *job.inverse_bas_species : inactive;
            if(std::none_of(data.begin(),data.end(),gas) && std::any_of(original.begin(),original.end(),gas)) {
                catalog=&original;
                // The normal resolver below must still find this exact
                // product, including formula order and charge, in BAS.
                if(!bas_ion || any_compatible_feed(job,excluded.atoms)) {
                    result.missing_nasa_exclusions.push_back(excluded.source_name);
                    result.warnings.push_back("DEL="+excluded.source_name+(ion_switch ?
                        " пропущено при переходе на NASA. В ASTRA.BAS ион известен, в NASA его нет." :
                        " пропущено при переходе на NASA. В этой базе нет такого газа."));
                }
            }
        }
        // A neutral installed overlay never imports charged fits. Resolve
        // a disabled ion against the selected directory without adding it.
        if(job.installed_astra_overlay && !job.ionized && !job.incomp_base &&
           (excluded.charge || excluded.electron))
            catalog=!excluded.electron && inactive_del(job,excluded,true) ? &inactive : &nasa_species();
        const auto resolved=resolve_species(excluded,"DEL",*catalog,inactive_ion);
        if(resolved.empty())continue;
        if(std::find(result.excluded_species.begin(),result.excluded_species.end(),resolved)!=result.excluded_species.end())
            throw std::runtime_error("Duplicate resolved DEL species: "+excluded.source_name);
        result.excluded_species.push_back(resolved);
        if(noion)result.job.exclusions.push_back(excluded);
    }
    for(const auto& fixed:job.fixed_species) {
        checkpoint();
        if(!std::isfinite(fixed.moles_per_kg) || fixed.moles_per_kg<=0)throw std::runtime_error("FIX amount must be finite and positive");
        const auto resolved=resolve_species({fixed.source_name,fixed.atoms,fixed.condensed,fixed.charge,fixed.electron},"FIX",data);
        if(!job.ionized && fixed.charge!=0)throw std::runtime_error("Charged FIX requires Ion model");
        if((job.tv || job.uv || job.vs) && !ordinary_or_fuel_equilibrium(job) && job.mixtures.empty() && find_species(data,resolved).condensed)
            throw std::runtime_error(job.vs?"FIX condensed phases require volume data unavailable for V,S":"FIX condensed phases require volume data unavailable for V,T or V,U");
        if(std::find(result.excluded_species.begin(),result.excluded_species.end(),resolved)!=result.excluded_species.end())
            throw std::runtime_error("FIX species also excluded by DEL: "+fixed.source_name);
        if(std::any_of(result.fixed_species.begin(),result.fixed_species.end(),[&](const auto& entry){return entry.first==resolved;}))
            throw std::runtime_error("Duplicate resolved FIX species: "+fixed.source_name);
        result.fixed_species.emplace_back(resolved,fixed.moles_per_kg);
    }
}
// Both catalogs have independently checked atoms, order, charge and
// gas/condensate against the same DEL or FIX entry. Ignore only the phase suffix.
template<class Entry>
bool same_condensate_constraint(const Entry& entry,const std::string& from,const std::string& to) {
    return entry.condensed && !entry.charge && !entry.electron &&
           catalog_formula_matches(to,true,0,formula_spelling(from.substr(0,from.find('('))));
}

std::vector<std::string> expanded_exclusions(const DosResult& resolved) {
    std::vector<std::string> names;
    for(const auto& excluded:resolved.excluded_species) {
        const auto it=resolved.condensed_phases.find(excluded);
        if(it==resolved.condensed_phases.end())names.push_back(excluded);
        else names.insert(names.end(),it->second.begin(),it->second.end());
    }
    return names;
}

// A prescribed condensate consumes its atoms once. No alternative
// phase of the same product may enter the free equilibrium.
bool exclude_fixed_phases(const DosResult& resolved,std::vector<std::string>& removed) {
    const auto count=removed.size();
    for(const auto& entry:resolved.fixed_species) {
        const auto group=resolved.condensed_phases.find(entry.first);
        if(group==resolved.condensed_phases.end())continue;
        removed.insert(removed.end(),group->second.begin(),group->second.end());
    }
    return removed.size()!=count;
}

void select_fixed_phases(DosPoint& point,const DosResult& resolved,const std::vector<Species>& data,
                         double lo,double hi) {
    std::vector<std::pair<std::string,double>> assignments;
    for(size_t i=0;i<resolved.fixed_species.size();++i) {
        const auto group=resolved.condensed_phases.find(resolved.fixed_species[i].first);
        if(group==resolved.condensed_phases.end())continue;
        const auto& input=resolved.job.fixed_species[i].source_name;
        const Species* selected=nullptr;
        for(const auto& name:group->second) {
            const auto& phase=find_species(data,name);
            if(lo==hi) {
                if(!thermo_interval_at(phase,lo))continue;
                if(selected)throw std::runtime_error("FIX species is ambiguous at the phase boundary: "+input);
            } else {
                // A shared endpoint also needs its own boundary probe.
                double covered=lo;
                bool intersects=false;
                for(const auto& fit:phase.intervals) {
                    if(fit.minimum_K>hi || fit.maximum_K<lo)continue;
                    intersects=true;
                    if(fit.minimum_K<=covered)covered=(std::max)(covered,fit.maximum_K);
                }
                if(!intersects)continue;
                if(selected || covered<hi)
                    throw PartialCoverageError("FIX requires separate temperature intervals for "+input);
            }
            selected=&phase;
        }
        if(!selected)throw std::runtime_error("FIX species is unavailable at the requested temperature: "+input);
        if(assignments.empty())assignments=resolved.fixed_species;
        assignments[i].first=selected->name;
    }
    point.fixed_species=std::move(assignments);
}

bool fixed_charge_present(const DosJob& job) {
    return std::any_of(job.fixed_species.begin(),job.fixed_species.end(),
                       [](const DosFixed& f){return f.charge!=0;});
}
bool volume_with_fixed_condensate(const DosJob& job) {
    return (job.tv || job.uv || job.vs) && (ordinary_or_fuel_equilibrium(job) || !job.mixtures.empty()) &&
        std::any_of(job.fixed_species.begin(),job.fixed_species.end(),[](const DosFixed& f){return f.condensed;});
}
// A fixed product needs its own thermodynamic data even when it uses up
// an element. Other rows compete only for the remaining elements.
bool bas_row_needed(const std::string& name,const ElementVector& atoms,const ElementVector& free,
                    const DosResult& constraints) {
    if(std::find(constraints.excluded_species.begin(),constraints.excluded_species.end(),name)!=
       constraints.excluded_species.end())return false;
    return dos_species_compatible(atoms,free) ||
        std::any_of(constraints.fixed_species.begin(),constraints.fixed_species.end(),
                    [&](const auto& entry){return entry.first==name;});
}
bool bas_row_needed(const Species& row,const ElementVector& free,const DosResult& constraints) {
    return bas_row_needed(row.name,row.atoms,free,constraints);
}

struct DosPointLayout {
    std::vector<double> values;
    bool two_axes{},composition_varies{},fuel_thermal{};
    std::size_t count{}, thermal_count{};
};
void validate_component_energy(const std::vector<DosComponent>& components,double percent_sum,double input_mass,double target) {
    if(!std::isfinite(percent_sum) || percent_sum<=0 || !std::isfinite(input_mass) || input_mass<1 ||
       !std::isfinite(target*1000))throw std::runtime_error("Invalid component energy basis");
    // Energy fractions refer to the original formula portions. Reported
    // percentages include any mass added via separately entered elements.
    double weights=0;
    for(const auto& c:components) {
        const double w=c.original_percent/percent_sum;
        if(!c.enthalpy_kJ_kg || !std::isfinite(*c.enthalpy_kJ_kg) || !std::isfinite(w) || w<0 ||
           !std::isfinite(c.normalized_percent) || c.normalized_percent<0 ||
           (c.normalized_percent==0)!=(w==0) || std::abs(c.normalized_percent*input_mass/100-w)>1e-12)
            throw std::runtime_error("Invalid component energy metadata");
        weights+=w;
    }
    const double sum=dos_component_energy(components,percent_sum);
    const double scale=(std::max)({1.,std::abs(sum),std::abs(target)});
    if(!std::isfinite(sum) || std::abs(weights-1)>1e-12 || std::abs(sum/scale-target/scale)>1e-12)
        throw std::runtime_error("Inconsistent component energy series metadata");
}
DosPointLayout dos_point_layout(const DosJob& job) {
    const auto point_limit=dos_composition_point_limit(job);
    const bool ordinary_components=!job.components.empty() && job.fuel_points.empty() && !job.fuel && !job.oxidizer;
    const bool complete_energy=ordinary_components && std::all_of(job.components.begin(),job.components.end(),[](const DosComponent& c){return c.enthalpy_kJ_kg.has_value();});
    if(complete_energy && ((job.hp && (job.axis=="I" || job.axis2=="I")) || (job.uv && (job.axis=="U" || job.axis2=="U"))))
        throw std::runtime_error("Component energy series must be normalized by the DOS parser");
    if(job.energy_series_override) {
        const auto& m=*job.energy_series_override;
        const bool fuel=!job.fuel_points.empty();
        const bool fuel_energy=fuel && (job.hp || job.uv) && job.fuel && job.oxidizer && job.fuel->energy_kJ_kg &&
            job.oxidizer->energy_kJ_kg && job.components.empty() && !has_nonideal_mx(job) &&
            job.axis=="ALPHA" && (job.fuel_thermal_axis.empty() || job.fuel_thermal_axis==(job.hp?"P":"V") ||
                                  (job.shock && job.fuel_thermal_axis=="V"));
        if(!(complete_energy || fuel_energy) || job.axis.empty()!=job.values.empty() ||
           !job.axis2.empty() || !job.values2.empty() ||
           (!fuel && !job.axis.empty() && job.axis!=(job.hp?"P":"V") && !(job.shock && job.axis=="V")) ||
           std::any_of(job.values.begin(),job.values.end(),[&](double v){return !(v>0) || !std::isfinite(job.axis=="P"?v*1e6:v);}) ||
           (!job.hp && (!job.nozzle_conditions_MPa.empty() || !job.nozzle_exit_pressures_MPa.empty() || job.nozzle_ratio_kind)) ||
           !((m.axis=="I" && job.hp && !job.uv && !job.tv && !job.ps && !job.vs) || (m.axis=="U" && job.uv && !job.hp && !job.tv && !job.ps && !job.vs)) ||
           m.requested_values_kJ_kg.size()<2 || !point_limit ||
           m.effective_value_kJ_kg.has_value()!=(!fuel && job.composition_points.empty()) ||
           std::any_of(m.requested_values_kJ_kg.begin(),m.requested_values_kJ_kg.end(),[](double v){return !std::isfinite(v) || !std::isfinite(v*1000);}))
            throw std::runtime_error("Invalid component energy series metadata");
        if(m.effective_value_kJ_kg) {
            const double target=m.axis=="I"?job.enthalpy_kJ_kg:job.internal_energy_kJ_kg;
            if(*m.effective_value_kJ_kg!=target || bool(job.mixed_input_mass_kg)!=bool(job.mixed_element_moles))
                throw std::runtime_error("Inconsistent component energy series metadata");
            validate_component_energy(job.components,job.percentage_sum,job.mixed_input_mass_kg.value_or(1.0),target);
        } else {
            for(const auto& cp:job.composition_points) {
                if(!cp.error.empty())continue;
                if(!cp.energy_kJ_kg || cp.components.size()!=job.components.size())
                    throw std::runtime_error("Missing component energy for N series");
                validate_component_energy(cp.components,cp.percentage_sum,1.0,*cp.energy_kJ_kg);
            }
        }
    }
    if(!job.composition_points.empty() && (!job.fuel_points.empty() || job.fuel || job.oxidizer))
        throw std::runtime_error("Invalid combined DOS composition and fuel input");
    if(job.shock && !job.shock_third_i && complete_energy && job.composition_points.empty() && !job.energy_series_override)
        validate_component_energy(job.components,job.percentage_sum,1.0,job.enthalpy_kJ_kg);
    if(job.shock && !job.composition_points.empty()) {
        for(const auto& row:job.composition_points) {
            if(!row.error.empty())continue;
            if(job.components.empty() && row.components.empty() && !row.energy_kJ_kg && row.elements &&
               std::any_of(row.variables.begin(),row.variables.end(),[](const auto& value){return value.has_value();}))
                continue; // Element moles have no component energies.
            if(!ordinary_components || row.components.size()!=job.components.size() || !row.energy_kJ_kg)
                throw std::runtime_error("Shock: incomplete composition metadata");
            for(std::size_t k=0;k<job.components.size();++k) {
                const auto& input=job.components[k];
                const auto& part=row.components[k];
                if(input.formula!=part.formula || input.variable!=part.variable ||
                   input.enthalpy_kJ_kg!=part.enthalpy_kJ_kg || input.density!=part.density ||
                   (input.variable ? row.variables.at(*input.variable)!=part.original_percent :
                                     input.original_percent!=part.original_percent))
                    throw std::runtime_error("Shock: inconsistent composition row");
            }
            if(job.energy_series_override)continue; // Already checked against the effective energy.
            if(!job.shock_third_i && complete_energy)validate_component_energy(row.components,row.percentage_sum,1.0,*row.energy_kJ_kg);
            else if(*row.energy_kJ_kg!=job.enthalpy_kJ_kg)
                throw std::runtime_error("Shock: inconsistent initial enthalpy");
        }
    }
    if(!job.fuel_points.empty()) {
        if(job.axis!="ALPHA" || job.fuel_points.size()>20 || job.fuel_points.size()!=job.values.size() ||
           !job.fuel || !job.oxidizer)throw std::runtime_error("Invalid FUEL/OX point series");
        for(size_t n=0;n<job.fuel_points.size();++n)
            if(!std::isfinite(job.fuel_points[n].alpha) || job.fuel_points[n].alpha<=0 || job.fuel_points[n].alpha!=job.values[n])
                throw std::runtime_error("Invalid FUEL/OX ALPHA coordinate");
        if(job.hp && job.fuel->energy_kJ_kg && job.oxidizer->energy_kJ_kg &&
           (job.fuel_thermal_axis=="I" || job.axis2=="I"))
            throw std::runtime_error("FUEL/OX component enthalpies replace I for each ALPHA");
        if(job.uv && job.fuel->energy_kJ_kg && job.oxidizer->energy_kJ_kg &&
           (job.fuel_thermal_axis=="U" || job.axis2=="U"))
            throw std::runtime_error("FUEL/OX component energies replace U for each ALPHA");
        // Validate every derived energy and composition on both the
        // main path and the separate temperature-interval search.
        const auto close=[](double a,double b) {
            if(!std::isfinite(a) || !std::isfinite(b))return false;
            if(a==b)return true;
            if(a==0 || b==0 || std::fpclassify(a)==FP_SUBNORMAL || std::fpclassify(b)==FP_SUBNORMAL)return false;
            const double scale=(std::max)(std::abs(a),std::abs(b));
            return std::abs(a/scale-b/scale)<=64*std::numeric_limits<double>::epsilon();
        };
        for(const auto& point:job.fuel_points) {
            const auto expected=calculate_dos_fuel_point(*job.fuel,*job.oxidizer,point.alpha);
            if(!close(point.oxidizer_fuel_ratio,expected.oxidizer_fuel_ratio) || bool(point.energy_kJ_kg)!=bool(expected.energy_kJ_kg) ||
               (point.energy_kJ_kg && !close(*point.energy_kJ_kg,*expected.energy_kJ_kg)))
                throw std::runtime_error("Точка FUEL/OX не соответствует компонентам");
            for(std::size_t k=0;k<element_count;++k)if((expected.elements[k]==0 && point.elements[k]!=0) || !close(point.elements[k],expected.elements[k]))
                throw std::runtime_error("Состав FUEL/OX не соответствует компонентам");
        }
    }
    DosPointLayout layout;layout.fuel_thermal=!job.fuel_thermal_axis.empty();
    const bool volume_mode=job.tv || job.uv || job.vs;
    const char* thermal_axis=job.hp?"I":job.uv?"U":(job.ps||job.vs)?"S":"T";
    if(layout.fuel_thermal || !job.fuel_thermal_values.empty()) {
        const auto valid_series=[&](const std::string& axis,const std::vector<double>& values) {
            if(axis!=(volume_mode?"V":"P") && axis!=thermal_axis && !(job.shock && axis=="V"))return false;
            return values.size()>=2 && std::all_of(values.begin(),values.end(),[&](double v){
                if(axis=="I" || axis=="U" || axis=="S")return std::isfinite(v*1000);
                return std::isfinite(v) && v>0 && (axis!="P" || std::isfinite(v*1e6));
            });
        };
        if(job.fuel_points.empty() ||
           (has_nonideal_mx(job) && (!job.axis2.empty() || volume_mode || job.ps)) ||
           !valid_series(job.fuel_thermal_axis,job.fuel_thermal_values) ||
           job.axis2.empty()!=job.values2.empty() || job.axis2==job.fuel_thermal_axis ||
           (!job.axis2.empty() && !valid_series(job.axis2,job.values2)))
            throw std::runtime_error("Invalid FUEL/OX thermodynamic series");
    }
    layout.values=layout.fuel_thermal?job.fuel_thermal_values:(job.values.empty()?std::vector<double>{0}:job.values);
    layout.two_axes=!job.axis2.empty();
    if(layout.two_axes && (job.axis.empty() || job.values.empty() || job.values2.empty() ||
       (!job.fuel_points.empty() && !layout.fuel_thermal) || layout.values.size()>point_limit/job.values2.size()))
        throw std::runtime_error("Invalid two-axis DOS series");
    layout.composition_varies=job.composition_points.size()>1;
    const bool known_axis=job.axis.empty() || job.axis==(volume_mode?"V":"P") || job.axis==thermal_axis || (job.shock && job.axis=="V");
    if(layout.composition_varies && (!known_axis || (job.values.empty()!=job.axis.empty()) || job.composition_points.size()>20 ||
       (layout.two_axes ? !job.shock && !supports_dos_composition_grid(job) && !supports_nozzle_grid(job) : !job.values2.empty())))
        throw std::runtime_error("Invalid combined DOS composition and thermodynamic series");
    layout.thermal_count=layout.two_axes?layout.values.size()*job.values2.size():layout.values.size();
    const auto compositions=layout.fuel_thermal?job.fuel_points.size():(layout.composition_varies?job.composition_points.size():std::size_t{1});
    if(layout.thermal_count>point_limit || compositions>point_limit/layout.thermal_count)throw std::runtime_error("Too many DOS composition and thermodynamic points");
    layout.count=compositions*layout.thermal_count;
    if(job.shock) {
        // dos_composition_point_limit has already reserved these factors.
        if(!job.shock_third_values.empty())layout.count*=job.shock_third_values.size();
        if(!job.shock_targets.empty())layout.count*=job.shock_targets.size();
    }
    return layout;
}
// Both reports use the same order as the point layout.
static std::vector<std::pair<std::string,double>> point_coordinates(const DosJob& job,const DosPoint& p) {
    std::vector<std::pair<std::string,double>> axes;
    if(p.value)axes.emplace_back(job.axis,*p.value);
    if(p.value2)axes.emplace_back(job.fuel_thermal_axis.empty()?job.axis2:job.fuel_thermal_axis,*p.value2);
    if(p.value3)axes.emplace_back(job.axis2,*p.value3);
    if(p.shock_third)axes.emplace_back(job.shock_third_axis,*p.shock_third);
    if(p.shock_target)axes.emplace_back(job.shock_final_pressure_MPa?"PS":"WS",*p.shock_target);
    return axes;
}
struct ShockInitialState {
    double pressure_MPa, volume_m3_kg;
    std::optional<double> enthalpy_kJ_kg;
};
ShockInitialState shock_initial_state(const DosJob& job,const DosPoint& point) {
    const auto coordinate=[&](const char* axis,double value) {
        if(job.axis==axis && point.value)return *point.value;
        if(job.fuel_thermal_axis==axis && point.value2)return *point.value2;
        const auto& second=job.fuel_thermal_axis.empty()?point.value2:point.value3;
        if(job.axis2==axis && second)return *second;
        if(job.shock_third_axis==axis && point.shock_third)return *point.shock_third;
        return value;
    };
    std::optional<double> h=job.enthalpy_kJ_kg;
    if(!job.composition_points.empty() && !job.components.empty())h=job.composition_points.at(point.composition_index).energy_kJ_kg;
    if(!job.shock_third_i && !job.fuel_points.empty())h=job.fuel_points.at(point.fuel_index).energy_kJ_kg.value_or(job.enthalpy_kJ_kg);
    if(h)h=coordinate("I",*h);
    return {coordinate("P",job.pressure_MPa),coordinate("V",job.volume_m3_kg),h};
}
struct DosPreparedPoint {
    std::size_t index{},composition_index{},fuel_index{};
    double first{},second{},third{},shock_target{},p{},t{},h{},v{},u{},s{};
    std::optional<ElementVector> elements;
    std::optional<ElementVector> fuel_elements;
    std::optional<double> oxidizer_fuel_ratio;
    std::string error;

    void set_coordinates(const DosJob& job,const DosPointLayout& layout,DosPoint& point) const {
        if(job.shock) {
            if(!job.shock_third_values.empty())point.shock_third=third;
            if(!job.shock_targets.empty())point.shock_target=shock_target;
            point.shock_input_error=!error.empty();
        }
        if(layout.fuel_thermal) {
            point.value=job.fuel_points[fuel_index].alpha;
            point.value2=first;
            if(layout.two_axes)point.value3=second;
        } else {
            if(!job.values.empty())point.value=first;
            if(layout.two_axes)point.value2=second;
        }
    }
};
DosPreparedPoint dos_prepare_point(const DosJob& job,const DosPointLayout& layout,std::size_t i) {
    DosPreparedPoint p;p.index=i;
    // The target varies fastest, then the third input, then the existing
    // two-axis grid within each N row or ALPHA value.
    if(job.shock) {
        if(!job.shock_targets.empty()) {
            p.shock_target=job.shock_targets[i%job.shock_targets.size()];
            i/=job.shock_targets.size();
        } else p.shock_target=job.shock_final_pressure_MPa.value_or(job.shock_velocity_m_s.value_or(0.));
        if(!job.shock_third_values.empty()) {
            p.third=job.shock_third_values[i%job.shock_third_values.size()];
            i/=job.shock_third_values.size();
        }
    }
    p.composition_index=layout.composition_varies?i/layout.thermal_count:0;
    p.fuel_index=layout.fuel_thermal?i/layout.thermal_count:i;
    const auto ti=i%layout.thermal_count;
    p.first=layout.values[layout.two_axes?ti/job.values2.size():ti];
    if(layout.two_axes)p.second=job.values2[ti%job.values2.size()];
    p.p=job.pressure_MPa;p.t=job.temperature_K;p.h=job.enthalpy_kJ_kg;p.v=job.volume_m3_kg;p.u=job.internal_energy_kJ_kg;p.s=job.entropy_kJ_kg_K;
    try {
        if(!job.composition_points.empty() && !job.composition_points[p.composition_index].error.empty())throw std::runtime_error(job.composition_points[p.composition_index].error);
        if(!job.composition_points.empty() && !job.composition_points[p.composition_index].elements)throw std::runtime_error("Missing DOS composition elements");
        p.elements=!job.composition_points.empty()?*job.composition_points[p.composition_index].elements:(job.fuel_points.empty()?job.elements:job.fuel_points[p.fuel_index].elements);
        if(!job.composition_points.empty() && job.composition_points[p.composition_index].energy_kJ_kg) {
            if(job.hp)p.h=*job.composition_points[p.composition_index].energy_kJ_kg; if(job.uv)p.u=*job.composition_points[p.composition_index].energy_kJ_kg;
        }
        if(!job.fuel_points.empty()) {
            const auto& mixture=job.fuel_points[p.fuel_index];
            p.fuel_elements=p.elements;
            p.oxidizer_fuel_ratio=mixture.oxidizer_fuel_ratio;
            if(job.hp && !job.shock_third_i && mixture.energy_kJ_kg)p.h=*mixture.energy_kJ_kg;
            if(job.uv && mixture.energy_kJ_kg)p.u=*mixture.energy_kJ_kg;
        }
        const auto apply_axis=[&](const std::string& axis,double value) {
            if(axis=="P")p.p=value;else if(axis=="T")p.t=value;else if(axis=="I")p.h=value;else if(axis=="V")p.v=value;else if(axis=="U")p.u=value;else if(axis=="S")p.s=value;
        };
        apply_axis(layout.fuel_thermal?job.fuel_thermal_axis:job.axis,p.first);
        if(layout.two_axes)apply_axis(job.axis2,p.second);
        if(job.shock) {
            if(!job.shock_third_axis.empty())apply_axis(job.shock_third_axis,p.third);
            if(!valid_shock_target(job,p.p,p.shock_target))
                throw std::runtime_error(job.shock_final_pressure_MPa ?
                    "Shock: давление PS должно превышать начальное P." : "Shock: значение WS должно быть положительным.");
        }
        // A skipped DEL does not provide missing thermodynamic data.
        // Fail affected feeds before both regular and segmented searches.
        if(nasa_with_bas_ions(job))
            for(const auto& excluded:job.exclusions)
                if(excluded.charge && !excluded.electron && dos_species_compatible(excluded.atoms,*p.elements) &&
                   inactive_del(job,excluded,true)) {
                    for(std::size_t e=0;e<element_count;++e)
                        if(excluded.atoms[e]>0 && !nasa_contains_element(e))
                            throw std::runtime_error("DEL="+excluded.source_name+
                                ". В NASA нет веществ с элементом "+std::string(element_symbols[e])+".");
                }
    } catch(const std::exception& e){p.error=e.what();}
    return p;
}

// The echo after a T-list comma may have lost a leading digit. Validate
// the entire ordered grid. Never substitute printed values into the job.
bool matches_temperature_report(const DosJob& job,std::string_view table) {
    const auto layout=dos_point_layout(job);
    const auto next=[&]() {
        auto row=table.substr(0,table.find('\n'));
        table.remove_prefix(row.size()+(row.size()<table.size()));
        if(!row.empty() && row.back()=='\r')row.remove_suffix(1);
        return row;
    };
    const auto matches=[](std::string_view field,double expected) {
        field=trim_report_line(field);
        // validate_report_padding admits a NUL in P only before the
        // decimal point. Compare the remaining fraction to the input.
        if(!field.empty() && field.front()=='\0')field.remove_prefix(1);
        if(field.empty() || field.size()>9 || !(expected>0) || !std::isfinite(expected))return false;
        double value{};
        const auto end=field.data()+field.size();
        const auto parsed=std::from_chars(field.data(),end,value);
        if(parsed.ec!=std::errc{} || parsed.ptr!=end || !(value>0) || !std::isfinite(value))return false;
        // Six significant figures without trailing zeroes, at most seven
        // places after the dot. Scientific notation fills all nine columns.
        double unit=std::max(1e-7,std::pow(10.,std::floor(std::log10(expected))-5));
        if(const auto e=field.find('e');e!=field.npos) {
            if(field.size()!=9 || (e!=5 && e!=6) || field.substr(0,2)!="0." || field[2]=='0')return false;
            unit=std::pow(10.,std::floor(std::log10(expected))+3-static_cast<int>(e));
        }
        return std::abs(value-expected)<=.5*unit+std::numeric_limits<float>::epsilon()*expected;
    };
    // A clipped final point may still start with each expected row label.
    // Require every printed field before using the grid as evidence. NUL
    // substitutions have already passed validate_report_padding.
    const auto field=[](std::string_view row,std::size_t start,std::size_t end,std::string_view label) {
        if(end>row.size() || row.substr(start,label.size())!=label)return false;
        start+=label.size();
        const auto text=trim_report_line(row.substr(start,end-start));
        if(text.empty() || text.size()>9)return false;
        if(text.front()=='\0')return true;
        double value{};
        const auto last=text.data()+text.size();
        const auto parsed=std::from_chars(text.data(),last,value);
        return parsed.ec==std::errc{} && parsed.ptr==last && std::isfinite(value);
    };
    // Older reports (EXAMPLE3, 5 and 7) use a fixed mix of Latin and
    // Cyrillic letters. Keep both spellings exact, including the unit suffix.
    const std::string_view units=job.print_technical_units ? "техн" : "СИ";
    const std::string_view spacing=job.print_technical_units ? "     " : "       ";
    // PA lists all printed sections. FOTH/DOTH also print a throat
    // when it is not already requested by KP or a ratio of one.
    std::size_t sections=job.nozzle_conditions_MPa.size();
    if(job.nozzle_ratio_kind) {
        const auto& ratios=job.nozzle_ratio_conditions;
        sections=ratios.size()+std::none_of(ratios.begin(),ratios.end(),
            [](const auto& ratio){return !ratio || *ratio==1;});
    }
    std::size_t count=0,remaining=0;
    while(!table.empty()) {
        auto title=trim_report_line(next());
        constexpr std::string_view standard="Характеристики равновесия";
        constexpr std::string_view legacy="Xapaктepиcтики paвновесия";
        if(title.substr(0,standard.size())==standard)title.remove_prefix(standard.size());
        else if(title.substr(0,legacy.size())==legacy)title.remove_prefix(legacy.size());
        else {
            if(title.substr(0,2)=="P=")return false;
            continue;
        }
        if(title.substr(0,3)!=" - " || title.substr(3,units.size())!=units)return false;
        title.remove_prefix(3+units.size());
        const bool nozzle=!title.empty();
        if(nozzle) {
            if(!remaining || title.substr(0,spacing.size())!=spacing)return false;
            title.remove_prefix(spacing.size());
            if(title!="(кp.ceчeниe)" && title!="(выx.ceчeниe)")return false;
        }
        const auto row=next();
        const auto u=next(),k=next(),gas=next(),z=next();
        if(row.size()!=77 || !field(row,0,21,"      P=") || !field(row,21,36,"T=") ||
           !field(row,36,51,"V=") || !field(row,51,66,"S=") || !field(row,66,77,"I=") ||
           u.size()!=77 || !field(u,0,21,"      U=") || !field(u,21,35,"M=") || !field(u,35,51,"Cp=") ||
           !field(u,51,64,"k=") || !field(u,64,77,"Cp\"=") ||
           k.size()!=77 || !field(k,0,21,"     k\"=") || !field(k,21,35,"A=") ||
           !field(k,35,50,"Mu=") || !field(k,50,64,"Lt=") || !field(k,64,77,"Lt\"=") ||
           gas.size()!=81 || !field(gas,0,18,"     MM=") || !field(gas,18,35,"Cp.г=") ||
           !field(gas,35,50,"k.г=") || !field(gas,50,67,"MM.г=") || !field(gas,67,81,"R.г=") ||
           !field(z,0,20,"      Z="))return false;
        if(!job.mixtures.empty()) {
            if(z.size()!=47 || !field(z,20,35,"Z1=") || !field(z,35,47,"Z2="))return false;
        } else {
            if(z.size()!=(nozzle ? 79 : 49) || !field(z,20,37,"Пл=") || !field(z,37,nozzle?53:49,"Bm="))return false;
            if(nozzle && (!field(z,53,68,"n=") || !field(z,68,79,"W=")))return false;
        }
        if(nozzle) {
            --remaining;
            continue;
        }
        if(remaining || count>=layout.count)return false;
        remaining=sections;
        const auto point=dos_prepare_point(job,layout,count++);
        if(!point.error.empty() || !matches(row.substr(23,13),point.t))return false;
        if(job.tv) {
            if(!matches(row.substr(38,13),point.v))return false;
        } else if(!matches(row.substr(8,13),point.p/(job.print_technical_units?.0980665:1.))) {
            // ASTRA converts via physical atmospheres with rounded factors.
            // Reproduce that print path only when checking technical units.
            if(!job.input_technical_units && !job.print_technical_units)return false;
            const double atm=job.input_technical_units ? (point.p/.0980665)*.967839 : point.p*9.86923;
            if(!matches(row.substr(8,13),atm*.101325*(job.print_technical_units?10.1972:1.)))return false;
        }
    }
    return count==layout.count && remaining==0;
}

}
// A manual selection must not hide missing gas fits, even if a gas
// lies entirely outside the bracket. Incomp END can extend the base.
static void validate_table_nozzle_data(const std::vector<Species>& data,const ElementVector& feed,
    const detail::FixedGases& fixed,
    const std::vector<std::string>& excluded,double lo,double hi,const CalculationBudget* budget,
    bool check_phases=false) {
    for(const auto& row:data) {
        if(budget)budget->checkpoint();
        if(!dos_species_compatible(row.atoms,feed) && !detail::is_fixed_gas(fixed,row.name))continue;
        if(std::find(excluded.begin(),excluded.end(),row.name)!=excluded.end())continue;
        if(row.condensed && check_phases)continue;
        if(row.condensed)throw std::runtime_error("Сопло: частная таблица содержит совместимый конденсат "+row.name+".");
        if(lo==hi) {
            if(!thermo_interval_at(row,lo))
                throw std::runtime_error("Сопло: в частной таблице нет данных для "+row.name+" при температуре камеры.");
        } else validate_ps_species_intervals(row,lo,hi);
    }
}


// List only the selected fits that end at the automatic floor. Do not
// extrapolate or claim that a lower outlet actually exists.
static std::string nozzle_lower_coverage(const std::vector<Species>& data,
                                         const std::vector<std::string>& names,double floor_K) {
    std::string missing;
    for(const auto& name:names) {
        const auto& row=find_species(data,name);
        if(thermo_interval_at(row,std::nextafter(floor_K,0.)))continue;
        if(!missing.empty())missing+=", ";
        missing+=name;
    }
    const auto floor=report_coordinate(floor_K)+" К";
    return missing.empty() ? " Автоматический поиск ограничен снизу температурой "+floor+"." :
        " Ниже "+floor+" нет продолжения таблиц для "+missing+". Экстраполяция не выполнялась.";
}

// Walk down from the chamber one fit at a time. Stop at the first
// discontinuity, without using it to bracket a pressure or temperature.
static double overlay_nozzle_floor(const std::vector<Species>& data,const ElementVector& feed,
    const detail::FixedGases& fixed,
    const std::vector<std::string>& excluded,double lo,double hi,const CalculationBudget* budget,
    FrozenSearch& search,std::string& fit_limit) {
    std::set<double,std::greater<double>> edges{lo};
    for(const auto& row:data) {
        budget->checkpoint();
        if((!dos_species_compatible(row.atoms,feed) && !detail::is_fixed_gas(fixed,row.name)) ||
           std::find(excluded.begin(),excluded.end(),row.name)!=excluded.end())continue;
        for(const auto& fit:row.intervals) {
            if(fit.minimum_K>lo && fit.minimum_K<=hi) {
                edges.insert(fit.minimum_K);
                edges.insert(std::nextafter(fit.minimum_K,hi));
            }
            if(fit.maximum_K>lo && fit.maximum_K<hi)
                edges.insert(std::nextafter(fit.maximum_K,hi));
        }
    }
    double covered=hi;
    for(double t:edges) {
        if(t>=covered)continue;
        try {validate_table_nozzle_data(data,feed,fixed,excluded,t,covered,budget,true);}
        catch(const CalculationCancelled&) {throw;}
        catch(const std::runtime_error& error) {
            const std::string prefix=search.incomp_overlay ? "Incomp END. " : "Сопло. ";
            if(const auto* jump=dynamic_cast<const PSFitDiscontinuity*>(&error)) {
                const char* property=jump->enthalpy ? (jump->entropy ? "энтальпии и энтропии" : "энтальпии") : "энтропии";
                fit_limit=prefix+"У "+jump->species+" при "+report_coordinate(jump->temperature_K)+
                          " К скачок "+property+". Поиск через этот стык остановлен.";
                if(covered==hi)throw std::runtime_error(fit_limit);
            }
            if(covered==hi)throw;
            search.warn(prefix+"Равновесие ниже "+report_coordinate(covered)+" К не проверено. "+error.what());
            search.equilibrium_floor_K=covered;
            return covered;
        }
        covered=t;
    }
    return lo;
}

static bool gas_only_feed(const std::vector<Species>& catalog,const ElementVector& feed,const CalculationBudget& budget) {
    return std::none_of(catalog.begin(),catalog.end(),[&](const auto& row) {
        budget.checkpoint();
        return row.condensed && dos_species_compatible(row.atoms,feed);
    });
}

static bool numeric_pa_outlet(const DosJob& job) {
    return !job.hp && !job.frozen_nozzle && !job.nozzle_ratio_kind &&
           (!job.nozzle_conditions_MPa.empty() || !job.nozzle_exit_pressures_MPa.empty()) &&
           std::all_of(job.nozzle_conditions_MPa.begin(),job.nozzle_conditions_MPa.end(),[](const auto& p){return bool(p);});
}

static bool explicit_pa_outlet(const DosJob& job,const DosOptions& opts) {
    return opts.temperature_bounds_explicit && numeric_pa_outlet(job);
}

static const char* invalid_outlet(bool ratio) {
    return ratio ? "FOTH и DOTH должны быть не меньше единицы." :
                   "Давление выхода PA должно быть положительным и ниже давления этой камеры.";
}

// Keep the original positions for diagnostics. Frex emits a single throat
// ahead of its exits even when KP or a unit ratio was requested repeatedly.
static std::vector<std::optional<double>> select_outlets(
        DosPoint& point,const std::vector<std::optional<double>>& requested,
        double chamber_Pa,bool ratio,bool frozen_throat,bool& invalid) {
    std::vector<std::optional<double>> accepted;
    std::vector<std::optional<std::size_t>> positions;
    std::size_t next=frozen_throat ? 1 : 0;
    bool skipped_zero=false;
    for(const auto& value:requested) {
        if(value && (ratio ? *value<1 : !valid_exit_pressure(*value,chamber_Pa))) {
            if(*value==0)skipped_zero=true;
            else invalid=true;
            positions.push_back(std::nullopt);
            continue;
        }
        accepted.push_back(value);
        const bool throat=!value || (ratio && *value==1);
        positions.push_back(frozen_throat && throat ? 0 : next++);
    }
    if(accepted.size()!=requested.size()) {
        point.nozzle_condition_requests=requested;
        point.nozzle_section_indices=std::move(positions);
        if(skipped_zero)point.warnings.push_back("Сопло. Нулевые значения в списке сечений пропущены.");
        if(accepted.empty())throw std::runtime_error(invalid_outlet(ratio));
    }
    return accepted;
}

// Match the solver's numeric targets back to the original input. KP is
// not a target. Frex also shares its implicit throat with every unit ratio.
static void record_area_gaps(DosPoint& point,const DosJob& job,const std::vector<NozzleAreaGap>& gaps,
                             const std::optional<std::vector<NozzleAreaGap>>& trial,double max_K,const std::string& phase_limit) {
    if(gaps.empty())return;
    const auto& requested=job.nozzle_ratio_conditions;
    const bool frozen=job.frozen_nozzle;
    const std::string kind=*job.nozzle_ratio_kind==DosNozzleRatioKind::diameter ? "DOTH" : "FOTH";
    point.nozzle_condition_requests=requested;
    point.nozzle_section_indices.assign(requested.size(),std::nullopt);
    point.nozzle_condition_errors.resize(requested.size());
    std::size_t target=0,next=frozen ? 1 : 0;
    bool any=false;
    for(std::size_t i=0;i<requested.size();++i) {
        const auto ratio=requested[i];
        if(ratio && *ratio<1)continue;
        if(!ratio || (frozen && *ratio==1)) {
            point.nozzle_section_indices[i]=frozen ? 0 : next++;
            any=true;
            continue;
        }
        const auto index=target++;
        const auto matches=[&](const auto& issue){return issue.target_index==index;};
        const auto issue=std::find_if(gaps.begin(),gaps.end(),matches);
        if(issue==gaps.end()) {
            point.nozzle_section_indices[i]=next++;
            any=true;
            continue;
        }
        auto& error=point.nozzle_condition_errors[i];
        if(issue->phase_limited || issue->resolution_limited) {
            error=issue->cause;
            continue;
        }
        error=issue->temperature_limited ? "Заданное отношение не достигнуто до нижней границы температуры." :
                                         "Заданное отношение не достигнуто в проверенном диапазоне давлений.";
        if(!phase_limit.empty())error+=" "+phase_limit;
        if(issue->temperature_limited && trial && std::none_of(trial->begin(),trial->end(),matches)) {
            const auto hint="Для этого сечения проверен диапазон 200–"+report_coordinate(max_K)+" К. Задайте его вручную.";
            error+=" "+hint;
            point.warnings.push_back(kind+"="+report_coordinate(*ratio)+". "+hint);
        }
    }
    point.error=kind+". Не все заданные сечения достижимы в пределах поиска.";
    if(!any)throw std::runtime_error(phase_limit.empty() || gaps.front().phase_limited || gaps.front().resolution_limited ? gaps.front().cause : phase_limit+" "+gaps.front().cause);
}

// A colder solid/liquid transition cannot invalidate an outlet reached
// entirely on the warm side. Check complete candidate sets, including
// the two sides of a shared endpoint, never just the chamber products.
static double condensed_section_floor(double low,double chamber,
        const std::function<void(double,double)>& check,const std::vector<Species>& selection,
        const ElementVector& feed,const std::vector<std::string>& excluded,
        std::string& limit,const CalculationBudget& budget) {
    try {check(low,chamber);return low;}
    catch(const PartialCoverageError& error) {
        const auto covered=[&](double t,double edge) {
            if(t>=chamber)return false;
            budget.checkpoint();
            try {check(t,chamber);}
            catch(const PartialCoverageError&) {return false;}
            // Report the physical table edge even if the first usable
            // temperature is its floating-point successor.
            const double cold=std::nextafter(edge,0.),hot=std::nextafter(edge,chamber);
            std::string phases;
            for(const auto& row:selection) {
                budget.checkpoint();
                if(!row.condensed || row.synthetic || !dos_species_compatible(row.atoms,feed) ||
                   std::find(excluded.begin(),excluded.end(),row.name)!=excluded.end())continue;
                if(bool(thermo_interval_at(row,cold))==bool(thermo_interval_at(row,hot)))continue;
                if(!phases.empty())phases+=", ";
                phases+=row.name;
            }
            limit="При "+report_coordinate(edge)+" К меняется "+
                  (phases.empty() ? "доступный набор веществ." : "набор доступных фаз ("+phases+").")+
                  " Проверен только участок со стороны камеры.";
            return true;
        };
        // At an inclusive upper limit a colder competing phase may
        // still be present, so also try the next representable T.
        if(covered(std::nextafter(low,chamber),low))return std::nextafter(low,chamber);
        for(double edge:error.interior_K) {
            if(covered(edge,edge))return edge;
            const double above=std::nextafter(edge,chamber);
            if(covered(above,edge))return above;
        }
        throw;
    }
}

// Check equilibrium at each new condensate table, keeping all previously
// available phases. A change of gases or a phase replacement still limits
// the usable range to the chamber side.
static std::string nozzle_table_edges(FrozenSearch& search,Request inlet,const Result& chamber,
        const FrozenSearch::Selection& select,const PartialCoverageError& error,double low,
        const std::vector<Species>& data) {
    auto edges=error.interior_K;
    edges.insert(edges.begin(),low);
    double high=chamber.temperature_K;
    for(auto it=edges.rbegin();it!=edges.rend();++it) {
        inlet.budget->checkpoint();
        const double t=*it;
        const std::set<std::string> previous(inlet.candidates.begin(),inlet.candidates.end());
        const auto all=select(t,t);
        const std::set<std::string> next(all.begin(),all.end());
        if(next==previous)continue;
        if(!std::includes(next.begin(),next.end(),previous.begin(),previous.end()))break;
        for(const auto& name:next)
            if(!previous.count(name) && !find_species(data,name).condensed)return {};
        const auto warm=select(std::nextafter(t,high),high);
        if(std::set<std::string>(warm.begin(),warm.end())!=previous)break;
        // A shared endpoint of two modifications is not a new,
        // continuously available phase on the colder side.
        if(t>low) {
            const double below=std::nextafter(t,0.);
            const auto cold=select(below,below);
            if(std::set<std::string>(cold.begin(),cold.end())!=next)break;
        }
        auto edge=nozzle_phase_edge(inlet,chamber,t,all,data);
        if(!edge)break;
        const auto label="На границе таблицы "+edge->phases+" при "+report_coordinate(t)+" К ";
        if(edge->new_phase_active)return label+"количество конденсата ненулевое. Путь ниже границы не подтверждён.";
        search.warn(label+"количество конденсата равно нулю. Проверено сохранение остальных количеств и свойств смеси. Ниже границы фаза учитывается по доступным данным.");
        search.cooling_edges.push_back(std::move(*edge));
        inlet.candidates=all;
        high=t;
    }
    return {};
}

// PA has no implicit throat in equilibrium mode. Map a known failed
// section back to its original position, keeping earlier results and
// the order of subsequent requests (including repeated pressures).
static void record_pa_gap(DosPoint& point,const std::vector<std::optional<double>>& requested,
                          const std::string& reason) {
    if(point.nozzle_section_indices.empty()) {
        point.nozzle_condition_requests=requested;
        for(std::size_t i=0;i<requested.size();++i)point.nozzle_section_indices.push_back(i);
    }
    point.nozzle_condition_errors.resize(requested.size());
    const auto next=point.nozzle_sections.size();
    auto& indices=point.nozzle_section_indices;
    const auto gap=std::find(indices.begin(),indices.end(),next);
    if(gap==indices.end())throw std::runtime_error("PA. Не найден номер сечения.");
    point.nozzle_condition_errors[gap-indices.begin()]=reason;
    gap->reset();
    for(auto it=std::next(gap);it!=indices.end();++it)if(*it)--**it;
    point.error=reason;
}

// Match only final PA requests, never pressure probes used to find the
// throat or Tfr. The shared Frex throat always precedes successful exits.
static void record_frozen_pressure_errors(DosPoint& point,const std::vector<std::optional<double>>& requested,
                                          const FrozenPressureErrors& errors,double chamber_Pa,
                                          bool has_throat,std::size_t calculated) {
    if(errors.empty())return;
    point.nozzle_condition_requests=requested;
    point.nozzle_section_indices.assign(requested.size(),std::nullopt);
    point.nozzle_condition_errors.resize(requested.size());
    std::size_t next=has_throat ? 1 : 0;
    for(std::size_t i=0;i<requested.size();++i) {
        const auto pressure=requested[i];
        if(!pressure) {point.nozzle_section_indices[i]=0;continue;}
        if(!valid_exit_pressure(*pressure,chamber_Pa))continue;
        const auto error=errors.find(*pressure*1e6);
        if(error==errors.end())point.nozzle_section_indices[i]=next++;
        else point.nozzle_condition_errors[i]=error->second;
    }
    if(next!=calculated)throw std::runtime_error("Frex: inconsistent outlet count");
    if(!next)throw std::runtime_error(errors.begin()->second);
    point.error="Frex. Для части давлений PA выход не найден в пределах проверенных данных.";
}

// A failed temperature band can hide another chamber state. Preserve the
// verified root and the exact diagnostic for each incomplete band.
template<class ChamberRequest>
static auto nozzle_chamber_segments(DosPoint& point,bool frozen,const ChamberRequest& request,
        const std::vector<Species>& data,const FrozenSearch::Selection& select={}) {
    FrozenSearch search{point.warnings};
    if(!frozen)search.mode_label="Сопло";
    const auto warnings=point.warnings.size();
    auto result=search.chamber(request,data,select);
    if(point.warnings.size()!=warnings)point.partial_nozzle=true;
    return result;
}

static const Result* dos_chamber_state(const DosPoint& point) {
    if(point.uv_result)return &point.uv_result->tv_result;
    if(point.vs_result)return &point.vs_result->tv_result;
    if(point.ps_result)return &point.ps_result->tp_result;
    if(point.output && point.output->snapshot) {
        const auto* single=std::get_if<SingleSnapshot>(&point.output->snapshot->result);
        if(single && single->hp_result)return &single->hp_result->tp_result;
        if(single && single->tp_result)return &*single->tp_result;
    }
    return nullptr;
}

// Keep the large nozzle-specific temporaries off execute_dos's stack frame.
// This also keeps ordinary TP/HP calls within the default Windows stack.
#if defined(_MSC_VER)
__declspec(noinline)
#elif defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
static void exclude_candidates(std::vector<std::string>& names,const std::vector<std::string>& removed,
                               bool has_fixed_phases=false) {
    names.erase(std::remove_if(names.begin(),names.end(),[&](const std::string& name){
        return std::find(removed.begin(),removed.end(),name)!=removed.end();
    }),names.end());
    if(names.empty() && has_fixed_phases)throw std::runtime_error("No free candidate species after FIX and DEL");
    if(names.empty())throw std::runtime_error("DEL excludes all available candidate species");
}

static void execute_dos_nozzle(DosPoint& point,const DosJob& job,const DosOptions& opts,double chamber_volume,bool cold_chamber,bool gas_traces,bool unchanged_gases,bool nosol_from_nasa,const std::vector<Species>& data,DosResult& result,
    const ElementVector& point_elements,const ElementVector& free_elements,const std::vector<Species>& selection,bool automatic,bool split_chamber,
    bool has_tfr,bool has_throat,bool has_ratio,const std::vector<std::optional<double>>& requested_pressures,
    const CalculationBudget* active_budget,const std::vector<std::string>& excluded) {
                const auto* single=point.output && point.output->snapshot ? std::get_if<SingleSnapshot>(&point.output->snapshot->result) : nullptr;
                const auto* solved=dos_chamber_state(point);
                if(!solved || (job.hp && (!single || !single->hp_result)))
                    throw std::runtime_error("Сопло: состояние камеры недоступно");
                const auto& chamber=*solved;
                bool invalid_condition=false;
                const auto accepted=select_outlets(point,has_ratio ? job.nozzle_ratio_conditions : requested_pressures,
                    chamber.pressure_Pa,has_ratio,job.frozen_nozzle && has_throat,invalid_condition);
                const auto& nozzle_conditions=has_ratio ? requested_pressures : accepted;
                const auto& ratio_conditions=has_ratio ? accepted : job.nozzle_ratio_conditions;
                const bool condensed_chamber=std::any_of(chamber.amounts.begin(),chamber.amounts.end(),[](const auto& a){return a.condensed && a.moles>0;});
                const bool table_nozzle=astra_table_nozzle(job);
                const bool nasa_path=&data==&nasa_species() && !table_nozzle && !job.frozen_nozzle && !has_tfr;
                const bool nasa_inverse_path=nasa_path && automatic && (split_chamber || (job.hp && condensed_chamber));
                // Keep the full set of possible condensates in a gas inlet.
                // A zero amount there says nothing about a colder section.
                const bool condensation_path=nasa_path && automatic && !condensed_chamber &&
                    std::any_of(chamber.amounts.begin(),chamber.amounts.end(),[](const auto& a){return a.condensed;});
                bool condensed_areas=(condensed_chamber || condensation_path) && has_ratio && !job.frozen_nozzle;
                if(condensed_chamber && job.frozen_nozzle &&
                   std::none_of(chamber.amounts.begin(),chamber.amounts.end(),[](const auto& a){return !a.condensed && a.moles>0;}))
                    throw std::runtime_error("Frex не может рассчитать истечение, в камере нет газа");
                Request inlet{chamber.temperature_K,chamber.pressure_Pa,point_elements,point.candidates,chamber.ionized};
                inlet.fixed_species=point.fixed_species.empty()?result.fixed_species:point.fixed_species;
                detail::verify_flow_fixed(inlet.fixed_species,chamber);
                inlet.budget=active_budget;
                inlet.allow_negligible_traces=gas_traces;
                if(job.tv || job.uv || job.vs || job.ps) {
                    verify_condensed_nozzle_equilibrium(chamber,inlet,data,active_budget);
                    if(!job.ps && (!(chamber_volume>0) || !std::isfinite(chamber_volume) ||
                       std::abs(chamber.properties.ideal_gas_volume_m3/chamber_volume-1)>1e-9))
                        throw std::runtime_error("Сопло: объём газа не соответствует заданному объёму камеры.");
                }
                const bool check_path=automatic && job.frozen_nozzle && &data==&nasa_species();
                const bool cold_side=check_path && condensed_chamber && (has_throat || has_tfr) &&
                                     select_frozen_cooling_phases(inlet,chamber,data);
                const auto select_interval=[&](double minimum_K,double maximum_K) {
                    if(inlet.candidates.empty() && !inlet.fixed_species.empty())return std::vector<std::string>{};
                    auto interval_candidates=inlet.ionized ? automatic_ion_candidates(free_elements,minimum_K,maximum_K,selection,excluded,active_budget,&data,inlet.fixed_species)
                                                         : automatic_candidates(free_elements,minimum_K,maximum_K,false,selection,active_budget);
                    exclude_candidates(interval_candidates,excluded);
                    return interval_candidates;
                };
                const auto check_candidates=[&](double minimum_K,double maximum_K) {
                    const auto interval_candidates=select_interval(minimum_K,maximum_K);
                    if(std::set<std::string>(interval_candidates.begin(),interval_candidates.end())!=std::set<std::string>(inlet.candidates.begin(),inlet.candidates.end()))
                        throw std::runtime_error("Сопло: набор веществ камеры не покрывает весь интервал температур");
                };
                const auto products=detail::flow_products(inlet.candidates,inlet.fixed_species,data);
                double nozzle_minimum=cold_chamber ? 300 : opts.t_min;
                // The expanding equilibrium path cannot be hotter than
                // the inlet. An unrelated fit above it must not block END.
                const bool hot_chamber=!job.hp && !opts.temperature_bounds_explicit &&
                    opts.t_max==DosOptions{}.t_max && chamber.temperature_K>opts.t_max;
                // Private gas tables must still cover the whole path up to
                // the known chamber, even when only the outlet is bounded.
                // NoSol clears the input flag during transformation. Only
                // opt in its verified C(L) model for numeric PA.
                const auto active_phase=[&](const char* name) {
                    return std::any_of(chamber.amounts.begin(),chamber.amounts.end(),[&](const auto& a) {
                        return a.condensed && a.name==name && a.moles>0;
                    });
                };
                const bool liquid_carbon=nosol_from_nasa && active_phase("C(L)");
                const bool clipped_phase=nasa_path && !has_ratio && condensed_chamber && automatic &&
                    !opts.temperature_bounds_explicit && !job.hp &&
                    std::any_of(chamber.amounts.begin(),chamber.amounts.end(),[&](const auto& a) {
                        return a.condensed && a.moles>0 && !thermo_interval_at(find_species(data,a.name),opts.t_min);
                    });
                const bool saturated=(job.tv || job.uv || job.vs) && &data==&nasa_species() &&
                    !table_nozzle && inlet.fixed_species.empty() && (active_phase("Na(L)") || active_phase("K(L)")) &&
                    std::count_if(point_elements.begin(),point_elements.end(),[](double x){return x>0;})==1;
                // Graphite can be present while a second condensate is
                // inactive. Its table edge or the gas dimer's join at
                // 1000 K must not hide a warmer pressure outlet.
                const bool mixed_graphite=nasa_path && automatic && !has_ratio && active_phase("C(gr)") &&
                    std::any_of(chamber.amounts.begin(),chamber.amounts.end(),[](const auto& a) {
                        return (a.condensed && a.name!="C(gr)") || a.name=="Na2" || a.name=="K2";
                    });
                bool segmented_pa=nasa_path && !has_ratio &&
                    (saturated || condensation_path || clipped_phase || mixed_graphite || (condensed_chamber &&
                     (nasa_inverse_path ||
                      (has_throat && (!inlet.fixed_species.empty() || active_phase("C(gr)"))) ||
                      (automatic && point_elements[*element_index("Ar")]>0 &&
                       (active_phase("Na(L)") || active_phase("Mg(L)") ||
                        active_phase("Al2O3(a)") || active_phase("Al2O3(L)"))))));
                const bool nosol_retry=nosol_from_nasa && job.hp && !job.ionized && condensed_chamber &&
                                       !job.frozen_nozzle && !has_ratio && !table_nozzle;
                const auto verify_retry=[&](const NozzleResult& section) {
                    verify_nosol_nozzle_path(inlet,section,data);
                    if(!point.partial_nozzle)
                        point.warnings.push_back("Частичный результат NoSol при P,I. После singular повторён расчёт P,T на тех же веществах. Балансы и фазы проверены в отдельных точках пути. Объём учитывает только газ. Возможны отличия от DOSBox.");
                    point.partial_nozzle=true;
                };
                const bool condensed_outlet=condensed_chamber && numeric_pa_outlet(job) &&
                    (&data==&nasa_species() || liquid_carbon) && !table_nozzle;
                const bool carbon_retry=condensed_outlet && (liquid_carbon || active_phase("C(gr)")) &&
                    !opts.temperature_bounds_explicit && opts.t_min==DosOptions{}.t_min &&
                    opts.t_max==DosOptions{}.t_max && chamber.temperature_K>300;
                const bool outlet_only=explicit_pa_outlet(job,opts) && (!condensed_chamber || condensed_outlet);
                // A manual bracket can include a NASA gas join above the
                // chamber. It cannot affect the cooling path or the throat.
                // Keep the original bounds for determining the chamber itself.
                const bool unused_hot_join=unchanged_gases && automatic && !table_nozzle &&
                    chamber.temperature_K<6000 && opts.t_max>=6000 &&
                    std::none_of(chamber.amounts.begin(),chamber.amounts.end(),[](const auto& a){return a.condensed;});
                // Check private tables up to this chamber, independently of
                // other temperatures in the series and any hotter search bound.
                const double nozzle_maximum=(nasa_inverse_path || hot_chamber || outlet_only || condensed_outlet ||
                                             unused_hot_join) ? chamber.temperature_K :
                    table_nozzle ? std::min(opts.t_max,chamber.temperature_K) : opts.t_max;
                if(hot_chamber)point.warnings.push_back("Сопло. Верхняя граница поиска поднята с 4000 К до температуры камеры "+
                                                        std::to_string(chamber.temperature_K)+" К.");
                if(outlet_only && !job.ps && !job.uv && !job.vs)
                    point.warnings.push_back("PA. Заданные границы температуры относятся к выходу. Путь до камеры проверяется отдельно.");
                FrozenSearch search{point.warnings};
                search.incomp_overlay=job.astra_overlay_database;
                if(condensed_areas)search.mode_label="FOTH/DOTH";
                if(segmented_pa)search.mode_label="PA";
                search.narrow_phase_brackets=segmented_pa || condensed_areas;
                search.allow_condensation=condensation_path;
                const bool pure_vapor=(condensation_path || (check_path && !condensed_chamber && (has_throat || has_tfr))) &&
                    !table_nozzle && inlet.fixed_species.empty() &&
                    std::count_if(point_elements.begin(),point_elements.end(),[](double x){return x>0;})==1 &&
                    std::any_of(chamber.amounts.begin(),chamber.amounts.end(),[](const auto& a) {
                        return a.condensed && (a.name=="Na(L)" || a.name=="K(L)") && a.moles==0 && !a.trace;
                    });
                if(pure_vapor) {
                    search.allow_condensation=true;
                    search.saturation.chamber=&chamber;
                    point.partial_nozzle=true;
                    search.warn("Сопло. При расширении пара Na или K учитывается возможная конденсация. Объём учитывает только газ.");
                }
                if(saturated) {
                    search.saturation.chamber=&chamber;
                    point.partial_nozzle=true;
                    search.warn("Сопло. В камере жидкость и насыщенный пар. Сохранены количества из расчёта по объёму. На равновесном участке проверяются баланс энтропии и состав фаз. Объём учитывает только газ.");
                }
                const bool overlay_path=job.astra_overlay_database &&
                    (automatic || gas_only_feed(selection,free_elements,*active_budget));
                if(overlay_path && (job.hp || job.uv || job.vs || job.ps))
                    validate_table_nozzle_data(data,free_elements,inlet.fixed_species,excluded,
                                               chamber.temperature_K,chamber.temperature_K,active_budget,true);
                if(overlay_path && condensed_chamber)
                    throw std::runtime_error("Сопло Incomp END. В камере образуется конденсат.");
                // An equilibrium pressure probe can be colder than every
                // requested exit. Solve for a provisional gas path and
                // reselect all phases along each section before publishing it.
                const bool check_overlay=overlay_path && automatic && !job.frozen_nozzle &&
                    !gas_only_feed(selection,free_elements,*active_budget);
                if(check_overlay) {
                    auto& names=inlet.candidates;
                    names.erase(std::remove_if(names.begin(),names.end(),[&](const auto& name){
                        return find_species(data,name).condensed;
                    }),names.end());
                    search.mode_label="Сопло Incomp END";
                }
                // A failed stability check is local to this path. Keep both
                // the original cause and the other requested sections.
                const auto verify_overlay_path=[&](FrozenSearch& scan,const NozzleRequest& request,
                                                   const NozzleResult& state,bool throat) {
                    try {
                        scan.check_gas_path(request,state,data,select_interval,false,throat);
                    } catch(const FrozenPathCondensate& e) {
                        throw NozzlePhaseLimit(e.what());
                    } catch(const TPPhaseSearchError& e) {
                        if(e.kind!=TPPhaseSearchError::Kind::condensed_stability)throw;
                        throw NozzlePhaseLimit(std::string("Сопло Incomp END. Устойчивость фаз на пути к сечению не подтверждена. ")+e.what());
                    }
                };
                const bool split_nasa_6000=!job.frozen_nozzle && !table_nozzle && !condensed_chamber &&
                    nozzle_nasa_6000_join(inlet,data,nozzle_minimum,nozzle_maximum);
                std::string fit_limit;
                const bool default_range=!opts.temperature_bounds_explicit && opts.t_min==DosOptions{}.t_min &&
                                         opts.t_max==DosOptions{}.t_max && (unchanged_gases || table_nozzle);
                // The equilibrium path can stop above a gas fit jump. Include
                // the automatic cold retry when Tfr is below the standard
                // range or above the chamber. Frozen fits are checked separately.
                const bool cold_tfr=has_tfr && !opts.temperature_bounds_explicit &&
                    nozzle_minimum==1000 && (*job.freeze_temperature_K<nozzle_minimum ||
                                            *job.freeze_temperature_K>chamber.temperature_K) &&
                    std::any_of(chamber.amounts.begin(),chamber.amounts.end(),
                                [](const auto& a){return a.condensed;});
                // The first throat scan can miss a peak just above 1000 K.
                // For an active alkali dimer, check the cold retry interval
                // before discarding the warm side of a gas fit jump. A fit
                // limit triggers pressure refinement on the continuous side.
                const bool cold_throat=default_range && has_throat && !has_tfr && nozzle_minimum==1000 &&
                    std::any_of(products.begin(),products.end(),[](const auto& name) {return name=="Na2" || name=="K2";});
                const bool frozen_gas_path=check_path && !condensed_chamber && !pure_vapor &&
                    (has_throat || (has_tfr && *job.freeze_temperature_K!=chamber.temperature_K)) &&
                    (opts.temperature_bounds_explicit || cold_tfr || cold_throat) && nozzle_minimum<chamber.temperature_K;
                if((hot_chamber && !table_nozzle && !condensed_chamber && !split_nasa_6000) || frozen_gas_path) {
                    // A join below the requested exit cannot invalidate the
                    // continuous, hotter part of the expansion. Restrict
                    // the check to the gases selected for this chamber.
                    std::vector<Species> gases;
                    for(const auto& name:products) {
                        active_budget->checkpoint();
                        const auto& row=find_species(data,name);
                        if(!row.condensed)gases.push_back(row);
                    }
                    const double cold_limit=overlay_nozzle_floor(gases,free_elements,inlet.fixed_species,{},
                        frozen_gas_path && (cold_tfr || cold_throat) ? 300. : nozzle_minimum,
                        std::min(nozzle_maximum,chamber.temperature_K),active_budget,search,fit_limit);
                    nozzle_minimum=std::max(nozzle_minimum,cold_limit);
                    if(frozen_gas_path && search.equilibrium_floor_K)point.partial_nozzle=true;
                } else if(overlay_path && nozzle_minimum<nozzle_maximum) {
                    nozzle_minimum=overlay_nozzle_floor(data,free_elements,inlet.fixed_species,excluded,
                                                        nozzle_minimum,nozzle_maximum,active_budget,search,fit_limit);
                } else if(table_nozzle && !job.hp) {
                    const double upper=job.frozen_nozzle && !has_tfr && !has_throat ? chamber.temperature_K : nozzle_maximum;
                    if(nozzle_minimum<=upper)
                        validate_table_nozzle_data(data,free_elements,inlet.fixed_species,excluded,nozzle_minimum,upper,active_budget);
                }
            try {
                std::string barrier;
                if(automatic && (!job.hp || nasa_inverse_path) && !check_path && !check_overlay && nozzle_minimum<chamber.temperature_K &&
                   (nasa_path || (!condensed_areas && !segmented_pa))) {
                    try {check_candidates(nozzle_minimum,chamber.temperature_K);}
                    catch(const PartialCoverageError& error) {
                        if(!nasa_path)throw;
                        barrier=nozzle_table_edges(search,inlet,chamber,select_interval,error,nozzle_minimum,data);
                        if(!condensed_areas && !segmented_pa && search.cooling_edges.empty() && barrier.empty())throw;
                        condensed_areas=has_ratio;
                        segmented_pa=!has_ratio;
                        search.allow_condensation=!condensed_chamber;
                        search.narrow_phase_brackets=true;
                        search.mode_label=has_ratio ? "FOTH/DOTH" : "PA";
                    }
                }
                const auto check_section=[&](double low,double high) {
                    const auto* edge=search.edge_at(low);
                    if(!edge) {
                        check_candidates(low,high);
                        return;
                    }
                    // Warmer intervals have already been checked up to the chamber.
                    const auto cold=select_interval(low,edge->state.temperature_K);
                    if(std::set<std::string>(cold.begin(),cold.end())!=
                       std::set<std::string>(edge->candidates.begin(),edge->candidates.end()))
                        throw NozzlePhaseLimit("Сопло. На холодном участке меняется набор доступных веществ.");
                };
                FrozenPressureErrors pressure_errors;
                FrozenFlowOptions frozen_options{condensed_chamber || pure_vapor,default_range,&search};
                if(job.frozen_nozzle && (job.astra_overlay_database || saturated) && !has_ratio && nozzle_conditions.size()>1)
                    frozen_options.pressure_errors=&pressure_errors;
                const auto check_lower_bound=[&](double lower_K) {
                    active_budget->checkpoint();
                    if(table_nozzle)
                        validate_table_nozzle_data(data,free_elements,inlet.fixed_species,excluded,lower_K,nozzle_maximum,active_budget,overlay_path);
                    // solve_areas checks the continuous part of the catalog
                    // connected to this chamber, including the fixed gases.
                    // validate_table_nozzle_data covered every compatible
                    // gas above. A condensate need only cover its own band.
                    if(condensed_areas || check_overlay)return;
                    if(automatic)check_candidates(lower_K,job.hp && !overlay_path && !nasa_inverse_path ? opts.t_max : chamber.temperature_K);
                    for(const auto& name:products) {
                        active_budget->checkpoint();
                        const auto& row=find_species(data,name);
                        if(split_nasa_6000 && lower_K<6000) {
                            validate_ps_species_intervals(row,lower_K,std::nextafter(6000.,0.));
                            validate_ps_species_intervals(row,6000.,nozzle_maximum);
                        } else validate_ps_species_intervals(row,lower_K,nozzle_maximum);
                    }
                };
                // A colder equilibrium retry must stay on the same continuous
                // fits as the chamber. A 200 K suggestion still needs the
                // entire requested interval to pass check_lower_bound.
                const auto retry_floor=[&] {
                    if(!overlay_path)return 300.;
                    return overlay_nozzle_floor(data,free_elements,inlet.fixed_species,excluded,
                                                300.,nozzle_maximum,active_budget,search,fit_limit);
                };
                const auto floor_label=[](double minimum_K) {
                    std::ostringstream text;
                    text<<std::setprecision(15)<<minimum_K<<" К";
                    return text.str();
                };
                bool checked_gas_path=false;
                const bool sequential=!job.frozen_nozzle && !has_tfr && !has_ratio;
                std::vector<DosNozzleSection> sections;sections.reserve(accepted.size());
                std::optional<NozzleThroatResult> throat;
                const auto append_throat=[&](std::optional<NozzleAreaResult> ratio={}) {
                    sections.push_back({throat->state,throat->sound_speed_m_s,throat->search_pressure_bracket_Pa,
                                        throat->warnings,std::move(ratio)});
                    sections.back().sound_limits=throat->sound_limits;
                };
                std::vector<NozzleAreaGap> area_gaps;
                std::string phase_limit;
                if(frozen_gas_path && has_tfr && search.equilibrium_floor_K &&
                   (*job.freeze_temperature_K<search.equilibrium_floor_K || *job.freeze_temperature_K>chamber.temperature_K))
                    phase_limit=fit_limit;
                if(!phase_limit.empty() && !has_ratio && nozzle_conditions.size()>1) {
                    frozen_options.pressure_errors=&pressure_errors;
                    frozen_options.equilibrium_fit_limit=phase_limit;
                }
                std::optional<std::vector<NozzleAreaGap>> manual_gaps;
                const auto temperature_limited=[&] {
                    return std::any_of(area_gaps.begin(),area_gaps.end(),[](const auto& gap){return gap.temperature_limited;});
                };
                // A manual-range probe can justify a hint for an individual
                // section. Never publish its throat or exits in the main run.
                const auto check_manual_range=[&](auto probe) {
                    if(!default_range || chamber.temperature_K<=200 || !temperature_limited())return;
                    active_budget->checkpoint();
                    try {
                        check_lower_bound(200.);
                        std::vector<NozzleAreaGap> gaps;
                        probe(gaps);
                        active_budget->checkpoint();
                        manual_gaps=std::move(gaps);
                    } catch(const CalculationCancelled&) {throw;}
                      catch(const std::runtime_error&) {active_budget->checkpoint();}
                };
                // A gaseous chamber can still have liquid in a cold P,S
                // probe. Use the same segmented search for the equilibrium
                // reference throat used by Tfr, retaining the gas path checks.
                const bool tfr_phase_search=check_path && has_tfr && has_throat &&
                    !condensed_chamber && !pure_vapor &&
                    std::any_of(chamber.amounts.begin(),chamber.amounts.end(),
                                [](const auto& a){return a.condensed;});
                if(tfr_phase_search) {
                    search.allow_condensation=true;
                    search.narrow_phase_brackets=true;
                    point.partial_nozzle=true;
                    search.warn("Frex с Tfr. Равновесное горло проверено по участкам с учётом возможной конденсации. Проверены отдельные состояния пути. Если замораживание происходит до горла, его положение оценено по энтальпии.");
                }
                const auto frozen_sections=[&](auto calculate) {
                    NozzleRequest request{inlet,0,opts.t_min,nozzle_maximum,1.0,active_budget};
                    auto options=frozen_options;
                    if(has_ratio)options.area_gaps=&area_gaps;
                    auto answer=calculate(request,options);
                    check_manual_range([&](auto& gaps) {
                        if(job.hp) {
                            auto hp=single->request.hp_request;
                            hp.minimum_K=200;
                            hp.budget=active_budget;
                            request.chamber.temperature_K=solve_hp(hp,data).tp_result.temperature_K;
                        }
                        request.minimum_K=200;
                        std::vector<std::string> trial_warnings;
                        FrozenSearch trial{trial_warnings};
                        trial.incomp_overlay=search.incomp_overlay;
                        trial.saturation=search.saturation;
                        trial.allow_condensation=pure_vapor || tfr_phase_search;
                        trial.narrow_phase_brackets=tfr_phase_search;
                        (void)calculate(request,FrozenFlowOptions{condensed_chamber || pure_vapor,false,&trial,&gaps});
                    });
                    return answer;
                };
                if(has_tfr && has_throat) {
                    std::vector<FrozenThroatTarget> targets;
                    if(has_ratio) {
                        for(const auto& ratio:ratio_conditions)if(ratio && *ratio!=1) {
                            const double area=job.nozzle_ratio_kind==DosNozzleRatioKind::diameter?*ratio * *ratio:*ratio;
                            targets.push_back({FrozenThroatTargetKind::area_ratio,area});
                        }
                    } else for(const auto& pressure:nozzle_conditions)if(pressure)
                        targets.push_back({FrozenThroatTargetKind::pressure_Pa,*pressure*1e6});
                    auto calculated=frozen_sections([&](const NozzleRequest& q,FrozenFlowOptions options) {
                        return solve_nozzle_frozen_tfr_critical(q,*job.freeze_temperature_K,targets,data,options);
                    });
                    DosFreezeTemperatureInfo info;
                    if(calculated.freeze_point) {
                        info.pressure_Pa=calculated.freeze_point->state.pressure_Pa;
                        info.temperature_K=calculated.freeze_point->state.temperature_K;
                        info.entropy_residual_J_per_K=calculated.freeze_point->entropy_residual_J_per_K;
                    }
                    info.pressure_bracket_Pa=calculated.freeze_pressure_bracket_Pa;
                    info.warnings=std::move(calculated.warnings);
                    const auto append=[&](FrozenTfrCriticalSection selected,bool critical) {
                        if(bool(selected.equilibrium)==bool(selected.frozen))throw std::runtime_error("Tfr: неверный тип критического сечения или выхода");
                        DosNozzleSection section;
                        if(selected.equilibrium) {
                            section.state=std::move(*selected.equilibrium);
                            for(auto& warning:section.state.warnings) {
                                if(warning.find("freezing are not modeled")!=std::string::npos)
                                    warning="This section is equilibrium; the Tfr model determines any subsequent freezing. Condensed volume, continuity between pressure probes and global uniqueness are not established.";
                                constexpr std::string_view suffix="Freezing is not modeled.";
                                if(const auto pos=warning.find(suffix);pos!=std::string::npos)
                                    warning.replace(pos,suffix.size(),"This section is in equilibrium. Tfr determines subsequent freezing.");
                            }
                        }
                        else {section.frozen_result=std::move(*selected.frozen);section.frozen_at_temperature=true;}
                        selected.equilibrium.reset();selected.frozen.reset();
                        section.tfr_critical=critical;
                        if(critical) {
                            section.reference_enthalpy_J=calculated.reference_enthalpy_J;
                            section.throat_pressure_bracket_Pa=calculated.search_pressure_bracket_Pa;
                            section.sound_speed_m_s=calculated.sound_speed_m_s;
                            section.sound_limits=calculated.sound_limits;
                        }
                        section.tfr_critical_detail=std::move(selected);
                        sections.push_back(std::move(section));
                    };
                    append(std::move(calculated.throat),true);
                    for(auto& selected:calculated.sections)append(std::move(selected),false);
                    point.freeze_temperature_info=std::move(info);
                } else if(has_tfr) {
                    std::vector<double> pressures;
                    for(const auto& pressure:nozzle_conditions)pressures.push_back(*pressure*1e6);
                    auto calculated=solve_nozzle_frozen_temperature({inlet,0,opts.t_min,nozzle_maximum,1.0,active_budget},*job.freeze_temperature_K,pressures,data,frozen_options);
                    DosFreezeTemperatureInfo info;
                    if(calculated.freeze_point) {
                        info.pressure_Pa=calculated.freeze_point->state.pressure_Pa;
                        info.temperature_K=calculated.freeze_point->state.temperature_K;
                        info.entropy_residual_J_per_K=calculated.freeze_point->entropy_residual_J_per_K;
                    }
                    info.pressure_bracket_Pa=calculated.pressure_bracket_Pa;
                    info.warnings=std::move(calculated.warnings);
                    for(auto& selected:calculated.sections) {
                        if(bool(selected.equilibrium)==bool(selected.frozen))throw std::runtime_error("Tfr: неверный тип состояния выхода");
                        if(selected.equilibrium)sections.push_back({std::move(*selected.equilibrium)});
                        else sections.push_back({{},{},{},{},{},std::move(*selected.frozen),{},true});
                    }
                    point.freeze_temperature_info=std::move(info);
                } else if(job.frozen_nozzle && has_throat) {
                    std::vector<FrozenThroatTarget> targets;
                    if(has_ratio) {
                        for(const auto& ratio:ratio_conditions)if(ratio && *ratio!=1) {
                            const double area=job.nozzle_ratio_kind==DosNozzleRatioKind::diameter?*ratio * *ratio:*ratio;
                            targets.push_back({FrozenThroatTargetKind::area_ratio,area});
                        }
                    } else for(const auto& pressure:nozzle_conditions)if(pressure)
                        targets.push_back({FrozenThroatTargetKind::pressure_Pa,*pressure*1e6});
                    auto frozen=frozen_sections([&](const NozzleRequest& q,FrozenFlowOptions options) {
                        if((!check_path && !overlay_path) || condensed_chamber || pure_vapor || gas_only_feed(selection,free_elements,*active_budget))
                            return solve_nozzle_frozen_throat_sections(q,targets,data,options);
                        // The cold end of the pressure scan can condense even
                        // though the composition freezes before that point.
                        auto gas=q;
                        auto& names=gas.chamber.candidates;
                        names.erase(std::remove_if(names.begin(),names.end(),[&](const auto& name){
                            return find_species(data,name).condensed;
                        }),names.end());
                        // Resolve a near-saturation maximum accurately enough
                        // for the smaller pressure steps used in the phase check.
                        if(check_path) {
                            gas.refine_entropy=true;
                            // The equilibrium path to the throat only cools.
                            // The preliminary gas-only search no longer sees
                            // the liquid that normally bounds this scan.
                            for(const auto& name:names) {
                                const auto& fits=find_species(data,name).intervals;
                                if(!fits.empty() && fits.back().maximum_K<gas.maximum_K &&
                                   fits.back().maximum_K>=gas.chamber.temperature_K) {
                                    gas.maximum_K=gas.chamber.temperature_K;
                                    break;
                                }
                            }
                        }
                        const auto verify_gas=[&](const NozzleResult& throat,double& sound) {
                            gas.minimum_K=std::max(gas.minimum_K,options.search->equilibrium_floor_K);
                            const double lo=throat.exit.tp_result.temperature_K;
                            bool possible=false;
                            double cold_end=0;
                            for(const auto& species:selection) {
                                active_budget->checkpoint();
                                if(species.synthetic || (!inlet.ionized && species.charge) ||
                                   !dos_species_compatible(species.atoms,free_elements))continue;
                                if(species.condensed)for(const auto& fit:species.intervals)
                                    if(fit.maximum_K<lo)cold_end=std::max(cold_end,fit.maximum_K);
                                if(std::none_of(species.intervals.begin(),species.intervals.end(),[&](const auto& fit){
                                    return fit.maximum_K>=lo && fit.minimum_K<=gas.chamber.temperature_K;
                                }))continue;
                                if(species.condensed)possible=true;
                                else if(std::find(names.begin(),names.end(),species.name)==names.end())
                                    throw std::runtime_error("Frex. На пути к горлу меняется набор газов. "+species.name);
                            }
                            if(options.automatic_bounds && lo<=gas.minimum_K && !options.search->equilibrium_floor_K)
                                gas.minimum_K=300;
                            // The outer sound probe can cross the end of a fit
                            // even if the whole chamber-to-throat path is gaseous.
                            if(!possible && cold_end>=gas.minimum_K) {
                                auto cold=gas;
                                cold.exit_pressure_Pa=throat.exit.tp_result.pressure_Pa*std::exp(-.01);
                                possible=solve_nozzle(cold,data).exit.tp_result.temperature_K<=cold_end;
                            }
                            if(possible) {
                                options.search->check_gas_path(gas,throat,data,select_interval,options.automatic_bounds,true,&sound);
                                if(gas.chamber.temperature_K==chamber.temperature_K && options.search==&search) {
                                    checked_gas_path=true;
                                    point.partial_nozzle=true;
                                    search.warn("Частичный результат Frex. Равновесие с возможными конденсатами проверено в камере, в горле и в пробах давления между ними. Между пробами и после замораживания фазовое равновесие не проверено.");
                                }
                            }
                        };
                        try {
                            return solve_nozzle_frozen_throat_sections(gas,targets,data,options,verify_gas);
                        } catch(const FrozenPathCondensate&) {
                            if(!check_path)throw;
                            active_budget->checkpoint();
                            options.search->allow_condensation=true;
                            options.condensed=true;
                            auto result=solve_nozzle_frozen_throat_sections(q,targets,data,options);
                            if(options.search==&search) {
                                point.partial_nozzle=true;
                                search.warn("Частичный результат Frex. До замораживания возможно образование конденсата. Равновесие проверено по участкам. Объём рассчитан по газу, скорости фаз приняты одинаковыми. Между пробами возможны другие решения.");
                            }
                            return result;
                        }
                    });
                    const auto& critical=frozen.throat;
                    auto throat_state=critical.state;
                    for(auto& warning:throat_state.warnings) {
                        if(warning.find("freezing are not modeled")!=std::string::npos)
                            warning="Throat is calculated in equilibrium; composition is frozen after it. Condensed volume, stability between pressure samples and global uniqueness are not established.";
                        constexpr std::string_view suffix="Freezing is not modeled.";
                        if(const auto pos=warning.find(suffix);pos!=std::string::npos)
                            warning.replace(pos,suffix.size(),"Composition freezes at this equilibrium throat.");
                    }
                    sections.push_back({std::move(throat_state),critical.sound_speed_m_s,critical.search_pressure_bracket_Pa,critical.warnings});
                    sections.back().sound_limits=critical.sound_limits;
                    for(auto& selected:frozen.sections) {
                        if(!selected.frozen)continue;
                        auto state=std::move(*selected.frozen);selected.frozen.reset();
                        sections.push_back({{},{},{},{},{},std::move(state),std::move(selected)});
                    }
                } else if(has_ratio) {
                    std::vector<double> ratios;
                    for(const auto& ratio:ratio_conditions)if(ratio)
                        ratios.push_back(job.nozzle_ratio_kind==DosNozzleRatioKind::diameter?*ratio * *ratio:*ratio);
                    const auto solve_areas=[&](double minimum_K,auto& gaps,bool hint=false) {
                        std::string limit;
                        std::vector<std::string> trial_warnings;
                        FrozenSearch trial{trial_warnings};
                        trial.mode_label=search.mode_label;
                        trial.saturation=search.saturation;
                        trial.incomp_overlay=search.incomp_overlay;
                        trial.narrow_phase_brackets=search.narrow_phase_brackets;
                        trial.allow_condensation=search.allow_condensation;
                        if(hint)trial.cooling_edges=search.cooling_edges;
                        auto& path=hint ? trial : search;
                        if(condensed_areas && automatic && minimum_K<chamber.temperature_K) {
                            minimum_K=condensed_section_floor(minimum_K,chamber.temperature_K,check_section,
                                                          selection,free_elements,excluded,limit,*active_budget);
                            if(!limit.empty() && !barrier.empty())limit=barrier;
                            if(!hint && !limit.empty()) {
                                phase_limit=limit;
                                search.warn("FOTH/DOTH. "+limit);
                            }
                        }
                        NozzleRequest request{inlet,0,minimum_K,nozzle_maximum,1.0,active_budget};
                        request.refine_temperature_edge=!default_range || minimum_K!=opts.t_min;
                        request.split_nasa_6000=split_nasa_6000;
                        try {
                            NozzleAreaPathCheck verify;
                            if(check_overlay)verify=[&](const NozzleResult& state,bool throat) {
                                verify_overlay_path(path,request,state,throat);
                            };
                            return solve_nozzle_areas(request,ratios,data,&gaps,condensed_areas?&path:nullptr,verify);
                        } catch(const NozzleThroatScanMiss& error) {
                            if(!limit.empty())throw std::runtime_error(limit+" Не удалось подтвердить горло до этой границы.");
                            if(condensed_areas && default_range && minimum_K==opts.t_min)
                                throw NozzleThroatTemperatureLimit(error.what());
                            throw;
                        } catch(const NozzlePhaseLimit&) {throw;}
                          catch(const std::runtime_error& error) {
                            if(limit.empty())throw;
                            throw std::runtime_error(limit+" "+error.what());
                        }
                    };
                    NozzleAreasResult areas;
                    try {
                        // Every expanded state must be colder than the chamber.
                        // A chamber on the default floor has no admissible probe.
                        if(chamber.temperature_K<=nozzle_minimum)
                            throw NozzleThroatTemperatureLimit("The lower temperature bound must be below the chamber temperature");
                        areas=solve_areas(nozzle_minimum,area_gaps);
                        if(temperature_limited() && phase_limit.empty() && default_range && !cold_chamber && chamber.temperature_K>300)
                            throw NozzleAreaTemperatureLimit("Заданное отношение не достигнуто до нижней границы температуры.");
                    } catch(const NozzleTemperatureLimit& original) {
                        active_budget->checkpoint();
                        // Never extend a user interval or a catalog prepared for
                        // the original lower bound (for example a NoSol liquid).
                        if(!default_range)throw;
                        // A 200 K solve can justify a suggestion, never a published
                        // result. Check all requested sections on the same budget.
                        const auto suggest_colder_range=[&] {
                            if(chamber.temperature_K<=200)return;
                            try {
                                check_lower_bound(200);
                                std::vector<NozzleAreaGap> trial;
                                (void)solve_areas(200,trial,true);
                                if(!trial.empty())return;
                                active_budget->checkpoint();
                            } catch(const std::runtime_error&) {
                                active_budget->checkpoint();
                                return;
                            }
                            point.warnings.push_back("FOTH/DOTH: все сечения проверены при 200–4000 К. Для получения результата задайте эти границы вручную.");
                        };
                        if(cold_chamber || chamber.temperature_K<=300) {
                            suggest_colder_range();
                            throw;
                        }
                        const double lower_K=retry_floor();
                        if(lower_K>=nozzle_minimum)throw;
                        try {
                            check_lower_bound(lower_K);
                            // Recompute the throat and every section together,
                            // preserving the chamber, its composition and deadline.
                            point.warnings.push_back("FOTH/DOTH: нижняя граница 1000 К мешает определить критическое сечение или заданное отношение. Повторный поиск от "+floor_label(lower_K)+" в пределах общего времени расчёта.");
                            areas=solve_areas(lower_K,area_gaps);
                            active_budget->checkpoint();
                        } catch(const NozzleTemperatureLimit&) {
                            suggest_colder_range();
                            throw;
                        } catch(const std::runtime_error& retry) {
                            active_budget->checkpoint();
                            if(!phase_limit.empty())throw;
                            throw std::runtime_error(std::string(original.what())+". FOTH/DOTH: поиск от "+floor_label(lower_K)+" не завершён. "+retry.what());
                        }
                    }
                    if(phase_limit.empty())check_manual_range([&](auto& gaps){(void)solve_areas(200.,gaps,true);});
                    if(condensed_areas) {
                        point.partial_nozzle=true;
                        if(!condensed_chamber)search.warn("FOTH/DOTH. Частичный результат для газовой камеры с возможной конденсацией. Объём учитывает только газ. Фазы движутся вместе. Балансы и фазы проверены в отдельных точках пути до горла и выхода. Между пробами равновесие не проверено.");
                        else search.warn("FOTH/DOTH. Частичный результат для равновесного сопла с конденсатом. Объём учитывает только газ. Фазы движутся вместе. От камеры до горла и выхода проверены активные фазы и балансы в отдельных точках. Между пробами равновесие не проверено.");
                    }
                    if(check_overlay)
                        search.warn("Сопло Incomp END. Наличие конденсата проверено в пробах давления до горла и каждого выхода. Между пробами равновесие не проверено.");
                    throat=std::move(areas.throat);
                    std::size_t ratio_index=0,section_index=0;
                    for(const auto& ratio:ratio_conditions) {
                        active_budget->checkpoint();
                        if(!ratio)append_throat();
                        else {
                            const auto index=ratio_index++;
                            if(std::any_of(area_gaps.begin(),area_gaps.end(),[&](const auto& issue){
                                return issue.target_index==index;
                            }))continue;
                            auto area=std::move(areas.sections.at(section_index++));
                            if(area.requested_area_ratio==1)append_throat(std::move(area));
                            else sections.push_back({area.state,{},{},{},std::move(area)});
                        }
                    }
                }
                // PA publishes sections in input order. Keep any earlier verified
                // sections when a later pressure needs the colder interval.
                const auto start_throat_trace=[&] {
                    const auto retained=std::count_if(result.points.begin(),result.points.end(),[](const DosPoint& p){return bool(p.nozzle_throat_trace);});
                    auto trace=std::make_shared<ThroatTrace>();
                    point.nozzle_throat_trace_condition=std::find(requested_pressures.begin(),
                        requested_pressures.end(),std::nullopt)-requested_pressures.begin();
                    if(retained<8)point.nozzle_throat_trace=trace;
                    else point.nozzle_throat_trace_omitted=true;
                    return trace;
                };
                double pa_minimum=nozzle_minimum;
                if(!has_tfr && !(job.frozen_nozzle && has_throat))for(const auto& pressure:nozzle_conditions) {
                    active_budget->checkpoint();
                    if(job.frozen_nozzle) {
                        frozen_options.append_pressure(*pressure*1e6,[&] {
                            auto frozen=solve_nozzle_frozen_chamber({inlet,*pressure*1e6,opts.t_min,nozzle_maximum,1.0,active_budget},data,frozen_options);
                            sections.push_back({{},{},{},{},{},std::move(frozen)});
                        });
                    } else if(segmented_pa) {
                        // Only the hot side connected to this chamber is
                        // eligible. Check any onset of condensation on that path.
                        phase_limit.clear();
                        const bool expand=default_range && chamber.temperature_K>300.;
                        const auto solve_pressure=[&](double minimum_K) {
                            if(!pressure && throat) {
                                append_throat();
                                return;
                            }
                            if(minimum_K>=chamber.temperature_K)
                                throw NozzleTemperatureLimit("PA. Интервал поиска должен захватывать температуры ниже температуры камеры.");
                            if(automatic) {
                                minimum_K=condensed_section_floor(minimum_K,chamber.temperature_K,check_section,
                                                                 selection,free_elements,excluded,phase_limit,*active_budget);
                                if(!phase_limit.empty() && !barrier.empty())phase_limit=barrier;
                                if(!phase_limit.empty())search.warn("PA. "+phase_limit);
                            }
                            NozzleRequest request{inlet,pressure.value_or(0.)*1e6,minimum_K,chamber.temperature_K,1.,active_budget};
                            if(pressure) {
                                if(outlet_only)request.exit_maximum_K=std::min(opts.t_max,chamber.temperature_K);
                                auto state=solve_nozzle_pure_condensed(request,data,&search);
                                verify_condensed_section_path(inlet,state,data,"PA",search);
                                sections.push_back({std::move(state),{},{},{}});
                            } else {
                                auto trace=start_throat_trace();
                                auto found=solve_nozzle_condensed_throat_strict(request,data,*trace,&search);
                                verify_condensed_section_path(inlet,found.state,data,"PA=KP",search);
                                throat=std::move(found);
                                append_throat();
                            }
                        };
                        const auto limited=[](const std::runtime_error& e) {
                            return dynamic_cast<const InverseBracketError*>(&e) ||
                                   dynamic_cast<const NozzleTemperatureLimit*>(&e) ||
                                   dynamic_cast<const NozzleThroatScanMiss*>(&e);
                        };
                        try {
                            try {solve_pressure(nozzle_minimum);}
                            catch(const std::runtime_error& e) {
                                if(!expand || !phase_limit.empty() || nozzle_minimum<=300. || !limited(e))throw;
                                active_budget->checkpoint();
                                search.warn("PA. Поиск расширен до 300 К в пределах общего времени расчёта.");
                                solve_pressure(300.);
                            }
                        } catch(const NozzlePhaseLimit& e) {
                            active_budget->checkpoint();
                            if(nozzle_conditions.size()==1)throw;
                            record_pa_gap(point,requested_pressures,e.what());
                            continue;
                        } catch(const std::runtime_error& e) {
                            active_budget->checkpoint();
                            const auto* gap=dynamic_cast<const SaturationPressureGap*>(&e);
                            if(gap && pressure && gap->pressure_Pa==*pressure*1e6) {
                                if(nozzle_conditions.size()==1)throw;
                                record_pa_gap(point,requested_pressures,e.what());
                                continue;
                            }
                            if(phase_limit.empty() || !limited(e))throw;
                            const auto message=phase_limit+(pressure ? " До этой границы выход не подтверждён." :
                                                                     " До этой границы горло не подтверждено.");
                            if(nozzle_conditions.size()==1)throw std::runtime_error(message);
                            record_pa_gap(point,requested_pressures,message);
                            continue;
                        }
                        point.partial_nozzle=true;
                        if(!condensed_chamber)search.warn("PA. Частичный результат для газовой камеры с возможной конденсацией. Объём учитывает только газ. Балансы и фазы проверены в отдельных точках пути до каждого показанного сечения. Между пробами равновесие не проверено.");
                        else search.warn("PA. Частичный результат для равновесного сопла с конденсатом. Объём учитывает только газ. Фазы и балансы проверены в отдельных точках пути до каждого показанного сечения.");
                    } else if(condensed_chamber && !pressure) {
                        if(!throat) {
                            auto trace=start_throat_trace();
                            NozzleRequest request{inlet,0,opts.t_min,nozzle_maximum,1.0,active_budget};
                            bool retried=false;
                            if(nosol_retry)request.nosol_tp_retry=&retried;
                            throat=solve_nozzle_condensed_throat_strict(request,data,*trace);
                            if(retried)verify_retry(throat->state);
                        }
                        sections.push_back({throat->state,throat->sound_speed_m_s,throat->search_pressure_bracket_Pa,throat->warnings});
                    } else if(condensed_chamber) {
                        NozzleRequest request{inlet,*pressure*1e6,opts.t_min,nozzle_maximum,1.0,active_budget};
                        request.allow_local_ps_fallback=true;
                        bool retried=false;
                        if(nosol_retry)request.nosol_tp_retry=&retried;
                        if(condensed_outlet)request.exit_maximum_K=outlet_only ?
                            std::min(opts.t_max,chamber.temperature_K) : chamber.temperature_K;
                        const auto solve_section=[&] {
                            auto state=solve_nozzle_pure_condensed(request,data);
                            if(retried)verify_retry(state);
                            sections.push_back({std::move(state),{},{},{}});
                            if(condensed_outlet && liquid_carbon) {
                                point.partial_nozzle=true;
                                search.warn("Частичный результат PA NoSol. Для C(L) принята постоянная теплоёмкость. Объём рассчитан только по газу. Возможны отличия от DOSBox.");
                            }
                        };
                        const auto retry=[&] {
                            active_budget->checkpoint();
                            if(automatic)check_candidates(300.,chamber.temperature_K);
                            request.minimum_K=300.;
                            search.warn("PA. Поиск выхода расширен до 300 К в пределах общего времени расчёта.");
                            try {solve_section();}
                            catch(const InverseRootNotBracketed& e) {
                                throw InverseRootNotBracketed(e.what()+nozzle_lower_coverage(data,products,request.minimum_K));
                            }
                            catch(const PurePSLocalBelowRange&) {
                                search.warn("PA."+nozzle_lower_coverage(data,products,request.minimum_K));
                                throw;
                            }
                        };
                        if(carbon_retry && chamber.temperature_K<=request.minimum_K)retry();
                        else try {solve_section();}
                        catch(const InverseRootNotBracketed&) {if(!carbon_retry)throw;retry();}
                        catch(const PurePSLocalBelowRange&) {if(!carbon_retry)throw;retry();}
                    } else {
                        const bool can_retry=default_range && pa_minimum==opts.t_min && chamber.temperature_K>300;
                        const auto solve_section=[&] {
                            if(chamber.temperature_K<=pa_minimum)
                                throw NozzleTemperatureLimit("The lower temperature bound must be below the chamber temperature");
                            if(pressure) {
                                NozzleRequest request{inlet,*pressure*1e6,pa_minimum,nozzle_maximum,1.0,active_budget};
                                request.split_nasa_6000=split_nasa_6000;
                                if(outlet_only)request.exit_maximum_K=std::min(opts.t_max,chamber.temperature_K);
                                sections.push_back({solve_nozzle(request,data),{},{},{}});
                            } else {
                                if(!throat) {
                                    NozzleRequest request{inlet,0,pa_minimum,nozzle_maximum,1.0,active_budget};
                                    request.refine_temperature_edge=!default_range || pa_minimum!=opts.t_min;
                                    request.split_nasa_6000=split_nasa_6000;
                                    throat=solve_nozzle_throat(request,data);
                                }
                                sections.push_back({throat->state,throat->sound_speed_m_s,throat->search_pressure_bracket_Pa,throat->warnings});
                            }
                        };
                        const auto retry_cold=[&] {
                            const double lower_K=retry_floor();
                            if(lower_K>=pa_minimum)throw;
                            check_lower_bound(lower_K);
                            pa_minimum=lower_K;
                            point.warnings.push_back("PA: нижняя граница 1000 К мешает определить сечение. Повторный поиск от "+floor_label(pa_minimum)+" в пределах общего времени расчёта.");
                            solve_section();
                        };
                        try {solve_section();}
                        catch(const NozzleTemperatureLimit&) {if(!can_retry)throw;retry_cold();}
                        catch(const PSEntropyBelowRange&) {if(!can_retry)throw;retry_cold();}
                    }
                    active_budget->checkpoint();
                    if(check_overlay) {
                        const auto& state=sections.back().state;
                        NozzleRequest path{inlet,0,pa_minimum,nozzle_maximum,1.,active_budget};
                        try {
                            verify_overlay_path(search,path,state,!pressure);
                        } catch(const NozzlePhaseLimit& e) {
                            if(nozzle_conditions.size()==1)throw;
                            sections.pop_back();
                            record_pa_gap(point,requested_pressures,e.what());
                            continue;
                        }
                        search.warn("Сопло Incomp END. Наличие конденсата проверено в пробах давления. Между пробами равновесие не проверено.");
                    }
                    if(sequential) {
                        point.nozzle_sections.push_back(std::move(sections.back()));
                        sections.pop_back();
#ifdef ETHERMO_DOS_SHOCK_TESTING
                        if(testing::after_nozzle_section && point.nozzle_sections.size()<nozzle_conditions.size())
                            testing::after_nozzle_section(point.nozzle_sections.size()-1,active_budget);
#endif
                    }
                }
                if((segmented_pa || check_overlay) && !point.error.empty() && point.nozzle_sections.empty())
                    throw std::runtime_error(point.error);
                if(job.frozen_nozzle && default_range && table_nozzle) {
                    double minimum=chamber.temperature_K;
                    // Incomp joins on the frozen part were already verified
                    // with the actual amounts. Only check the equilibrium
                    // interval here, ending at Tfr, the throat or the chamber.
                    if(job.astra_overlay_database && point.freeze_temperature_info &&
                       point.freeze_temperature_info->temperature_K)
                        minimum=std::min(minimum,*point.freeze_temperature_info->temperature_K);
                    for(const auto& section:sections) {
                        if(section.frozen_result && job.astra_overlay_database)continue;
                        minimum=std::min(minimum,section.frozen_result ? section.frozen_result->exit.temperature_K :
                                                                      section.state.exit.tp_result.temperature_K);
                    }
                    if(minimum<opts.t_min)
                        validate_table_nozzle_data(data,free_elements,inlet.fixed_species,excluded,minimum,chamber.temperature_K,active_budget,overlay_path);
                }
                // Equilibrium candidates must cover the path to the freeze
                // point. Downstream the quantities of all phases are fixed.
                if((check_path && !checked_gas_path) || (job.frozen_nozzle && condensed_chamber && automatic && default_range)) {
                    double lowest=chamber.temperature_K;
                    if(point.freeze_temperature_info && point.freeze_temperature_info->temperature_K)
                        lowest=std::min(lowest,*point.freeze_temperature_info->temperature_K);
                    for(const auto& section:sections)if(!section.frozen_result)
                        lowest=std::min(lowest,section.state.exit.tp_result.temperature_K);
                    if((check_path || lowest<opts.t_min) && lowest<chamber.temperature_K)
                        check_candidates(lowest,cold_side ? std::nextafter(chamber.temperature_K,0.) : chamber.temperature_K);
                }
                if(job.frozen_nozzle && (!has_tfr || condensed_chamber || pure_vapor)) {
                    active_budget->checkpoint();
                    if(condensed_chamber || pure_vapor) {
                        point.partial_nozzle=true;
                        if(has_tfr) {
                            if(has_throat)point.warnings.push_back("Frex с Tfr. Горло оценено по равновесному расчёту. При замораживании до горла его энтальпия приближённо принята равной равновесной.");
                            if(default_range)point.warnings.push_back("Frex с Tfr. Поиск выхода по участкам от 300 К в пределах общего времени расчёта.");
                            if(has_ratio)point.warnings.push_back("Frex с Tfr. Давление выхода проверяется до 0,1% давления камеры.");
                        }
                        point.warnings.push_back("Частичный результат Frex. Теплоёмкость, энтальпия и энтропия учитывают газ и конденсат. Объём рассчитан только по газу. Скорость обеих фаз принята одинаковой.");
                    }
                    if(std::any_of(sections.begin(),sections.end(),[](const auto& section){
                        return section.frozen_result && section.frozen_result->expanded_bounds;
                    }))point.warnings.push_back(has_ratio && !default_range ?
                        "Frex для FOTH/DOTH. Поиск расширен до 0,1% давления камеры в заданных границах температуры." :
                        has_ratio ? "Frex для FOTH/DOTH. Поиск на замороженном участке расширен до 300 К и 0,1% давления камеры в пределах общего времени расчёта." :
                        "Frex для PA. Поиск на замороженном участке расширен до 300 К в пределах общего времени расчёта.");
                }
                record_frozen_pressure_errors(point,requested_pressures,pressure_errors,chamber.pressure_Pa,has_throat,sections.size());
                record_area_gaps(point,job,area_gaps,manual_gaps,nozzle_maximum,phase_limit);
                if(!sequential)point.nozzle_sections=std::move(sections);
                if(invalid_condition) {
                    if(!point.error.empty())point.error+=" ";
                    point.error+=invalid_outlet(has_ratio);
                }
            } catch(const NozzleTemperatureLimit& error) {
                if(fit_limit.empty())throw;
                throw NozzleTemperatureLimit(fit_limit+" "+error.what());
            } catch(const PSEntropyBelowRange& error) {
                if(fit_limit.empty())throw;
                throw PSEntropyBelowRange(fit_limit+" "+error.what());
            }
}
namespace {
// An installed supplement may apply to only some compositions. Other
// rows use an independent BAS or NASA catalog without the supplement.
bool uses_incomp_base(const DosJob& job,const DosPoint& point) {
    return job.astra_overlay_database && point.inventory_valid &&
        (point.catalog==DosPoint::Catalog::common || point.catalog==DosPoint::Catalog::supplement);
}

class AstraIntervalGap : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

void validate_astra_axes(const DosJob& job) {
    const std::string fixed = job.tv || job.uv || job.vs ? "V" : "P";
    const std::string thermal = job.hp ? "I" : job.uv ? "U" : job.ps || job.vs ? "S" : "T";
    const std::string coordinates = fixed + "," + thermal;
    auto validate = [&](const std::string& axis, const std::vector<double>& values) {
        if (axis.empty() != values.empty() || (!axis.empty() && axis != fixed && axis != thermal))
            throw std::runtime_error("Inbibl/Incomp: invalid " + coordinates + " series axis");
        for (double value : values) {
            const bool signed_value = axis == "I" || axis == "U" || axis == "S";
            if (signed_value ? !std::isfinite(value*1000)
                             : !std::isfinite(value) || value <= 0 || (axis == "P" && !std::isfinite(value * 1e6)))
                throw std::runtime_error("Inbibl/Incomp: invalid " + coordinates + " series coordinate");
        }
    };
    validate(fixed, {fixed=="V" ? job.volume_m3_kg : job.pressure_MPa});
    validate(thermal, {job.hp ? job.enthalpy_kJ_kg : job.uv ? job.internal_energy_kJ_kg :
                       job.ps || job.vs ? job.entropy_kJ_kg_K : job.temperature_K});
    if ((fixed=="V" ? job.pressure_MPa : job.volume_m3_kg)!=0)
        throw std::runtime_error("Inbibl/Incomp: conflicting volume and pressure");
    if(!job.fuel_points.empty()) {
        // ALPHA is the outer axis. Check both thermal axes, all derived
        // compositions and the total point limit with the shared layout.
        (void)dos_point_layout(job);
        if(job.elements!=job.fuel_points.front().elements)
            throw std::runtime_error("Inbibl/Incomp: inconsistent first ALPHA composition");
        return;
    }
    validate(job.axis, job.values);
    validate(job.axis2, job.values2);
    if (!job.axis2.empty() && (job.axis.empty() || job.axis == job.axis2))
        throw std::runtime_error("Inbibl/Incomp: invalid " + coordinates + " series axes");
    const auto point_limit=dos_composition_point_limit(job);
    if (job.values.size() > point_limit / (std::max)(std::size_t{1}, job.values2.size()))
        throw std::runtime_error("Inbibl/Incomp: too many " + coordinates + " points");
    if (job.composition_points.empty()) return;
    const auto thermal_count = (std::max)(std::size_t{1},job.values.size()) * (std::max)(std::size_t{1},job.values2.size());
    if (job.composition_points.size() > 20 || job.composition_points.size() > point_limit / thermal_count)
        throw std::runtime_error("Inbibl/Incomp: too many composition and " + coordinates + " points");
    if (job.values.size() == 1 || job.values2.size() == 1)
        throw std::runtime_error("Inbibl/Incomp: expected varying " + coordinates + " axes with a composition series");
    const auto& variables = job.composition_points.front().variables;
    if (std::none_of(variables.begin(),variables.end(),[](const auto& value){return value.has_value();}))
        throw std::runtime_error("Inbibl/Incomp: missing composition variables");
    for (const auto& point : job.composition_points) {
        for (std::size_t i=0; i<variables.size(); ++i) {
            const auto& value = point.variables[i];
            if (value.has_value() != variables[i].has_value() || (value && (!std::isfinite(*value) || *value<0)))
                throw std::runtime_error("Inbibl/Incomp: invalid composition variables");
        }
        if (point.elements && (std::any_of(point.elements->begin(),point.elements->end(),[](double n){return !std::isfinite(n) || n<0;}) ||
                               std::none_of(point.elements->begin(),point.elements->end(),[](double n){return n>0;})))
            throw std::runtime_error("Inbibl/Incomp: invalid composition inventory");
        if (point.elements.has_value() != point.error.empty())
            throw std::runtime_error("Inbibl/Incomp: inconsistent composition state");
    }
}

// Groups, the source snapshot and the neutral base catalog live for one request.
// Only the effective catalog and interval choices depend on the temperature.
bool fixed_product(const DosResult* constraints,const std::string& name) {
    return constraints && std::any_of(constraints->fixed_species.begin(),constraints->fixed_species.end(),
        [&](const auto& entry){return entry.first==name;});
}

std::string nickel_gas_warning(double temperature,double maximum) {
    std::ostringstream message;
    message.imbue(std::locale::classic());
    message<<std::setprecision(12)<<"ASTRA.BAS: при "<<temperature
           <<" K конденсат Ni(c) не учтён. Его данные заканчиваются при "<<maximum
           <<" K. Использованы данные газообразного Ni.";
    return message.str();
}

// A prescribed Ni vapor cannot take up the remaining nickel. Retain the
// last BAS condensate polynomial only at this point, never in the snapshot.
void extend_nickel_condensate(Species& phase,double t,std::vector<std::string>& warnings) {
    auto fit=phase.intervals.back();
    const auto limit=fit.maximum_K;
    fit.minimum_K=fit.maximum_K=t;
    fit.origin=IntervalOrigin::astra_polynomial_extension;
    phase.intervals.push_back(fit);
    validate_astra_properties(phase,t);
    std::ostringstream message;
    message.imbue(std::locale::classic());
    message<<std::setprecision(12)<<"ASTRA.BAS при "<<t
           <<" K. Из-за FIX газообразного Ni применена экстраполяция полинома Ni(c) выше "
           <<limit<<" K. Свойства конденсата за этой границей не проверены.";
    warnings.push_back(message.str());
}

// Only a row actually matched in BAS can identify the same replacement
// after a point switches to the NASA base.
struct IncompFallbackNames {
    std::map<std::string,std::string> aliases;
    std::set<std::string> condensates;
};

// A fully assigned mixture has no free atomic species. Even when the
// input table contains ions, only a charged FIX can still need electrons.
std::set<std::string> complete_fix_products(const std::vector<std::pair<std::string,double>>& fixed,
                                            bool ionized) {
    std::set<std::string> names;
    for(const auto& item:fixed)names.insert(item.first);
    if(ionized)names.insert("e-");
    return names;
}

class AstraPointCatalog {
public:
    AstraPointCatalog(const std::vector<Species>& records, bool overlay, bool ionized, bool automatic_installed_overlay,
                      const CalculationBudget& budget, const std::string& local_source,const AstraBasIndex* index,
                      bool implicit_electron=false,const std::vector<Species>* overlay_base=nullptr,
                      IncompFallbackNames* fallback=nullptr, bool direct_atomic_overlay=false)
        : rows_(records), overlay_(overlay), automatic_installed_overlay_(automatic_installed_overlay),
          direct_atomic_overlay_(overlay_base && !ionized && direct_atomic_overlay), budget_(budget),
          strict_source_(local_source.empty() ? "Inbibl" : local_source) {
        if(!overlay_ || !rows_.empty())
            groups_=group_astra_records(rows_, overlay_, [&]{ budget_.checkpoint(); },index);
        if (overlay_) {
            const auto& catalog=overlay_base ? *overlay_base : nasa_species();
            if(overlay_base) {
                std::set<const Species*> replaced;
                for(auto& group:groups_) {
                    const auto& row=rows_[group.rows.front()];
                    group.original=nullptr;
                    const auto spelling=formula_spelling(row.name);
                    for(const auto& species:catalog) {
                        budget_.checkpoint();
                        if(species.atoms!=row.atoms || species.charge!=row.charge ||
                           species.condensed!=row.condensed || formula_spelling(species.name)!=spelling)continue;
                        if(group.original || !replaced.insert(&species).second)
                            throw std::runtime_error("Incomp: ambiguous replacement in ASTRA.BAS for "+row.name);
                        if(fallback) {
                            if(row.condensed)fallback->condensates.insert(group.name);
                            if(species.name!=group.name) {
                                // The same row matched by atoms, ordered
                                // formula, charge and phase in both directions.
                                aliases_.emplace(group.name,species.name);
                                fallback->aliases.emplace(species.name,group.name);
                            }
                        }
                        group.original=&species;
                        group.name=species.name;
                    }
                }
            }
            if(!overlay_base && fallback) {
                aliases_=fallback->aliases;
                bas_condensates_=fallback->condensates;
            }
            std::set<const Species*> replaced_phases;
            if(!overlay_base)for(auto& group:groups_) {
                const auto& row=rows_[group.rows.front()];
                if(!row.condensed)continue;
                const auto spelling=formula_spelling(row.name.substr(0,row.name.find('(')));
                std::vector<std::string> phases;
                for(const auto& species:catalog) {
                    budget_.checkpoint();
                    if(!species.condensed || species.synthetic || species.atoms!=row.atoms ||
                       !catalog_formula_matches(species.name,true,0,spelling))continue;
                    if(!replaced_phases.insert(&species).second)
                        throw std::runtime_error("Incomp: duplicate condensed replacement for "+row.name);
                    phases.push_back(species.name);
                }
                if(phases.empty())continue;
                if(!consecutive_phases(phases,catalog))
                    throw std::runtime_error("Incomp: overlapping NASA phases for "+row.name);
                // Keep one identity for DEL, FIX and the inverse solver. Outside
                // user intervals each fit retains its original NASA domain.
                auto& combined=phase_sources_.emplace(group.name,find_species(catalog,phases.front())).first->second;
                combined.name=group.name;
                combined.intervals.clear();
                for(const auto& phase:phases) {
                    const auto& fits=find_species(catalog,phase).intervals;
                    combined.intervals.insert(combined.intervals.end(),fits.begin(),fits.end());
                }
                group.original=&combined;
                slots_.emplace(group.original,base_.size());
                base_.push_back(combined);
            }
            for (const auto& species : catalog) {
                budget_.checkpoint();
                if ((ionized || species.charge == 0) && !species.synthetic) {
                    if(replaced_phases.count(&species))continue;
                    slots_.emplace(&species, base_.size());
                    base_.push_back(implicit_electron && species.name=="e-" ? astra_default_electron() : species);
                }
            }
        } else if(implicit_electron) {
            // A generated carrier must not consume one of the 128 input
            // rows or change the text or interval numbering of the table.
            base_.push_back(astra_default_electron());
        }
    }

    void exclude(const std::vector<std::string>& names) {
        excluded_.insert(names.begin(),names.end());
        omitted_.resize(rows_.size());
        for(const auto& group:groups_) {
            budget_.checkpoint();
            if(excluded_.count(group.name))
                for(const auto index:group.rows)omitted_[index]=true;
        }
    }

    void set_bas_overlay_constraints(const DosResult& resolved,bool direct) {
        exclude(resolved.excluded_species);
        fixed_nickel_vapor_=direct && fixed_product(&resolved,"Ni") && !fixed_product(&resolved,"Ni(c)");
    }

    bool has_new_species() const {
        return std::any_of(groups_.begin(),groups_.end(),[&](const auto& g){return !g.original && !omitted(g);});
    }

    // User fits own their intervals. Only uncovered portions of a
    // replacement need data from the underlying binary catalog.
    std::string missing_overlay_fit(const ElementVector& free,const DosResult& constraints,double lo,double hi,
            std::vector<std::string>* direct_warnings=nullptr) const {
        if(lo==hi && can_extend_atomic_overlay(lo,free,constraints))return {};
        double nickel_limit=0;
        for(const auto& row:base_) {
            budget_.checkpoint();
            if(!bas_row_needed(row,free,constraints))continue;
            if(thermo_interval_at(row,lo) && thermo_interval_at(row,hi))continue;
            std::vector<std::pair<double,double>> ranges;
            for(const auto& fit:row.intervals)ranges.emplace_back(fit.minimum_K,fit.maximum_K);
            for(const auto& group:groups_)if(group.original && group.name==row.name)
                for(auto i:group.rows) {
                    const auto& fit=rows_[i].intervals.front();
                    ranges.emplace_back(fit.minimum_K,fit.maximum_K);
                }
            std::sort(ranges.begin(),ranges.end());
            double covered=lo;
            bool found=false;
            for(const auto& [first,last]:ranges) {
                if(first>covered)break;
                if(last>=covered) {covered=last;found=true;}
            }
            if(!found || covered<hi) {
                if((direct_warnings || fixed_nickel_vapor_) && row.name=="Ni(c)" && lo>row.intervals.back().maximum_K &&
                   !excluded_.count("Ni") && std::any_of(base_.begin(),base_.end(),[&](const auto& species) {
                       return species.name=="Ni" && thermo_interval_at(species,lo);
                   })) {
                    nickel_limit=row.intervals.back().maximum_K;
                    continue;
                }
                return row.name;
            }
        }
        if(nickel_limit && !fixed_nickel_vapor_)direct_warnings->push_back(nickel_gas_warning(lo,nickel_limit));
        return {};
    }

    Species identity(const AstraSpeciesRows& group) const {
        auto row=rows_[group.rows.front()];
        row.name=group.name;
        return row;
    }

    // Resolve FIX once by chemical identity, independently of the temperature
    // and composition of the first point. Do not copy all fits of a species.
    std::vector<Species> identities() const {
        auto data=base_;
        for(const auto& group:groups_) {
            budget_.checkpoint();
            if(!group.original)data.push_back(identity(group));
        }
        return data;
    }

    // Keep source rows intact for the final report. The solver needs one
    // ordered, non-overlapping set of polynomials per canonical gas.
    std::vector<Species> inverse_catalog(double lo, double hi) const {
        auto data=base_;
        for(const auto& group:groups_) {
            // The interval planner validates DEL identities before skipping
            // them. One record suffices, even if its fit misses the bracket.
            if(omitted(group)) {
                if(!group.original)data.push_back(identity(group));
                continue;
            }
            // A BAS replacement without a NASA phase has only its supplied
            // intervals. Only genuine additions may extend an exterior fit.
            const bool overlay_fit=overlay_ && (group.original || !bas_condensates_.count(group.name));
            auto species=astra_inverse_species(rows_,group,overlay_fit,lo,hi,[&]{budget_.checkpoint();});
            if(group.original) data[slots_.at(group.original)]=std::move(species);
            else data.push_back(std::move(species));
        }
        return data;
    }

    // A replacement uses its base fits in gaps. A new gas may be
    // omitted there only when neither the caller nor FIX requires it.
    std::vector<std::string> segmented_gases(const std::vector<Species>& data,double lo,double hi) const {
        std::vector<std::string> names;
        for(const auto& group:groups_) {
            budget_.checkpoint();
            if(group.original || omitted(group) || rows_[group.rows.front()].condensed ||
               group.rows.size()<2)continue;
            const auto& fits=find_species(data,group.name).intervals;
            for(size_t i=1;i<fits.size();++i) {
                const double left=fits[i-1].maximum_K,right=fits[i].minimum_K;
                if(left<hi && right>lo && left<right) {
                    names.push_back(group.name);
                    break;
                }
            }
        }
        return names;
    }

    // A private table must cover every compatible gas. An Incomp addition
    // may be absent in an internal gap only with automatic product selection.
    std::vector<const Species*> required_at_solution(const std::vector<Species>& data,
            const ElementVector& atoms,const std::vector<std::string>& requested,
            const std::set<std::string>& complete_fix) const {
        std::vector<const Species*> required;
        for(const auto& group:groups_) {
            budget_.checkpoint();
            const auto& row=rows_[group.rows.front()];
            if (omitted(group) || (overlay_ && !group.original) || !dos_species_compatible(row.atoms,atoms)) continue;
            if(!complete_fix.empty() && !complete_fix.count(group.name))continue;
            // A NASA phase can be unavailable at a gas-only solution.
            // Mandatory products are added explicitly below.
            if(phase_sources_.count(group.name))continue;
            required.push_back(&find_species(data,group.name));
        }
        for (const auto& name:requested) required.push_back(&find_species(data,name));
        return required;
    }

    const std::string& candidate_name(const std::string& name) const {
        const auto it=aliases_.find(name);
        return it==aliases_.end()?name:it->second;
    }

    const ElementVector& candidate_atoms(const std::string& label) const {
        budget_.checkpoint();
        const auto& name=candidate_name(label);
        for (const auto& species : base_) if (species.name == name) return species.atoms;
        for (const auto& group : groups_) {
            const auto& row = rows_[group.rows.front()];
            if (!group.original && group.name == name) return row.atoms;
        }
        throw std::runtime_error("Unknown or unavailable species: " + name);
    }

    void validate_candidates(const std::vector<std::string>& requested) const {
        // An effective DEL can refer to a BAS-only gas on a NASA fallback.
        // Validate every surviving name, just as candidates_for does per feed.
        for(const auto& label:requested)
            if(!excluded_.count(candidate_name(label)))(void)candidate_atoms(label);
    }

    std::vector<std::string> candidates_for(const std::vector<std::string>& requested, const ElementVector& input_elements) const {
        std::vector<std::string> result;
        for (const auto& label : requested) {
            const auto& name=candidate_name(label);
            if (!excluded_.count(name) && dos_species_compatible(candidate_atoms(name),input_elements))result.push_back(name);
        }
        if (!requested.empty() && result.empty()) {
            if(std::any_of(requested.begin(),requested.end(),[&](const auto& name){return excluded_.count(candidate_name(name));}))
                throw std::runtime_error("DEL excludes all available candidate species");
            throw std::runtime_error("No requested species is compatible with this composition");
        }
        return result;
    }

    void select(double temperature, const std::vector<std::string>& candidates, bool series,
                std::vector<Species>& data, std::vector<AstraIntervalInfo>& intervals,
                std::vector<AstraOverlayEntry>& overlays, std::vector<std::string>& warnings,
                const ElementVector& composition,const DosResult* constraints=nullptr,
                DosPoint::Catalog* automatic_source=nullptr,
                const std::set<std::string>& complete_fix={},bool fuel_bas=false) {
        locate_astra_intervals(rows_, temperature, groups_, [&]{ budget_.checkpoint(); });
        // Keep relevant records in source order even when their intervals are interleaved.
        std::vector<std::size_t> positions(rows_.size(),rows_.size());
        std::size_t count = 0;
        for(const auto& group:groups_) {
            if(omitted(group) || (!complete_fix.empty() && !complete_fix.count(group.name)))continue;
            // FIX uses the canonical product name even for an aliased replacement.
            const auto& atoms=rows_[group.rows.front()].atoms;
            if(constraints ? !bas_row_needed(group.name,atoms,composition,*constraints) :
                             !dos_species_compatible(atoms,composition))continue;
            for(auto i:group.rows)positions[i]=0;
        }
        for(auto& position:positions)if(position!=rows_.size())position=count++;
        bool omit_nickel=false,extend_nickel=false;
        // Check all required identities first. The order of the records must
        // not decide whether a point switches catalogs or omits Ni(c).
        if (automatic_source && !overlay_ && strict_source_=="ASTRA.BAS") {
            const AstraSpeciesRows* gas_above=nullptr;
            bool nickel_gas=false;
            double nickel_limit=0;
            for(const auto& group:groups_) {
                if(positions[group.rows.front()]==rows_.size())continue;
                const auto& row=rows_[group.rows.front()];
                if(group.active_row) {
                    if(group.name=="Ni" && !row.condensed)nickel_gas=true;
                    continue;
                }
                double maximum=0;
                for(auto i:group.rows)maximum=(std::max)(maximum,rows_[i].intervals.front().maximum_K);
                if(row.condensed && fixed_product(constraints,group.name))
                    throw AstraIntervalGap("ASTRA.BAS: FIX: no active data for "+group.name);
                if(temperature<=maximum)continue;
                if(!row.condensed && !gas_above)gas_above=&group;
                if(row.condensed && group.name=="Ni(c)")nickel_limit=maximum;
            }
            if(gas_above) {
                std::ostringstream message;
                message.imbue(std::locale::classic());
                message<<std::setprecision(12)<<"При "<<temperature<<" K превышена верхняя граница газовых данных ASTRA.BAS для "
                       <<gas_above->name<<". Для всей точки выбрана встроенная база NASA. Результаты могут отличаться от DOSBox.";
                warnings.push_back(message.str());
                *automatic_source=DosPoint::Catalog::nasa;
                data.clear();
                return;
            }
            if(nickel_limit && nickel_gas && fixed_product(constraints,"Ni")) {
                extend_nickel=true;
            } else if(nickel_limit && nickel_gas) {
                warnings.push_back(nickel_gas_warning(temperature,nickel_limit));
                omit_nickel=true;
            }
        }
        const bool extend_atomic = can_extend_atomic_bas(temperature,composition,positions);
        // For direct FUEL/OX check the whole feed before copying any
        // coefficients. Never change catalogs after a numerical failure.
        if(fuel_bas && automatic_source && !extend_atomic) {
            for(const auto& group:groups_) {
                if(positions[group.rows.front()]==rows_.size() || group.active_row ||
                   ((omit_nickel || extend_nickel) && group.name=="Ni(c)"))continue;
                warnings.push_back("FUEL/OX: в ASTRA.BAS нет данных для "+group.name+
                    " при этой температуре. Для всей точки выбрана встроенная база NASA. Результаты могут отличаться от DOSBox.");
                *automatic_source=DosPoint::Catalog::nasa;
                data.clear();
                return;
            }
        }
        if (overlay_) overlays.resize(count);
        else if (series || groups_.size() < rows_.size() || extend_atomic || extend_nickel) intervals.resize(count);
        for (auto& group : groups_) {
            if (positions[group.rows.front()] == rows_.size()) continue;
            const auto& name = group.name;
            bool extrapolated = false;
            if(extend_nickel && name=="Ni(c)") {
                group.active_row=*std::max_element(group.rows.begin(),group.rows.end(),[&](auto a,auto b) {
                    return rows_[a].intervals.front().maximum_K < rows_[b].intervals.front().maximum_K;
                });
                extrapolated=true;
            } else if (extend_atomic && !group.active_row) {
                group.active_row = group.rows.front();
                extrapolated = true;
                warn_atomic_extension(rows_[*group.active_row],temperature,warnings);
            } else if (overlay_ && !group.original && !group.active_row && bas_condensates_.count(name)) {
                // A BAS replacement without a NASA counterpart is not
                // a new substance. Never extend its fit outside the table.
                if(std::find(candidates.begin(),candidates.end(),name)!=candidates.end())
                    throw std::runtime_error("Incomp: no active data for "+name);
                warnings.push_back(name+" пропущен. При этой температуре нет термоданных ни в дополнении, ни в базе NASA.");
            } else if (overlay_ && !group.original && !group.active_row) {
                group.active_row = exterior_row(group, temperature);
                extrapolated = group.active_row.has_value();
                if (extrapolated) warnings.push_back("Incomp: " + name +
                    " — экстраполяция за пределами пользовательского интервала; свойства в этой точке не проверены.");
            }
            for (auto index : group.rows) {
                const auto& row = rows_[index];
                const auto& range = row.intervals.front();
                const bool active = group.active_row == index;
                if (overlay_) {
                    std::string kind;
                    if (group.active_row && !active) kind = "inactive";
                    else if (group.original) kind = "replace";
                    else if (extrapolated) kind = "extrapolated";
                    else kind = active ? "added" : "omitted";
                    overlays[positions[index]] = {row.name,name,range.minimum_K,range.maximum_K,active,kind};
                } else if (!intervals.empty()) {
                    intervals[positions[index]] = {row.name,range.minimum_K,range.maximum_K,active,{}};
                    if (active && extrapolated) intervals[positions[index]].extrapolated_to_K = temperature;
                }
            }
        }
        data = base_;
        if (constraints && can_extend_atomic_overlay(temperature,composition,*constraints)) {
            for (auto& row : data) {
                if (!bas_row_needed(row,composition,*constraints) || temperature >= row.intervals.front().minimum_K) continue;
                if (std::any_of(groups_.begin(),groups_.end(),[&](const auto& g) {
                        return g.original && g.name==row.name && g.active_row;
                    })) continue;
                warn_atomic_extension(row,temperature,warnings);
                auto& fit = row.intervals.front();
                fit.minimum_K = fit.maximum_K = temperature;
                validate_astra_properties(row,temperature);
            }
        }
        for (const auto& group : groups_) {
            budget_.checkpoint();
            if (positions[group.rows.front()] == rows_.size()) continue;
            const auto& name = group.name;
            if (group.active_row) {
                auto selected = rows_[*group.active_row];
                if(extend_nickel && name=="Ni(c)") {
                    extend_nickel_condensate(selected,temperature,warnings);
                } else if (extend_atomic && temperature < selected.intervals.front().minimum_K) {
                    // The report keeps the source interval. Only this point can evaluate the extended fit.
                    selected.intervals.front().minimum_K = selected.intervals.front().maximum_K = temperature;
                } else if (overlay_ && !group.original && overlays[positions[*group.active_row]].kind == "extrapolated") {
                    // This local polynomial may be evaluated only at the requested point.
                    auto& range = selected.intervals.front();
                    range.minimum_K = range.maximum_K = temperature;
                    selected.reference = "user_supplied_astra_extrapolated_unverified";
                }
                validate_astra_properties(selected, temperature);
                selected.name = name;
                if (group.original) data[slots_.at(group.original)] = std::move(selected);
                else data.push_back(std::move(selected));
            } else if (!overlay_) {
                if(omit_nickel && name=="Ni(c)")continue;
                throw AstraIntervalGap(astra_interval_gap_message(strict_source_,rows_,group,temperature));
            } else if (group.original) {
                const auto& original = data[slots_.at(group.original)];
                const auto& ranges = original.intervals;
                // missing_overlay_fit already verified the gas and ruled out
                // a mandatory condensate before retaining this BAS point.
                if(name=="Ni(c)" && group.original->reference=="local_astra_bas_unverified" &&
                   temperature>ranges.back().maximum_K) {
                    for(auto index:group.rows)overlays[positions[index]].kind="omitted";
                    continue;
                }
                // A manual replay of the gas list must keep the same base.
                // FIX is checked separately against the active point data.
                const bool optional_phase=phase_sources_.count(name) &&
                    std::find(candidates.begin(),candidates.end(),name)==candidates.end();
                if ((automatic_installed_overlay_ || optional_phase) && std::none_of(ranges.begin(), ranges.end(), [&](const Interval& r) {
                    return r.minimum_K <= temperature && temperature <= r.maximum_K;
                })) {
                    for (auto index : group.rows) overlays[positions[index]].kind = "omitted";
                    warnings.push_back(name + " пропущен. При этой температуре нет термоданных ни в дополнении, ни в базе NASA.");
                } else {
                    (void)nasa_properties(original, temperature);
                    if(group.original->charge && group.original->reference!="local_astra_bas_unverified" &&
                       group.original->reference!=astra_electron_reference && (candidates.empty() ||
                       std::find(candidates.begin(),candidates.end(),name)!=candidates.end()))
                        warnings.push_back("Incomp: для "+name+" вне интервала замены использованы данные NASA9. Количество частиц может существенно отличаться от DOSBox.");
                }
            } else if (std::find(candidates.begin(), candidates.end(), name) != candidates.end()) {
                throw std::runtime_error("Incomp: species " + name + " unavailable outside its temperature intervals");
            }
        }
        for(const auto& name:candidates) {
            // Names were validated against all identities in candidates_for.
            if(!complete_fix.empty() && !complete_fix.count(name))continue;
            // A shared manual list can name a valid addition that needs
            // atoms exhausted by FIX in this composition only.
            if(constraints && !constraints->fixed_species.empty() &&
               !dos_species_compatible(candidate_atoms(name),composition) && !fixed_product(constraints,name))continue;
            (void)find_species(data,name);
        }
    }

    // Extend only a condensate still needed after FIX and manual selection.
    void apply_fixed_nickel(double temperature,const ElementVector& free,std::vector<Species>& data,
                            DosPoint& point,std::vector<AstraOverlayEntry>& overlays) const {
        if(!fixed_nickel_vapor_ || excluded_.count("Ni(c)") || free[*element_index("Ni")]<=0)return;
        const auto& names=point.candidates;
        if(!names.empty() && std::find(names.begin(),names.end(),"Ni(c)")==names.end())return;
        for(auto& row:data)if(row.name=="Ni(c)" && row.reference=="local_astra_bas_unverified" &&
                               temperature>row.intervals.back().maximum_K) {
            extend_nickel_condensate(row,temperature,point.warnings);
            for(auto& entry:overlays)
                if(entry.canonical_species=="Ni(c)" && entry.kind=="omitted")entry.kind="replace";
        }
    }
private:
    bool omitted(const AstraSpeciesRows& group) const {
        return !omitted_.empty() && omitted_[group.rows.front()];
    }

    static bool atomic_bas_fit(const Species& row, double temperature) {
        if (row.reference != "local_astra_bas_unverified" || row.intervals.size()!=1 ||
            row.condensed || row.charge!=0 || row.synthetic ||
            (row.name != "He" && row.name != "Ne" && row.name != "Ar" && row.name != "Kr")) return false;
        const auto& range = row.intervals.front();
        const auto& c = range.coefficients;
        // NASA9 Cp/R has one constant term, c[2], and six temperature-dependent terms.
        return c[2] > 0 && c[0] == 0 && c[1] == 0 && c[3] == 0 && c[4] == 0 &&
               c[5] == 0 && c[6] == 0 && temperature <= range.maximum_K;
    }

    static void warn_atomic_extension(const Species& row, double temperature, std::vector<std::string>& warnings) {
        std::ostringstream warning;
        warning.imbue(std::locale::classic());
        warning << std::setprecision(12) << "ASTRA.BAS: " << row.name << " при T=" << temperature
                << " K — экстраполяция ниже исходной границы "
                << row.intervals.front().minimum_K
                << " K с постоянной теплоёмкостью. Учтена только газовая фаза.";
        warnings.push_back(warning.str());
    }

    bool can_extend_atomic_overlay(double temperature, const ElementVector& free, const DosResult& constraints) const {
        if (!direct_atomic_overlay_ || !(temperature > 0)) return false;
        // Check the whole current composition. A new molecular species or
        // a condensate cannot inherit the single-atom continuation.
        for (const auto& group : groups_)
            if (!group.original && bas_row_needed(group.name,rows_[group.rows.front()].atoms,free,constraints))
                return false;
        bool below = false;
        for (const auto& row : base_) {
            budget_.checkpoint();
            if (!bas_row_needed(row,free,constraints)) continue;
            if (!atomic_bas_fit(row,temperature)) return false;
            below = below || temperature < row.intervals.front().minimum_K;
        }
        return below;
    }

    bool can_extend_atomic_bas(double temperature, const ElementVector& composition,
                               const std::vector<std::size_t>& positions) const {
        if (overlay_ || strict_source_ != "ASTRA.BAS" || !(temperature > 0)) return false;
        std::array<bool,element_count> covered{};
        bool below = false;
        for (const auto& group : groups_) {
            const auto& row = rows_[group.rows.front()];
            if (positions[group.rows.front()]==rows_.size()) continue;
            if (group.rows.size() != 1 || !atomic_bas_fit(row,temperature)) return false;
            // group_astra_records validates neutral gas identity, atom counts and the single source interval.
            const auto index = *element_index(row.name);
            if (covered[index]) return false;
            covered[index] = true;
            below = below || temperature < row.intervals.front().minimum_K;
        }
        for (std::size_t i=0; i<composition.size(); ++i)
            if (composition[i] > 0 && !covered[i]) return false;
        return below;
    }

    std::optional<std::size_t> exterior_row(const AstraSpeciesRows& group, double temperature) const {
        auto lowest = group.rows.front();
        auto highest = lowest;
        // Strict comparisons retain the first source row at a tied outer bound.
        for (auto index : group.rows) {
            const auto& range = rows_[index].intervals.front();
            if (range.minimum_K < rows_[lowest].intervals.front().minimum_K) lowest = index;
            if (range.maximum_K > rows_[highest].intervals.front().maximum_K) highest = index;
        }
        if (temperature < rows_[lowest].intervals.front().minimum_K) return lowest;
        if (temperature > rows_[highest].intervals.front().maximum_K) return highest;
        return std::nullopt;
    }

    const std::vector<Species>& rows_;
    bool overlay_;
    bool automatic_installed_overlay_;
    bool direct_atomic_overlay_;
    bool fixed_nickel_vapor_=false;
    const CalculationBudget& budget_;
    const std::string strict_source_;
    std::vector<AstraSpeciesRows> groups_;
    std::set<std::string> excluded_;
    std::vector<bool> omitted_;
    std::vector<Species> base_;
    std::map<const Species*, std::size_t> slots_;
    std::map<std::string,Species> phase_sources_;
    std::map<std::string,std::string> aliases_;
    std::set<std::string> bas_condensates_;
};

constexpr char ion_bas_kind[] = "mixed_pinned_nasa_astra_unverified";
constexpr char local_bas_kind[] = "local_astra_bas_unverified";

void validate_bas_snapshot(const DosJob& job, const std::vector<Species>& snapshot) {
    const bool incomp=job.incomp_base && &snapshot==&job.incomp_base->rows;
    const auto inventories=incomp ? incomp_bas_inventories(job) : job.mx_catalog ? mx_bas_inventories(job) :
        job.nosol_catalog ? nosol_bas_inventories(job) :
        job.shock_catalog ? shock_bas_inventories(job) :
        job.inverse_bas_species ? inverse_bas_inventories(job) : ionized_bas_inventories(job);
    if (inventories.empty()) throw std::runtime_error("ASTRA.BAS: unsupported job for grouped catalog");
    const auto* index=incomp ? job.incomp_base->index.get() :
        job.nosol_catalog ? job.nosol_catalog->index.get() : job.local_astra_index.get();
    std::set<std::string> expected;
    if(index) {
        for(const auto& entry:index->intervals)expected.insert(entry.first);
    } else {
        const auto names=job.ionized ? astra_bas_ionized_names(inventories) : astra_bas_neutral_names(inventories);
        expected.insert(names.begin(),names.end());
    }
    if (snapshot.size()!=expected.size()) throw std::runtime_error("ASTRA.BAS: incomplete mixture snapshot");
    const bool astra_electron=job.ionized &&
        std::any_of(snapshot.begin(),snapshot.end(),[](const auto& row){return row.charge>0;});
    for (const auto& species : snapshot) {
        const auto phase_ranges=index ? index->condensed_intervals(species.name) : astra_bas_condensed_intervals(species.name);
        if (!expected.erase(species.name) || species.condensed!=(phase_ranges!=0) || species.synthetic || species.intervals.empty() ||
            (phase_ranges && species.intervals.size()!=phase_ranges) ||
            (index && species.intervals.size()!=index->intervals.at(species.name)))
            throw std::runtime_error("ASTRA.BAS: unexpected record in mixture");
        const bool electron=species.name=="e-";
        const int charge=species.name.back()=='-' ? -1 : species.name.back()=='+' ? 1 : 0;
        const auto formula=species.name.substr(0,species.name.size()-(phase_ranges ? 3 : charge ? 1 : 0));
        const auto atoms=electron ? ElementVector{} : formula_atoms(formula);
        if (index && !electron && std::none_of(inventories.begin(),inventories.end(),[&](const auto& mix){
            return dos_species_compatible(atoms,mix);
        }))throw std::runtime_error("ASTRA.BAS: species outside the mixture inventory: "+species.name);
        if (species.charge!=charge || species.atoms!=atoms)
            throw std::runtime_error("ASTRA.BAS: incorrect atom count or charge for "+species.name);
        const Species* pinned=electron ? &(astra_electron ? astra_default_electron() : find_species(nasa_species(),"e-")) : nullptr;
        if (pinned ? (species.reference!=pinned->reference || species.intervals.size()!=pinned->intervals.size()) :
                     (species.reference!="local_astra_bas_unverified"))
            throw std::runtime_error("ASTRA.BAS: unexpected source for "+species.name);
        for (std::size_t i=0; i<species.intervals.size(); ++i) {
            const auto& range=species.intervals[i];
            if (range.origin!=IntervalOrigin::source || !std::isfinite(range.minimum_K) || !std::isfinite(range.maximum_K) ||
                !(range.minimum_K>0 && range.maximum_K>range.minimum_K) ||
                !std::all_of(range.coefficients.begin(),range.coefficients.end(),[](double value){return std::isfinite(value);}) ||
                (i && range.minimum_K!=species.intervals[i-1].maximum_K &&
                 !astra_bas_rounding_gap(species.name,species.intervals[i-1].maximum_K,range.minimum_K)))
                throw std::runtime_error("ASTRA.BAS: invalid interval in mixture for "+species.name);
            if (pinned && (range.minimum_K!=pinned->intervals[i].minimum_K || range.maximum_K!=pinned->intervals[i].maximum_K ||
                           range.coefficients!=pinned->intervals[i].coefficients))
                throw std::runtime_error("ASTRA.BAS: electron data must match the selected reference");
        }
    }
}

std::string bas_phase_warning(const std::vector<Species>& catalog,const DosResult& result) {
    std::set<std::string> phases;
    for (const auto& row:catalog) if(row.condensed &&
        std::find(result.excluded_species.begin(),result.excluded_species.end(),row.name)==result.excluded_species.end() &&
        std::none_of(result.fixed_species.begin(),result.fixed_species.end(),[&](const auto& f){return f.first==row.name;}))
        phases.insert(row.name);
    if(phases.empty() && (!result.excluded_species.empty() || !result.fixed_species.empty()))
        return "Свободных конденсированных фаз ASTRA.BAS для этих условий нет.";
    if(phases.empty())return "Конденсированные фазы из ASTRA.BAS в этом наборе не учтены.";
    std::string names;
    for(const auto& name:phases)names+=(names.empty() ? "" : ", ")+name;
    return "Проверяемые конденсированные фазы ASTRA.BAS — "+names+". Фактическое количество каждой фазы определяется для каждой точки.";
}

Result& inverse_state(SegmentAttempt& attempt) {
    return attempt.hp ? attempt.hp->tp_result : attempt.uv ? attempt.uv->tv_result :
           attempt.ps ? attempt.ps->tp_result : attempt.vs.value().tv_result;
}

// A bracket only a few binary64 values wide can be checked exhaustively
// within the existing per-point segment budget. Do not sample a prefix of
// a wider bracket and infer agreement across the unexamined temperatures.
bool can_enumerate_bracket(double lo,double hi) {
    constexpr auto count=SegmentPlannerLimits{}.max_segments_per_point;
    if(!(lo>0 && hi>lo) || hi-lo>hi*std::numeric_limits<double>::epsilon()*count)return false;
    for(std::size_t i=0;i<count && lo<hi;++i)lo=std::nextafter(lo,hi);
    return lo==hi;
}

static void warn_candidate_traces(DosPoint& point) {
    if(std::any_of(point.temperature_candidates.begin(),point.temperature_candidates.end(),[](const auto& state) {
        return std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return a.trace;});
    }))point.warnings.push_back("В вариантах решения есть следы веществ ниже численного диапазона. Их вклад в балансы и свойства смеси пренебрежимо мал.");
}

static MXCatalogScope mx_scope(const std::vector<ElementVector>& feeds,const std::vector<Species>& data,
        const DosResult& constraints,const CalculationBudget& budget,const std::vector<std::string>& requested={}) {
    MXCatalogScope scope;
    for(const auto& feed:feeds) {
        budget.checkpoint();
        try {scope.free_feeds.push_back(dos_fixed_inventory(feed,constraints.fixed_species,data).free);}
        catch(const std::runtime_error&) {
            // The point loop reports an invalid FIX balance. This
            // row must not change the model used by valid rows.
        }
    }
    for(const auto& row:data) {
        budget.checkpoint();
        if(!requested.empty() && std::find(requested.begin(),requested.end(),row.name)==requested.end() &&
           std::none_of(constraints.fixed_species.begin(),constraints.fixed_species.end(),[&](const auto& item){
               return item.first==row.name;
           })) {
            scope.inactive.insert(row.name);
            continue;
        }
        if(std::none_of(scope.free_feeds.begin(),scope.free_feeds.end(),[&](const auto& free){
            return bas_row_needed(row,free,constraints);
        }))scope.inactive.insert(row.name);
    }
    return scope;
}

static void limit_mx_range(std::optional<MXSearchRange> range,DosOptions& opts,std::vector<std::string>& warnings) {
    if(!range)return;
    const auto [lo,hi]=*range;
    std::ostringstream warning;
    warning.imbue(std::locale::classic());
    warning<<std::setprecision(15)<<"MX: поиск по ASTRA.BAS ограничен диапазоном ";
    if(lo>opts.t_min) {
        const double edge=std::nextafter(lo,opts.t_min);
        warning<<edge<<" < T ≤ "<<hi<<" К. Участок "<<opts.t_min<<" ≤ T ≤ "<<edge
               <<" К не проверен: для раствора нужны однозначно жидкие фазы Na и NaF.";
    } else warning<<lo<<"–"<<hi<<" К.";
    if(hi<opts.t_max)warning<<" Участок "<<hi<<" < T ≤ "<<opts.t_max<<" К не проверен из-за границ термоданных.";
    warning<<" Возможны другие решения.";
    warnings.push_back(warning.str());
    opts.t_min=lo;
    opts.t_max=hi;
}

struct MXIncompleteSearch final : std::runtime_error { using std::runtime_error::runtime_error; };
struct MXRequiredGasGap {};
struct MXMissingCarrier final : std::runtime_error { using std::runtime_error::runtime_error; };
struct MXPhaseChange final : PhaseRefinementError {
    MXPhaseChange() : PhaseRefinementError("MX bracket changes active phases") {}
};

// Keep phase-search failures distinct from the TP errors that HP can
// discard while scanning for a bracket. MX refines the interval itself.
struct MXPurePhaseFailure final : PhaseRefinementError { using PhaseRefinementError::PhaseRefinementError; };

// The MX solvers certify composition, charge, active groups and the target
// independently on each interval. A polynomial join belongs to its own
// probe. In particular a jump across the target does not bracket a root.
static SegmentAttempt solve_mx_segments(const DosJob& job,DosPoint& point,double lo,double hi,
        const std::vector<Species>& data,const CalculationBudget& budget,
        const std::function<SegmentAttempt(double,double,InverseDomain)>& solve_interval,
        const std::vector<std::string>& candidates,
        const std::function<void(const Result&,DosPoint&)>& check_source={}) {
    std::set<double> nodes;
    if(!job.mx_catalog && !job.astra_overlay_database)return solve_interval(lo,hi,InverseDomain::interval);
    for(const auto& name:candidates) {
        budget.checkpoint();
        const auto& row=find_species(data,name);
        if(job.astra_overlay_database) {
            // Include the ends of the requested range when the exact
            // endpoint uses different coefficients than its neighbour.
            const auto add=[&](double t) {
                if(t<lo || t>hi)return;
                budget.checkpoint();
                const auto* at=thermo_interval_at(row,t);
                if((t>lo && at!=thermo_interval_at(row,std::nextafter(t,lo))) ||
                   (t<hi && at!=thermo_interval_at(row,std::nextafter(t,hi))))nodes.insert(t);
            };
            for(const auto& fit:row.intervals) {add(fit.minimum_K);add(fit.maximum_K);}
            for(const auto& fit:row.astra_point_fits)add(fit.minimum_K);
        } else if(row.reference!="local_astra_bas_unverified")continue;
        if(!job.astra_overlay_database)for(size_t i=1;i<row.intervals.size();++i) {
            const double t=row.intervals[i].minimum_K;
            if(t>=lo && t<=hi && row.intervals[i-1].maximum_K==t)nodes.insert(t);
        }
        if(row.astra_transition_fits)for(double t:astra_transition_boundaries(row))
            if(t>=lo && t<=hi)nodes.insert(t);
    }

    const std::string source=job.astra_overlay_database ? "Incomp END" : "ASTRA.BAS";
    // A group cannot change its species mapping in evaluate_mx. Preserve
    // distinct temperatures unless every intervening binary64 value also
    // met the target with the same active species and there is a single node.
    const auto adjacent=[&](const Result& a,const Result& b) {
        if(std::nextafter(a.temperature_K,b.temperature_K)!=b.temperature_K)return false;
        if(job.astra_overlay_database)for(const auto& item:a.amounts) {
            if(item.moles==0 && !item.trace)continue;
            budget.checkpoint();
            const auto& row=find_species(data,item.name);
            const auto* left=thermo_interval_at(row,a.temperature_K);
            const auto* right=thermo_interval_at(row,b.temperature_K);
            if(!left || !right)return false;
            // Adjacent fits in the same underlying catalog share the
            // exact table node. Keep discontinuous user fits distinct.
            if(left==right || (left->astra_row==~0U && right->astra_row==~0U))continue;
            if(left->coefficients==right->coefficients)continue;
            try {validate_ps_species_intervals(row,a.temperature_K,b.temperature_K);}
            catch(const std::runtime_error&) {return false;}
        }
        return std::equal(a.amounts.begin(),a.amounts.end(),b.amounts.begin(),b.amounts.end(),
                [](const Amount& x,const Amount& y) {
                    return x.name==y.name && x.solution_group==y.solution_group &&
                           (x.moles>0 || x.trace)==(y.moles>0 || y.trace);
                });
    };
    std::vector<SegmentAttempt> run,roots;
    std::optional<std::pair<double,double>> previous_energy;
    std::vector<std::string> energy_jumps;
    const auto finish_run=[&] {
        size_t count=0,node=0;
        for(size_t i=0;i<run.size();++i)if(nodes.count(inverse_state(run[i]).temperature_K)){++count;node=i;}
        // Apply the reporting limit after coalescing verified neighbours.
        if(roots.size()+(count==1?1:run.size())>SegmentExecutionLimits{}.max_results)
            throw std::runtime_error("MX: слишком много решений. Уточните границы поиска температуры.");
        if(count==1)roots.push_back(std::move(run[node]));
        else for(auto& root:run)roots.push_back(std::move(root));
        run.clear();
    };
    size_t subdivisions=0;
    bool unverified=false;
    const auto unresolved=[&](double first,double last,const std::string& reason) {
        unverified=true;
        std::ostringstream warning;
        warning.imbue(std::locale::classic());
        warning<<std::setprecision(std::numeric_limits<double>::max_digits10)
               <<"MX: на участке "<<first<<"–"<<last<<" К "<<reason
               <<". Поиск здесь не завершён. Возможны другие решения.";
        point.warnings.push_back(warning.str());
    };
    const auto numerical_reason=[](const char* description,const std::exception& e) {
        // The exception class selects a retry strategy. A failed trace
        // check does not establish a singularity or a phase cycle.
        if(std::string_view(e.what())==mx_trace_balance_failure)
            description="не подтверждён баланс следовых количеств";
        return std::string(description)+" ("+e.what()+")";
    };
    // Keep pending brackets on the heap. Recursing in an exception
    // handler exhausts the Windows thread stack at phase boundaries.
    std::vector<std::pair<double,double>> pending;
    const auto subdivide=[&](double first,double last) {
        const double mid=first+(last-first)/2;
        if(last-first<=mid*1e-7 || subdivisions>=SegmentPlannerLimits{}.max_segments_per_point)return false;
        ++subdivisions;
        // Visit the lower half first so consecutive roots stay ordered.
        pending.emplace_back(mid,last);
        pending.emplace_back(first,mid);
        return true;
    };
    const auto probe=[&](double lower,double upper) {
        pending.emplace_back(lower,upper);
        while(!pending.empty()) {
            budget.checkpoint();
            const auto [first,last]=pending.back();
            pending.pop_back();
            try {
                auto result=solve_interval(first,last,first==last?InverseDomain::table_node:InverseDomain::interval);
                // Both children check the common midpoint. Keep only one copy.
                if(!run.empty() && inverse_state(run.back()).temperature_K==inverse_state(result).temperature_K)continue;
                if(!run.empty() && !adjacent(inverse_state(run.back()),inverse_state(result)))finish_run();
                run.push_back(std::move(result));
            } catch(const MXVolumeBracketMiss& miss) {
                if(!job.uv)continue;
                // Only compare adjacent, independently verified values. A
                // failed probe or an unexamined gap cannot establish a jump.
                if(previous_energy) {
                    const auto [t,a]=*previous_energy;
                    const double other=miss.lower_K,b=miss.lower_value;
                    if(t<other && std::nextafter(t,other)==other && (nodes.count(t) || nodes.count(other)) &&
                       std::min(a,b)<miss.target && miss.target<std::max(a,b)) {
                        std::ostringstream warning;
                        warning.imbue(std::locale::classic());
                        warning<<std::setprecision(std::numeric_limits<double>::max_digits10)
                               <<"MX: скачок U на стыке таблиц "<<source<<". При "<<t<<" К U = "<<a/1000
                               <<" кДж/кг, при "<<other<<" К U = "<<b/1000
                               <<" кДж/кг. Заданная энергия находится между этими значениями.";
                        energy_jumps.push_back(warning.str());
                    }
                }
                previous_energy=std::make_pair(miss.upper_K,miss.upper_value);
            } catch(const InverseRootNotBracketed&) {
                // A verified target miss. Invalid data, failed verification,
                // deadline and cancellation still terminate this point.
            } catch(const MXRequiredGasGap&) {
                // The exact missing interval is already reported per gas.
                unverified=true;
            } catch(const MXMissingCarrier& e) {
                unresolved(first,last,e.what());
            } catch(const MXPhaseChange&) {
                if(first==last)throw;
                if(subdivide(first,last))continue;
                // A change of active phases rules out interpolation. Both
                // endpoints can still independently satisfy the target.
                pending.emplace_back(last,last);
                pending.emplace_back(first,first);
                unresolved(first,last,"меняется набор активных фаз");
            } catch(const MXPurePhaseFailure& e) {
                if(subdivide(first,last))continue;
                unresolved(first,last,e.what());
            } catch(const MXPressureResolutionError&) {
                unresolved(first,last,"не удалось подобрать давление с требуемой точностью по объёму газа");
            } catch(const MXPhaseIndeterminate&) {
                unresolved(first,last,"устойчивость активных фаз не подтверждена");
            } catch(const TPSingularError& e) {
                unresolved(first,last,numerical_reason("вырожденная система уравнений",e));
            } catch(const MXActiveSetStall& e) {
                unresolved(first,last,numerical_reason("не удалось определить набор активных фаз",e));
            }
        }
    };
    const auto between=[&](double first,double last) {
        if(first>last)return;
        if(!can_enumerate_bracket(first,last))return probe(first,last);
        for(double t=first;;t=std::nextafter(t,last)) {
            probe(t,t);
            if(t==last)break;
        }
    };
    double first=lo;
    for(double node:nodes) {
        if(first<node)between(first,std::nextafter(node,first));
        probe(node,node);
        first=std::nextafter(node,std::numeric_limits<double>::infinity());
    }
    between(first,hi);
    finish_run();
    budget.checkpoint();
    if(roots.empty())point.warnings.insert(point.warnings.end(),energy_jumps.begin(),energy_jumps.end());
    if(roots.empty() && unverified)
        throw MXIncompleteSearch("MX: поиск не завершён, решение не подтверждено. Уточните границы с учётом предупреждений.");
    if(roots.empty())throw InverseRootNotBracketed("MX: на участках "+source+" и их границах решение не найдено.");

    if(check_source)for(auto& root:roots) {
        DosPoint diagnostic;
        diagnostic.incomp_bas=point.incomp_bas;
        check_source(inverse_state(root),roots.size()==1 ? point : diagnostic);
    }
    if(roots.size()==1)return std::move(roots.front());
    for(auto& root:roots)point.temperature_candidates.push_back(std::move(inverse_state(root)));
    warn_candidate_traces(point);
    throw std::runtime_error("MX по "+source+": найдено несколько решений. Уточните границы поиска температуры.");
}

// Report a jump only between adjacent temperatures verified independently
// by the node probe and the solver on the open interval. A shorter bracket,
// missing fit or failed equilibrium cannot be used to fill the gap.
std::string astra_target_gap(const SegmentPointPlan& plan,const SegmentPointExecution& attempts,
        const std::vector<const Species*>& required,const CalculationBudget* budget) {
    const auto& input=plan.input;
    const bool entropy=input.mode==SegmentMode::ps || input.mode==SegmentMode::vs;
    const double target=entropy?input.target_entropy_J_per_K:input.target_energy_J;
    for(std::size_t i=0;i<plan.segments.size();++i) {
        if(budget)budget->checkpoint();
        const auto& part=attempts.segments.at(i);
        if(part.status!=SegmentAttemptStatus::failed || !part.unmatched_endpoints)continue;
        const auto& ends=*part.unmatched_endpoints;
        for(const auto j:{i,i+1}) {
            const auto& node=attempts.boundaries.at(j);
            if(node.status!=SegmentAttemptStatus::failed || !node.unmatched_property_SI)continue;
            double t=plan.boundaries.at(j).temperature_K,a=*node.unmatched_property_SI;
            double other=j==i?ends.lower_K:ends.upper_K,b=j==i?ends.lower_SI:ends.upper_SI;
            if(other==t || std::nextafter(t,other)!=other || !std::isfinite(b) ||
               !(std::min(a,b)<target && target<std::max(a,b)))continue;
            if(!std::all_of(required.begin(),required.end(),[&](const Species* species) {
                return thermo_interval_at(*species,t) && thermo_interval_at(*species,other);
            }))continue;
            if(t>other) {std::swap(t,other);std::swap(a,b);}
            const std::string symbol=entropy?"S":input.mode==SegmentMode::uv?"U":"I";
            const std::string unit=entropy?" кДж/(кг·К)":" кДж/кг";
            return " Скачок "+symbol+" на стыке таблиц. При "+report_coordinate(t)+" К "+symbol+" = "+
                   report_coordinate(a/1000)+unit+", при "+report_coordinate(other)+" К "+symbol+" = "+
                   report_coordinate(b/1000)+unit+". Заданное значение "+report_coordinate(target/1000)+
                   unit+" находится между ними.";
        }
    }
    return {};
}

// The polynomials on opposite sides of an ASTRA join can have different H or
// S. Reuse the verified searches on open intervals and their separate probes
// at exact boundaries. Never interpolate a root through a jump.
std::unique_ptr<SegmentAttempt> solve_astra_segments(const SegmentPointInput& input,double lo,double hi,
        const std::vector<Species>& data,const CalculationBudget* budget,const std::string& source,
        const std::vector<const Species*>& required,DosPoint& point,
        const std::function<void(DosPoint&,double)>& check_source={},std::string* boundary_values=nullptr,
        bool* below_target_at_max=nullptr) {
    SegmentExecutionLimits limits;
    if (source!="ASTRA.BAS") {
        // A nested replacement can split an existing interval in three.
        limits.planner.max_intervals_per_species=2*max_astra_thermo_records+8;
        limits.planner.max_segments_per_point=2*max_astra_thermo_records+128;
    }
    std::vector<SegmentPointInput> requests{input};
    const bool prefer_table_node=source=="ASTRA.BAS" || source=="Incomp";
    if(prefer_table_node && can_enumerate_bracket(lo,hi)) {
        for(double t=std::nextafter(lo,hi);t<hi;t=std::nextafter(t,hi))
            requests.front().additional_boundaries_K.push_back(t);
    }
    auto search=execute_segment_search(requests,lo,hi,data,limits,budget);
    if(budget)budget->checkpoint();
    auto& attempts=search.points.at(0);
    const auto& plan=search.plan.points.at(0);
    if(!plan.error.empty())throw std::runtime_error(plan.error);
    const auto covered=[&](double t) {
        return std::all_of(required.begin(),required.end(),[&](const Species* species) {
            return thermo_interval_at(*species,t)!=nullptr;
        });
    };
    const auto unverified=[&](const std::string& reason,const SegmentCoverage& coverage,double a,double b) {
        if(reason.empty() || reason==segment_not_examined)
            return std::runtime_error(search.stop_reason);
        std::ostringstream message;
        message.imbue(std::locale::classic());
        message<<source<<": "<<std::setprecision(15);
        if(a==b)message<<"T = "<<a<<" К. ";
        else message<<a<<" < T < "<<b<<" К. ";
        if(!coverage.free_unavailable.empty()) {
            message<<"Нет термоданных для ";
            bool first=true;
            for(const auto index:coverage.free_unavailable) {
                if(!first)message<<", ";
                message<<plan.species.at(index).name;
                first=false;
            }
            message<<". ";
        }
        message<<reason;
        return std::runtime_error(message.str());
    };
    struct LocalRoot {
        SegmentBoundaryAttempt* edge;
        SegmentAttempt* segment;
        Result& state() const { return edge ? *edge->state : inverse_state(*segment); }
        double temperature() const { return state().temperature_K; }
    };
    std::vector<LocalRoot> roots;
    bool reported_coverage=false;
    const auto unavailable=[&](const SegmentCoverage& c) {
        // A broad V,U range can start below the electron or the neutral
        // carrier data. Such a segment cannot contain an admissible root.
        if(input.ionized_overlay && c.missing_ion_coverage && !c.free_unavailable.empty()) {
            if(!reported_coverage) {
                point.warnings.push_back("Incomp: пропущены температуры без полного набора данных для ионизации. "+c.reason);
                reported_coverage=true;
            }
            return true;
        }
        return (c.free_available.empty() && !c.fully_fixed) || !c.fixed_unavailable.empty();
    };
    // Empty open intervals need no search. A lone representable temperature
    // still needs an exact probe, just like either of its two endpoints.
    for (const auto& segment:plan.segments) {
        if (segment.first_interior_K!=segment.last_interior_K) continue;
        auto probe=execute_segment_search({input},segment.lower_K,segment.first_interior_K,data,limits,budget);
        if(budget)budget->checkpoint();
        if(unavailable(probe.plan.points.at(0).boundaries.at(1).coverage)) continue;
        attempts.boundaries.push_back(std::move(probe.points.at(0).boundaries.at(1)));
    }
    const auto same_endpoint=[&](const Result& boundary,const Result& neighbor) {
        const double first=boundary.temperature_K,second=neighbor.temperature_K;
        if(std::nextafter(first,second)!=second)return false;
        // Both probes must have passed the target and balance checks
        // independently. Preserve different phase sets even at a knot.
        const auto activity=[&](const Result& state) {
            std::map<std::string_view,bool> active;
            for(const auto& item:state.amounts) {
                if(budget)budget->checkpoint();
                const bool present=item.moles>0 || item.trace;
                // At the last Incomp fit a condensate may have exactly zero
                // amount and be unavailable one representable step later.
                if(source=="Incomp" && item.condensed && !present)continue;
                active.emplace(item.name,present);
            }
            return active;
        };
        const auto present=activity(boundary);
        if(present!=activity(neighbor))return false;
        for(const auto& item:plan.species) {
            if(budget)budget->checkpoint();
            const auto& species=find_species(data,item.name);
            const auto* a=thermo_interval_at(species,first);
            const auto* b=thermo_interval_at(species,second);
            if(a==b)continue;
            const auto n=present.find(item.name);
            if(source=="Incomp" && species.condensed && n==present.end())continue;
            if(!a || !b)return false;
            if(n!=present.end() && !n->second)continue;
            // The installed ASTRA tables own their exact endpoints.
            // Adjacent binary64 temperatures can both match the target
            // even when a trace jumps between two fitted polynomials.
            // Keep the node's state intact. Private fits remain strict.
            // An Incomp replacement tags its own fits with a row number.
            // Retain the BAS rule only when both sides use the base fits.
            if(source=="ASTRA.BAS" || (point.incomp_bas && a->astra_row==~0U && b->astra_row==~0U))continue;
            // Two adjacent temperatures on continuous fits can both meet
            // the residual tolerance. Retain the exact shared boundary.
            try {validate_ps_species_intervals(species,(std::min)(first,second),(std::max)(first,second));}
            catch(const std::runtime_error&) {return false;}
        }
        return true;
    };
    for(std::size_t i=0;i<attempts.boundaries.size();++i) {
        if(i<plan.boundaries.size() && unavailable(plan.boundaries[i].coverage))continue;
        auto& attempt=attempts.boundaries[i];
        if(attempt.status==SegmentAttemptStatus::unverified) {
            if(i>=plan.boundaries.size())throw std::runtime_error(source+": "+attempt.reason+" "+search.stop_reason);
            const auto& boundary=plan.boundaries[i];
            throw unverified(attempt.reason,boundary.coverage,boundary.temperature_K,boundary.temperature_K);
        }
        if(attempt.status!=SegmentAttemptStatus::root || !covered(attempt.state->temperature_K))continue;
        roots.push_back({&attempt,nullptr});
    }
    for(std::size_t i=0;i<attempts.segments.size();++i) {
        if(!plan.segments[i].has_search_interval || unavailable(plan.segments[i].coverage))continue;
        auto& attempt=attempts.segments[i];
        if(attempt.status==SegmentAttemptStatus::unverified) {
            const auto& segment=plan.segments[i];
            throw unverified(attempt.reason,segment.coverage,segment.lower_K,segment.upper_K);
        }
        if(attempt.status!=SegmentAttemptStatus::root || !covered(inverse_state(attempt).temperature_K))continue;
        roots.push_back({nullptr,&attempt});
    }
    if(roots.empty()) {
        // A different NoSol composition can force a segmented search for
        // the whole grid. Report a candidate list only if it applied to
        // every probe, including the exact table boundaries.
        if(source=="NoSol NASA" && point.candidates.empty() && !plan.boundaries.empty() &&
           search.stop_reason==segment_search_finished) {
            const auto& first=plan.boundaries.front().coverage;
            const auto same_products=[&](const auto& probe) {
                if(budget)budget->checkpoint();
                const auto& c=probe.coverage;
                return !c.missing_ion_coverage && c.fixed_unavailable.empty() &&
                       c.fixed_available==first.fixed_available && c.free_available==first.free_available;
            };
            if(!first.free_available.empty() &&
               std::all_of(plan.boundaries.begin(),plan.boundaries.end(),same_products) &&
               std::all_of(plan.segments.begin(),plan.segments.end(),same_products))
                for(const auto id:first.free_available)point.candidates.push_back(plan.species.at(id).name);
        }
        // Only a completed trial at the upper endpoint can prioritize
        // a hotter range. This is a search hint, not a monotonicity test.
        if(below_target_at_max && input.mode==SegmentMode::uv && search.stop_reason==segment_search_finished &&
           !plan.boundaries.empty() && attempts.boundaries.size()==plan.boundaries.size() &&
           plan.boundaries.back().temperature_K==hi && !unavailable(plan.boundaries.back().coverage) && covered(hi)) {
            const auto& end=attempts.boundaries.back();
            *below_target_at_max=end.status==SegmentAttemptStatus::failed && end.unmatched_property_SI &&
                                 *end.unmatched_property_SI<input.target_energy_J;
        }
        // Never suggest a temperature by extrapolating a private fit.
        // Show only checked values inside the common data range. An
        // automatic V,U retry replaces the values from the first pass.
        if(boundary_values)boundary_values->clear();
        if(boundary_values && source=="ASTRA.BAS" && search.stop_reason==segment_search_finished) {
            *boundary_values=astra_target_gap(plan,attempts,required,budget);
        } else if(boundary_values && search.stop_reason==segment_search_finished && attempts.boundaries.size()>=plan.boundaries.size()) {
            const auto n=plan.boundaries.size();
            std::size_t first=n,last=n;
            for(std::size_t i=0;i<n;++i) {
                if(budget)budget->checkpoint();
                const auto& attempt=attempts.boundaries.at(i);
                if(attempt.status!=SegmentAttemptStatus::failed || !attempt.unmatched_property_SI ||
                   !covered(plan.boundaries[i].temperature_K))continue;
                if(first==n)first=i;
                last=i;
            }
            if(first!=n) {
                const bool entropy=input.mode==SegmentMode::ps || input.mode==SegmentMode::vs;
                const char* symbol=entropy?"S":input.mode==SegmentMode::uv?"U":"I";
                const char* unit=entropy?" кДж/(кг·К)":" кДж/кг";
                std::ostringstream details;
                details.imbue(std::locale::classic());
                details<<std::setprecision(12)<<" Задано "<<symbol<<" = "
                       <<(entropy?input.target_entropy_J_per_K:input.target_energy_J)/1000<<unit<<".";
                for(const auto i:{first,last}) {
                    details<<" При "<<plan.boundaries[i].temperature_K<<" К получено "<<symbol<<" = "
                           <<*attempts.boundaries[i].unmatched_property_SI/1000<<unit<<".";
                    if(first==last)break;
                }
                *boundary_values=details.str();
            }
        }
        return {};
    }
    std::sort(roots.begin(),roots.end(),[](const auto& a,const auto& b){return a.temperature()<b.temperature();});
    const auto table_edge=[&](const LocalRoot& root) {
        if(!root.edge)return false;
        const double t=root.temperature();
        for(const auto& item:plan.species)
            for(const auto& range:item.intervals_K)
                if(t==range[0] || t==range[1])return true;
        const auto& extra=input.additional_boundaries_K;
        return std::find(extra.begin(),extra.end(),t)!=extra.end();
    };
    std::vector<LocalRoot> distinct;
    std::size_t next_run=0;
    bool selected_node=false;
    for(std::size_t i=0;i<roots.size();) {
        if(prefer_table_node && i==next_run) {
            // Only a consecutive run of independently verified solutions
            // with a single real table node has a preferred representative.
            next_run=i+1;
            while(next_run<roots.size() && same_endpoint(roots[next_run-1].state(),roots[next_run].state()))
                ++next_run;
            if(next_run==i+1) {
                distinct.push_back(roots[i++]);
                continue;
            }
            const LocalRoot* node=nullptr;
            bool multiple_nodes=false;
            for(auto j=i;j<next_run;++j) {
                if(!table_edge(roots[j]))continue;
                if(node) {multiple_nodes=true;break;}
                node=&roots[j];
            }
            if(node) {
                if(multiple_nodes)distinct.insert(distinct.end(),roots.begin()+i,roots.begin()+next_run);
                else {
                    distinct.push_back(*node);
                    selected_node=true;
                }
                i=next_run;
                continue;
            }
            // If the node itself failed the target, keep the usual handling
            // of adjacent probes that agree on a single polynomial.
        }
        const auto& first=roots[i++];
        if(i<roots.size() && (first.edge || roots[i].edge) && same_endpoint(first.state(),roots[i].state())) {
            const auto& next=roots[i++];
            // Both immediate neighbours may match the same exact node, even
            // when the user has set those neighbours as the search limits.
            // Compare each to the node. Never chain across a longer run.
            if(next.edge && i<roots.size() && same_endpoint(next.state(),roots[i].state())) {
                const auto& last=roots[i++];
                // A lone interior probe is also stored with the boundaries.
                // Prefer a real table node at either limit over that probe.
                if(table_edge(next))distinct.push_back(next);
                else if(table_edge(first))distinct.push_back(first);
                else if(table_edge(last))distinct.push_back(last);
                else distinct.push_back(next);
            } else if(!first.edge || (table_edge(next) && !table_edge(first)))distinct.push_back(next);
            else distinct.push_back(first);
        } else distinct.push_back(first);
    }
    // A verified boundary can replace its immediate neighbour during
    // deduplication. Retain the declining-branch warning in that case.
    const bool decreasing=std::any_of(roots.begin(),roots.end(),[](const auto& candidate) {
        return candidate.segment && candidate.segment->decreasing_entropy;
    });
    if(decreasing)point.warnings.push_back("Ni(c) около 700 К. Энтропия смеси убывает с ростом температуры при положительной табличной теплоёмкости. Решение на убывающем участке подтверждено прямым расчётом. Объём учитывает только газ.");
    if(source=="ASTRA.BAS" && (distinct.size()>1 || !selected_node))
        point.warnings.push_back("Поиск по ASTRA.BAS выполнен отдельно на участках между границами полиномов и на самих границах. Единственность решения не подтверждена.");
    if(distinct.size()>1) {
        std::vector<Result> alternatives;
        alternatives.reserve(distinct.size());
        for(const auto& candidate:distinct) {
            if(budget)budget->checkpoint();
            if(check_source) {
                DosPoint diagnostic;
                check_source(diagnostic,candidate.temperature());
            }
            alternatives.push_back(std::move(candidate.state()));
        }
        point.temperature_candidates=std::move(alternatives);
        warn_candidate_traces(point);
        throw std::runtime_error(source+": найдено несколько решений. Уточните границы поиска температуры.");
    }
    const auto& root=distinct.front();
    if(check_source)check_source(point,root.temperature());
    if(root.segment)return std::make_unique<SegmentAttempt>(std::move(*root.segment));
    auto* edge=root.edge;
    const double t=edge->state->temperature_K;
    auto out=std::make_unique<SegmentAttempt>();
    out->status=SegmentAttemptStatus::root;
    out->reason=edge->reason;
    out->decreasing_entropy=decreasing;
    if(input.mode==SegmentMode::hp)
        out->hp=HPResult{std::move(*edge->state),input.target_energy_J,edge->residual_J,edge->energy_scale_J,{t,t},0,"user_direct",{}};
    else if(input.mode==SegmentMode::uv)
        out->uv=UVResult{std::move(*edge->state),input.target_energy_J,edge->residual_J,edge->energy_scale_J,{t,t},0,{}};
    else if(input.mode==SegmentMode::ps)
        out->ps=PSResult{std::move(*edge->state),input.target_entropy_J_per_K,edge->entropy_residual_J_per_K,edge->entropy_scale_J_per_K,{t,t},0,{}};
    else
        out->vs=VSResult{std::move(*edge->state),input.target_entropy_J_per_K,edge->entropy_residual_J_per_K,edge->entropy_scale_J_per_K,{t,t},0,{}};
    return out;
}

void remove_table_fixed(std::vector<std::string>& names,const std::vector<std::pair<std::string,double>>& fixed) {
    if(fixed.empty())return;
    names.erase(std::remove_if(names.begin(),names.end(),[&](const auto& name){
        return std::any_of(fixed.begin(),fixed.end(),[&](const auto& item){return item.first==name;});
    }),names.end());
    if(names.empty())throw EmptyCandidateSet("FIX: no free candidate species remain");
}

DosSpeciesDataSource ion_fit_source(const Species& row,const Interval& fit,const char* source) {
    if(fit.origin==IntervalOrigin::astra_polynomial_extension) {
        const auto& original=row.intervals.at(row.intervals.size()-2);
        return {row.name,source,original.minimum_K,original.maximum_K,fit.maximum_K};
    }
    return {row.name,source,fit.minimum_K,fit.maximum_K};
}

// The ionized overlay is a mix of pinned gas data and the active input
// rows. Report the actual fit for each product, including fixed amounts.
void record_ion_overlay(DosPoint& point,const std::vector<Species>& table,double temperature,
        const std::vector<std::pair<std::string,double>>& fixed,const CalculationBudget* budget,
        const std::vector<Species>* merged_rows=nullptr,const Result* state=nullptr) {
    point.ion_catalog_kind=ion_bas_kind;
    const auto record=[&](const std::string& name) {
        if(budget)budget->checkpoint();
        const auto& species=find_species(table,name);
        const auto* fit=thermo_interval_at(species,temperature);
        if(!fit)throw std::runtime_error("Incomp: no active source interval for "+name);
        // In a flow, a merged species holds both the base fits and
        // all user fits. Only the active polynomial identifies the source.
        if(merged_rows && fit->astra_row!=~0U) {
            const auto& original=merged_rows->at(fit->astra_row).intervals.front();
            const bool outside=temperature<original.minimum_K || temperature>original.maximum_K;
            point.ion_species_sources.push_back({name,outside?"Incomp_extrapolated":"Incomp",
                original.minimum_K,original.maximum_K,outside?std::optional<double>{temperature}:std::nullopt});
            return;
        }
        const char* source=species.reference==astra_electron_reference ? astra_electron_reference :
            merged_rows && species.reference==astra_text_reference ? (point.incomp_bas?"ASTRA.BAS":"NASA9_pinned") :
            species.reference==astra_text_reference ? "Incomp" :
            species.reference=="user_supplied_astra_extrapolated_unverified" ? "Incomp_extrapolated" :
            species.reference=="local_astra_bas_unverified" ? "ASTRA.BAS" : "NASA9_pinned";
        point.ion_species_sources.push_back(ion_fit_source(species,*fit,source));
    };
    if(state) {
        for(const auto& amount:state->amounts)record(amount.name);
    } else {
        for(const auto& name:point.candidates)record(name);
        for(const auto& item:fixed)record(item.first);
    }
    if(point.incomp_bas && std::none_of(point.ion_species_sources.begin(),point.ion_species_sources.end(),
        [](const auto& row){return row.source=="NASA9_pinned";}))
        point.ion_catalog_kind="user_supplied_astra_unverified";
}

std::unique_ptr<SegmentAttempt> solve_table_point(AstraPointCatalog& catalog,const std::string& source,
        SegmentPointInput input,const DosOptions& opts,const std::vector<Species>& data,const DosResult& resolved,
        DosPoint& point,const CalculationBudget* budget) {
    const auto& atoms=input.element_moles;
    const auto& fixed=input.fixed_species;
    const auto inventory=dos_fixed_inventory(atoms,fixed,data);
    const auto& free_elements=inventory.free;
    // With no free atoms, a manual list may repeat the fixed products.
    // Validate it against the feed before dropping those bound species.
    auto requested=catalog.candidates_for(opts.candidates,inventory.specified()?atoms:free_elements);
    if(inventory.specified())requested.clear();
    else if(!requested.empty()) {
        // Remove all alternatives before checking for an empty manual list.
        for(const auto& [name,phases]:input.fixed_condensates)
            for(const auto& phase:phases)
                requested.erase(std::remove(requested.begin(),requested.end(),phase),requested.end());
        remove_table_fixed(requested,fixed);
    }
    const bool free_electron=input.ionized &&
        std::none_of(fixed.begin(),fixed.end(),[](const auto& item){return item.first=="e-";});
    if(free_electron && !requested.empty() && std::find(requested.begin(),requested.end(),"e-")==requested.end())
        throw std::runtime_error(source+": добавьте e- в список продуктов или оставьте список пустым.");
    auto mandatory=requested;
    for(const auto& item:fixed)
        if(!input.fixed_condensates.count(item.first))mandatory.push_back(item.first);
    // Require FIX itself and products of the remaining atoms, exactly as
    // in the direct reconstruction. An inactive dimer must not cut a gap
    // in the inverse search after its element has been bound completely.
    const auto* constraints=fixed.empty() ? nullptr : &resolved;
    const auto& relevant=free_elements;
    const auto complete_fix=inventory.specified() ? complete_fix_products(fixed,input.ionized) : std::set<std::string>{};
    auto required=catalog.required_at_solution(data,relevant,mandatory,complete_fix);
    // The segment planner chooses exactly one phase for each FIX. Retain
    // every alternative in a manual catalog without requiring simultaneous fits.
    for(const auto& [name,phases]:input.fixed_condensates)
        mandatory.insert(mandatory.end(),phases.begin(),phases.end());
    // Restrict the search itself to the requested products. Filtering just
    // the final report would leave unrequested species in the equilibrium.
    std::vector<Species> selection;
    const auto boundary_count=input.additional_boundaries_K.size();
    const auto restrict_products=[&](const std::vector<Species>& table) {
        input.manual_candidates=true;
        input.additional_boundaries_K.resize(boundary_count);
        selection.clear();
        std::set<std::string> seen;
        for(const auto& name:mandatory) {
            if(!seen.insert(name).second)throw std::runtime_error("Duplicate candidate: "+name);
            selection.push_back(find_species(table,name));
        }
        for(const auto& name:input.excluded_species)selection.push_back(find_species(table,name));
        for(const auto* species:required) if(!seen.count(species->name)) {
            for(const auto& range:species->intervals) {
                input.additional_boundaries_K.push_back(range.minimum_K);
                input.additional_boundaries_K.push_back(range.maximum_K);
            }
        }
    };
    if(!requested.empty())restrict_products(data);
    const auto check_source=[&](DosPoint& checked,double t) {
        // Check the solved state against the same source-order selection as a
        // direct P,T or V,T job. Report original intervals, not split pieces.
        std::vector<Species> direct;
        // FIX alone does not turn automatic product selection into a manual list.
        catalog.select(t,requested.empty() ? requested : mandatory,true,direct,
                       checked.astra_intervals,checked.astra_overlays,checked.warnings,relevant,constraints,
                       nullptr,complete_fix);
        if(!input.fixed_condensates.empty())select_fixed_phases(checked,resolved,direct,t,t);
        const auto& active_fixed=checked.fixed_species.empty()?fixed:checked.fixed_species;
        const auto at_solution=[&](const std::vector<Species>& table) {
            // A fully assigned atomic inventory may still need free
            // electrons. Keep their source in the inverse report as well.
            if(inventory.specified())return free_electron ?
                std::vector<std::string>{"e-"} : std::vector<std::string>{};
            // The direct reconstruction drops DEL rows. The inverse catalog
            // still knows that a neutral was deliberately excluded.
            const auto& coverage=resolved.job.astra_user_database && !input.excluded_species.empty() ? data : table;
            auto names=input.ionized ? automatic_ion_candidates(free_elements,t,t,table,input.excluded_species,budget,&coverage,active_fixed) :
                                       automatic_candidates(free_elements,t,t,false,table,budget);
            const auto& excluded=input.excluded_species;
            names.erase(std::remove_if(names.begin(),names.end(),[&](const auto& name){
                return std::find(excluded.begin(),excluded.end(),name)!=excluded.end();
            }),names.end());
            remove_table_fixed(names,active_fixed);
            return names;
        };
        checked.candidates=requested.empty() ? at_solution(direct) : requested;
        const auto& gases=selection.empty() ? data : selection;
        if(requested.empty() && checked.candidates!=at_solution(gases))
            throw std::runtime_error(source+": несовпадение набора веществ при найденной температуре.");
        const auto check_fit=[&](const std::string& name) {
            const auto* expected=thermo_interval_at(find_species(direct,name),t);
            const auto* used=thermo_interval_at(find_species(gases,name),t);
            if (!expected || !used || expected->coefficients!=used->coefficients ||
                find_species(direct,name).charge!=find_species(gases,name).charge)
                throw std::runtime_error(source+": несовпадение термоданных при найденной температуре для "+name);
        };
        for(const auto& name:checked.candidates)check_fit(name);
        for(const auto& item:active_fixed)check_fit(item.first);
        // Fully specified neutral inventories bypass the charge solver,
        // but the report still needs the source of each fixed species.
        if(resolved.job.ionized && resolved.job.astra_overlay_database)
            record_ion_overlay(checked,direct,t,active_fixed,budget);
    };
    std::string boundary_values;
    auto* diagnostic=resolved.job.astra_user_database ? &boundary_values : nullptr;
    auto root=solve_astra_segments(input,opts.t_min,opts.t_max,requested.empty() ? data : selection,budget,source,required,point,check_source,diagnostic);
    if(!root && opts.uv_temperature_auto && !input.allow_fixed_condensate_volume) {
        // The extra V,U pass must follow the same rows and gap rules.
        double lo=std::numeric_limits<double>::infinity(),hi=0;
        for(const auto& gas:data) {
            if(!dos_species_compatible(gas.atoms,atoms) ||
               std::find(input.excluded_species.begin(),input.excluded_species.end(),gas.name)!=input.excluded_species.end())continue;
            lo=(std::min)(lo,gas.intervals.front().minimum_K);
            hi=(std::max)(hi,gas.intervals.back().maximum_K);
        }
        // An added gas can use its outer polynomial beyond the initial
        // bracket. Check mandatory coverage only after rebuilding those fits.
        std::vector<Species> expanded;
        if(resolved.job.astra_overlay_database && lo<=hi && (lo<opts.t_min || hi>opts.t_max)) {
            expanded=catalog.inverse_catalog(lo,hi);
            required=catalog.required_at_solution(expanded,relevant,mandatory,complete_fix);
        }
        for(const auto* gas:required) {
            lo=(std::max)(lo,gas->intervals.front().minimum_K);
            hi=(std::min)(hi,gas->intervals.back().maximum_K);
        }
        if(lo<=hi && (lo<opts.t_min || hi>opts.t_max)) {
            // A shared endpoint can be the sole common temperature. Give
            // the planner a nonempty bracket. Only the exact node can pass
            // the required-record check in this case.
            if(lo==hi)hi=std::nextafter(lo,std::numeric_limits<double>::infinity());
            if(requested.empty()) {
                selection=expanded.empty() ? catalog.inverse_catalog(lo,hi) : std::move(expanded);
                required=catalog.required_at_solution(selection,relevant,mandatory,complete_fix);
            } else restrict_products(resolved.job.astra_overlay_database ? expanded : data);
            root=solve_astra_segments(input,lo,hi,selection,budget,source,required,point,check_source,diagnostic);
            if(root) point.warnings.push_back("V,U рассчитано при автоматическом расширении границ поиска по таблицам задания.");
        }
    }
    if(!root)throw std::runtime_error(source+": в доступных интервалах и на их границах решение не подтверждено."+
        boundary_values+" Проверьте диапазон температур и данные веществ.");
    return root;
}

std::vector<Species> select_ion_bas_point(const std::vector<Species>& snapshot, const ElementVector& free,
                                          double temperature, DosPoint& point,const DosResult& constraints) {
    std::vector<Species> selected;
    std::string missing;
    const Species* hot_nickel=nullptr;
    for (const auto& species : snapshot) {
        if (!bas_row_needed(species,free,constraints)) continue;
        const auto* active=thermo_interval_at(species,temperature);
        if (active) {
            selected.push_back(species);
            selected.back().intervals={*active};
        } else {
            if(species.condensed && fixed_product(&constraints,species.name))
                throw AstraIntervalGap("ASTRA.BAS: FIX: no active data for "+species.name);
            if(species.condensed && species.name=="Ni(c)" && temperature>species.intervals.back().maximum_K) {
                hot_nickel=&species;
                continue;
            }
            if(species.condensed && temperature>species.intervals.front().minimum_K &&
               temperature<species.intervals.back().maximum_K)
                throw std::runtime_error("ASTRA.BAS: temperature in a gap between intervals for "+species.name);
            if (!missing.empty()) missing+=", ";
            missing+=species.name;
        }
    }
    if(hot_nickel && std::none_of(selected.begin(),selected.end(),[](const Species& row){return row.name=="Ni";})) {
        if(!missing.empty())missing+=", ";
        missing+="Ni(c)";
    }
    if (missing.empty()) {
        if(hot_nickel && fixed_product(&constraints,"Ni")) {
            selected.push_back(*hot_nickel);
            extend_nickel_condensate(selected.back(),temperature,point.warnings);
        } else if(hot_nickel)point.warnings.push_back(nickel_gas_warning(temperature,hot_nickel->intervals.back().maximum_K));
        point.ion_catalog_kind=local_bas_kind;
        return selected;
    }
    std::ostringstream message;
    message.imbue(std::locale::classic());
    message<<std::setprecision(12)<<"При "<<temperature<<" K в ASTRA.BAS отсутствуют данные для веществ "
           <<missing<<". Для всей точки выбрана встроенная база NASA. Результаты могут отличаться от DOSBox.";
    point.warnings.push_back(message.str());
    point.ion_catalog_kind="NASA9_pinned";
    return {};
}

void record_bas_sources(DosPoint& point,const std::vector<Species>& data,double temperature,
                        const DosResult& result,bool ions,bool using_bas,const CalculationBudget& budget) {
    const auto record=[&](const std::string& name){
        budget.checkpoint();
        const auto& row=find_species(data,name);
        const auto* range=thermo_interval_at(row,temperature);
        if(!range)throw std::runtime_error("No active source interval for "+name);
        if(ions)
            point.ion_species_sources.push_back(ion_fit_source(row,*range,
                row.reference==astra_electron_reference ? astra_electron_reference :
                using_bas && name!="e-" ? "ASTRA.BAS" : "NASA9_pinned"));
        else point.astra_intervals.push_back({name,range->minimum_K,range->maximum_K,true,{}});
    };
    for(const auto& name:point.candidates)record(name);
    const auto& fixed_species=point.fixed_species.empty()?result.fixed_species:point.fixed_species;
    for(const auto& fixed:fixed_species)record(fixed.first);
}
}
#ifdef ETHERMO_DOS_SHOCK_TESTING
namespace testing {
SegmentAttempt solve_mx_segments_for_test(const DosJob& job,DosPoint& point,double lo,double hi,
        const std::vector<Species>& data,const CalculationBudget& budget,
        const std::function<SegmentAttempt(double,double,InverseDomain)>& solve_interval) {
    return solve_mx_segments(job,point,lo,hi,data,budget,solve_interval,point.candidates);
}
}
#endif

static void write_segment_heading(std::ostream& o,const SegmentExecution& a,bool automatic_range) {
    o<<"\nСЕГМЕНТНЫЙ ПОИСК — НЕПОЛНЫЙ РЕЗУЛЬТАТ\n"
     <<(automatic_range?"Температурный диапазон выбран по данным каталога для каждого состава.\n":"Температурный диапазон задан пользователем или по умолчанию.\n")
     <<"Рассмотрены только вещества каталога; каталог может быть неполным. Необследованные границы, другие решения и полная физическая устойчивость не проверены. Решения на границе и соседнем интервале могут совпадать.\n"
     <<"Остановка: "<<a.stop_reason<<"; проб: "<<a.probes<<"; локальных решений: "<<a.roots<<'\n';
}

static std::string trace_warning(const Result& state) {
    const auto names=detail::trace_names(state);
    if(names.empty())return {};
    return "Для "+names+" указаны следы. Количество или мольная доля ниже численного диапазона. Вклад в балансы и свойства смеси пренебрежимо мал.";
}

static constexpr double minimum_printed_mol_kg=1e-6;
static bool visible_amount(const DosJob& job,const Amount& x) {
    return x.trace || job.print_full_composition || x.moles>=minimum_printed_mol_kg;
}

struct CompositionUnitsUnavailable : std::runtime_error {using std::runtime_error::runtime_error;};

static bool use_molar_output(std::ostream& o,const DosJob& job,const Result& state) {
    if(job.print_mode==DosPrintMode::molar)return true;
    // At fixed pressure the equilibrium may contain no gas. A zero gas
    // volume alone is insufficient: never hide an invalid gas conversion.
    if(job.tv || job.uv || job.vs || job.shock || has_nozzle_conditions(job) ||
       state.properties.ideal_gas_volume_m3!=0 || state.charge_residual_mol!=0 ||
       !std::isfinite(state.pressure_Pa) || state.pressure_Pa<=0 ||
       !std::isfinite(state.temperature_K) || state.temperature_K<=0)return false;
    bool condensed=false;
    for(const auto& x:state.amounts) {
        if(!std::isfinite(x.moles) || x.moles<0 || x.trace)return false;
        if(x.moles==0)continue;
        if(!x.condensed || x.charge)return false;
        condensed=true;
    }
    if(condensed)o<<"ПРЕДУПРЕЖДЕНИЕ: Газовой фазы нет. Состав в моль/кг.\n";
    return condensed;
}

static void write_prc(std::ostream& o,const DosJob& job,const std::vector<Amount>& amounts,
                      double volume,bool nozzle=false,const EmpiricalMXResult* empirical=nullptr) {
    double gas_moles=0;
    bool has_condensate=false;
    for(const auto& x:amounts) {
        if(!std::isfinite(x.moles) || x.moles<0)throw std::runtime_error("Invalid amount in DOS composition report");
        if(!x.condensed)gas_moles+=x.moles;
        else if(visible_amount(job,x))has_condensate=true;
    }
    if(!std::isfinite(volume) || volume<=0)throw CompositionUnitsUnavailable("PrC requires a finite positive gas volume");
    if(!std::isfinite(gas_moles) || gas_moles<=0)throw CompositionUnitsUnavailable("PrC requires a finite positive gas amount");
    o<<(nozzle?"\nСОСТАВ ВЫХОДА, ":"СОСТАВ, ")
     <<(has_condensate?"газ: частиц/см³; конденсат: моль/кг":"частиц/см³")<<'\n';
    for(std::size_t i=0;i<amounts.size();++i) {
        const auto& x=amounts[i];
        if(!visible_amount(job,x))continue;
        o<<x.name;
        unsigned group=x.solution_group;
        if(empirical && empirical->phase_indices.at(i)==1)group=job.mixtures.at(0).id;
        if(group)o<<" (MX"<<group<<", раствор)";
        if(x.trace) {o<<(x.condensed?" [конденсированная]":" [газ]")<<" = следы\n";continue;}
        // Only gas volume is known. Keep condensed phases on the one-kilogram basis.
        if(x.condensed) {
            o<<(nozzle?" [конденсат, моль/кг]":" [конденсированная, моль/кг]")<<" = "<<x.moles<<'\n';
            continue;
        }
        double value=0;
        if(x.moles>0) {
            constexpr double avogadro_per_cm3=6.02214076e17;
            const double ratio=x.moles/volume;
            if(std::isnormal(ratio))value=ratio*avogadro_per_cm3;
            else if(std::isfinite(ratio))value=std::exp(std::log(x.moles)-std::log(volume)+std::log(avogadro_per_cm3));
            else throw CompositionUnitsUnavailable("PrC number density is not representable");
            if(!std::isfinite(value) || value<=0)throw CompositionUnitsUnavailable("PrC number density is not representable");
        }
        if(!nozzle)o<<" [газ, 1/см³]";
        o<<" = "<<value<<'\n';
    }
}

static void write_gas_fractions(std::ostream& o,const DosResult& r,const Result& v) {
    const bool technical=r.job.print_technical_units;
    double gas_moles=0;
    for(const auto& x:v.amounts) if(!x.condensed) gas_moles+=x.moles;
    if(!(gas_moles>0) || !std::isfinite(gas_moles) || !(v.pressure_Pa>0) || !std::isfinite(v.pressure_Pa))
        throw CompositionUnitsUnavailable("Cannot report gas fractions or partial pressures without a finite positive gas amount and pressure");
    o<<"СОСТАВ: газ — "<<(r.job.print_mode==DosPrintMode::volume_fraction?"объёмная доля":(technical?"парциальное давление, ата":"парциальное давление, МПа"))<<"; конденсат — массовая доля рабочего тела\n";
    for(const auto& x:v.amounts) {
        if(!std::isfinite(x.moles) || x.moles<0) throw std::runtime_error("Invalid amount in DOS composition report");
        if(!visible_amount(r.job,x)) continue;
        if(x.trace) {o<<x.name<<" [газ] = следы\n";continue;}
        double value=0;
        if(x.condensed) {
            const auto it=r.condensed_molar_mass_kg.find(x.name);
            if(x.moles!=0 && (it==r.condensed_molar_mass_kg.end() || !it->second || !std::isfinite(*it->second)))
                throw CompositionUnitsUnavailable("Condensed species molar mass unavailable: "+x.name);
            if(x.moles!=0) value=x.moles*(*it->second); // DOS basis is one kg.
        } else {
            value=x.moles/gas_moles;
            if(r.job.print_mode==DosPrintMode::partial_pressure) value*=v.pressure_Pa/(technical?98066.5:1e6);
        }
        if(!std::isfinite(value))throw CompositionUnitsUnavailable("DOS composition value is not representable");
        o<<x.name;
        if(x.solution_group)o<<" (MX"<<x.solution_group<<", раствор)";
        o<<(x.condensed?" [конденсированная, массовая доля]":" [газ, ")
         <<(x.condensed?"":(r.job.print_mode==DosPrintMode::volume_fraction?"объёмная доля]":(technical?"ата]":"МПа]")))<<" = ";
        if(!x.condensed && r.job.print_mode==DosPrintMode::partial_pressure)o<<report_coordinate(value);
        else o<<value;
        o<<'\n';
    }
}

static void write_segment_amounts(std::ostream& o,const Result& state,const DosResult& r) {
    const auto& job=r.job;
    bool converted=false;
    if(!use_molar_output(o,job,state)) {
        // Long series render each diagnostic before releasing the solver state.
        // Never keep a half-written composition or lose a verified local root.
        std::ostringstream composition;
        composition.imbue(o.getloc());
        composition.precision(o.precision());
        try {
            if(job.print_mode==DosPrintMode::number_density)
                write_prc(composition,job,state.amounts,state.properties.ideal_gas_volume_m3);
            else write_gas_fractions(composition,r,state);
            o<<composition.str();
            converted=true;
        } catch(const CompositionUnitsUnavailable& e) {
            o<<"ПРЕДУПРЕЖДЕНИЕ: состав показан в моль/кг. "<<e.what()<<'\n';
        }
    }
    if(!converted) {
        o<<"Состав, моль на базис 1 кг:\n";
        for(const auto& amount:state.amounts) {
            if(!visible_amount(job,amount))continue;
            o<<amount.name<<(amount.condensed?" [конденсированная]":" [газ]")<<" = ";
            if(amount.trace)o<<"следы";
            else o<<amount.moles;
            o<<'\n';
        }
    }
    if(auto warning=trace_warning(state);!warning.empty())o<<"ПРЕДУПРЕЖДЕНИЕ: "<<warning<<'\n';
}

static void write_segment_details(std::ostream& o,const SegmentExecution& a,const DosResult& report) {
    for(size_t i=0;i<a.plan.points.size();++i) {
        const auto& p=a.plan.points[i];o<<"Точка "<<p.input.index+1<<'\n';
        if(p.input.temperature_range_K && !p.boundaries.empty())
            o<<"Границы поиска для состава, К: "<<p.boundaries.front().temperature_K<<" – "<<p.boundaries.back().temperature_K<<'\n';
        if(!p.error.empty())o<<"ОШИБКА: "<<p.error<<'\n';
        for(size_t j=0;j<p.boundaries.size();++j) {
            const auto& boundary=p.boundaries[j];const auto& attempt=a.points.at(i).boundaries.at(j);
            o<<"Граница "<<boundary.temperature_K<<" K: "<<attempt.reason<<'\n';
            o<<"Недоступные известные вещества и фазы: ";
            for(auto id:boundary.coverage.free_unavailable)o<<p.species.at(id).name<<' ';
            for(auto id:boundary.coverage.fixed_unavailable)o<<p.species.at(id).name<<" [FIX] ";
            o<<'\n';
            if(attempt.state) {
                o<<"Локальное решение на границе: T = "<<attempt.state->temperature_K<<" K, P = "<<attempt.state->pressure_Pa<<" Па\n";
                write_segment_amounts(o,*attempt.state,report);
                if(p.input.mode==SegmentMode::ps || p.input.mode==SegmentMode::vs)o<<"Невязка энтропии, Дж/(кг K) = "<<attempt.entropy_residual_J_per_K<<'\n';
                else o<<"Невязка энергии, Дж = "<<attempt.residual_J<<'\n';
            }
        }
        for(size_t j=0;j<p.segments.size();++j) {
            const auto& s=p.segments[j];const auto& attempt=a.points[i].segments[j];
            o<<"Интервал ("<<s.lower_K<<", "<<s.upper_K<<") K: "<<attempt.reason<<'\n';
            o<<"Недоступные известные вещества и фазы: ";
            for(auto id:s.coverage.free_unavailable)o<<p.species.at(id).name<<' ';
            for(auto id:s.coverage.fixed_unavailable)o<<p.species.at(id).name<<" [FIX] ";
            o<<'\n';
            const Result* state=attempt.hp?&attempt.hp->tp_result:attempt.uv?&attempt.uv->tv_result:attempt.ps?&attempt.ps->tp_result:attempt.vs?&attempt.vs->tv_result:nullptr;
            if(state) {o<<"Локальное решение: T = "<<state->temperature_K<<" K, P = "<<state->pressure_Pa<<" Па\n";
                write_segment_amounts(o,*state,report);
                if(attempt.ps)o<<"Невязка энтропии, Дж/(кг K) = "<<attempt.ps->entropy_residual_J_per_K<<'\n';
                else if(attempt.vs)o<<"Невязка энтропии, Дж/(кг K) = "<<attempt.vs->entropy_residual_J_per_K<<'\n';
                if(attempt.ps)for(const auto& warning:attempt.ps->warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<warning<<'\n';
                if(attempt.vs)for(const auto& warning:attempt.vs->warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<warning<<'\n';
                if(attempt.uv)for(const auto& warning:attempt.uv->warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<warning<<'\n';
            }
        }
    }
}

// A diagnostic pass uses the same input and catalog selection as a manual
// retry. It never replaces a primary result or starts another search.
struct TemperatureChecks {
    CalculationBudget::TimePoint deadline=(CalculationBudget::TimePoint::max)();
    const DosResult* original{};
    CalculationBudget::Clock::duration remaining=std::chrono::seconds(5);
    void start() {
        deadline=(std::min)(deadline,CalculationBudget::Clock::now()+remaining);
    }
    // Retain just a trial range when a V,U root is found outside the
    // default bracket. The full search may be streamed one point at a time.
    using Range=std::pair<double,double>;
    std::map<size_t,Range> uv_ranges;
    // A verified, fully covered local root is a better lead than a
    // blind retry on the opposite side of the default interval.
    std::map<size_t,Range> preferred_uv;
    // A pressure or charge bracket failure is not a temperature miss.
    std::set<size_t> mx_temperature_misses;
    // Only the affected feeds may use a narrower NASA interval. Keep the
    // normal full-range failure until a complete rerun verifies a hint.
    std::map<Range,std::set<size_t>> mx_subranges;
    std::vector<Range> mx_trials;
    void add_mx(size_t index,double lo,double hi) {
        if(!(lo<hi) || (lo==DosOptions{}.t_min && hi==DosOptions{}.t_max))return;
        const auto [it,inserted]=mx_subranges.try_emplace(Range{lo,hi});
        if(inserted)mx_trials.push_back(it->first);
        it->second.insert(index);
    }
    void refine_mx(size_t index,const DosOptions& opts) {
        if(original) {
            if(!mx_subranges.count({opts.t_min,opts.t_max}))return;
        } else {
            if(opts.temperature_bounds_explicit || opts.t_min!=DosOptions{}.t_min || opts.t_max!=DosOptions{}.t_max)return;
            mx_temperature_misses.insert(index);
        }
        const double mid=opts.t_min+(opts.t_max-opts.t_min)*.5;
        if(!(opts.t_min<mid && mid<opts.t_max))return;
        add_mx(index,opts.t_min,mid);
        add_mx(index,mid,opts.t_max);
    }
    void collect_mx(size_t index,const std::vector<double>& boundaries,const DosOptions& opts) {
        if(opts.temperature_bounds_explicit || opts.t_min!=DosOptions{}.t_min || opts.t_max!=DosOptions{}.t_max)return;
        // Prefer whole kelvins. Fall back to the full open interval for
        // roots within a fraction of a kelvin of a table boundary.
        for(bool precise:{false,true}) {
            double left=opts.t_min;
            for(size_t n=0;n<=boundaries.size();++n) {
                const double right=n<boundaries.size()?boundaries[n]:opts.t_max;
                if(left<right && left>=opts.t_min && right<=opts.t_max) {
                    if(precise)add_mx(index,std::nextafter(left,right),std::nextafter(right,left));
                    else add_mx(index,left==opts.t_min?left:std::floor(left)+1,
                                right==opts.t_max?right:std::ceil(right)-1);
                }
                left=right;
            }
        }
    }
    bool priority_retry{},segment_retry{};
    void collect(const SegmentExecution& search) {
        const DosOptions defaults;
        for(size_t i=0;i<search.points.size();++i) {
            const auto& point=search.points[i];
            const auto& plan=search.plan.points.at(i);
            if(std::any_of(point.boundaries.begin(),point.boundaries.end(),[](const auto& a){return bool(a.state);}) ||
               std::count_if(point.segments.begin(),point.segments.end(),[](const auto& s){return bool(s.uv);})!=1)
                continue;
            for(size_t j=0;j<point.segments.size();++j)if(const auto& uv=point.segments[j].uv) {
                const auto& segment=plan.segments.at(j);
                const double t=uv->tv_result.temperature_K;
                double lo=segment.first_interior_K,hi=segment.last_interior_K;
                if(t<defaults.t_min)hi=std::min(hi,defaults.t_min);
                else if(t>defaults.t_max)lo=std::max(lo,defaults.t_max);
                else continue;
                // Prefer whole kelvins strictly inside the table if the
                // proposed interval still contains the computed temperature.
                if(std::ceil(lo)<t)lo=std::ceil(lo);
                if(std::floor(hi)>t)hi=std::floor(hi);
                if(lo<hi && lo<=t && t<=hi) {
                    const auto id=plan.input.index;
                    uv_ranges.emplace(id,Range{lo,hi});
                    const auto& coverage=segment.coverage;
                    if(coverage.free_unavailable.empty() && coverage.fixed_unavailable.empty() &&
                       !coverage.missing_ion_coverage)preferred_uv.emplace(id,Range{lo,hi});
                }
            }
        }
    }
    bool pending(const DosPoint& p,const DosOptions* trial=nullptr) const {
        if(p.skipped || p.temperature_hint || p.alternative_count() || p.error.empty())return false;
        if(trial) {
            const auto mx=mx_subranges.find({trial->t_min,trial->t_max});
            if(mx!=mx_subranges.end())return mx->second.count(p.index)!=0;
            const auto first=preferred_uv.find(p.index);
            const bool match=first!=preferred_uv.end() && first->second==Range{trial->t_min,trial->t_max};
            if(priority_retry)return match;
            if(match)return false;
        }
        if(original && !original->job.mixtures.empty())return mx_temperature_misses.count(p.index)!=0;
        const auto band=uv_ranges.find(p.index);
        if(band!=uv_ranges.end() && (!trial || band->second==Range{trial->t_min,trial->t_max}))return true;
        if(trial && segment_retry)return false;
        return p.error.find("not bracketed")!=std::string::npos ||
               p.error.find("решение не подтверждено")!=std::string::npos ||
               p.error.find("NoSol: решение не найдено")!=std::string::npos ||
               p.error.find("Неполное покрытие данных")!=std::string::npos;
    }
};

// Supplemental searches use the original point indices and the same deadline
// throughout. For long series release each plan and its solver states as soon
// as both report formats have consumed it.
static bool store_dos_segments(DosResult& result,const std::vector<SegmentPointInput>& inputs,
                               double lo,double hi,const std::vector<Species>& catalog,
                               const CalculationBudget& budget,const CalculationBudget& external,
                               TemperatureChecks* auto_uv=nullptr,
                               const std::map<std::size_t,std::vector<Species>>* point_catalogs=nullptr) {
    SegmentExecutionLimits limits;
    limits.max_probes=512;
    limits.max_results=64;
    const bool automatic_range=auto_uv!=nullptr;
    result.segment_analysis_automatic_range=automatic_range;
    if(inputs.size()<=64 && (!point_catalogs || point_catalogs->empty())) {
        // A short batch retains its structured plan. Allocate the same
        // per-point probe and root allowances as for streamed searches.
        limits.max_probes*=inputs.size();
        limits.max_results*=inputs.size();
        auto analysis=execute_segment_search(inputs,lo,hi,catalog,limits,&budget);
        external.checkpoint();
        auto serialized=segment_report_json(analysis);
        if(auto_uv)auto_uv->collect(analysis);
        result.segment_analysis=std::make_shared<const SegmentExecution>(std::move(analysis));
        result.segment_analysis_json=std::move(serialized);
        const auto& stored=*result.segment_analysis;
        const auto root=[](const auto& test){return test.status==SegmentAttemptStatus::root;};
        for(size_t i=0;i<stored.points.size();++i) {
            const auto& point=stored.points[i];
            if(std::any_of(point.segments.begin(),point.segments.end(),root) ||
               std::any_of(point.boundaries.begin(),point.boundaries.end(),root))
                result.points.at(stored.plan.points.at(i).input.index).has_segment_solution=true;
        }
        return stored.roots!=0;
    }
    SegmentReportSeries series(lo,hi);
    std::ostringstream details;
    details.imbue(std::locale::classic());
    details<<std::setprecision(12);
    std::size_t recorded=0;
    std::size_t failed=0;
    std::string reason=segment_search_finished;
    for(const auto& input:inputs) {
        try {
            budget.checkpoint();
            const auto& source=point_catalogs && point_catalogs->count(input.index) ?
                point_catalogs->at(input.index) : catalog;
            auto part=execute_segment_search({input},lo,hi,source,limits,&budget);
            external.checkpoint();
            series.append(part);
            write_segment_details(details,part,result);
            if(auto_uv)auto_uv->collect(part);
            if(part.roots)result.points.at(input.index).has_segment_solution=true;
            ++recorded;
            if(part.stop_reason!=segment_search_finished)reason=part.stop_reason;
        } catch(const CalculationCancelled& e) {
            if(e.reason()==CalculationCancelled::Reason::cancelled)throw;
            reason=e.what();
            break;
        } catch(const std::length_error& e) {
            reason=e.what();
            break;
        } catch(const std::bad_alloc&) {
            throw;
        } catch(const std::exception& e) {
            ++failed;
            result.warnings.push_back("Дополнительный поиск, точка "+std::to_string(input.index+1)+": "+e.what());
        }
    }
    external.checkpoint();
    if(recorded+failed<inputs.size())
        result.warnings.push_back("Дополнительный поиск температур остановлен. Осталось точек без проверки — "+
            std::to_string(inputs.size()-recorded-failed)+" из "+std::to_string(inputs.size())+". "+
            "Первая из них — № "+std::to_string(inputs[recorded+failed].index+1)+". "+reason);
    auto serialized=series.finish(reason);
    std::ostringstream header;
    write_segment_heading(header,series.totals(),automatic_range);
    result.segment_analysis_text=header.str()+details.str();
    result.segment_analysis_json=std::move(serialized);
    return series.totals().roots!=0;
}

static void merge_nosol_info(NoSolData& metadata,const NoSolData& point) {
    for(const auto& m:point.mappings)
        if(std::none_of(metadata.mappings.begin(),metadata.mappings.end(),[&](const auto& entry){
            return entry.solid_name==m.solid_name;
        }))metadata.mappings.push_back(m);
    for(const auto& ext:point.extrapolations) {
        auto& ranges=metadata.extrapolations;
        const auto previous=std::find_if(ranges.begin(),ranges.end(),[&](const auto& entry){
            return entry.liquid_name==ext.liquid_name;
        });
        if(previous==ranges.end())ranges.push_back(ext);
        else previous->extrapolated_minimum_K=std::min(previous->extrapolated_minimum_K,ext.extrapolated_minimum_K);
    }
    if(point.carbon_model)metadata.carbon_model=point.carbon_model;
}

// The last K/Na condensate fit may continue down to the gas data,
// never below them. Use the same closed interval for hints and solves.
static std::pair<double,double> nosol_alkali_bounds(const DosPhaseCatalog& catalog) {
    double lower=0,upper=std::numeric_limits<double>::infinity();
    for(const auto& row:catalog.species) {
        if(!row.condensed)lower=std::max(lower,row.intervals.front().minimum_K);
        upper=std::min(upper,row.intervals.back().maximum_K);
    }
    return {lower,upper};
}

// The main inverse pass only needs liquids down to its own lower
// limit. The supplemental UV search can start lower. Reuse the direct
// NoSol transformation there so that it cannot find a gas-only root by
// silently dropping a liquid that the direct calculation would include.
static bool extend_nosol_uv(std::vector<Species>& snapshot,NoSolData& report,
        const SegmentPointInput& input,const ElementVector& free,double lower,
        const CalculationBudget& budget) {
    const auto needed=[&](const Species& row){
        return row.condensed && lower<row.intervals.front().minimum_K &&
            dos_species_compatible(row.atoms,free) &&
            std::find(input.excluded_species.begin(),input.excluded_species.end(),row.name)==input.excluded_species.end();
    };
    if(std::none_of(snapshot.begin(),snapshot.end(),needed))return false;
    auto expanded=make_nosol_data(input.element_moles,lower,nasa_species(),{},&budget,NoSolCoverage::direct_points);
    NoSolData applied;
    for(auto& row:snapshot)if(needed(row)) {
        const auto& extended=find_species(expanded.species,row.name);
        if(extended.intervals.front().minimum_K!=lower)
            throw std::runtime_error("NoSol: нет данных для "+row.name+" в дополнительном диапазоне V,U");
        row=extended;
        for(const auto& item:expanded.extrapolations)
            if(item.liquid_name==row.name)applied.extrapolations.push_back(item);
    }
    merge_nosol_info(report,applied);
    return true;
}

struct NoSolSource {
    bool nasa{};
    const DosPhaseCatalog* bas{};
    // Two N rows at the same temperature can use different catalogs.
    std::map<std::size_t,std::string> nasa_points;
    std::vector<std::string> nasa_warnings;
    NoSolData* report{};
};

static void suggest_temperature_ranges(DosResult&,const DosJob&,const DosOptions&,
        const std::vector<Species>&,const CommandSolvers&,const std::shared_ptr<CancellationState>&,
        TemperatureChecks&,bool hot_only=false);

// A locally verified root (including multiple alternatives) must survive
// even if a different temperature band failed or could not be searched.
static bool shock_solution(const DosPoint& p) {
    if(p.shock_result || !p.shock_candidates.empty())return true;
    if(!p.shock_segment_search)return false;
    const auto& attempts=p.shock_segment_search->attempts;
    return std::any_of(attempts.begin(),attempts.end(),[](const auto& a) {
        return a.status==ShockSegmentStatus::found && a.result;
    });
}

static DosResult execute_dos_pass(const DosJob& submitted,DosOptions opts,const std::vector<Species>& supplied_data,
        const CommandSolvers& solvers,std::shared_ptr<CancellationState> cancellation,TemperatureChecks& checks,
        const NoSolSource* liquid_source=nullptr,std::optional<std::array<double,2>> shock_limits={},
        const DosResult* primary_shocks=nullptr) {
    const bool nosol_from_nasa=liquid_source && liquid_source->nasa;
    const bool nosol_from_bas=liquid_source && liquid_source->bas;
    CalculationBudget external_budget(checks.deadline, {}, cancellation);
    external_budget.checkpoint();
    // Ignore unavailable DEL gases before probing the MX catalog. An
    // absent neutral must not switch an otherwise valid BAS job to NASA.
    auto filtered=skip_missing_gases(submitted,supplied_data,&external_budget);
    if(!submitted.mixtures.empty() && opts.candidates.empty() && &supplied_data==&nasa_species()) {
        if(auto binary=filter_binary_mx(filtered ? *filtered : submitted,external_budget))
            filtered=std::move(binary);
    }
    std::optional<DosJob> selected_mx;
    std::map<size_t,std::string> mx_nasa_points, mx_manual_gaps;
    std::map<size_t,MXSearchRange> mx_point_limits;
    if(submitted.mx_catalog) {
        if(submitted.mixtures.empty() || submitted.astra_user_species || submitted.ionized_bas_species || submitted.inverse_bas_species ||
           submitted.installed_astra_overlay || (!opts.candidates.empty() && has_nonideal_mx(submitted)) ||
            &supplied_data!=&nasa_species())
            throw std::runtime_error("MX: conflicting catalog or manual product list");
        selected_mx=filtered ? *filtered : submitted;
        auto& selected=*selected_mx;
        const auto& catalog=*submitted.mx_catalog;
        selected.local_astra_index=catalog.index;
        validate_bas_snapshot(selected,catalog.species);
        for(const auto& name:opts.candidates)(void)find_species(catalog.species,name);
        selected.local_astra_catalog_source="ASTRA.BAS";
        selected.inactive_bas_exclusions=catalog.inactive_exclusions;
        std::string reason;
        DosResult probe;
        if(!selected.exclusions.empty() || !selected.fixed_species.empty()) {
            // Resolve exact identities before checking phase support. Atom
            // counts alone cannot distinguish DEL=NaK from DEL=KNa.
            try {resolve_dos_species(selected,catalog.species,probe,&external_budget);}
            catch(const CalculationCancelled&) {throw;}
            catch(const std::runtime_error& e){reason=std::string("В ASTRA.BAS не удалось применить DEL/FIX. ")+e.what();}
        }
        std::optional<MXSearchRange> mx_limit;
        if(reason.empty()) {
            const bool inverse=selected.hp || selected.uv || selected.ps || selected.vs;
            const bool series=selected.composition_points.size()>1 || selected.fuel_points.size()>1;
            if(!inverse || (series && !has_nonideal_mx(selected) && !opts.temperature_bounds_explicit &&
                            opts.t_min==DosOptions{}.t_min && opts.t_max==DosOptions{}.t_max)) {
                // N and ALPHA can change the set of liquid components.
                // Reuse a search interval only for the same feed.
                const auto grid=dos_point_layout(selected);
                std::optional<ElementVector> previous;
                MXCatalogScope scope;
                std::map<double,std::string> gaps;
                std::optional<MXSearchRange> feed_limit;
                bool bas_available=false;
                for(size_t i=0;i<grid.count;++i) {
                    external_budget.checkpoint();
                    const auto point=dos_prepare_point(selected,grid,i);
                    if(!point.elements || !point.error.empty())continue;
                    if(previous!=point.elements) {
                        previous=point.elements;
                        scope=mx_scope({*previous},catalog.species,probe,external_budget,opts.candidates);
                        gaps.clear();
                        feed_limit.reset();
                    }
                    if(scope.free_feeds.empty())continue;
                    const auto entry=gaps.try_emplace(inverse?0.:point.t);
                    if(entry.second) {
                        auto& gap=entry.first->second;
                        gap=mx_catalog_gap(selected,opts,scope,&external_budget,point.t);
                        if(inverse && !gap.empty()) {
                            feed_limit=mx_alkali_search_limit(selected,opts,scope,&external_budget);
                            if(feed_limit)gap.clear();
                        }
                    }
                    if(feed_limit)mx_point_limits.emplace(i,*feed_limit);
                    if(entry.first->second.empty())bas_available=true;
                    else if(!opts.candidates.empty())mx_manual_gaps.emplace(i,entry.first->second);
                    else mx_nasa_points.emplace(i,entry.first->second);
                }
                if(!bas_available && !mx_nasa_points.empty())reason=mx_nasa_points.begin()->second;
            } else {
                const auto scope=mx_scope(mx_bas_inventories(submitted),catalog.species,probe,external_budget,opts.candidates);
                reason=mx_catalog_gap(selected,opts,scope,&external_budget);
                if(!reason.empty()) {
                    mx_limit=mx_alkali_search_limit(selected,opts,scope,&external_budget);
                    if(mx_limit)reason.clear();
                }
            }
        }
        if(reason.empty()) {
            limit_mx_range(mx_limit,opts,selected.warnings);
            selected.local_astra_catalog_sha256=catalog.sha256;
            selected.warnings.insert(selected.warnings.end(),catalog.warnings.begin(),catalog.warnings.end());
        } else {
            if(!opts.candidates.empty())
                throw std::runtime_error("MX: для указанного списка веществ требуется ASTRA.BAS. "+reason);
            // If all points use NASA, a single global explanation is valid
            // only when every point failed the same BAS coverage check.
            if(std::any_of(mx_nasa_points.begin(),mx_nasa_points.end(),
                           [&](const auto& entry){return entry.second!=reason;}))
                reason="Причина перехода на NASA указана для каждой точки.";
            else mx_nasa_points.clear();
            mx_point_limits.clear();
            selected.mx_catalog.reset();
            selected.local_astra_index.reset();
            selected.local_astra_catalog_source.clear();
            selected.local_astra_catalog_sha256.reset();
            selected.inactive_bas_exclusions.clear();
            selected.warnings.push_back("MX: "+reason+" Для всего задания используется встроенная база NASA.");
        }
    }
    const DosJob& job=selected_mx ? *selected_mx : filtered ? *filtered : submitted;
    if((job.astra_user_database && job.astra_overlay_database) ||
       ((job.astra_user_database || job.astra_overlay_database) != bool(job.astra_user_species)))
        throw std::runtime_error("Inbibl/Incomp: missing, conflicting or unexpected user data snapshot");
    const bool user_astra=job.astra_user_database || job.astra_overlay_database;
    // Shock uses the supplied enthalpy upstream. It is not the HP
    // target of an ordinary private-table temperature search.
    const bool table_shock=job.shock && user_astra;
    // Explicit WS bounds restrict the temperature search, not automatic
    // pressure and phase selection in an Incomp END overlay or BAS.
    const bool bounded_catalog_ws=job.shock && job.shock_velocity_m_s && (job.astra_overlay_database || job.shock_catalog) &&
                                  opts.temperature_bounds_explicit && opts.candidates.empty();
    const bool table_nozzle=astra_table_nozzle(job);
    const bool table_flow=table_shock || table_nozzle;
    // Positive ALPHA values retain both reactants. Distinct N rows can
    // lose an element, so select their ranges and candidates separately.
    const bool shock_rows=job.shock && job.composition_points.size()>1;
    const auto& flow_elements=(table_shock || job.shock_catalog) && !job.composition_points.empty() && job.composition_points.front().elements
        ? *job.composition_points.front().elements : job.elements;
    const bool inverse_table=user_astra && !table_flow && (job.hp || job.uv || job.ps || job.vs);
    const bool inverse_overlay_mx=inverse_table && job.astra_overlay_database && !job.mixtures.empty();
    const auto& ion_bas=job.ionized_bas_species;
    auto inverse_bas=job.inverse_bas_species;
    DosResult result;
    const bool constrained_bas=!nosol_from_bas && supports_constrained_bas(job) && job.local_astra_catalog_source=="ASTRA.BAS";
    std::string inverse_fallback;
    std::set<std::string> split_species;
    if (inverse_bas) {
        if (user_astra || ion_bas || !opts.candidates.empty() || job.installed_astra_overlay ||
            job.local_astra_catalog_source!="ASTRA.BAS" || &supplied_data!=&nasa_species() || opts.shock_temperature_auto)
            throw std::runtime_error("ASTRA.BAS: conflicting source or manual options for inverse calculation");
        validate_bas_snapshot(job,*inverse_bas);
        std::vector<ElementVector> free_inventories;
        if(constrained_bas) {
            resolve_dos_species(job,*inverse_bas,result,&external_budget);
            for(const auto& atoms:inverse_bas_inventories(job)) {
                try { free_inventories.push_back(dos_fixed_inventory(atoms,result.fixed_species,*inverse_bas).free); }
                catch(const std::runtime_error&) {
                    // Report an invalid FIX balance on that point alone below.
                }
            }
        }
        const bool exhaustive=can_enumerate_bracket(opts.t_min,opts.t_max);
        // Check the entire bracket before probing, even for a composition grid.
        // A failed solve must never trigger a change of thermodynamic data.
        for (const auto& species:*inverse_bas) {
            external_budget.checkpoint();
            if(constrained_bas && std::none_of(free_inventories.begin(),free_inventories.end(),
                   [&](const auto& atoms){return bas_row_needed(species,atoms,result);}))continue;
            if (species.intervals.front().minimum_K>opts.t_min || species.intervals.back().maximum_K<opts.t_max) {
                inverse_fallback="Для "+species.name+" нет данных на всём интервале поиска температуры по ASTRA.BAS. Для всего задания используется встроенная база NASA.";
                break;
            }
            // A join at either inclusive limit also belongs to an exhaustive
            // search, even if the whole bracket uses just one polynomial.
            if(exhaustive && std::any_of(species.intervals.begin(),species.intervals.end(),[&](const auto& fit) {
                return (fit.minimum_K>=opts.t_min && fit.minimum_K<=opts.t_max) ||
                       (fit.maximum_K>=opts.t_min && fit.maximum_K<=opts.t_max);
            }))split_species.insert(species.name);
            if(species.astra_transition_fits) {
                // A manual bracket can lie wholly inside one declining branch.
                if((job.ps || job.vs) && species.name=="Ni(c)" && astra_transition_join(species,700) &&
                   opts.t_min>699 && opts.t_max<701)split_species.insert(species.name);
                for(double cut:astra_transition_boundaries(species))
                    if(cut>=opts.t_min && cut<=opts.t_max)split_species.insert(species.name);
            }
            // A discontinuity requires separate searches on the two sides.
            try { validate_ps_species_intervals(species,opts.t_min,opts.t_max); }
            catch (const std::runtime_error&) { split_species.insert(species.name); }
        }
        if (!inverse_fallback.empty()) {
            inverse_bas.reset();
            split_species.clear();
            result.fixed_species.clear();
            result.excluded_species.clear();
        }
    }
    if (ion_bas) {
        if (user_astra || !opts.candidates.empty() || job.installed_astra_overlay || job.local_astra_catalog_source!="ASTRA.BAS" ||
            &supplied_data!=&nasa_species() || opts.shock_temperature_auto || opts.uv_temperature_auto)
            throw std::runtime_error("ASTRA.BAS: conflicting source or manual options for ionized P,T or V,T");
        validate_bas_snapshot(job,*ion_bas);
    }
    // Callers must not mutate the source concurrently while taking the snapshot.
    const bool astra_compositions = user_astra && !job.composition_points.empty();
    const bool table_del=user_astra && !job.exclusions.empty() &&
                         (job.local_astra_catalog_source.empty() || job.installed_astra_overlay);
    // DEL and FIX must be resolved from all identities before selecting
    // active intervals, even when the file contains only one point.
    const bool direct_bas_constraints=user_astra && constrained_bas && !inverse_table;
    const bool astra_series = user_astra && (!job.axis.empty() || astra_compositions || direct_bas_constraints);
    const bool known_chamber_temperature=!job.hp && !job.uv && !job.ps && !job.vs;
    const bool per_flow=astra_series && job.astra_overlay_database &&
        ((table_nozzle && (known_chamber_temperature || astra_compositions)) ||
         (shock_rows && opts.candidates.empty()));
    double nozzle_data_maximum=opts.t_max;
    if(table_nozzle && known_chamber_temperature &&
       ((!opts.temperature_bounds_explicit && opts.t_max==DosOptions{}.t_max) ||
        explicit_pa_outlet(job,opts))) {
        nozzle_data_maximum=std::max(nozzle_data_maximum,job.temperature_K);
        const auto include=[&](const std::string& axis,const auto& values) {
            if(axis=="T")for(double t:values)nozzle_data_maximum=std::max(nozzle_data_maximum,t);
        };
        include(job.axis,job.values);
        include(job.axis2,job.values2);
        include(job.fuel_thermal_axis,job.fuel_thermal_values);
    }
    const bool single_table_fix=user_astra && !astra_series && !inverse_table && !job.fixed_species.empty();
    const bool fuel_bas=job.astra_user_database && job.local_astra_catalog_source=="ASTRA.BAS" &&
                        !job.ionized && direct_fuel_state(job);
    const bool allow_bas_switch=user_astra && opts.candidates.empty() && &supplied_data==&nasa_species() &&
        !inverse_table && !job.ionized && (ordinary_dos_mode(job) || fuel_bas || constrained_bas) &&
        (job.local_astra_catalog_source=="ASTRA.BAS" || job.overlay_fallback);
    auto single_source=DosPoint::Catalog::common;
    std::shared_ptr<const std::vector<Species>> user_snapshot;
    std::optional<AstraPointCatalog> astra_catalog;
    std::optional<AstraPointCatalog> nasa_overlay;
    const bool private_ion_del=table_del && job.astra_user_database && job.ionized;
    std::vector<Species> table_del_identities;
    bool incomp_bas=false;
    bool allow_incomp_nickel=!inverse_table && !table_flow &&
        std::find(opts.candidates.begin(),opts.candidates.end(),"Ni(c)")==opts.candidates.end();
    std::string incomp_fallback;
    std::optional<AstraPointCatalog> fallback_bas;
    std::vector<Species> user_point_data,flow_fallback_data;
    // Build both flow catalogs over the same bounds. A new overlay gas
    // keeps its outermost polynomial during an automatic flow search.
    const bool extend_flow=job.astra_overlay_database && table_flow && !opts.temperature_bounds_explicit;
    const double flow_min=extend_flow ? (table_nozzle ? 300. : 1.) : opts.t_min;
    const double flow_max=extend_flow && table_shock ? 100000. : nozzle_data_maximum;
    std::optional<DosResult::AstraOverlayInfo> overlay_info;
    std::vector<DosResult::AstraOverlayEntry> overlay_entries;
    std::vector<DosResult::AstraIntervalInfo> user_intervals;
    std::vector<std::string> single_point_warnings;
    std::vector<std::string> single_point_candidates;
    if(user_astra || ion_bas || job.inverse_bas_species || job.mx_catalog) {
        using TPFunction=Result(*)(const Request&,const std::vector<Species>&);
        using HPFunction=HPResult(*)(const HPRequest&,const std::vector<Species>&);
        const auto tp=solvers.tp.target<TPFunction>(); const auto hp=solvers.hp.target<HPFunction>();
        if(!tp || !hp || *tp!=&solve || *hp!=&solve_hp)
            throw std::runtime_error(user_astra ? "Inbibl: custom solvers are not supported" : "ASTRA.BAS: custom solvers are not supported");
    }
    const auto uses=[&](DosPoint::Catalog source) {
        return std::find(job.composition_catalogs.begin(),job.composition_catalogs.end(),source)!=job.composition_catalogs.end();
    };
    if(!job.composition_catalogs.empty() &&
       (!astra_compositions || job.composition_catalogs.size()!=job.composition_points.size() ||
        job.ionized || !opts.candidates.empty() || !ordinary_dos_temperature_state(job) ||
        (uses(DosPoint::Catalog::supplement) && !job.installed_astra_overlay) ||
        (uses(DosPoint::Catalog::bas) && !job.overlay_fallback && job.local_astra_catalog_source!="ASTRA.BAS")))
        throw std::runtime_error("Invalid composition-specific catalog request");
    if(user_astra) {
        if ((direct_bas_constraints ? (!opts.candidates.empty() || job.energy_series_override.has_value()) :
                                       !supports_astra_thermo_state(job)) || (opts.shock_temperature_auto && !table_shock) ||
            (opts.uv_temperature_auto && !job.uv) ||
            (inverse_table && (job.installed_astra_overlay || !job.local_astra_catalog_source.empty())))
            throw std::runtime_error("Inbibl/Incomp: expected an ordinary state with consistent sources");
        // Shock validates all three independent initial values below.
        if(!table_shock)validate_astra_axes(job);
        const bool overlay = job.astra_overlay_database;
        if (overlay && &supplied_data != &nasa_species())
            throw std::runtime_error("Incomp: requires the pinned NASA base catalog");
        if(job.astra_overlay_filtered_out) {
            if(!overlay || job.ionized || !job.astra_user_species->empty() || job.installed_astra_overlay ||
               !job.local_astra_catalog_source.empty() || job.local_astra_index)
                throw std::runtime_error("Incomp: inconsistent Noion overlay");
        } else {
            validate_astra_record_count(*job.astra_user_species, !overlay && job.local_astra_catalog_source=="ASTRA.BAS",
                                        job.local_astra_index.get());
        }
        user_snapshot = std::make_shared<const std::vector<Species>>(*job.astra_user_species);
        const bool charged=std::any_of(user_snapshot->begin(),user_snapshot->end(),
                                       [](const Species& s){return s.charge!=0;});
        const bool cation=std::any_of(user_snapshot->begin(),user_snapshot->end(),
                                      [](const Species& s){return s.charge>0;});
        if((charged && !job.ionized) || (job.ionized && !overlay && !cation))
            throw std::runtime_error("Inbibl: inconsistent charge mode or missing cation");
        result.implicit_astra_electron=job.ionized && cation && job.local_astra_catalog_source.empty() &&
            std::none_of(user_snapshot->begin(),user_snapshot->end(),
                         [](const Species& s){return s.name=="e-" && s.charge==-1;});
        IncompFallbackNames fallback_names;
        const auto configure=[&](auto& catalog,const std::vector<Species>* base) {
            if(job.nosol_gas_overlay)
                verify_dos_nosol_table(job,base ? *base : supplied_data,base ? "в ASTRA.BAS" : "в NASA");
            catalog.emplace(*user_snapshot,overlay,job.ionized,job.installed_astra_overlay && opts.candidates.empty(),
                            external_budget,job.local_astra_catalog_source,job.local_astra_index.get(),
                            result.implicit_astra_electron,base,job.incomp_base ? &fallback_names : nullptr,
                            !inverse_table && !job.nosol_gas_overlay && ordinary_dos_mode(job));
        };
        DosResult overlay_constraints;
        auto single_free=job.elements;
        if(job.incomp_base) {
            // A manual product list restricts the same merged catalog as
            // automatic selection. Validate every name before using it.
            if(!overlay || job.local_astra_index)
                throw std::runtime_error("Incomp: incompatible ASTRA.BAS snapshot");
            validate_bas_snapshot(job,job.incomp_base->rows);
            configure(astra_catalog,&job.incomp_base->rows);
            incomp_bas=true;
            try {
                for(const auto& name:opts.candidates)(void)astra_catalog->candidate_atoms(name);
            } catch(const CalculationCancelled&) {throw;}
            catch(const std::runtime_error& e) {incomp_fallback=e.what();}
            std::vector<Species> overlay_identities;
            if(table_del || !job.fixed_species.empty()) {
                try {
                    overlay_identities=astra_catalog->identities();
                    resolve_dos_species(job,overlay_identities,overlay_constraints,&external_budget);
                    if(fixed_product(&overlay_constraints,"Ni(c)"))allow_incomp_nickel=false;
                    astra_catalog->set_bas_overlay_constraints(overlay_constraints,!inverse_table);
                } catch(const CalculationCancelled&) {throw;}
                catch(const std::runtime_error& e) {incomp_fallback=e.what();}
            }
            if(incomp_fallback.empty() && !per_flow && (!astra_series || inverse_table || table_flow)) {
                const bool direct_nozzle=table_nozzle && known_chamber_temperature;
                const double lo=(inverse_table || table_flow) ? opts.t_min : job.temperature_K;
                const double hi=direct_nozzle ? job.temperature_K :
                    (inverse_table || table_flow) ? opts.t_max : job.temperature_K;
                if(inverse_overlay_mx) {
                    // Establish phase identity and continuous coverage on the
                    // actual merged catalog before falling back to NASA.
                    const auto merged=astra_catalog->inverse_catalog(lo,hi);
                    auto scope=mx_scope(incomp_bas_inventories(job),merged,overlay_constraints,external_budget);
                    // An internal gap in a new gas is independent of the
                    // underlying database. It cannot be filled by replacing BAS.
                    for(const auto& row:merged) {
                        external_budget.checkpoint();
                        if(row.condensed || row.reference!=astra_text_reference)continue;
                        if(std::none_of(job.incomp_base->rows.begin(),job.incomp_base->rows.end(),
                            [&](const auto& original){return original.name==row.name;}))
                            scope.inactive.insert(row.name);
                    }
                    scope.overlay=&merged;
                    incomp_fallback=mx_catalog_gap(job,opts,scope,&external_budget);
                    if(!incomp_fallback.empty()) {
                        if(const auto limit=mx_alkali_search_limit(job,opts,scope,&external_budget)) {
                            limit_mx_range(limit,opts,result.warnings);
                            incomp_fallback.clear();
                        }
                    }
                } else for(const auto& atoms:incomp_bas_inventories(job)) {
                    ElementVector free;
                    try {free=dos_fixed_inventory(atoms,overlay_constraints.fixed_species,overlay_identities).free;}
                    catch(const std::runtime_error&) {
                        // The point reports its own invalid FIX balance below.
                        continue;
                    }
                    if(!inverse_table)single_free=free;
                    auto missing=astra_catalog->missing_overlay_fit(free,overlay_constraints,std::min(lo,hi),hi,
                        allow_incomp_nickel ? &single_point_warnings : nullptr);
                    if(missing.empty() && !job.mixtures.empty())
                        missing=missing_mx_overlay_component(job,free,hi,&external_budget);
                    if(!missing.empty()) {
                        incomp_fallback="Недостаточно данных для "+missing+".";
                        break;
                    }
                }
            }
            if(!incomp_fallback.empty())incomp_bas=false;
            else if(astra_series && !inverse_table)configure(nasa_overlay,nullptr);
        }
        if(!incomp_bas)configure(astra_catalog,nullptr);
        if(job.nosol_gas_overlay)
            result.warnings.push_back("NoSol. В дополнении Incomp и его основе нет подходящих конденсатов. Использованы исходные газовые данные.");
        std::set<std::string> single_complete_fix;
        if(table_del || single_table_fix) {
            auto identities=astra_catalog->identities();
            const BasFallback bas{nullptr,job.incomp_base ? job.incomp_base->rows : identities};
            resolve_dos_species(job,identities,result,&external_budget,
                                !incomp_bas && job.incomp_base ? &bas : nullptr);
            if(single_table_fix) {
                try {
                    const auto inventory=dos_fixed_inventory(job.elements,result.fixed_species,identities);
                    single_free=inventory.free;
                    if(inventory.specified())single_complete_fix=complete_fix_products(result.fixed_species,
                        job.ionized && fixed_charge_present(job));
                } catch(const std::runtime_error&) {
                    // Report an invalid inventory with its point in the main loop.
                    // An unrelated inactive row must not mask this error.
                    single_free={};
                }
            }
            if(!inverse_table && (private_ion_del || (incomp_bas && astra_series)))
                table_del_identities=std::move(identities);
            if(table_del)astra_catalog->exclude(expanded_exclusions(result));
        }
        if(job.overlay_fallback) {
            const auto& fallback=*job.overlay_fallback;
            if(!overlay || !job.installed_astra_overlay || fallback.rows.empty() || !uses(DosPoint::Catalog::bas))
                throw std::runtime_error("Invalid installed ASTRA.BAS fallback");
            fallback_bas.emplace(fallback.rows,false,false,false,external_budget,"ASTRA.BAS",fallback.index.get());
            if(table_del)fallback_bas->exclude(expanded_exclusions(result));
        }
        if(table_del || !job.fixed_species.empty() || !fallback_names.aliases.empty()) {
            std::set<std::string> seen;
            for(const auto& name:opts.candidates)
                if(!seen.insert(astra_catalog->candidate_name(name)).second)
                    throw std::runtime_error("Duplicate candidate: "+name);
        }
        if(astra_series || inverse_table || table_flow)astra_catalog->validate_candidates(opts.candidates);
        if (inverse_table || table_flow) {
            user_point_data=astra_catalog->inverse_catalog(flow_min,flow_max);
            if(table_flow) {
                // Compile all fits once. Temperatures change downstream, even
                // for a single chamber with a specified inlet temperature.
                if((table_shock && !shock_rows) || !astra_series) {
                    // inverse_catalog retains DEL identities for name validation.
                    // Excluded phases are never candidates for the flow path.
                    const auto excluded=expanded_exclusions(result);
                    for(const auto& row:user_point_data)
                        if(row.condensed && dos_species_compatible(row.atoms,flow_elements) &&
                           std::find(excluded.begin(),excluded.end(),row.name)==excluded.end() &&
                           !(overlay && table_nozzle && opts.candidates.empty()) &&
                           !(overlay && table_shock && opts.candidates.empty() &&
                             (job.shock_final_pressure_MPa || opts.shock_temperature_auto || bounded_catalog_ws)))
                            throw std::runtime_error(std::string(table_shock?"Shock":"Сопло")+
                                (overlay ? ": Incomp END" : ": частная таблица")+
                                " содержит совместимый конденсат "+row.name+".");
                    opts.candidates=astra_catalog->candidates_for(opts.candidates,flow_elements);
                }
            }
        } else if (!astra_series) {
            single_point_candidates = astra_catalog->candidates_for(opts.candidates,job.elements);
            astra_catalog->select(job.temperature_K, single_point_candidates, false, user_point_data, user_intervals,
                                  overlay_entries, single_point_warnings, single_free,
                                  incomp_bas ? &overlay_constraints : single_table_fix ? &result : nullptr,
                                  allow_bas_switch ? &single_source : nullptr,single_complete_fix);
            if (overlay_entries.size() == 1 && overlay_entries.front().kind == "replace") {
                const auto& e = overlay_entries.front();
                overlay_info = DosResult::AstraOverlayInfo{e.species, e.minimum_K, e.maximum_K, e.active, {}};
            }
        }
    }
    // Resolve DEL and select/evaluate candidates against the same snapshot.
    // The pinned extension never displaces a local, private or caller catalog.
    const auto& equilibrium_nasa=dos_nasa_species(job);
    const auto& data = user_astra ? user_point_data : inverse_bas ? *inverse_bas :
        job.mx_catalog ? job.mx_catalog->species : &supplied_data==&nasa_species() ? equilibrium_nasa : supplied_data;
    if(job.no_sol) {
        // A separate snapshot is essential: the built-in source catalog must
        // remain unchanged across subsequent calculations.
        const bool nozzle=has_nozzle_conditions(job);
        const bool constrained=!job.fixed_species.empty() || !job.exclusions.empty();
        if(!job.mixtures.empty() || !opts.candidates.empty())
            throw std::runtime_error("NoSol: требуется автоматический подбор без MX");
        // A flow can remove candidates just as in an ordinary NoSol job.
        // Resolve DEL after building the liquid catalog, including C(L).
        if((job.shock || nozzle || job.frozen_nozzle) && !neutral_gas_fixes(job))
            throw std::runtime_error("В Shock и сопле через FIX можно задать только нейтральный газ.");
        if(job.fuel || job.oxidizer || !job.fuel_points.empty()) {
            if(job.fuel_points.empty() || !job.components.empty())
                throw std::runtime_error("Invalid NoSol FUEL/OX input");
            (void)dos_point_layout(job);
        }
        using TPFunction=Result(*)(const Request&,const std::vector<Species>&);
        using HPFunction=HPResult(*)(const HPRequest&,const std::vector<Species>&);
        const auto tp=solvers.tp.target<TPFunction>(); const auto hp=solvers.hp.target<HPFunction>();
        if(!tp || !hp || *tp!=&solve || *hp!=&solve_hp)
            throw std::runtime_error("NoSol: пользовательские решатели не поддерживаются");
        const bool inverse=job.hp || job.uv || job.ps || job.vs;
        double minimum=inverse ? opts.t_min : job.temperature_K;
        double maximum=inverse ? opts.t_max : job.temperature_K;
        if(!(job.hp || job.uv || job.ps || job.vs)) {
            if(job.axis=="T")for(double t:job.values){minimum=(std::min)(minimum,t);maximum=(std::max)(maximum,t);}
            if(job.fuel_thermal_axis=="T")for(double t:job.fuel_thermal_values){minimum=(std::min)(minimum,t);maximum=(std::max)(maximum,t);}
            if(job.axis2=="T")for(double t:job.values2){minimum=(std::min)(minimum,t);maximum=(std::max)(maximum,t);}
        }
        const auto cover_nozzle=[&](double& lo,double& hi) {
            if(!nozzle)return;
            lo=std::min(lo,opts.t_min);
            hi=std::max(hi,opts.t_max);
            if(job.frozen_nozzle && job.freeze_temperature_K && *job.freeze_temperature_K>0) {
                lo=std::min(lo,*job.freeze_temperature_K);
                hi=std::max(hi,*job.freeze_temperature_K);
            }
        };
        cover_nozzle(minimum,maximum);
        // make_nosol_data selects records by the presence of elements.
        // For an N series the inventory lives on each row, not on the job.
        // All positive ALPHAs combine the same two feeds. Use their
        // validated elements instead of relying on the job's first row.
        DosJob inner=job;
        inner.no_sol=false;
        bool varying_elements=false;
        const ElementVector* inventory=job.fuel_points.empty()?&job.elements:&job.fuel_points.front().elements;
        if(!job.composition_points.empty()) {
            (void)dos_point_layout(job);
            inventory=nullptr;
            for(const auto& row:job.composition_points) {
                external_budget.checkpoint();
                if(!row.error.empty())continue;
                if(!row.elements)throw std::runtime_error("Missing DOS composition elements");
                if(!inventory)inventory=&*row.elements;
                for(size_t e=0;e<element_count;++e)
                    if(((*inventory)[e]>0)!=((*row.elements)[e]>0))
                        varying_elements=true;
            }
        }
        if(constrained && inventory) {
            // CO denotes cobalt in ASTRA. Do not silently skip an apparent
            // carbon monoxide constraint as a missing neutral gas.
            const auto co=*element_index("Co"),carbon=*element_index("C"),oxygen=*element_index("O");
            bool cobalt=(*inventory)[co]>0,carbon_oxygen=(*inventory)[carbon]>0 && (*inventory)[oxygen]>0;
            for(const auto& row:job.composition_points)if(row.elements && row.error.empty()) {
                cobalt=cobalt || (*row.elements)[co]>0;
                carbon_oxygen=carbon_oxygen || ((*row.elements)[carbon]>0 && (*row.elements)[oxygen]>0);
            }
            const auto is_cobalt=[&](const auto& entry) {
                return !entry.charge && !entry.condensed && entry.atoms[co]==1 && formula_spelling(entry.source_name)=="CO";
            };
            if(!cobalt && carbon_oxygen && (std::any_of(job.exclusions.begin(),job.exclusions.end(),is_cobalt) ||
                std::any_of(job.fixed_species.begin(),job.fixed_species.end(),is_cobalt)))
                throw std::runtime_error("NoSol: CO обозначает кобальт. Для оксида углерода в DEL или FIX укажите C1O.");
        }
        // No valid row needs a catalog when all compositions have input
        // errors. Keep the point loop so it reports each original reason.
        NoSolData transformed;
        NoSolSource liquids;
        if(job.nosol_catalog) {
            if(&data!=&nasa_species())throw std::runtime_error("NoSol: conflicting data source");
            const auto& catalog=*job.nosol_catalog;
            validate_bas_snapshot(job,catalog.species);
            inner.nosol_catalog.reset();
            // The checked upper fits describe liquid continuation. Neither
            // gas intervals nor the original grouped catalog are extended.
            const auto [lower,upper]=nosol_alkali_bounds(catalog);
            if(inverse && opts.uv_temperature_auto)minimum=std::min(minimum,lower);
            if(!inverse || (minimum>=lower && maximum<=upper)) {
                const auto grid=dos_point_layout(job);
                double first=std::numeric_limits<double>::infinity();
                for(size_t i=0;i<grid.count;++i) {
                    external_budget.checkpoint();
                    const auto point=dos_prepare_point(job,grid,i);
                    if(!point.error.empty() || !point.elements)continue;
                    if(!nosol_alkali_feed(*point.elements))
                        liquids.nasa_points.emplace(i,"для этого состава нет проверенной модели K/Na по ASTRA.BAS");
                    else if(!inverse && (point.t<lower || point.t>upper))
                        liquids.nasa_points.emplace(i,"температура вне диапазона ASTRA.BAS");
                    else first=std::min(first,inverse ? minimum : point.t);
                }
                if(std::isfinite(first)) {
                    liquids.bas=&catalog;
                    minimum=first;
                }
            }
            if(liquids.bas) {
                // An excluded gas outside the current feed may exist only
                // in the BAS directory. Account for it on hot NASA points.
                if(!liquids.nasa_points.empty() && !catalog.inactive_exclusions.empty()) {
                    if(auto nasa_only=skip_missing_gases(inner,data,&external_budget))
                        liquids.nasa_warnings.assign(nasa_only->warnings.begin()+inner.warnings.size(),nasa_only->warnings.end());
                }
                inner.local_astra_catalog_source="ASTRA.BAS";
                inner.inactive_bas_exclusions=catalog.inactive_exclusions;
                transformed.species=catalog.species;
                transformed.model="NoSol K/Na по верхним полиномам конденсатов ASTRA.BAS";
                for(auto& row:transformed.species)if(row.condensed) {
                    if(row.name!="K(c)" && row.name!="Na(c)")
                        throw std::runtime_error("NoSol: unexpected BAS condensate "+row.name);
                    auto fit=row.intervals.back();
                    if(minimum<fit.minimum_K) {
                        transformed.extrapolations.push_back({row.name,fit.minimum_K,minimum});
                        fit.minimum_K=minimum;
                    }
                    row.intervals={fit};
                    row.astra_transition_fits.reset();
                }
                inner.warnings.insert(inner.warnings.end(),catalog.warnings.begin(),catalog.warnings.end());
            } else inner.warnings.push_back("NoSol: диапазон выходит за границы данных ASTRA.BAS. Используется NASA. Возможны отличия от DOSBox.");
        }
        // A gas-only first row says nothing about a later feed with
        // carbon. Keep the liquid model and its limits local to each feed.
        std::set<std::size_t> gas_only_rows;
        bool plain_shock=job.shock && inventory;
        if(plain_shock && varying_elements) {
            for(std::size_t k=0;k<inner.composition_points.size();++k) {
                auto& row=inner.composition_points[k];
                if(!row.error.empty())continue;
                if(gas_only_feed(data,*row.elements,external_budget))gas_only_rows.insert(k);
                else if(job.shock_velocity_m_s && !opts.shock_temperature_auto)
                    row.error="NoSol и WS: для состава с возможным конденсатом включите автоматический диапазон температур.";
                else plain_shock=false;
            }
        } else if(plain_shock)plain_shock=gas_only_feed(data,*inventory,external_budget);
        if(plain_shock) {
            transformed.model="Возможны только газовые компоненты. Замена фаз не требуется.";
        } else if(inventory && !liquids.bas) {
            if(job.shock) {
                if(job.shock_velocity_m_s && !opts.shock_temperature_auto)
                    throw std::runtime_error("NoSol и WS: для состава с возможным конденсатом включите автоматический диапазон температур.");
                // PS may extend beyond the default bracket. Prepare the liquid
                // continuation for the entire automatic search, never changing
                // the gas fits or the user's explicit PS limits.
                if(opts.shock_temperature_auto || (!opts.temperature_bounds_explicit &&
                   opts.t_min==DosOptions{}.t_min && opts.t_max==DosOptions{}.t_max)) {
                    minimum=200;maximum=6000;
                }
            }
            const bool builtin=&data==&nasa_species();
            const auto coverage=builtin && (!nozzle || job.shock) ? NoSolCoverage::direct_points : NoSolCoverage::require_minimum;
            std::vector<std::string> excluded_liquids;
            if(builtin && nozzle && !job.exclusions.empty())for(const auto& row:data) {
                external_budget.checkpoint();
                if(row.condensed && is_nosol_product(row) &&
                   std::any_of(job.exclusions.begin(),job.exclusions.end(),[&](const auto& entry){return del_matches(row,entry,true);}))
                    excluded_liquids.push_back(row.name);
            }
            // Build the C(L) snapshot only over temperatures used by eligible
            // direct points. The point loop rejects every other carbon state
            // before selecting products, including when DEL removed C(L).
            double carbon_lo=minimum,carbon_hi=maximum;
            const auto carbon=*element_index("C");
            if(builtin && !inverse && !job.shock &&
               (minimum<nosol_carbon_minimum_K || maximum>nosol_carbon_maximum_K)) {
                const auto grid=dos_point_layout(job);
                double first=std::numeric_limits<double>::infinity(),last=0;
                for(size_t i=0;i<grid.count;++i) {
                    external_budget.checkpoint();
                    const auto point=dos_prepare_point(job,grid,i);
                    if(!point.error.empty() || !point.elements || !(*point.elements)[carbon] ||
                       point.t<nosol_carbon_minimum_K || point.t>nosol_carbon_maximum_K)continue;
                    first=std::min(first,point.t);
                    last=std::max(last,point.t);
                }
                if(first<=last) {
                    carbon_lo=first;
                    carbon_hi=last;
                    // Discard only invalid chamber temperatures. The entire
                    // requested path, including Tfr, still needs a valid fit.
                    cover_nozzle(carbon_lo,carbon_hi);
                    if(!varying_elements)minimum=carbon_lo;
                }
            }
            const auto snapshot=[&](const ElementVector& atoms) {
                const bool cold_pa=builtin && numeric_pa_outlet(job) && atoms[*element_index("C")]>0 &&
                    !opts.temperature_bounds_explicit && opts.t_min==DosOptions{}.t_min && opts.t_max==DosOptions{}.t_max;
                const auto lo=atoms[carbon]>0 ? carbon_lo : minimum;
                const auto hi=atoms[carbon]>0 ? carbon_hi : maximum;
                return make_nosol_data(atoms,cold_pa ? std::min(lo,300.) : lo,data,
                    NoSolCarbonOptions{builtin,hi},&external_budget,coverage,excluded_liquids);
            };
            if(!varying_elements) {
                transformed=snapshot(*inventory);
            } else {
                // Union the records selected by actual rows, not their elements.
                // This avoids requiring a liquid made of atoms that never coexist.
                // The normal point loop filters the shared snapshot by each row.
                std::map<std::string,Species> products;
                for(auto& row:inner.composition_points) {
                    external_budget.checkpoint();
                    if(!row.error.empty())continue;
                    try {
                        auto selected=snapshot(*row.elements);
                        for(auto& sp:selected.species) {
                            auto [found,inserted]=products.try_emplace(sp.name,std::move(sp));
                            // A carbon-free row can use a colder continuation
                            // of the same liquid than an earlier C(L) row.
                            if(!inserted && !sp.intervals.empty() &&
                               sp.intervals.front().origin==IntervalOrigin::nosol_constant_cp_extension &&
                               sp.intervals.front().minimum_K<found->second.intervals.front().minimum_K)
                                found->second=std::move(sp);
                        }
                        merge_nosol_info(transformed,selected);
                    } catch(const NoSolDataError& error) {
                        if(error.kind==NoSolDataErrorKind::malformed_catalog || error.kind==NoSolDataErrorKind::invalid_input)throw;
                        row.error=std::string("NoSol: ")+error.what();
                    }
                }
                // Match standalone solver order even when the first row
                // uses only a subset of the gases. Generated C(L) comes last.
                transformed.species.reserve(products.size());
                for(const auto& sp:data) {
                    external_budget.checkpoint();
                    if(auto product=products.extract(sp.name);product)
                        transformed.species.push_back(std::move(product.mapped()));
                }
                for(auto& product:products)transformed.species.push_back(std::move(product.second));
            }
        }
        const auto feed_rows=transformed.species.size();
        if(!liquids.bas && (!inner.exclusions.empty() || (plain_shock && !inner.fixed_species.empty())) && &data==&nasa_species()) {
            if(auto valid=skip_missing_gases(inner,data,&external_budget))inner=std::move(*valid);
            // The snapshot includes only compatible species. A DEL outside
            // every feed still needs its verified gas or liquid name.
            for(const auto& row:data) {
                external_budget.checkpoint();
                // The gas-only shock path uses the original catalog for
                // solving and this snapshot for resolving both DEL and FIX.
                const bool fixed=plain_shock && !row.condensed && !row.charge &&
                    std::any_of(inner.fixed_species.begin(),inner.fixed_species.end(),[&](const auto& entry){
                        return entry.atoms==row.atoms;
                    });
                if(!fixed && (!std::any_of(inner.exclusions.begin(),inner.exclusions.end(),[&](const auto& entry){
                    return del_matches(row,entry,false);
                }) || !is_nosol_product(row)))continue;
                if(std::none_of(transformed.species.begin(),transformed.species.end(),[&](const auto& s){return s.name==row.name;}))
                    transformed.species.push_back(row);
            }
        }
        DosOptions inner_opts=opts;
        // A shared NoSol snapshot may include C(L) for just one N row.
        // Leave the catalog search enabled for the other compositions.
        const bool carbon_uv_limit=transformed.carbon_model && inner_opts.uv_temperature_auto;
        const bool mixed_carbon_uv=carbon_uv_limit && varying_elements &&
            std::any_of(inner.composition_points.begin(),inner.composition_points.end(),[](const auto& row) {
                return row.error.empty() && row.elements && (*row.elements)[*element_index("C")]==0;
            });
        if(carbon_uv_limit && !mixed_carbon_uv)inner_opts.uv_temperature_auto=false;
        external_budget.checkpoint();
        // A NoSol snapshot copies the gases unchanged. Keep their source
        // for completeness checks that rely on the built-in catalog.
        if(job.shock && transformed.carbon_model) {
            const auto& model=*transformed.carbon_model;
            shock_limits=std::array<double,2>{model.minimum_K,model.maximum_K};
        }
        liquids.nasa=!plain_shock && !liquids.bas && &data==&nasa_species();
        liquids.report=&transformed;
        auto out=execute_dos_pass(inner,inner_opts,plain_shock ? data : transformed.species,solvers,cancellation,checks,
                                  &liquids,shock_limits);
        out.options.uv_temperature_auto=opts.uv_temperature_auto;
        if(carbon_uv_limit)out.warnings.push_back(mixed_carbon_uv ?
            "NoSol C(L). В составах с углеродом автоматическое расширение диапазона V,U отключено. Для остальных составов действуют границы газовых данных." :
            "NoSol C(L): автоматическое расширение диапазона V,U отключено; температуры вне 200–6000 K не проверены.");
        auto effective_del=std::move(out.job.exclusions);
        out.job=job;
        out.job.exclusions=std::move(effective_del);
        out.thermodynamic_data=thermodynamic_data_provenance(data);
        auto& extensions=transformed.extrapolations;
        extensions.erase(std::remove_if(extensions.begin(),extensions.end(),[&](const auto& fit){
            // The BAS and NASA liquid have different names in mixed grids.
            return std::any_of(out.excluded_species.begin(),out.excluded_species.end(),[&](const auto& name){
                return name==fit.liquid_name || (name=="Na(c)" && fit.liquid_name=="Na(L)") ||
                       (name=="K(c)" && fit.liquid_name=="K(L)");
            });
        }),extensions.end());
        const bool bas_extrapolated=liquids.bas && std::any_of(extensions.begin(),extensions.end(),
            [](const auto& fit){return fit.liquid_name=="K(c)" || fit.liquid_name=="Na(c)";});
        for(const auto& fit:extensions)minimum=std::min(minimum,fit.extrapolated_minimum_K);
        out.no_sol=DosResult::NoSolInfo{transformed.model,minimum,std::move(transformed.mappings),std::move(transformed.extrapolations),std::move(transformed.carbon_model)};
        if(plain_shock)return out;
        const auto removed_liquid=[&](const std::string& name){
            return std::find(out.excluded_species.begin(),out.excluded_species.end(),name)!=out.excluded_species.end();
        };
        const bool carbon_removed=out.no_sol->carbon_model && removed_liquid("C(L)");
        if(carbon_removed)out.warnings.push_back("DEL=K*C исключает C(L). Ограничение диапазона 200–6000 К сохранено.");
        else if(out.no_sol->carbon_model) out.warnings.push_back("C(L): экспериментальная постоянная Cp от 5000 K отличается от исходной модели CALPHAD 21He и не подтверждена как модель ASTRA; диапазон 200–6000 K. Источник и условия: docs/research/nosol-carbon-model.md.");
        if(liquids.bas) {
            out.job.local_astra_catalog_source="ASTRA.BAS";
            out.job.local_astra_catalog_sha256=job.nosol_catalog->sha256;
            const auto used_nasa=std::any_of(out.points.begin(),out.points.end(),[](const auto& point){
                return !point.skipped && point.inventory_valid && point.catalog==DosPoint::Catalog::nasa;
            });
            if(!used_nasa)out.thermodynamic_data={local_bas_kind,std::nullopt,std::nullopt};
            else {
                out.thermodynamic_data.kind=ion_bas_kind;
                out.no_sol->model+=" с переходом на модель NASA для отдельных точек";
                out.warnings.push_back("NoSol: источник данных указан отдельно для каждой точки. При переходе на NASA возможны отличия от DOSBox.");
            }
            out.implicit_astra_electron=job.ionized;
            if(out.status=="complete")out.status="partial";
            out.warnings.push_back("NoSol: для K и Na используются верхние таблицы ASTRA.BAS. Полная эквивалентность DOSBox не подтверждена.");
            if(bas_extrapolated)out.warnings.push_back("NoSol: полиномы конденсатов продолжены ниже нижней границы исходных таблиц.");
            return out;
        }
        out.job.nosol_catalog.reset();
        if(job.shock) {
            if(out.status=="complete")out.status="partial";
            for(auto& point:out.points)
                if(point.shock_result && !gas_only_rows.count(point.composition_index))point.partial_shock=true;
        }
        out.thermodynamic_data.kind="transformed_"+out.thermodynamic_data.kind;
        if((job.shock || nozzle) && inventory) {
            // Entries appended for DEL outside the feed do not participate.
            const auto end=transformed.species.begin()+feed_rows;
            if(std::none_of(transformed.species.begin(),end,[&](const Species& row){
                return row.condensed && !removed_liquid(row.name);
            })) {
                const bool excluded=std::any_of(transformed.species.begin(),end,[](const auto& row){return row.condensed;});
                out.no_sol->model=excluded ? "DEL исключает доступные конденсаты. В расчёте остались только газы." :
                    "Возможны только газовые компоненты. Замена фаз не требуется.";
                if(excluded)out.warnings.push_back("NoSol: "+out.no_sol->model+" Сохранены температурные ограничения модели NoSol.");
                return out;
            }
        }
        if(job.shock)out.warnings.push_back("NoSol и Shock: использована экспериментальная модель жидких фаз. Возможны отличия от DOSBox. Для расчёта объёма учитывается только газ.");
        out.warnings.push_back("NoSol: экспериментальное продолжение жидких фаз с постоянной Cp ниже исходного диапазона; точное соответствие ASTRA не установлено. Исходная база не изменена.");
        return out;
    }
    const bool has_mx=!job.mixtures.empty();
    const bool nosol_segments=(job.hp || job.uv || job.ps || job.vs) && !job.shock &&
        !job.nozzle_ratio_kind && job.nozzle_conditions_MPa.empty() && job.nozzle_exit_pressures_MPa.empty() &&
        (nosol_from_bas || (nosol_from_nasa && std::any_of(data.begin(),data.end(),[&](const Species& row) {
            if(row.condensed)return row.intervals.back().maximum_K<opts.t_max;
            if(!job.ionized && row.charge)return false;
            // A gas fit can change or begin inside a single liquid range.
            // At a bracket endpoint use the same side as the property evaluator.
            return std::any_of(row.intervals.begin(),row.intervals.end(),[&](const Interval& fit) {
                return crosses_thermo_boundary(row,fit.minimum_K,opts.t_min,opts.t_max) ||
                       crosses_thermo_boundary(row,fit.maximum_K,opts.t_min,opts.t_max);
            });
        })));
    const bool interval_selection=(inverse_table && !inverse_overlay_mx) || nosol_segments;
    const bool ws_auto=bounded_catalog_ws ||
                       (opts.shock_temperature_auto && job.shock && job.shock_velocity_m_s && opts.candidates.empty());
    if(opts.shock_temperature_auto && !ws_auto) throw std::runtime_error("Автодиапазон доступен только для WS с автоматическим подбором веществ");
    // User tables implement their own extended search with the original
    // coverage rules, including required records and explicit replacements.
    const bool uv_auto=opts.uv_temperature_auto && job.uv && !job.shock && opts.candidates.empty() && !has_mx &&
                       !inverse_table && !volume_with_fixed_condensate(job);
    const bool manual_table_uv=inverse_table && !has_mx &&
                                 !opts.temperature_bounds_explicit;
    if(opts.uv_temperature_auto && (!job.uv || job.shock || (!opts.candidates.empty() && !manual_table_uv)))
        throw std::runtime_error("Автодиапазон V,U с ручным списком веществ доступен только для Inbibl или Incomp без MX");
    if(job.nozzle_conditions_MPa.size()>6 || job.nozzle_exit_pressures_MPa.size()>6 || job.nozzle_ratio_conditions.size()>6)
        throw std::runtime_error("Сопло: слишком много сечений");
    if(!job.shock && (job.shock_final_pressure_MPa || job.shock_velocity_m_s || !job.shock_targets.empty() ||
                      !job.shock_third_axis.empty() || !job.shock_third_values.empty()))
        throw std::runtime_error("PS требует режима ударной волны; WS также допустим только в Shock");
    auto nozzle_conditions=job.nozzle_conditions_MPa;
    if(!nozzle_conditions.empty() && !job.nozzle_exit_pressures_MPa.empty()) {
        std::vector<double> numeric;
        for(const auto& pressure:nozzle_conditions)if(pressure)numeric.push_back(*pressure);
        if(numeric!=job.nozzle_exit_pressures_MPa)throw std::runtime_error("Сопло: несогласованные условия выхода");
    }
    if(nozzle_conditions.empty())for(double pressure:job.nozzle_exit_pressures_MPa)nozzle_conditions.push_back(pressure);
    const bool has_ratio=bool(job.nozzle_ratio_kind);
    if(has_ratio && *job.nozzle_ratio_kind!=DosNozzleRatioKind::area && *job.nozzle_ratio_kind!=DosNozzleRatioKind::diameter)
        throw std::runtime_error("Сопло: неизвестный тип отношения");
    if(has_ratio != !job.nozzle_ratio_conditions.empty() || (has_ratio && !nozzle_conditions.empty()))
        throw std::runtime_error("Сопло: несогласованные условия площади или давления");
    if(has_ratio && (std::any_of(job.nozzle_ratio_conditions.begin(),job.nozzle_ratio_conditions.end(),[&](const auto& value){
        return value && (!std::isfinite(*value) || (job.nozzle_ratio_kind==DosNozzleRatioKind::diameter && *value>=1 && !std::isfinite(*value * *value)));}) ||
        std::none_of(job.nozzle_ratio_conditions.begin(),job.nozzle_ratio_conditions.end(),[](const auto& value){return !value || *value>=1;})))
        throw std::runtime_error("Сопло: неверное отношение площади или диаметра");
    const bool has_nozzle=!nozzle_conditions.empty() || has_ratio;
    const bool has_throat=has_ratio || std::any_of(nozzle_conditions.begin(),nozzle_conditions.end(),[](const auto& value){return !value;});
    if(job.freeze_temperature_K && (!std::isfinite(*job.freeze_temperature_K) || *job.freeze_temperature_K<0))
        throw std::runtime_error("Tfr: неверная температура замораживания");
    const bool has_tfr=job.frozen_nozzle && job.freeze_temperature_K && *job.freeze_temperature_K>0;
    if(has_tfr && !has_nozzle)
        throw std::runtime_error("Tfr с Frex требует сопла");
    if(job.frozen_nozzle && (!has_nozzle || job.shock))
        throw std::runtime_error("Frex требует сопла и несовместим с Shock");
    if(job.shock && (bool(job.shock_final_pressure_MPa)==bool(job.shock_velocity_m_s) || !job.hp || job.tv || job.uv || job.ps || job.vs || has_nozzle || has_mx || !neutral_gas_fixes(job) ||
       !std::isfinite(job.pressure_MPa) || job.pressure_MPa<=0 || !std::isfinite(job.pressure_MPa*1e6) || !std::isfinite(job.enthalpy_kJ_kg) || !std::isfinite(job.enthalpy_kJ_kg*1000) || !std::isfinite(job.volume_m3_kg) || job.volume_m3_kg<=0 ||
       !supports_shock_grid(job)))
        throw std::runtime_error("Ударная волна: неподдерживаемое сочетание входных данных");
    const bool fuel_nozzle=has_nozzle && !job.fuel_points.empty();
    if((!job.fuel_thermal_axis.empty() || !job.fuel_thermal_values.empty()) && (!job.fuel || !job.oxidizer))
        throw std::runtime_error("FUEL/OX thermodynamic series requires both components");
    const bool n_nozzle=has_nozzle && job.composition_points.size()>1;
    const bool chamber_grid=has_nozzle && !fuel_nozzle &&
        (!job.axis.empty() || !job.values.empty() || !job.axis2.empty() || !job.values2.empty());
    const bool series_nozzle=fuel_nozzle || n_nozzle || chamber_grid;
    if(fuel_nozzle)for(std::size_t i=0;i<job.fuel_points.size() && i<job.values.size();++i) {
        const auto& point=job.fuel_points[i];
        if(!std::isfinite(point.alpha) || point.alpha<=0 || point.alpha!=job.values[i] ||
           !std::isfinite(point.oxidizer_fuel_ratio) || point.oxidizer_fuel_ratio<=0 ||
           (point.energy_kJ_kg && !std::isfinite(*point.energy_kJ_kg)))
            throw std::runtime_error("Сопло: некорректная точка FUEL/OX");
    }
    if(has_nozzle && (job.shock || has_mx || !neutral_gas_fixes(job) || job.hp+job.tv+job.ps+job.uv+job.vs>1 ||
       (!fuel_nozzle && (job.fuel || job.oxidizer)) || (chamber_grid && !supports_nozzle_grid(job)) ||
       (fuel_nozzle && (job.axis!="ALPHA" || !job.composition_points.empty() ||
                        (job.fuel_thermal_axis.empty() && (!job.axis2.empty() || !job.values2.empty())) ||
                        job.fuel_points.size()>20 || job.values.size()!=job.fuel_points.size() || !job.fuel || !job.oxidizer)) ||
       job.composition_points.size()>20 || job.nozzle_ratio_conditions.size()>6 ||
       nozzle_conditions.size()>6 || std::any_of(nozzle_conditions.begin(),nozzle_conditions.end(),
           [](const auto& value){return value && !std::isfinite(*value*1e6);}) ||
       (!nozzle_conditions.empty() && std::none_of(nozzle_conditions.begin(),nozzle_conditions.end(),
           [upper=nozzle_pressure_bound_Pa(job)](const auto& value){return !value || valid_exit_pressure(*value,upper);}))))
        throw std::runtime_error("Сопло: неподдерживаемое сочетание входных данных");
    if(job.shock || has_nozzle) {
        using TPFunction=Result(*)(const Request&,const std::vector<Species>&);
        using HPFunction=HPResult(*)(const HPRequest&,const std::vector<Species>&);
        const auto tp=solvers.tp.target<TPFunction>();const auto hp=solvers.hp.target<HPFunction>();
        if(!tp || *tp!=&solve || (has_nozzle && job.hp && (!hp || *hp!=&solve_hp)))
            throw std::runtime_error("Сопло и ударная волна недоступны для пользовательского решателя");
    }
    const bool mx_fixed_cation=has_mx && fixed_charge_present(job);
    if(has_mx && std::any_of(job.fixed_species.begin(),job.fixed_species.end(),[](const auto& entry){
        return entry.charge<0 || entry.electron;
    }))
        throw std::runtime_error("MX1/MX2: можно зафиксировать нейтральный газ, отдельный конденсат или катион в режиме Ion");
    const bool empirical_mx=has_nonideal_mx(job);
    if(empirical_mx)for(const auto& mixture:job.mixtures)for(const auto& component:mixture.components)
        if(component.coefficients)for(double value:*component.coefficients)
            if(!std::isfinite(value))throw std::runtime_error("MX: коэффициенты должны быть конечными");
    if(empirical_mx && (job.mixtures.size()!=1 || job.mixtures[0].components.size()!=2 || job.ionized || job.shock || has_nozzle || !job.fixed_species.empty()))
        throw std::runtime_error("MX1/MX2: неидеальный MX поддерживает только одну бинарную смесь с нейтральным газом");
    const bool empirical_inverse=empirical_mx && (job.hp || job.uv || job.ps || job.vs);
    double selection_min=empirical_inverse?(std::max)(1100.,opts.t_min):opts.t_min;
    double selection_max=empirical_inverse?(std::min)(1300.,opts.t_max):opts.t_max;
    if(empirical_inverse && selection_min>=selection_max)throw std::runtime_error("MX: диапазон поиска не пересекается с 1100–1300 K");
    if(has_mx) {
        using TPFunction=Result(*)(const Request&,const std::vector<Species>&);
        const auto tp=solvers.tp.target<TPFunction>();
        if(!tp || *tp!=&solve)throw std::runtime_error("MX1/MX2 unavailable for a custom equilibrium solver");
        using HPFunction=HPResult(*)(const HPRequest&,const std::vector<Species>&);
        const auto hp=solvers.hp.target<HPFunction>();
        if(job.hp && (!hp || *hp!=&solve_hp))throw std::runtime_error("MX1/MX2 unavailable for a custom HP solver");
    }
    std::unique_ptr<CalculationBudget> mx_budget;
    if(has_mx) {
        CalculationBudget::Now mx_now;
#ifdef ETHERMO_DOS_SHOCK_TESTING
        mx_now=testing::mx_now;
#endif
        // The deadline and every probe in the series must use the same clock.
        const auto start=mx_now ? mx_now() : CalculationBudget::Clock::now();
        const auto deadline=start+std::chrono::seconds(empirical_inverse?120:5);
        mx_budget=std::make_unique<CalculationBudget>((std::min)(checks.deadline,deadline),std::move(mx_now),cancellation);
    }
    const bool extended_throat_budget=has_throat && !job.frozen_nozzle && !has_tfr && !has_ratio;
    const auto overall_deadline=CalculationBudget::Clock::now()+std::chrono::seconds(extended_throat_budget?120:series_nozzle?60:(job.shock_velocity_m_s || uv_auto)?30:(has_throat||has_tfr)?20:5);
    // Even when the main V,U pass times out before segment analysis starts,
    // earlier failures must not receive another five seconds.
    if(uv_auto)checks.deadline=overall_deadline;
    const auto special_budget=(job.shock || has_nozzle || uv_auto)
        ? std::make_unique<CalculationBudget>(job.shock ? (std::min)(overall_deadline,checks.deadline) : overall_deadline,
                                              CalculationBudget::Now{}, cancellation) : nullptr;
    const CalculationBudget* selection_budget=mx_budget ? mx_budget.get() : special_budget ? special_budget.get() : &external_budget;
    const auto pure_ps_budget=(!has_mx && job.ps && job.fixed_species.empty())
        ? std::make_unique<CalculationBudget>((std::min)(checks.deadline,CalculationBudget::Clock::now()+std::chrono::seconds(5)), CalculationBudget::Now{}, cancellation) : nullptr;
    result.job=job; result.options=opts;
    result.warnings.insert(result.warnings.begin(),job.warnings.begin(),job.warnings.end());
    if (!inverse_fallback.empty()) {
        result.job.inverse_bas_species.reset();
        result.job.local_astra_index.reset();
        result.job.local_astra_catalog_source.clear();
        result.job.local_astra_catalog_sha256.reset();
        result.warnings.push_back(inverse_fallback);
    }
    if(user_astra)result.job.astra_user_species=user_snapshot;
    result.astra_overlay=overlay_info;
    result.astra_intervals=std::move(user_intervals);
    if(!overlay_info)result.astra_overlays=overlay_entries;
    if(opts.uv_temperature_auto && has_mx)
        result.warnings.push_back("Автоматическое расширение диапазона V,U для MX не поддерживается; используются заданные границы.");
    if(job.freeze_temperature_K && !job.frozen_nozzle && std::find(result.warnings.begin(),result.warnings.end(),"Tfr без Frex игнорируется.")==result.warnings.end())
        result.warnings.push_back("Tfr без Frex игнорируется.");
    if(job.shock)result.warnings.push_back(job.shock_velocity_m_s?"Ударная волна: WS трактуется как перепад скоростей вещества по проверенным опытам ASTRA для одной смеси; общая эквивалентность не установлена.":"Ударная волна: равновесие по заданному давлению за фронтом; соответствие трактовки PS версии ASTRA полностью не подтверждено.");
    if(has_nozzle)result.warnings.push_back(has_tfr?"Сопло: после достижения Tfr состав замораживается; состояния между пробами и единственность не подтверждены.":job.frozen_nozzle?(has_throat?"Сопло: состав замораживается в наблюдаемом критическом сечении; выход не является равновесным. Единственность и существование течения не подтверждены.":"Сопло: состав замораживается в камере; состояние выхода не является равновесным. Горло и существование течения не подтверждены."):has_throat?"Сопло: критическое сечение определяется как локальный максимум расхода; глобальная единственность, существование течения и состояние между пробами не подтверждены.":"Сопло: равновесное расширение при заданном давлении; горло, существование течения и состояние между пробами не подтверждены.");
    if(has_mx && !empirical_mx)result.warnings.push_back(job.mx_catalog || job.astra_overlay_database ?
        "MX1/MX2: предполагается идеальный раствор. Объём конденсата не учитывается. Время расчёта ограничено." :
        "MX1/MX2: предполагается идеальный раствор; данные NASA и нулевой объём конденсата не гарантируют совпадения с ASTRA. Время расчёта ограничено.");
    if(empirical_mx)result.warnings.push_back("Экспериментальный бинарный MX: формула по ограниченным опытам DOS расходится с инструкцией; правило включения коэффициентов неизвестно. Устойчивость, другие корни и полная совместимость с ASTRA не установлены; база ограничена. H/S доступны только как ограниченные экспериментальные оценки; G/Cp не рассчитаны.");
    if(has_mx && (job.tv || job.uv || job.vs))result.warnings.push_back(empirical_mx ? "Объём конденсата не учитывается: заданный объём приближается объёмом идеального газа." : "Объём конденсата не учитывается: заданный объём приближается объёмом идеального газа; внутренняя энергия рассчитана как H−P·V в этом приближении.");
    if(has_mx && (job.hp || job.ps || job.uv || job.vs)) {
        const std::string mode=job.hp?"P,I":job.ps?"P,S":job.uv?"V,U":"V,S";
        result.warnings.push_back("MX "+mode+((job.mx_catalog || inverse_overlay_mx) && !empirical_mx ?
            ". Программа проверяет участки с постоянным набором активных фаз и границы таблиц отдельно. Возможны другие решения." :
            ". Поиск ограничен заданным интервалом с постоянным набором фаз. Возможны другие решения."));
    }
    if(job.print_mode==DosPrintMode::volume_fraction || job.print_mode==DosPrintMode::partial_pressure) {
        const auto remember_condensates=[&](const std::vector<Species>& catalog) {
            for(const auto& species:catalog) if(species.condensed)
                result.condensed_molar_mass_kg.emplace(species.name,element_basis_kg(species.atoms));
        };
        remember_condensates(data);
        // A series can use different catalogs at different points.
        if(ion_bas)remember_condensates(*ion_bas);
        if(astra_series)remember_condensates(*user_snapshot);
        if(job.astra_overlay_database || (job.mx_catalog && !mx_nasa_points.empty()))remember_condensates(nasa_species());
        if(incomp_bas)remember_condensates(job.incomp_base->rows);
        if(fallback_bas)remember_condensates(job.overlay_fallback->rows);
        if(uses(DosPoint::Catalog::nasa) || allow_bas_switch)remember_condensates(nasa_species());
    }
    const bool direct_table_fix=user_astra && !inverse_table && !job.fixed_species.empty();
    const bool resolve_from_rows=direct_table_fix || direct_bas_constraints;
    const auto identities=resolve_from_rows ? astra_catalog->identities() : std::vector<Species>{};
    const auto& resolution_data=resolve_from_rows ? identities : ion_bas ? *ion_bas : data;
    // MX shares one deadline across preparation and all points. Route an
    // early interruption through the same path as an unfinished first solve.
    std::optional<CalculationCancelled> mx_selection_stop;
    if(!inverse_bas && !table_del && !single_table_fix) {
        try {
            // A gas-only NoSol shock uses the full NASA catalog for WS.
            // Resolve DEL against the filtered rows even outside this feed,
            // so K*Na names Na(L) and cannot also select Na(cr).
            const bool gas_shock=job.shock && liquid_source && &data==&nasa_species();
            resolve_dos_species(job,gas_shock ? liquid_source->report->species : resolution_data,result,selection_budget);
        } catch(const CalculationCancelled& e) {
            if(!mx_budget)throw;
            result.excluded_species.clear(); // DEL may only be partly resolved.
            mx_selection_stop=e;
        }
    }
    auto removed=expanded_exclusions(result);
    // DEL is validated against the directory first. A name from another
    // feed or a skipped BAS gas has no row in the active Shock catalog.
    // Keep it in the report but not in the segment planner.
    const auto active_shock_exclusions=[](auto& names,const std::vector<Species>& table) {
        names.erase(std::remove_if(names.begin(),names.end(),[&](const auto& name){
            return std::none_of(table.begin(),table.end(),[&](const auto& row){return row.name==name;});
        }),names.end());
    };
    const bool filter_shock_del=job.shock && (!job.inactive_bas_exclusions.empty() || job.astra_overlay_database);
    if(filter_shock_del)active_shock_exclusions(removed,data);
    const auto& ws_exclusions=filter_shock_del ? removed : result.excluded_species;
    // Shock points resolve DEL separately in their selected catalog.
    if(nasa_overlay && !table_shock)for(const auto& name:result.excluded_species) {
        const auto& alias=nasa_overlay->candidate_name(name);
        if(alias!=name)removed.push_back(alias);
    }
    const bool fixed_volume=volume_with_fixed_condensate(job);
    if(fixed_volume)
        result.warnings.push_back("FIX: заданный объём относится только к газу. Собственный объём фиксированного конденсата неизвестен и не учитывается.");
    const bool phase_search=!interval_selection && !inverse_overlay_mx && (job.hp || job.ps || (fixed_volume && (job.uv || job.vs))) && !result.condensed_phases.empty();
    const bool has_fixed_phases=exclude_fixed_phases(result,removed);
    const auto inventory_for=[&](const ElementVector& input) {return dos_fixed_inventory(input,result.fixed_species,resolution_data);};
    const auto apply_exclusions=[&](std::vector<std::string>& names) {
        exclude_candidates(names,removed,has_fixed_phases);
    };
    const bool automatic=opts.candidates.empty();
    const bool automatic_shock_ps=job.shock && job.shock_final_pressure_MPa && automatic;
    const bool allow_forced_zeros=automatic && !job.ionized && job.fixed_species.empty() && ordinary_or_fuel_equilibrium(job);
    // Mass data alone cannot supply products. Check the original database
    // before DEL filtering. Incomp can supply an element missing from
    // NASA, so also check the rows selected for this temperature and feed.
    const auto missing_nasa_elements=[&](const ElementVector& atoms,const std::vector<Species>& table,
                                         bool supplemented=false) {
        std::vector<std::string_view> missing;
        if(automatic && (is_nasa_catalog(table) || supplemented)) {
            for(std::size_t e=0;e<element_count;++e) {
                if(atoms[e]<=0 || nasa_contains_element(e))continue;
                if(supplemented && std::any_of(table.begin(),table.end(),[&](const Species& row){
                    return row.atoms[e]>0;
                }))continue;
                missing.push_back(element_symbols[e]);
            }
        }
        return missing;
    };
    static const ElementVector xe2_atoms = formula_atoms("Xe2");
    const auto is_xe2 = [](const auto& species) {
        return !species.condensed && species.charge == 0 && species.atoms == xe2_atoms;
    };
    const bool check_xe2 = automatic && (&supplied_data == &nasa_species() || nosol_from_nasa || nosol_from_bas) &&
        !job.hp && !job.tv && !job.uv && !job.ps && !job.vs && !job.shock && !has_nozzle && !has_mx &&
        std::none_of(job.exclusions.begin(),job.exclusions.end(),is_xe2) &&
        std::none_of(job.fixed_species.begin(),job.fixed_species.end(),is_xe2);
    bool missing_xe2 = false;
    bool missing_chloride = false;
    std::vector<Species> selection_data;
    const bool filter_catalog=automatic && (!user_astra || table_flow || inverse_overlay_mx) && (!result.excluded_species.empty() || !result.fixed_species.empty());
    const auto filtered_catalog=[](const auto& source,const auto& excluded,const auto& fixed) {
        std::vector<Species> available;
        for(const auto& species:source) {
            if(std::find(excluded.begin(),excluded.end(),species.name)!=excluded.end())continue;
            if(!species.charge && std::any_of(fixed.begin(),fixed.end(),
                    [&](const auto& entry){return entry.first==species.name;}))continue;
            available.push_back(species);
        }
        return available;
    };
    if(filter_catalog)selection_data=filtered_catalog(data,removed,result.fixed_species);
    const auto& selection=filter_catalog ? selection_data : data;
    const auto mx_variable_gases=inverse_overlay_mx ?
        astra_catalog->segmented_gases(data,selection_min,selection_max) : std::vector<std::string>{};
    const auto shock_gas_range=[&](const ElementVector& feed,const CalculationBudget& budget,
                                   const std::vector<Species>& table,const std::vector<std::string>& excluded,
                                   const detail::FixedGases& fixed_gases) {
        if(bounded_catalog_ws)return std::array<double,2>{opts.t_min,opts.t_max};
        const std::string mode=job.shock_velocity_m_s ? "WS" : "PS";
        double lo=std::numeric_limits<double>::infinity(),hi=0;
        // A completely prescribed gas has neither free products nor an
        // electron gas. Unused rows must not extend its WS search range.
        const bool prescribed=!fixed_gases.empty() && feed==ElementVector{};
        if(!prescribed)for(const auto& species:table) {
            budget.checkpoint();
            // The implicit ASTRA electron is valid up to 100000 K, but
            // cannot by itself supply any of the feed elements.
            if(species.synthetic || species.condensed || (job.shock_catalog && species.name=="e-") ||
               (!job.ionized && species.charge!=0) || !dos_species_compatible(species.atoms,feed) ||
               std::find(excluded.begin(),excluded.end(),species.name)!=excluded.end())continue;
            for(const auto& interval:species.intervals) {
                if(!std::isfinite(interval.minimum_K) || !std::isfinite(interval.maximum_K) ||
                   interval.minimum_K<=0 || interval.maximum_K<=interval.minimum_K)
                    throw std::runtime_error(mode+": неверный температурный интервал данных");
                lo=(std::min)(lo,interval.minimum_K);hi=(std::max)(hi,interval.maximum_K);
            }
        }
        // A fixed gas supplies pressure even when it consumes every
        // available atom. Its own fits remain mandatory on each segment.
        for(const auto& fixed:fixed_gases) {
            budget.checkpoint();
            for(const auto& interval:find_species(table,fixed.first).intervals) {
                lo=std::min(lo,interval.minimum_K);
                hi=std::max(hi,interval.maximum_K);
            }
        }
        if(shock_limits && feed[*element_index("C")]>0) {
            lo=(std::max)(lo,shock_limits->at(0));
            hi=(std::min)(hi,shock_limits->at(1));
        }
        if(!std::isfinite(lo) || !(hi>lo))throw std::runtime_error(mode+": нет температурного диапазона газовых данных");
        return std::array<double,2>{lo,hi};
    };
    const bool catalog_ws=(table_shock || job.shock_catalog) && ws_auto && !bounded_catalog_ws;
    if(catalog_ws && !shock_rows) {
        // A private table can lie entirely outside the default bracket.
        // Select, validate and solve over the same gas range. Partial
        // coverage is handled by the interval planner below.
        auto free_feed=flow_elements;
        if(!result.fixed_species.empty()) {
            try {
                if(inventory_for(flow_elements).specified())free_feed={};
            } catch(const std::runtime_error&) {
                // Preserve the original bracket until the row reports its balance error.
            }
        }
        const auto bounds=shock_gas_range(free_feed,*special_budget,data,removed,result.fixed_species);
        selection_min=opts.t_min=result.options.t_min=bounds[0];
        selection_max=opts.t_max=result.options.t_max=bounds[1];
    }
    const bool overlay_chamber=table_nozzle && job.astra_overlay_database;
    const bool segmented_chamber=has_nozzle &&
        ((!known_chamber_temperature && automatic && (&data==&nasa_species() || overlay_chamber)) ||
         (job.hp && &data==&nasa_species() && job.frozen_nozzle && opts.temperature_bounds_explicit));
    std::optional<PartialCoverageError> shared_partial;
    std::vector<std::size_t> partial_indices;
    std::vector<std::size_t> uv_auto_indices;
    TemperatureChecks hot;
    bool uv_auto_cancelled=false;
    std::vector<std::string> coverage_diagnostics;
    if(mx_selection_stop) {
        result.warnings.push_back("MX: проверка ограничений прервана до расчёта первой точки.");
    } else if(inverse_table && !inverse_overlay_mx) {
        result.warnings.push_back("Поиск температуры выполнен по пользовательским таблицам отдельно между границами полиномов и на самих границах. Единственность решения не подтверждена.");
    } else if(nosol_segments) {
        result.warnings.push_back("NoSol: поиск ведётся по участкам с доступными фазами и отдельно на границах таблиц.");
    } else if(automatic_shock_ps) {
        // Candidate sets are selected inside each pressure-shock temperature interval.
    } else if(automatic && (job.hp||job.uv||job.ps||job.vs) && job.fuel_points.empty() && job.composition_points.empty()) {
        ElementVector selection_elements{};bool inventory_ok=true;
        // The loop below reports an invalid shared inventory for each point.
        try {
            const auto inventory=inventory_for(job.elements);
            inventory_ok=!inventory.specified();
            selection_elements=inventory.free;
        } catch(const std::runtime_error&) {inventory_ok=false;}
        if(inventory_ok && missing_nasa_elements(selection_elements,data).empty()) {
            try {
                result.options.candidates=!mx_variable_gases.empty() ?
                    mx_interval_union(selection_elements,selection_min,selection_max,job.ionized,selection,mx_variable_gases,selection_budget)
                    : ws_auto ? automatic_ws_gas_candidates(selection_elements,selection_min,selection_max,job.ionized,selection,ws_exclusions,selection_budget,data,result.fixed_species)
                    : job.ionized ? automatic_ion_candidates(selection_elements,selection_min,selection_max,selection,removed,selection_budget,&data,result.fixed_species)
                                  : automatic_candidates(selection_elements,selection_min,selection_max,false,selection,selection_budget);
                apply_exclusions(result.options.candidates);
                if(mx_fixed_cation)remove_table_fixed(result.options.candidates,result.fixed_species);
            } catch(const EmptyCandidateSet& e) {
                if(result.fixed_species.empty())throw;
                throw std::runtime_error(e.what()+remaining_after_fix(selection_elements));
            } catch(const CalculationCancelled& e) {
                if(!mx_budget)throw;
                mx_selection_stop=e;
                result.warnings.push_back("MX: подбор веществ прерван до расчёта первой точки.");
            } catch(const PartialCoverageError& e) {
                if(!(job.hp||job.uv||job.ps||job.vs))throw;
                shared_partial=e;
            }
        }
        if(mx_variable_gases.empty() && !mx_selection_stop && !ws_auto && !shared_partial && !result.options.candidates.empty())
            result.warnings.push_back("Вещества автоматически выбраны из доступной базы на весь температурный интервал поиска; совместимые виды без данных в этом интервале не учитываются.");
    } else if(automatic && (job.hp||job.uv||job.ps||job.vs) && (!job.fuel_points.empty() || !job.composition_points.empty())) {
        if(mx_variable_gases.empty() && !segmented_chamber)result.warnings.push_back("Вещества автоматически выбираются для каждой смеси на весь температурный интервал поиска.");
    } else if(automatic) {
        result.warnings.push_back("Вещества автоматически выбираются из доступной базы отдельно при температуре каждой точки; состав набора может меняться.");
    } else apply_exclusions(result.options.candidates);
    result.thermodynamic_data=thermodynamic_data_provenance(data);
    if(job.astra_overlay_database) {
        result.thermodynamic_data=thermodynamic_data_provenance(nasa_species());
        result.thermodynamic_data.kind="mixed_pinned_nasa_astra_unverified";
        const bool has_new_overlay=astra_catalog->has_new_species();
        std::string warning=job.astra_overlay_filtered_out ?
            "Incomp: при Noion все вещества выбираются из основной базы. " :
            "Incomp: в пределах своих интервалов записи дополнения имеют приоритет. ";
        if(has_new_overlay) {
            warning+="Для новых веществ за внешними температурными границами применяется крайний пользовательский полином. ";
            warning+=table_flow ? "На внутренних разрывах нет данных для расчёта. " :
                                  "Во внутренних разрывах новое вещество исключается. ";
        }
        if(!incomp_fallback.empty())warning+="ASTRA.BAS: "+incomp_fallback+" ";
        if(!incomp_bas)warning+="Основа дополнения — газы и конденсаты NASA. Результаты могут отличаться от DOSBox. ";
        if(job.ionized && !result.implicit_astra_electron)
            warning+="Если нет строки электрона, при наличии катиона в выбранной ASTRA.BAS используется электрон ASTRA.4/pc, при переходе на NASA используется электрон NASA9. ";
        if(!job.composition_catalogs.empty())
            warning="Для составов с подходящими строками data/astra-incomp.txt действует дополнение. "+warning;
        if(!job.astra_overlay_filtered_out)
            warning+="Пользовательские записи не проверены. Исходное стандартное давление пользовательских данных 101325 Па. ";
        result.warnings.push_back(warning+"Результат частичный.");
    }
    if(job.mx_catalog) {
        result.warnings.push_back("MX: для расчётов по ASTRA.BAS агрегатное состояние компонентов проверяется по NASA. Данные ASTRA.BAS не прошли полную проверку.");
        if(!mx_nasa_points.empty()) {
            result.thermodynamic_data=thermodynamic_data_provenance(nasa_species());
            result.thermodynamic_data.kind=ion_bas_kind;
            result.warnings.push_back("MX: база выбирается отдельно для каждой температуры и состава. Для части точек используется NASA. Результаты могут отличаться от DOSBox.");
        } else {
            result.thermodynamic_data={local_bas_kind,std::nullopt,std::nullopt};
            result.warnings.push_back("MX: свойства веществ взяты из установленной ASTRA.BAS.");
        }
        result.warnings.push_back(bas_phase_warning(data,result));
    } else if(inverse_bas && job.ionized) {
        result.thermodynamic_data={local_bas_kind,std::nullopt,std::nullopt};
        result.implicit_astra_electron=true;
        result.warnings.push_back(bas_phase_warning(*inverse_bas,result));
    } else if(inverse_bas || (job.astra_user_database && job.local_astra_catalog_source == "ASTRA.BAS")) {
        result.thermodynamic_data.kind="local_astra_bas_unverified";
        if(!allow_bas_switch) {
            const auto& catalog=inverse_bas ? *inverse_bas : *user_snapshot;
            result.warnings.push_back("Используется локальная ASTRA.BAS. Полная эквивалентность DOS ASTRA не установлена.");
            result.warnings.push_back(bas_phase_warning(catalog,result));
        }
    } else if(job.astra_user_database) {
        result.thermodynamic_data.kind="user_supplied_astra_unverified";
        result.warnings.push_back("Inbibl: пользовательские коэффициенты не проверены; полнота базы, физическая точность и эквивалентность ASTRA не установлены. Исходное стандартное давление 101325 Па; коэффициент Hf трактуется как константа интегрирования. Результат частичный.");
    }
    result.warnings.push_back("Равновесие ограничено выбранными веществами и фазами; отсутствие графита в списке не доказывает отсутствия сажи.");
    bool uses_ions=false;
    if(job.hp) result.warnings.push_back("Условия и стандартное состояние заданной энтальпии не проверены.");
    if(job.uv) result.warnings.push_back("Условия и стандартное состояние заданной внутренней энергии не проверены.");
    if(job.ps || job.vs)result.warnings.push_back("Проверьте единицы и отсчёт заданной энтропии. Программа не проверяет их согласованность с термоданными.");
    const auto layout=dos_point_layout(job);
    result.points.reserve(layout.count);
    const auto prepare_segments=[&] {
        auto prepared=prepare_dos_segment_inputs(job,data,&external_budget);
        for(auto& input:prepared)input.allow_forced_zeros=allow_forced_zeros;
        return prepared;
    };
    std::map<std::size_t,std::vector<Species>> uv_catalogs;
    auto astra_inputs=!interval_selection && split_species.empty() ? std::vector<SegmentPointInput>{} :
        prepare_segments();
    bool series_interrupted=false;
    for(size_t i=0;i<layout.count;++i) {
        if(primary_shocks && (primary_shocks->points.at(i).shock_input_error || shock_solution(primary_shocks->points.at(i))))continue;
        if(checks.original) {
            if(CalculationBudget::Clock::now()>=checks.deadline)break;
            if(!checks.pending(checks.original->points.at(i),&opts))continue;
        }
        const auto point_budget=series_nozzle ? std::make_unique<CalculationBudget>((std::min)(overall_deadline,CalculationBudget::Clock::now()+std::chrono::seconds((has_throat||has_tfr)?20:5)), CalculationBudget::Now{}, cancellation) : nullptr;
        const CalculationBudget* active_budget=point_budget?point_budget.get():special_budget ? special_budget.get() : &external_budget;
        const CalculationBudget* active_selection_budget=point_budget?point_budget.get():selection_budget;
        const auto prepared=dos_prepare_point(job,layout,i);
        DosPoint point; point.index=i; point.composition_index=prepared.composition_index; point.fuel_index=prepared.fuel_index;
        prepared.set_coordinates(job,layout,point);
        if(empirical_inverse) { point.empirical_mx_inverse_trace=std::make_shared<EmpiricalMXInverseTrace>();
            point.empirical_mx_inverse_trace->requested_temperature_K={opts.t_min,opts.t_max};
            point.empirical_mx_inverse_trace->searched_temperature_K={selection_min,selection_max}; }
        point.input_elements=prepared.fuel_elements;point.oxidizer_fuel_ratio=prepared.oxidizer_fuel_ratio;
        if (astra_series) point.input_elements = prepared.elements;
        else {
            point.warnings = std::move(single_point_warnings);
            if (user_astra) point.candidates = single_point_candidates;
        }
        std::optional<NoSolData> nasa_liquids;
        DosFixedInventory inventory{};
        std::optional<std::vector<std::string>> nasa_removed;
        bool nasa_constraints_checked=false;
        bool calculation_cancelled=false,ws_coverage_failure=false,missing_products=false;
        detail::TraceProbes shock_traces;
        std::optional<CalculationCancelled::Reason> stop_reason;
        const auto interrupted=[&](const CalculationCancelled& e) {
            calculation_cancelled=true;
            stop_reason=e.reason();
            if(!has_nozzle || point.nozzle_condition_requests.empty() || point.nozzle_sections.empty()) {
                point.output.reset();
                point.uv_result.reset();
                point.ps_result.reset();
                point.vs_result.reset();
                point.shock_result.reset();
                point.partial_shock=false;
                point.partial_entropy=false;
                point.partial_nozzle=false;
                point.partial_mx=false;
                if(automatic_shock_ps)point.shock_candidates.clear();
                point.shock_velocity_result.reset();
                point.empirical_mx_result.reset();
                point.empirical_mx_inverse.reset();
                point.nozzle_sections.clear();
                point.freeze_temperature_info.reset();
            }
            if(has_mx) {
                // These sources describe the solution temperature. Keep the
                // input, interval warnings and empirical search diagnostics.
                point.temperature_candidates.clear();
                point.temperature_hint.reset();
                point.astra_intervals.clear();
                point.ion_species_sources.clear();
                point.ion_catalog_kind.clear();
            }
            point.error=e.what();
        };
        try {
            if(mx_selection_stop)throw *mx_selection_stop;
            if(active_selection_budget)active_selection_budget->checkpoint();
            if(!prepared.error.empty())throw std::runtime_error(prepared.error);
            const double p=prepared.p,t=prepared.t,h=prepared.h,v=prepared.v,u=prepared.u,s=prepared.s;
            // With one shared feed, Incomp already resolved the FIX names
            // against this base. Preserve its provenance for the job even
            // if the amount is invalid. A rejected row of N or ALPHA must
            // never select the base for other compositions.
            if(incomp_bas && !job.fixed_species.empty() && job.composition_points.empty() && job.fuel_points.empty())
                point.incomp_bas=true;
            inventory=inventory_for(*prepared.elements);
            // Only report point data after checking the feed balance.
            point.inventory_valid=true;
            if(!astra_series)point.catalog=single_source;
            else if(!job.composition_catalogs.empty())
                point.catalog=job.composition_catalogs.at(prepared.composition_index);
            if(nosol_from_bas && !liquid_source->nasa_points.empty()) {
                const auto fallback=liquid_source->nasa_points.find(i);
                point.catalog=fallback==liquid_source->nasa_points.end() ? DosPoint::Catalog::bas : DosPoint::Catalog::nasa;
                if(point.catalog==DosPoint::Catalog::nasa) {
                    point.warnings.push_back("NoSol: "+fallback->second+". Используется NASA. Возможны отличия от DOSBox.");
                    const auto& warnings=liquid_source->nasa_warnings;
                    point.warnings.insert(point.warnings.end(),warnings.begin(),warnings.end());
                }
            }
            if(const auto missing=mx_manual_gaps.find(i);missing!=mx_manual_gaps.end())
                throw std::runtime_error("MX: для указанного списка веществ требуется ASTRA.BAS. "+missing->second);
            if(!mx_nasa_points.empty()) {
                const auto fallback=mx_nasa_points.find(i);
                if(job.mx_catalog)
                    point.catalog=fallback==mx_nasa_points.end()?DosPoint::Catalog::bas:DosPoint::Catalog::nasa;
                if(fallback!=mx_nasa_points.end())
                    point.warnings.push_back("MX: "+fallback->second+" Для этой точки используется встроенная база NASA. Возможны отличия от DOSBox.");
            }
            point.incomp_bas=incomp_bas && uses_incomp_base(job,point);
            const auto& point_elements=inventory.total;
            if((nosol_from_nasa || nosol_from_bas) && !job.shock &&
               !job.hp && !job.uv && !job.ps && !job.vs && point_elements[*element_index("C")]>0 &&
               (t<nosol_carbon_minimum_K || t>nosol_carbon_maximum_K)) {
                std::ostringstream message;
                message.imbue(std::locale::classic());
                message<<"NoSol. Температура "<<std::setprecision(17)<<t
                       <<" К вне диапазона модели C(L) 200–6000 К.";
                throw std::runtime_error(message.str());
            }
            const auto& free_elements=inventory.free;
            const bool specified=inventory.specified();
            const bool ionized=job.ionized && (!specified || fixed_charge_present(job));
            uses_ions=uses_ions || ionized;
            const bool mx_bas=job.mx_catalog && point.catalog!=DosPoint::Catalog::nasa;
            // Keep the requested bounds on the report. Each row selects
            // products and solves on the very same verified interval.
            std::optional<DosOptions> limited;
            if(auto it=mx_point_limits.find(i);it!=mx_point_limits.end()) {
                limited=opts;
                limit_mx_range(it->second,*limited,point.warnings);
            }
            if(has_fixed_phases && (!inverse_table || (inverse_overlay_mx && !specified))) {
                const bool inverse=job.hp || job.ps || job.uv || job.vs;
                const double select_lo=limited?limited->t_min:selection_min;
                const double select_hi=limited?limited->t_max:selection_max;
                select_fixed_phases(point,result,resolution_data,inverse?select_lo:t,inverse?select_hi:t);
            }
            const auto local_ions=ion_bas ? select_ion_bas_point(*ion_bas,free_elements,t,point,result) : std::vector<Species>{};
            std::vector<Species> nasa_selection;
            // Direct Incomp selection copies the base rows, including their
            // original NASA phase names. Apply this point's DEL to those names.
            std::vector<std::string> overlay_removed;
            if (astra_series && !inverse_table && (!table_flow || per_flow) && point.catalog!=DosPoint::Catalog::nasa) {
                // A fixed product may use different spelling on the fallback
                // catalog. Keep the resolved point identities through select().
                std::optional<DosResult> overlay_fallback;
                if(point.incomp_bas) {
                    const auto& supported=job.incomp_base->supported_compositions;
                    // A missing fit switches only this feed. Check the same
                    // interval as the corresponding single-composition job.
                    const double upper=per_flow && (job.shock || !known_chamber_temperature) ? opts.t_max : t;
                    auto missing=!supported.empty() && !supported.at(prepared.composition_index)
                        ? "состава" : astra_catalog->missing_overlay_fit(free_elements,result,
                            per_flow ? std::min(upper,opts.t_min) : t,upper,
                            allow_incomp_nickel ? &point.warnings : nullptr);
                    if(missing.empty() && has_mx)
                        missing=missing_mx_overlay_component(job,free_elements,t,active_selection_budget);
                    if(!missing.empty()) {
                        point.incomp_bas=false;
                        point.warnings.push_back("Incomp: в ASTRA.BAS не хватает данных для "+missing+
                            ". Для всей точки дополнение применяется к NASA. Результаты могут отличаться от DOSBox.");
                        if(table_del || !job.fixed_species.empty()) {
                            auto& fallback=overlay_fallback.emplace();
                            const BasFallback bas{&*prepared.elements,table_del_identities};
                            const auto fallback_rows=nasa_overlay->identities();
                            resolve_dos_species(job,fallback_rows,fallback,active_selection_budget,
                                                table_del_identities.empty() ? nullptr : &bas);
                            // Both lookups validated the same formula, atom order, charge
                            // and phase. A gas can have a padded index (Xe02), and NASA
                            // can split one BAS condensate into consecutive phases.
                            // expanded_exclusions below removes every resolved phase.
                            bool same_del=fallback.excluded_species.size()==result.excluded_species.size();
                            for(size_t j=0;same_del && j<result.excluded_species.size();++j) {
                                const auto& from=result.excluded_species[j];
                                const auto& to=fallback.excluded_species[j];
                                if(from==to || nasa_overlay->candidate_name(from)==to)continue;
                                const auto& entry=job.exclusions.at(j);
                                same_del=same_condensate_constraint(entry,from,to) ||
                                         (!entry.condensed && !entry.charge && !entry.electron &&
                                          formula_spelling(from)==formula_spelling(to));
                            }
                            bool same_fix=fallback.fixed_species.size()==result.fixed_species.size();
                            for(size_t j=0;same_fix && j<result.fixed_species.size();++j) {
                                const auto& from=result.fixed_species[j];
                                const auto& to=fallback.fixed_species[j];
                                same_fix=from.second==to.second && (nasa_overlay->candidate_name(from.first)==to.first ||
                                    (!table_flow && !has_mx && same_condensate_constraint(job.fixed_species.at(j),from.first,to.first)));
                            }
                            if(!same_del || !same_fix)
                                throw std::runtime_error("Incomp: при переходе на NASA изменились имена DEL или FIX.");
                            if(!table_flow && !has_mx && !fallback.fixed_species.empty() && !fallback.condensed_phases.empty()) {
                                fallback.job.fixed_species=job.fixed_species;
                                select_fixed_phases(point,fallback,fallback_rows,t,t);
                            }
                            if(point.fixed_species.empty() && fallback.fixed_species!=result.fixed_species)
                                point.fixed_species=fallback.fixed_species;
                            point.warnings.insert(point.warnings.end(),fallback.warnings.begin(),fallback.warnings.end());
                            overlay_removed=expanded_exclusions(fallback);
                            nasa_overlay->exclude(overlay_removed);
                        }
                    }
                }
                auto& catalog=point.catalog==DosPoint::Catalog::bas && fallback_bas ? *fallback_bas :
                    nasa_overlay && !point.incomp_bas ? *nasa_overlay : *astra_catalog;
                // The list was validated against the merged catalog. A BAS-only
                // product for a different composition need not exist on NASA.
                if(nasa_overlay && !point.incomp_bas && !opts.candidates.empty()) {
                    const auto compatible=astra_catalog->candidates_for(opts.candidates,point_elements);
                    point.candidates=catalog.candidates_for(compatible,point_elements);
                } else point.candidates=catalog.candidates_for(opts.candidates,point_elements);
                // Fixed products need their own data. A different product
                // requiring an exhausted element cannot form at any T.
                const bool use_free=direct_table_fix || direct_bas_constraints || point.incomp_bas ||
                    (table_del && point.catalog==DosPoint::Catalog::bas);
                const auto& assignments=point.fixed_species.empty()?result.fixed_species:point.fixed_species;
                const auto complete_fix=specified ? complete_fix_products(assignments,ionized) : std::set<std::string>{};
                if(per_flow) {
                    if(nasa_overlay && !point.incomp_bas) {
                        if(flow_fallback_data.empty())
                            flow_fallback_data=catalog.inverse_catalog(flow_min,flow_max);
                        // Cache fits, not exclusions. DEL=K*C retains the BAS name
                        // C(c) on a carbon-free row but needs C(gr) on the next.
                        if(overlay_fallback) {
                            nasa_removed=std::move(overlay_removed);
                            if(job.shock)active_shock_exclusions(*nasa_removed,flow_fallback_data);
                        }
                        if(filter_catalog)nasa_selection=filtered_catalog(flow_fallback_data,
                            nasa_removed ? *nasa_removed : removed,assignments);
                    }
                } else catalog.select(t, point.candidates, true, user_point_data,
                               point.astra_intervals, point.astra_overlays, point.warnings,
                               use_free ? free_elements : point_elements,
                               overlay_fallback ? &*overlay_fallback : use_free ? &result : nullptr,
                               allow_bas_switch ? &point.catalog : nullptr,
                               complete_fix,fuel_bas);
            }
            if(point.incomp_bas && !inverse_table)
                astra_catalog->apply_fixed_nickel(t,free_elements,user_point_data,point,
                                                   astra_series ? point.astra_overlays : result.astra_overlays);
            const bool use_nasa=point.catalog==DosPoint::Catalog::nasa;
            // Without a BAS snapshot the merged DEL list has already
            // been checked against NASA and the supplement.
            const bool plain_overlay_fallback=use_nasa && table_del && incomp_bas;
            const bool constrained_fallback=constrained_bas && (use_nasa || (ion_bas && local_ions.empty()));
            if(constrained_fallback || plain_overlay_fallback || (use_nasa && job.mx_catalog && filter_catalog)) {
                // The shared report retains BAS names. Only the current
                // direct point can resolve an alias such as C(c) -> C(gr).
                const bool direct_fix=automatic && constrained_fallback && !job.fixed_species.empty() &&
                    !job.hp && !job.uv && !job.ps && !job.vs;
                DosResult fallback;
                BasFallback bas{&*prepared.elements,plain_overlay_fallback ? table_del_identities : resolution_data};
                bas.select_fixed_phase=direct_fix;
                resolve_dos_species(job,equilibrium_nasa,fallback,active_selection_budget,&bas);
                point.warnings.insert(point.warnings.end(),fallback.warnings.begin(),fallback.warnings.end());
                const auto& original=result.excluded_species;
                const auto& alternate=fallback.excluded_species;
                bool matched=original.size()==alternate.size();
                for(size_t j=0;matched && j<original.size();++j)
                    if(original[j]!=alternate[j])
                        matched=automatic && j<job.exclusions.size() &&
                                same_condensate_constraint(job.exclusions[j],original[j],alternate[j]);
                const bool changed=fallback.fixed_species!=result.fixed_species;
                if(changed) {
                    matched=matched && direct_fix && fallback.fixed_species.size()==result.fixed_species.size();
                    for(size_t j=0;matched && j<result.fixed_species.size();++j) {
                        const auto& from=result.fixed_species[j];
                        const auto& to=fallback.fixed_species[j];
                        matched=from.second==to.second && (from.first==to.first ||
                            same_condensate_constraint(job.fixed_species.at(j),from.first,to.first));
                    }
                }
                if(!matched)
                    throw std::runtime_error("DEL/FIX: имена веществ в ASTRA.BAS и NASA различаются. Расчёт точки остановлен.");
                if(direct_fix) {
                    if(!fallback.condensed_phases.empty()) {
                        fallback.job.fixed_species=job.fixed_species;
                        select_fixed_phases(point,fallback,equilibrium_nasa,t,t);
                    }
                    if(point.fixed_species.empty() && changed)point.fixed_species=fallback.fixed_species;
                }
                if(changed || alternate!=original || !fallback.condensed_phases.empty()) {
                    // Filter the actual NASA labels before checking coverage. Keep the
                    // BAS names unchanged for every other point and for the report.
                    nasa_removed=expanded_exclusions(fallback);
                    if(direct_fix)exclude_fixed_phases(fallback,*nasa_removed);
                    nasa_selection=filtered_catalog(equilibrium_nasa,*nasa_removed,fallback.fixed_species);
                } else if(job.mx_catalog && filter_catalog)
                    nasa_selection=filtered_catalog(nasa_species(),expanded_exclusions(fallback),fallback.fixed_species);
            }
            // Build the fallback from this row alone. A liquid unavailable
            // in NASA cannot invalidate a neighboring point using BAS.
            if(use_nasa && nosol_from_bas) {
                const double lo=nosol_segments ? opts.t_min : t,hi=nosol_segments ? opts.t_max : t;
                nasa_liquids=make_nosol_data(point_elements,lo,nasa_species(),{true,hi},active_selection_budget,NoSolCoverage::direct_points);
                if(job.print_mode==DosPrintMode::volume_fraction || job.print_mode==DosPrintMode::partial_pressure)
                    for(const auto& row:nasa_liquids->species)if(row.condensed)
                        result.condensed_molar_mass_kg.emplace(row.name,element_basis_kg(row.atoms));
                merge_nosol_info(*liquid_source->report,*nasa_liquids);
                if(!nasa_liquids->extrapolations.empty())
                    point.warnings.push_back("NoSol: для жидкой фазы NASA применено продолжение с постоянной теплоёмкостью.");
                if(filter_catalog) {
                    // Resolve K* against the liquid snapshot, not NASA's
                    // untransformed solid and liquid alternatives.
                    DosResult resolved;
                    const BasFallback bas{&point_elements,resolution_data,true};
                    resolve_dos_species(job,nasa_liquids->species,resolved,active_selection_budget,&bas);
                    point.warnings.insert(point.warnings.end(),resolved.warnings.begin(),resolved.warnings.end());
                    auto excluded=expanded_exclusions(resolved);
                    nasa_selection=filtered_catalog(nasa_liquids->species,excluded,resolved.fixed_species);
                    if(nosol_segments) {
                        // Only the active liquid name belongs to the segment
                        // planner. An inactive DEL is kept in the report.
                        excluded.erase(std::remove_if(excluded.begin(),excluded.end(),[&](const auto& name){
                            return std::none_of(nasa_liquids->species.begin(),nasa_liquids->species.end(),
                                [&](const auto& row){return row.name==name;});
                        }),excluded.end());
                        auto& input=astra_inputs.at(i);
                        input.excluded_species=std::move(excluded);
                        input.fixed_species=resolved.fixed_species;
                    }
                    if(resolved.fixed_species!=result.fixed_species)point.fixed_species=std::move(resolved.fixed_species);
                }
                nasa_constraints_checked=true;
            }
            const auto& point_fixed=point.fixed_species.empty()?result.fixed_species:point.fixed_species;
            const bool alternate_flow=per_flow && nasa_overlay && !point.incomp_bas;
            const auto& point_removed=nasa_removed ? *nasa_removed :
                                      !overlay_removed.empty() ? overlay_removed : removed;
            const auto& point_data=alternate_flow ? flow_fallback_data : nasa_liquids ? nasa_liquids->species :
                use_nasa ? equilibrium_nasa : local_ions.empty() ? data : local_ions;
            const auto& point_ws_exclusions=alternate_flow ? point_removed : ws_exclusions;
            if(shock_rows && catalog_ws) {
                const auto range=shock_gas_range(free_elements,*active_budget,point_data,point_removed,point_fixed);
                limited=opts;
                limited->t_min=range[0];
                limited->t_max=range[1];
            }
            const auto& bounds=limited?*limited:opts;
            const double select_lo=limited?bounds.t_min:selection_min;
            const double select_hi=limited?bounds.t_max:selection_max;
            const bool nasa_incomp=uses_incomp_base(job,point) && !point.incomp_bas;
            const bool nasa_point=is_nasa_catalog(point_data) || nosol_from_nasa || nasa_liquids || nasa_incomp;
            const auto contains=[&](const char* element){return point_elements[*element_index(element)]>0;};
            if(nasa_point && contains("Co") && contains("O"))
                throw std::runtime_error("Для смесей кобальта с кислородом нужна ASTRA.BAS. Во встроенной базе NASA нет оксидов кобальта.");
            if(table_shock && shock_rows && !(job.astra_overlay_database && automatic &&
               (job.shock_final_pressure_MPa || opts.shock_temperature_auto || bounded_catalog_ws))) {
                for(const auto& row:point_data)
                    if(row.condensed && dos_species_compatible(row.atoms,point_elements) &&
                       std::find(point_removed.begin(),point_removed.end(),row.name)==point_removed.end())
                        throw std::runtime_error(std::string("Shock: ")+(job.astra_overlay_database?"Incomp END":"частная таблица")+
                            " содержит совместимый конденсат "+row.name+".");
            }
            if(table_nozzle && !segmented_chamber)
                validate_table_nozzle_data(point_data,free_elements,point_fixed,point_removed,known_chamber_temperature?t:opts.t_min,known_chamber_temperature?t:opts.t_max,
                                           active_budget,job.astra_overlay_database && automatic);
            const bool check_supplement=nasa_incomp && (table_flow ||
                (!inverse_table && ordinary_or_fuel_equilibrium(job)));
            if(const auto missing=missing_nasa_elements(free_elements,point_data,check_supplement);!missing.empty()) {
                missing_products=true;
                std::string element_list=missing.size()==1 ? "с элементом " : "с элементами ";
                for(std::size_t e=0;e<missing.size();++e) {
                    if(e)element_list+=", ";
                    element_list+=missing[e];
                }
                if(check_supplement)throw std::runtime_error("В NASA и в доступных строках дополнения Incomp нет веществ "+
                    element_list+". Проверьте таблицы ASTRA.BAS для этой температуры или дополните Incomp.");
                if(table_flow)throw std::runtime_error("В частной таблице нет веществ "+element_list+".");
                if(direct_fuel_state(job))throw std::runtime_error("FUEL/OX: во встроенной базе NASA нет веществ "+element_list+
                    ". Проверьте таблицы ASTRA.BAS для этой температуры или задайте термоданные через Inbibl.");
                if(job.fuel)throw std::runtime_error("FUEL/OX: во встроенной базе NASA нет веществ "+element_list+
                    ". Для расчёта по ASTRA.BAS задайте состав в молях или массовых долях.");
                throw std::runtime_error("Во встроенной базе NASA нет веществ "+element_list+
                    ". Проверьте установку ASTRA.BAS или задайте термоданные через Inbibl.");
            }
            const auto& point_selection=alternate_flow ? (filter_catalog ? nasa_selection : point_data) :
                nasa_removed || (use_nasa && (nasa_liquids || job.mx_catalog) && filter_catalog) ? nasa_selection :
                use_nasa ? point_data : local_ions.empty() ? selection : local_ions;
            // Shock and nozzle calculations check the fixed rows at the
            // temperatures of their states, not a placeholder inlet value.
            if(direct_table_fix && !table_flow) {
                for(const auto& item:point_fixed)
                    if(std::none_of(point_data.begin(),point_data.end(),[&](const Species& row){
                        return row.name==item.first && thermo_interval_at(row,t);
                    }))
                        throw std::runtime_error("FIX: no active data for "+item.first);
                if(!automatic && !specified) {
                    const auto& active=nasa_overlay && !point.incomp_bas ? *nasa_overlay : *astra_catalog;
                    point.candidates=active.candidates_for(opts.candidates,free_elements);
                }
            }
            const bool check_chlorides=ordinary_dos_conditions(job) ||
                (job.fuel && ordinary_or_fuel_equilibrium(job) && job.fixed_species.empty() && job.exclusions.empty());
            if(automatic && check_chlorides && (!user_astra || use_nasa) && !inverse_bas &&
               local_ions.empty() && free_elements[*element_index("Cl")]>0) {
                constexpr std::pair<const char*,const char*> chlorides[]={
                    {"Li","LiCl"},{"Na","NaCl"},{"K","KCl"},{"Mg","MgCl"},{"Mg","MgCl2"},{"Ca","CaCl"},{"Ca","CaCl2"}
                };
                for(const auto& chloride:chlorides) {
                    if(free_elements[*element_index(chloride.first)]<=0)continue;
                    const auto salt=chloride.second;
                    if(std::any_of(point_data.begin(),point_data.end(),[&](const Species& species) {
                        return species.name==salt && !species.condensed;
                    }))continue;
                    point.warnings.push_back(std::string("Состав неполон. В используемой базе нет данных для газа ")+salt+
                        ". Для расчёта хлорида с азотом или благородным газом нужна локальная ASTRA.BAS.");
                    missing_chloride=true;
                }
            }
            if(job.shock && filter_catalog && !point_fixed.empty() && !specified) {
                // PS and WS build different lists on each temperature interval.
                // Only reject an element that has no free carrier anywhere
                // in this catalog after DEL and FIX, including condensed phases.
                for(std::size_t e=0;e<free_elements.size();++e) {
                    if(free_elements[e]<=0)continue;
                    const bool found=std::any_of(point_selection.begin(),point_selection.end(),[&](const Species& row){
                        active_selection_budget->checkpoint();
                        return row.atoms[e]>0 && !row.synthetic && (ionized || !row.charge) &&
                            dos_species_compatible(row.atoms,free_elements);
                    });
                    if(!found)throw std::runtime_error("Shock. После DEL или FIX нет свободного вещества с элементом "+
                                                       unassigned_element(e,free_elements[e]));
                }
            }
            if(ws_auto && !specified) {
                // Decide whether the whole known gas range is covered before
                // attempting a direct calculation. A failed direct solve must
                // never be reinterpreted as a reason to change phase sets.
                const auto [lo,hi]=shock_gas_range(free_elements,*active_budget,point_data,point_removed,point_fixed);
                auto coverage=automatic_ws_gas_candidates(free_elements,lo,hi,job.ionized,point_selection,point_ws_exclusions,active_budget,point_data,point_fixed);
                exclude_candidates(coverage,point_removed);
                // Even with complete gas coverage, an available condensed
                // phase requires a separate equilibrium on each interval.
                for(const auto& sp:point_selection) {
                    active_budget->checkpoint();
                    if(!sp.condensed || sp.synthetic || !dos_species_compatible(sp.atoms,free_elements))continue;
                    for(const auto& range:sp.intervals)if(range.minimum_K<=hi && range.maximum_K>=lo)
                        throw PartialCoverageError("Automatic WS cannot assume gas-only equilibrium with compatible condensed phases. See segment results.");
                }
            }
            bool split_chamber=shared_partial && segmented_chamber;
            if(shared_partial && !split_chamber)throw *shared_partial;
            const bool select_per_point=automatic && !automatic_shock_ps && !interval_selection && (!(job.hp||job.uv||job.ps||job.vs) || !job.fuel_points.empty() || !job.composition_points.empty());
            // A second composition may keep Ion enabled for the whole grid.
            // An electron alone cannot form a gas in a neutral pure phase.
            const bool electron_only=job.tv && ionized && automatic && !has_mx &&
                point_fixed.empty() && job.exclusions.empty() &&
                ((job.local_astra_index && local_ions.size()==2) ||
                 (point.incomp_bas && job.incomp_base->index)) &&
                std::none_of(point_data.begin(),point_data.end(),[&](const Species& row){
                    return !row.condensed && row.name!="e-" && dos_species_compatible(row.atoms,point_elements);
                });
            if(specified) {
                // The solver only sees the remaining electron, so validate
                // manual entries before discarding species with bound atoms.
                if(!automatic && !user_astra) {
                    std::set<std::string> seen;
                    for(const auto& name:result.options.candidates) {
                        if(!seen.insert(name).second)throw std::runtime_error("Duplicate candidate: "+name);
                        const auto& row=find_species(point_data,name);
                        if(row.charge && !job.ionized)throw std::runtime_error("Charged candidate requires ionized model: "+name);
                        if(row.charge && row.condensed)throw std::runtime_error("Charged condensed phases are unsupported: "+name);
                    }
                }
                point.candidates.clear();
                if(ionized && std::none_of(point_fixed.begin(),point_fixed.end(),[](const auto& f){return f.first=="e-";})) {
                    if(std::find(removed.begin(),removed.end(),"e-")!=removed.end() ||
                       (!automatic && std::find(opts.candidates.begin(),opts.candidates.end(),"e-")==opts.candidates.end()))
                        throw std::runtime_error("Ionized model requires candidate e-");
                    point.candidates.push_back("e-");
                }
                point.warnings.push_back("Все атомы распределены по FIX. Количества веществ с этими атомами заданы во входных данных.");
            } else if(select_per_point) {
                const double lo=(job.hp||job.uv||job.ps||job.vs)?select_lo:t, hi=(job.hp||job.uv||job.ps||job.vs)?select_hi:t;
                // Use grouped identities for the neutral-carrier check only.
                // Excluded fits never enter the point's thermodynamic data.
                const auto* complete_catalog=private_ion_del ? &table_del_identities :
                                             local_ions.empty() ? &point_data : ion_bas.get();
                try {
                    point.candidates=!mx_variable_gases.empty() ?
                        mx_interval_union(free_elements,lo,hi,job.ionized,point_selection,mx_variable_gases,active_selection_budget)
                        : ws_auto ? automatic_ws_gas_candidates(free_elements,lo,hi,job.ionized,point_selection,point_ws_exclusions,active_selection_budget,point_data,point_fixed)
                        : job.ionized && !electron_only ? automatic_ion_candidates(free_elements,lo,hi,point_selection,point_removed,active_selection_budget,complete_catalog,point_fixed)
                        : automatic_candidates(free_elements,lo,hi,false,point_selection,active_selection_budget);
                    exclude_candidates(point.candidates,point_removed,has_fixed_phases);
                } catch(const PartialCoverageError&) {
                    if(!segmented_chamber)throw;
                    split_chamber=true;
                }
            } else if((inverse_overlay_mx || (table_shock && shock_rows)) && !automatic) {
                point.candidates=astra_catalog->candidates_for(result.options.candidates,point_elements);
            } else if(table_nozzle && !automatic) {
                if(!per_flow)point.candidates=astra_catalog->candidates_for(result.options.candidates,point_elements);
            } else if (!user_astra || table_flow || inverse_overlay_mx) point.candidates=result.options.candidates;
            if(phase_search) {
                // Removing every condensed alternative can leave only gas
                // fits with a jump inside the bracket. Split before probing.
                const auto check_fit=[&](const std::string& name) {
                    if(active_selection_budget)active_selection_budget->checkpoint();
                    const auto& row=find_species(data,name);
                    try { validate_ps_species_intervals(row,selection_min,selection_max); }
                    catch(const std::runtime_error&) {
                        throw PartialCoverageError("DEL/FIX requires separate temperature intervals for "+name);
                    }
                };
                for(const auto& name:point.candidates)check_fit(name);
                for(const auto& fixed:point_fixed)check_fit(fixed.first);
            }
            const bool manual_mx_fix=has_mx && !automatic && !point_fixed.empty() && !specified;
            if(has_mx && !specified) {
                // Check coverage only after removing products of elements
                // absent from this composition or fully assigned by FIX.
                const auto& available=manual_mx_fix ? free_elements : point_elements;
                std::set<std::string> seen;
                point.candidates.erase(std::remove_if(point.candidates.begin(),point.candidates.end(),[&](const auto& name) {
                    mx_budget->checkpoint();
                    if(manual_mx_fix && !seen.insert(name).second)throw std::runtime_error("Duplicate candidate: "+name);
                    return !dos_species_compatible(find_species(point_data,name).atoms,available);
                }),point.candidates.end());
            }
            if(!specified && (manual_mx_fix || mx_fixed_cation || (direct_table_fix && !table_flow) || ion_bas || (inverse_bas && constrained_bas)))
                remove_table_fixed(point.candidates,point_fixed);
            if(&point_data==&equilibrium_nasa && &equilibrium_nasa!=&nasa_species()) {
                const auto included=[&](const char* name) {
                    return std::find(point.candidates.begin(),point.candidates.end(),name)!=point.candidates.end() ||
                           std::any_of(point_fixed.begin(),point_fixed.end(),[&](const auto& entry){return entry.first==name;});
                };
                const bool n3=included("N3"),hn3=included("HN3");
                if(n3 || hn3) {
                    const std::string gases=n3 && hn3 ? "N3 и HN3" : n3 ? "N3" : "HN3";
                    point.warnings.push_back("DEL=N2. Использованы дополнительные данные NASA для "+gases+
                        " в пределах 300–6000 К. Состав и энтальпия могут заметно отличаться от DOSBox.");
                }
            }
            const bool neutral_nasa=automatic && !job.ionized && is_nasa_catalog(point_data) &&
                ordinary_or_fuel_equilibrium(job) && !job.hp && !job.uv && !job.ps && !job.vs;
            const bool constrained_overlay=point.incomp_bas && automatic && !inverse_table && !table_flow &&
                (direct_table_fix || table_del);
            const bool neutral_table=automatic && !job.ionized && !inverse_table && ordinary_or_fuel_equilibrium(job) &&
                (uses_incomp_base(job,point) || (job.astra_user_database && job.local_astra_catalog_source.empty()));
            const bool fixed_nozzle=has_nozzle && !point_fixed.empty() && !split_chamber;
            const bool fixed_nasa_inverse=automatic && !point_fixed.empty() && is_nasa_catalog(point_data) &&
                ordinary_or_fuel_equilibrium(job) && (job.hp || job.uv || job.ps || job.vs) && !interval_selection;
            if(neutral_nasa || fixed_nasa_inverse || neutral_table || constrained_overlay || fixed_nozzle || (has_mx && !point_fixed.empty()) ||
               (constrained_bas && (direct_bas_constraints || inverse_bas || !local_ions.empty()))) {
                const auto covered=candidate_coverage(point.candidates,point_data,*active_selection_budget);
                for(std::size_t e=0;e<free_elements.size();++e)if(free_elements[e]>0 && !covered[e]) {
                    const auto detail=unassigned_element(e,free_elements[e]);
                    if(fixed_nozzle)throw std::runtime_error("Сопло. После FIX нет свободного вещества с элементом "+detail);
                    if(neutral_table) {
                        const char* source=!job.astra_overlay_database ? "В частной таблице" :
                            point.incomp_bas ? "В Incomp с ASTRA.BAS" : "В Incomp с NASA";
                        const char* constraints=point_fixed.empty() && job.exclusions.empty() ? "" : " после DEL или FIX";
                        std::ostringstream message;
                        message.imbue(std::locale::classic());
                        message<<source<<" при "<<report_coordinate(t)<<" К"<<constraints
                               <<" нет свободного вещества с элементом "<<detail;
                        throw std::runtime_error(message.str());
                    }
                    if(neutral_nasa) {
                        std::ostringstream message;
                        message.imbue(std::locale::classic());
                        message<<std::setprecision(12)<<"NASA: при "<<t
                               <<" K с учётом заданных условий нет доступного нейтрального вещества с элементом "<<detail;
                        throw std::runtime_error(message.str());
                    }
                    const char* source=has_mx ? "MX" : fixed_nasa_inverse ? "NASA" : "ASTRA.BAS";
                    throw std::runtime_error(std::string(source)+": после DEL или FIX нет свободного вещества с элементом "+detail);
                }
            }
            if(has_mx && specified) {
                // A fully bound feed still needs MX duplicate and DEL checks.
                const double reference=(job.hp || job.uv || job.ps || job.vs) ? bounds.t_min : t;
                const auto resolved=resolve_dos_mixtures(job,reference,free_elements,{},point_data,mx_budget.get());
                for(const auto& warning:resolved.warnings)
                    if(std::find(result.warnings.begin(),result.warnings.end(),warning)==result.warnings.end())
                        result.warnings.push_back(warning);
            }
            if(has_mx && !specified && point.candidates.empty())
                throw std::runtime_error("MX candidate list has no species compatible with this composition");
            if(job.tv && automatic && !use_nasa && !has_mx && ordinary_dos_mode(job) && (!job.ionized || electron_only))
                point.condensate_tv=pure_condensate_tv(job,point,point_elements,point_data,t,v);
            // A private inverse search validates charge carriers within each
            // fitted interval. Its candidates are not known before the search.
            if(ionized && !interval_selection && !point.condensate_tv && !automatic_shock_ps && !split_chamber && mx_variable_gases.empty()) {
                auto ion_candidates=point.candidates;
                for(const auto& fixed:point_fixed)
                    if(find_species(point_data,fixed.first).charge!=0 && std::find(ion_candidates.begin(),ion_candidates.end(),fixed.first)==ion_candidates.end()) ion_candidates.push_back(fixed.first);
                validate_ion_candidates(free_elements,(job.hp||job.uv||job.ps||job.vs)?bounds.t_min:t,ion_candidates,point_data,automatic,point_removed,active_selection_budget,point_fixed);
                if(job.hp||job.uv||job.ps||job.vs) {
                    const bool local_catalog=has_mx || alternate_flow;
                    validate_ion_candidates(free_elements,bounds.t_max,ion_candidates,local_catalog?point_data:data,
                                            automatic,local_catalog?point_removed:removed,active_selection_budget,point_fixed);
                }
            }
            // A complete neutral FIX does not need free charge carriers,
            // but its thermodynamic records still belong to this point.
            if(job.ionized && !inverse_table && !point.condensate_tv) {
                if(job.astra_overlay_database && !table_flow)
                    record_ion_overlay(point,point_data,t,point_fixed,active_selection_budget);
                if(ion_bas)record_bas_sources(point,point_data,t,result,true,!local_ions.empty(),external_budget);
            }
            // The product set can cover the entire search range even when
            // one of its polynomials has a jump inside it (e.g. Na2 at 1000 K).
            if(segmented_chamber && automatic && !split_chamber && !specified &&
               (&point_data==&nasa_species() || (overlay_chamber && !job.hp))) {
                try {
                    const auto check_fit=[&](const std::string& name) {
                        active_budget->checkpoint();
                        const auto& row=find_species(point_data,name);
                        // FIX removes the species from free selection, so its
                        // table can end before any free product drops out.
                        if(!thermo_interval_at(row,opts.t_min) || !thermo_interval_at(row,opts.t_max)) {
                            split_chamber=true;
                            return;
                        }
                        if(!job.hp)validate_ps_species_intervals(row,opts.t_min,opts.t_max);
                    };
                    for(const auto& name:point.candidates)check_fit(name);
                    for(const auto& fixed:point_fixed)check_fit(fixed.first);
                } catch(const PSFitDiscontinuity&) {split_chamber=true;}
            }
            FrozenSearch::Selection select_chamber;
            if(split_chamber) {
                // Use the union only to locate table boundaries. Each chamber
                // trial and the final path use their own verified candidates.
                point.candidates.clear();
                for(const auto& row:point_selection) {
                    active_budget->checkpoint();
                    if(!row.synthetic && (ionized || !row.charge) && dos_species_compatible(row.atoms,free_elements))
                        point.candidates.push_back(row.name);
                }
                select_chamber=[&](double lo,double hi) {
                    std::vector<std::string> names;
                    try {
                        names=ionized ? automatic_ion_candidates(free_elements,lo,hi,point_selection,point_removed,active_budget,&point_data,point_fixed)
                                      : automatic_candidates(free_elements,lo,hi,false,point_selection,active_budget);
                    } catch(const EmptyCandidateSet&) {
                        throw EmptyCandidateSet("Нет подходящих веществ с данными на всём участке.");
                    }
                    exclude_candidates(names,point_removed,has_fixed_phases);
                    // One gas may still be available after another element
                    // loses its last carrier. Diagnose just this chamber band.
                    const auto covered=candidate_coverage(names,point_data,*active_budget);
                    for(std::size_t e=0;e<free_elements.size();++e)if(free_elements[e]>0 && !covered[e])
                        throw EmptyCandidateSet("В камере нет доступного вещества с элементом "+
                                                unassigned_element(e,free_elements[e]));
                    return names;
                };
                const char* property=job.uv?" V,U":job.vs?" V,S":job.ps?" P,S":" P,I";
                point.warnings.push_back(std::string(job.frozen_nozzle?"Frex":"Сопло")+property+
                    ". Вещества камеры подобраны отдельно на каждом участке температур и на границах смены фаз.");
            }
            const bool gas_nozzle=has_nozzle && automatic && !job.frozen_nozzle && !has_tfr &&
                std::none_of(point.candidates.begin(),point.candidates.end(),[&](const auto& name) {
                    return find_species(point_data,name).condensed;
                });
            const bool allow_traces=ordinary_or_fuel_equilibrium(job) || (has_mx && automatic && !empirical_mx) || gas_nozzle;
            std::unique_ptr<SegmentAttempt> astra_root;
            bool cold_chamber=false;
            const auto* inverse_budget=inverse_overlay_mx ? mx_budget.get() :
                                       pure_ps_budget ? pure_ps_budget.get() : active_budget;
            if(inverse_table && (!inverse_overlay_mx || specified)) {
                if(inverse_overlay_mx && astra_inputs.empty()) {
                    // With no free atoms the groups were validated above
                    // and cannot form. Use the fixed-composition search.
                    auto fixed_job=job;
                    fixed_job.mixtures.clear();
                    astra_inputs=prepare_dos_segment_inputs(fixed_job,data,inverse_budget);
                }
                astra_root=solve_table_point(*astra_catalog,job.astra_user_database ? "Inbibl" : "Incomp",
                                            astra_inputs.at(i),opts,data,result,point,inverse_budget);
            } else if(nosol_segments) {
                const auto at_root=[&](DosPoint& checked,double temperature){
                    if(specified) {
                        checked.candidates=point.candidates;
                        return;
                    }
                    checked.candidates=ionized ?
                        automatic_ion_candidates(free_elements,temperature,temperature,point_selection,astra_inputs.at(i).excluded_species,
                                                 inverse_budget,&point_data,point_fixed) :
                        automatic_candidates(free_elements,temperature,temperature,false,point_selection,inverse_budget);
                    apply_exclusions(checked.candidates);
                };
                astra_root=solve_astra_segments(astra_inputs.at(i),opts.t_min,opts.t_max,point_data,inverse_budget,
                                               nosol_from_bas && !use_nasa ? "ASTRA.BAS" : "NoSol NASA",{},point,at_root);
                if(!astra_root)throw InverseRootNotBracketed("NoSol: решение не найдено на доступных участках и границах таблиц.");
            } else if(!astra_inputs.empty() &&
                      (std::any_of(point.candidates.begin(),point.candidates.end(),
                                   [&](const auto& name){return split_species.count(name)!=0;}) ||
                       std::any_of(result.fixed_species.begin(),result.fixed_species.end(),
                                   [&](const auto& fixed){return split_species.count(fixed.first)!=0;}))) {
                std::vector<const Species*> required;
                for(const auto& name:point.candidates)required.push_back(&find_species(data,name));
                for(const auto& fixed:result.fixed_species)required.push_back(&find_species(data,fixed.first));
                bool below_target=false;
                std::string jump;
                astra_root=solve_astra_segments(astra_inputs.at(i),opts.t_min,opts.t_max,data,inverse_budget,
                                               "ASTRA.BAS",required,point,{},&jump,uv_auto ? &below_target : nullptr);
                if(below_target)hot.preferred_uv.emplace(i,TemperatureChecks::Range{opts.t_max,6000});
                if(!astra_root)throw std::runtime_error("ASTRA.BAS: на отдельных интервалах и их границах решение не подтверждено."+jump);
            }
            if(point.condensate_tv) {
                if(electron_only) {
                    point.warnings.push_back("Для этого состава нет положительных ионов. Свободных электронов нет.");
                    if(point.incomp_bas)record_ion_overlay(point,point_data,t,point_fixed,active_selection_budget);
                    else record_bas_sources(point,point_data,t,result,true,true,external_budget);
                }
                point.warnings.push_back("V,T: в каталоге есть только конденсат. Для проверки заданного объёма нет данных о плотности. Показаны табличные свойства при заданной температуре.");
            } else if(astra_root && !job.hp) {
                point.uv_result=std::move(astra_root->uv);
                point.partial_entropy=astra_root->decreasing_entropy;
                point.ps_result=std::move(astra_root->ps);
                point.vs_result=std::move(astra_root->vs);
            } else if(job.shock) {
                ShockRequest request{p*1e6,h*1000,v,job.shock_final_pressure_MPa?prepared.shock_target*1e6:0,bounds.t_min,bounds.t_max,point_elements,point.candidates,ionized,active_budget};
                request.fixed_species=point_fixed;
                request.require_complete_gases=table_shock;
                request.allow_negligible_traces=automatic;
                request.trace_probes=&shock_traces;
                // Manual lists can reduce the gas set but cannot extend
                // the validity of a private table. Explicit WS bounds can
                // also leave a required species entirely outside the range.
                const auto verify_private=[&](const ShockResult& root) {
                    if(!table_shock)return;
                    for(const auto& row:point_data) {
                        active_budget->checkpoint();
                        if(!dos_species_compatible(row.atoms,free_elements) ||
                           std::find(point_removed.begin(),point_removed.end(),row.name)!=point_removed.end())continue;
                        if(!row.condensed && !thermo_interval_at(row,root.tp_result.temperature_K))
                            throw std::runtime_error("Shock: в таблице нет данных для "+row.name+" при найденной температуре.");
                    }
                };
                if(job.shock_velocity_m_s) {
                    request.allow_expansion_edges=ws_auto;
                    request.refine_energy_edges=bounded_catalog_ws;
                    point.shock_pressure_trace=std::make_shared<ShockPressureTrace>();
                    auto velocity=solve_shock_velocity_auto_strict(request,prepared.shock_target,point_data,*point.shock_pressure_trace);
                    verify_private(velocity.state);
                    active_budget->checkpoint();
                    point.shock_velocity_result=std::move(velocity);
                    point.shock_result=std::move(point.shock_velocity_result->state);
                    if(point.shock_pressure_trace->expansion_edges)
                        point.warnings.push_back("WS: на краях сетки давлений пропущены проверенные состояния с расширением. Поиск неполный.");
                } else {
                    request.allow_expansion_state=true;
                    if(automatic_shock_ps) {
                        const bool extend=!opts.temperature_bounds_explicit && opts.t_min==DosOptions{}.t_min &&
                                          opts.t_max==DosOptions{}.t_max;
                        auto limits=contains("C")?shock_limits:std::nullopt;
                        if(extend && job.shock_catalog && job.ionized) {
                            // Extend the default bracket only as far as the
                            // gas data, independently of the electron fit.
                            const auto gas_bounds=shock_gas_range(point_elements,*active_budget,point_data,point_removed,point_fixed);
                            limits=std::array<double,2>{(std::min)(opts.t_min,gas_bounds[0]),(std::max)(opts.t_max,gas_bounds[1])};
                        }
                        auto scan=search_shock_ps(request,extend,point_removed,point_data,*active_budget,limits);
                        point.warnings.insert(point.warnings.end(),scan.warnings.begin(),scan.warnings.end());
                        active_budget->checkpoint();
                        if(scan.roots.empty())throw std::runtime_error("Shock PS: решение по энергии в проверенных интервалах не найдено.");
                        if(scan.extended)point.warnings.push_back("Shock PS: решение найдено вне стандартного интервала 1000–4000 К при дополнительном поиске.");
                        if(scan.roots.size()>1) {
                            point.shock_candidates=std::move(scan.roots);
                            if(std::any_of(point.shock_candidates.begin(),point.shock_candidates.end(),[](const auto& state) {
                                return state.tp_result.gas_only_condensed_volume_ignored;
                            }))point.warnings.push_back("Shock PS: в вариантах с конденсатом учитывается только объём газа.");
                            active_budget->checkpoint();
                            throw std::runtime_error("Shock PS: найдено несколько решений. Уточните границы температуры.");
                        }
                        auto& state=scan.roots.front();
                        for(const auto& item:state.tp_result.amounts)
                            if(!detail::is_fixed_gas(point_fixed,item.name))point.candidates.push_back(item.name);
                        if(scan.segmented)point.warnings.push_back("Shock PS: проверены отдельные участки и границы таблиц. Единственность решения не подтверждена.");
                        if(state.tp_result.gas_only_condensed_volume_ignored)
                            point.warnings.push_back("Shock PS: для расчёта сжатия и внутренней энергии принят объём газа. Объём конденсата не учитывается.");
                        if(state.used_condensate_only_probe)
                            point.warnings.push_back("Shock PS: без газа в промежуточной пробе для поиска по энергии принят нулевой объём газа. В конечном состоянии есть газ.");
                        point.partial_shock=scan.segmented;
                        point.shock_result=std::move(state);
                    } else {
                        auto state=solve_shock_ps(request,point_data);
                        verify_private(state);
                        point.shock_result=std::move(state);
                    }
                    if(point.shock_result->expansion) {
                        point.partial_shock=true;
                        point.warnings.push_back("Shock PS: при росте давления объём увеличился. Баланс энергии выполнен, но действительной скорости ударной волны нет.");
                    }
                    active_budget->checkpoint();
                }
            } else if(job.vs && (!has_mx || specified)) {
                VSRequest request{v,s*1000,opts.t_min,opts.t_max,point_elements,point.candidates,ionized};
                request.allow_forced_zeros=allow_forced_zeros;
                request.allow_negligible_traces=allow_traces;
                request.fixed_species=point_fixed;
                request.allow_fixed_condensate_volume=fixed_volume;
                request.allow_condensed=ordinary_or_fuel_equilibrium(job) || has_nozzle;
                request.budget=active_budget;
                point.vs_result=split_chamber ? nozzle_chamber_segments(point,job.frozen_nozzle,request,point_data,select_chamber)
                                              : solve_vs(request,point_data);
            } else if(job.ps && (!has_mx || specified)) {
                PSRequest request{p*1e6,s*1000,opts.t_min,opts.t_max,point_elements,point.candidates,ionized};
                request.allow_forced_zeros=allow_forced_zeros;
                request.allow_negligible_traces=allow_traces;
                request.fixed_species=point_fixed;
                request.allow_condensed=ordinary_or_fuel_equilibrium(job) || specified || has_nozzle;
                request.budget=pure_ps_budget ? pure_ps_budget.get() : active_budget;
                if(split_chamber)point.ps_result=nozzle_chamber_segments(point,job.frozen_nozzle,request,point_data,select_chamber);
                else try { point.ps_result=solve_ps(request,point_data); }
                catch(const CalculationCancelled&) { throw; }
                catch(const std::runtime_error&) {
                    // FIX and gas-only paths retain the existing solver. A
                    // separate verified phase solver may recover pure solids
                    // and liquids when the gas-only search cannot do so.
                    const bool has_condensed=std::any_of(point.candidates.begin(),point.candidates.end(),
                        [&](const std::string& name){return find_species(point_data,name).condensed;});
                    if(!pure_ps_budget || !has_condensed)throw;
                    request.budget=pure_ps_budget.get();
                    point.ps_result=solve_pure_ps(request,point_data);
                }
            } else if(job.uv && (!has_mx || specified)) {
                UVRequest request{v,u*1000,opts.t_min,opts.t_max,point_elements,point.candidates,ionized};
                request.allow_forced_zeros=allow_forced_zeros;
                request.allow_negligible_traces=allow_traces;
                request.allow_fixed_condensate_volume=fixed_volume;
                request.fixed_species=point_fixed;
                request.budget=active_budget;
                if(split_chamber)point.uv_result=nozzle_chamber_segments(point,job.frozen_nozzle,request,point_data,select_chamber);
                else {
                    UVVolumeProbes probes;
                    point.uv_result=solve_uv_segment(request,point_data,InverseDomain::interval,&probes);
                    probes.report(*point.uv_result);
                }
            } else if(empirical_mx) {
                const double resolve_t=empirical_inverse?selection_min:t;
                auto resolved=resolve_dos_mixtures(job,resolve_t,point_elements,point.candidates,point_data,mx_budget.get(),true);
                if(empirical_inverse) {
                    const auto end=resolve_dos_mixtures(job,selection_max,point_elements,point.candidates,point_data,mx_budget.get(),true);
                    if(end.source_to_catalog!=resolved.source_to_catalog || end.pure_candidates!=resolved.pure_candidates)
                        throw std::runtime_error("MX: состав доступных фаз меняется на интервале поиска");
                }
                if(resolved.mixtures.size()!=1 || resolved.mixtures[0].species.size()!=2 || resolved.source_to_catalog.size()!=2)
                    throw std::runtime_error("Неидеальный MX требует оба доступных компонента бинарной смеси");
                for(const auto& warning:resolved.warnings)
                    if(std::find(result.warnings.begin(),result.warnings.end(),warning)==result.warnings.end())result.warnings.push_back(warning);
                EmpiricalMXRequest empirical;empirical.temperature_K=t;empirical.element_moles=point_elements;empirical.budget=mx_budget.get();
                if(job.tv || job.uv || job.vs)empirical.volume_m3=v;else empirical.pressure_Pa=p*1e6;
                for(size_t k=0;k<2;++k) {
                    const auto& component=job.mixtures[0].components[k];
                    auto match=std::find_if(resolved.source_to_catalog.begin(),resolved.source_to_catalog.end(),[&](const auto& pair){return pair.first==component.source_name;});
                    if(match==resolved.source_to_catalog.end())throw std::runtime_error("Не удалось сопоставить коэффициенты MX компоненту");
                    empirical.solution_species[k]=match->second;
                    if(std::find(point.candidates.begin(),point.candidates.end(),match->second)==point.candidates.end())
                        throw std::runtime_error("MX component is absent from the candidate list: "+match->second);
                    if(component.coefficients)for(size_t j=0;j<4;++j)
                        empirical.coefficients[k][j]=(*component.coefficients)[j]*(job.mixtures[0].technical_units?4.184:1.0);
                }
                for(const auto& name:resolved.pure_candidates) {
                    if(find_species(point_data,name).condensed)empirical.pure_condensed_species.push_back(name);
                    else empirical.gas_species.push_back(name);
                }
                if(empirical_inverse) {
                    EmpiricalMXInverseRequest request;request.base=empirical;request.minimum_K=opts.t_min;request.maximum_K=opts.t_max;
                    request.property=job.hp?EmpiricalMXInverseProperty::enthalpy:job.uv?EmpiricalMXInverseProperty::internal_energy:EmpiricalMXInverseProperty::entropy;
                    request.target=(job.hp?h:job.uv?u:s)*1000;request.budget=mx_budget.get();request.trace=point.empirical_mx_inverse_trace.get();
                    point.empirical_mx_inverse=solve_empirical_mx_inverse(request,point_data);
                    point.empirical_mx_result=point.empirical_mx_inverse->state;
                } else point.empirical_mx_result=solve_empirical_mx(empirical,point_data);
            } else {
            ParsedCommand request; request.hp=job.hp;
            request.tp={t,p*1e6,point_elements,point.candidates};
            request.tp.ionized=ionized;
            request.tp.allow_negligible_traces=allow_traces;
            request.tp.allow_forced_zeros=allow_forced_zeros;
            request.tp.allow_fixed_condensate_volume=fixed_volume;
            request.tp.fixed_species=point_fixed;
            request.tp.budget=active_budget;
            if(job.tv) request.tp.volume_m3=v; // Job basis is exactly 1 kg.
            if(job.hp) request.hp_request={p*1e6,h*1000,bounds.t_min,bounds.t_max,point_elements,point.candidates,"user_direct",{}};
            if(job.hp) {request.hp_request.ionized=ionized;request.hp_request.search_bracket=true;request.hp_request.fixed_species=point_fixed;request.hp_request.budget=active_budget;}
            if(job.hp) {
                request.hp_request.allow_negligible_traces=allow_traces;
                request.hp_request.allow_forced_zeros=allow_forced_zeros;
            }
            std::unique_ptr<HPResult> interval_chamber;
            if(split_chamber) {
                auto& hp=request.hp_request;
                interval_chamber=std::make_unique<HPResult>(nozzle_chamber_segments(point,job.frozen_nozzle,hp,point_data,select_chamber));
                const double tc=interval_chamber->tp_result.temperature_K;
                point.candidates=request.tp.candidates=hp.candidates=select_chamber(tc,tc);
            }
            CommandOutput output;
            if(has_mx && !specified) {
                const bool inverse_mx=job.hp || job.ps || job.uv || job.vs;
                const std::string mx_mode=job.ps?"MX P,S":job.uv?"MX V,U":job.vs?"MX V,S":"MX P,I";
                if(inverse_mx) {
                    // Resolve neither side of an unexamined condensed phase
                    // transition: an endpoint can hide an intermediate phase.
                    for(const auto& species:point_data) {
                        mx_budget->checkpoint();
                        if(!species.condensed || species.synthetic || species.charge)continue;
                        if(std::find(removed.begin(),removed.end(),species.name)!=removed.end())continue;
                        bool compatible=true;
                        for(size_t e=0;e<element_count;++e)if(species.atoms[e]>0 && free_elements[e]==0)compatible=false;
                        if(!compatible)continue;
                        // mx_catalog_gap verifies continuous BAS coverage and
                        // phase identity. We probe its polynomial joins below.
                        if(mx_bas || inverse_overlay_mx)continue;
                        for(const auto& range:species.intervals) {
                            mx_budget->checkpoint();
                            for(double boundary:{range.minimum_K,range.maximum_K})
                                if(boundary>bounds.t_min && boundary<bounds.t_max)
                                    throw std::runtime_error(mx_mode+" interval crosses a condensed-phase data boundary: "+species.name);
                        }
                    }
                    for(size_t a=0;a<point.candidates.size();++a) {
                        mx_budget->checkpoint();
                        const auto& first=find_species(point_data,point.candidates[a]);if(!first.condensed)continue;
                        for(size_t b=a+1;b<point.candidates.size();++b) {
                            mx_budget->checkpoint();
                            const auto& second=find_species(point_data,point.candidates[b]);
                            if(second.condensed && first.atoms==second.atoms)
                                throw std::runtime_error(mx_mode+" cannot verify latent heat between competing phases");
                        }
                    }
                }
                const double reference_temperature=inverse_mx?bounds.t_min:t;
                auto resolved=resolve_dos_mixtures(job,reference_temperature,free_elements,point.candidates,point_data,mx_budget.get(),
                    false,inverse_overlay_mx ? std::optional<double>{opts.t_max} : std::nullopt);
                if(inverse_mx) {
                    const auto end=resolve_dos_mixtures(job,bounds.t_max,free_elements,point.candidates,point_data,mx_budget.get());
                    if(end.source_to_catalog!=resolved.source_to_catalog || end.pure_candidates!=resolved.pure_candidates)
                        throw std::runtime_error(mx_mode+" phase mapping changes across the temperature interval");
                }
                for(const auto& warning:resolved.warnings)
                    if(std::find(result.warnings.begin(),result.warnings.end(),warning)==result.warnings.end())
                        result.warnings.push_back(warning);
                IdealTPRequest base_ideal;
                base_ideal.allow_negligible_traces=allow_traces;
                base_ideal.temperature_K=reference_temperature;base_ideal.pressure_Pa=p*1e6;base_ideal.element_moles=free_elements;base_ideal.budget=mx_budget.get();
                std::vector<unsigned> group_ids;
                for(const auto& mixture:resolved.mixtures) {
                    for(const auto& name:mixture.species)
                        if(std::find(point.candidates.begin(),point.candidates.end(),name)==point.candidates.end())
                            throw std::runtime_error("MX component is absent from the candidate list: "+name);
                    base_ideal.condensed_groups.push_back(mixture.species);group_ids.push_back(mixture.id);
                }
                for(const auto& name:resolved.pure_candidates) {
                    if(find_species(point_data,name).condensed) {base_ideal.condensed_groups.push_back({name});group_ids.push_back(0);}
                    else base_ideal.gas_species.push_back(name);
                }
                // The solver only varies the free products. Inverse
                // validation and the BAS interval scan see all products.
                std::vector<std::pair<std::string,double>> fixed_gases,fixed_solids;
                auto mx_candidates=point.candidates;
                auto mx_gases=base_ideal.gas_species;
                detail::FixedPhaseFeed pinned_feed;
                if(!point_fixed.empty()) {
                    pinned_feed.original.element_moles=point_elements;
                    pinned_feed.original.budget=mx_budget.get();
                    for(const auto& [name,n]:point_fixed)
                        pinned_feed.fixed.emplace_back(&find_species(point_data,name),n);
                    base_ideal.pinned_feed=&pinned_feed;
                }
                auto all_groups=base_ideal.condensed_groups;
                for(const auto& fixed:point_fixed) {
                    mx_budget->checkpoint();
                    mx_candidates.push_back(fixed.first);
                    if(find_species(point_data,fixed.first).condensed) {
                        fixed_solids.push_back(fixed);
                        all_groups.push_back({fixed.first});
                        group_ids.push_back(0);
                    } else {
                        fixed_gases.push_back(fixed);
                        mx_gases.push_back(fixed.first);
                    }
                }
                const auto mobile_elements=fixed_solids.empty() ? point_elements :
                    dos_fixed_inventory(point_elements,fixed_solids,point_data).free;
                std::vector<const Species*> variable_gases;
                for(const auto& name:mx_variable_gases) {
                    mx_budget->checkpoint();
                    if(std::find(mx_gases.begin(),mx_gases.end(),name)==mx_gases.end())continue;
                    const auto& row=find_species(point_data,name);
                    variable_gases.push_back(&row);
                    for(size_t k=1;k<row.intervals.size();++k) {
                        const double a=row.intervals[k-1].maximum_K,b=row.intervals[k].minimum_K;
                        if(a>=b || a>=opts.t_max || b<=opts.t_min)continue;
                        std::ostringstream message;
                        message.imbue(std::locale::classic());
                        message<<std::setprecision(15)<<"MX Incomp. В разрыве таблиц "<<a<<"–"<<b<<" К ";
                        if(automatic && !fixed_product(&result,name))
                            message<<"газ "<<name<<" исключён. На обеих границах он учитывается.";
                        else message<<"нет данных обязательного газа "<<name<<". Поиск в разрыве пропущен.";
                        point.warnings.push_back(message.str());
                    }
                }
                struct MXProducts {
                    IdealTPRequest model;
                    std::vector<std::string> free,candidates,gases;
                    std::vector<std::pair<std::size_t,Amount>> zero;
                };
                const auto products_for=[&](double lo,double hi) {
                    MXProducts products{base_ideal,point.candidates,mx_candidates,mx_gases,{}};
                    if(!mx_variable_gases.empty()) {
                        auto excluded=point_removed;
                        for(const auto* row:variable_gases) {
                            mx_budget->checkpoint();
                            const bool available=thermo_interval_at(*row,lo)!=nullptr;
                            if(available!=(thermo_interval_at(*row,hi)!=nullptr))
                                throw std::runtime_error("MX Incomp. Не разделены интервалы для "+row->name);
                            if(available)continue;
                            if(!automatic || fixed_product(&result,row->name))
                                throw MXRequiredGasGap{};
                            excluded.push_back(row->name);
                            for(auto* names:{&products.model.gas_species,&products.free,&products.candidates,&products.gases})
                                names->erase(std::remove(names->begin(),names->end(),row->name),names->end());
                        }
                        for(size_t e=0;e<element_count;++e)
                            if(free_elements[e]>0 && std::none_of(products.free.begin(),products.free.end(),[&](const auto& name) {
                                return find_species(point_data,name).atoms[e]>0;
                            }))throw MXMissingCarrier("нет вещества с элементом "+std::string(element_symbols[e]));
                        if(ionized)try {
                            if(automatic)validate_automatic_neutral_coverage(free_elements,products.free,point_data,excluded,point_fixed,mx_budget.get());
                            auto carriers=products.free;
                            for(const auto& fixed:point_fixed)if(find_species(point_data,fixed.first).charge)
                                carriers.push_back(fixed.first);
                            for(double temperature:{lo,hi})
                                validate_ion_candidates(free_elements,temperature,carriers,point_data,automatic,excluded,mx_budget.get(),point_fixed);
                        } catch(const IonCoverageError& error) {throw MXMissingCarrier(error.what());}
                    }
                    if(automatic && resolved.mixtures.size()==2 && (!job.exclusions.empty() || !point_fixed.empty()))
                        products.zero=detail::reduce_mx_gases(products.model,point_data);
                    return products;
                };
                const auto evaluate_mx=[&](double temperature,const MXProducts& products) {
                const auto& ideal=products.model;
                const auto& zero_gases=products.zero;
                if(inverse_mx) {
                    const auto current=resolve_dos_mixtures(job,temperature,free_elements,point.candidates,point_data,mx_budget.get());
                    if(current.source_to_catalog!=resolved.source_to_catalog || current.pure_candidates!=resolved.pure_candidates)
                        throw std::runtime_error(mx_mode+" phase mapping changed within the temperature interval");
                }
                auto input=ideal;input.temperature_K=temperature;
                const auto solve_free=[&](double pressure,std::optional<double> probe_volume) {
                    const bool use_bas=mx_bas || point.incomp_bas;
                    input.pressure_Pa=pressure;
                    const auto pure_phases=[&] {
                        try {
                            return solve_mx_pure_phases(input,job.ionized,probe_volume,point_data,allow_traces);
                        } catch(const TPPhaseSearchError& e) {
                            if(!inverse_mx || (!mx_bas && !inverse_overlay_mx))throw;
                            using Kind=TPPhaseSearchError::Kind;
                            switch(e.kind) {
                            case Kind::gas_stability:
                                throw MXPurePhaseFailure("устойчивость газовой фазы не подтверждена");
                            case Kind::condensed_stability:
                                throw MXPurePhaseFailure("устойчивость конденсата не подтверждена");
                            case Kind::singular:
                                throw TPSingularError(e.what());
                            case Kind::stalled:
                                throw MXActiveSetStall(e.what());
                            }
                            throw;
                        }
                    };
                    const bool pure=std::all_of(input.condensed_groups.begin(),input.condensed_groups.end(),
                                                [](const auto& group){return group.size()==1;});
                    // A one-component ideal solution has no mixing term.
                    // Solve the pure phases directly, including at fixed volume,
                    // and apply their original MX group numbers below.
                    if(pure)return pure_phases();
                    const auto activities=[&]() -> std::optional<IdealTPResult> {
                        if(!use_bas || input.pinned_feed)return {};
                        try {
                            return detail::binary_activity_retry(input,point_data,job.ionized,
                                                                 probe_volume,solve_mx_pure_phases);
                        } catch(const std::runtime_error&) {
                            // A failed alternative cannot replace the original diagnostic.
                            return {};
                        }
                    };
                    IdealTPResult solved;
                    try {
                        if(probe_volume) {
                            IdealTVRequest tv{temperature,*probe_volume,input.element_moles,input.gas_species,
                                              input.condensed_groups,mx_budget.get(),input.pinned_feed,allow_traces};
                            solved=job.ionized ? solve_ion_ideal_tv(tv,point_data) : solve_ideal_tv(tv,point_data);
                        } else solved=job.ionized ? solve_ion_ideal_tp(input,point_data) : solve_ideal_tp(input,point_data);
                    } catch(const MXPartitionUnderflow&) {
                        if(auto recovered=activities())return *recovered;
                        throw;
                    } catch(const PhaseRefinementError& error) {
                        if(dynamic_cast<const TPSingularError*>(&error) || dynamic_cast<const MXActiveSetStall*>(&error))
                            if(auto recovered=activities())return *recovered;
                        if(!detail::retry_mx_start(error,input))throw;
                        const auto element_total=std::count_if(input.element_moles.begin(),input.element_moles.end(),
                            [](double n){return n>0;});
                        const bool coupled=element_total>=3 && input.condensed_groups.size()>=2;
                        const bool carrier=element_total>=4;
                        // DEL may leave only the binary solution alongside
                        // the carrier. No other condensate is required.
                        const bool binary_carrier=carrier && input.condensed_groups.size()==1 &&
                            input.condensed_groups.front().size()==2;
                        if(!use_bas && ((&point_data!=&nasa_species() && !job.astra_overlay_database) || (!carrier && !coupled)))throw;
                        // Try a single pure-phase solve at the requested volume first.
                        // Repeating it for each pressure can exhaust the whole series.
                        auto verified=use_bas || !probe_volume ?
                            retry_mx_binary(input,job.ionized,probe_volume,point_data,use_bas) : std::nullopt;
                        if(verified)solved=std::move(*verified);
                        else if(probe_volume && (coupled || binary_carrier || (carrier && !fixed_solids.empty()))) {
                            IdealTVRequest tv{temperature,*probe_volume,input.element_moles,input.gas_species,
                                              input.condensed_groups,mx_budget.get(),input.pinned_feed,allow_traces};
                            solved=detail::solve_mx_tv_with_retry(tv,point_data,job.ionized,
                                [&](const IdealTPRequest& probe){
                                    return retry_mx_binary(probe,job.ionized,std::nullopt,point_data,use_bas);
                                });
                        } else throw;
                    }
                    return solved;
                };
                const auto volume=(job.tv || job.uv || job.vs) ? std::optional<double>{v} : std::nullopt;
                IdealTPResult solved;
                if(mx_fixed_cation) {
                    // The free ions and electron must see the prescribed
                    // charge in every equilibrium and pressure probe.
                    if(volume) {
                        IdealTVRequest tv{temperature,*volume,free_elements,ideal.gas_species,
                                          ideal.condensed_groups,mx_budget.get(),ideal.pinned_feed,allow_traces};
                        solved=solve_ion_ideal_tv(tv,point_data,fixed_gases,mobile_elements);
                    } else solved=solve_ion_ideal_tp(input,point_data,fixed_gases,mobile_elements);
                } else if(fixed_gases.empty())solved=solve_free(ideal.pressure_Pa,volume);
                else {
                    const auto separate=[&] {
                        input=ideal;
                        input.temperature_K=temperature;
                        return detail::solve_mx_fixed_gas(ideal.pressure_Pa,volume,input,
                                                           mobile_elements,fixed_gases,point_data,*mx_budget,solve_free);
                    };
                    if((automatic || manual_mx_fix) && fixed_solids.empty() &&
                       detail::independent_mx_carriers(input,mobile_elements,fixed_gases,point_data)) {
                        input.pinned_feed=nullptr;
                        input.element_moles=mobile_elements;
                        for(const auto& fixed:fixed_gases)input.gas_species.push_back(fixed.first);
                        try {
                            solved=solve_free(ideal.pressure_Pa,volume);
                            detail::restore_mx_carriers(solved.result,ideal.gas_species.size(),fixed_gases,
                                                        mobile_elements,volume,point_data,*mx_budget);
                        } catch(const CalculationCancelled&) {
                            throw;
                        } catch(const std::runtime_error&) {
                            // The carrier can make a joint solve ill-conditioned.
                            // The separate solve still has to verify both pressures.
                            mx_budget->checkpoint();
                            solved=separate();
                        }
                    } else solved=separate();
                }
                if(!fixed_solids.empty())
                    detail::append_mx_fixed_phases(solved,ideal.condensed_groups.size(),point_elements,
                                                   fixed_solids,point_data,*mx_budget);
                if(solved.phase_indices.size()!=solved.result.amounts.size())throw std::runtime_error("Invalid MX phase mapping");
                if(!fixed_gases.empty()) {
                    if(solved.result.amounts.size()<ideal.gas_species.size()+fixed_gases.size())throw std::runtime_error("Incomplete MX gas list");
                    for(size_t i=0;i<fixed_gases.size();++i) {
                        const auto& amount=solved.result.amounts[ideal.gas_species.size()+i];
                        if(amount.name!=fixed_gases[i].first || amount.moles!=fixed_gases[i].second || amount.condensed)
                            throw std::runtime_error("MX: неверное количество фиксированного газа");
                    }
                }
                for(const auto& [index,zero]:zero_gases) {
                    mx_budget->checkpoint();
                    if(index>solved.phase_indices.size())throw std::runtime_error("Invalid MX gas position");
                    solved.result.amounts.insert(solved.result.amounts.begin()+index,zero);
                    solved.phase_indices.insert(solved.phase_indices.begin()+index,0);
                }
                for(size_t k=0;k<solved.phase_indices.size();++k) {
                    const auto phase=solved.phase_indices[k];
                    if(phase>group_ids.size() || (phase==0)==solved.result.amounts[k].condensed)
                        throw std::runtime_error("Invalid MX phase identity");
                    if(phase)solved.result.amounts[k].solution_group=group_ids[phase-1];
                }
                for(const auto& name:resolved.require_absent) {
                    const auto& amounts=solved.result.amounts;
                    const auto a=std::find_if(amounts.begin(),amounts.end(),[&](const auto& x){return x.name==name;});
                    if(a==amounts.end() || !a->condensed || !a->solution_group || a->moles!=0 || a->trace)
                        throw std::runtime_error("MX. Для "+name+" выше границы данных NASA не подтверждено отсутствие конденсата.");
                    point.warnings.push_back("MX. Выше границы данных NASA фаза "+name+" неизвестна. По ASTRA.BAS проверен чистый конденсат, его равновесное количество равно нулю.");
                }
                solved.result.ideal_solution_model=!resolved.mixtures.empty();
                solved.result.gas_only_condensed_volume_ignored=job.tv || job.uv || job.vs;
                double hsum=0, hscale=0;
                for(const auto& amount:solved.result.amounts) {
                    mx_budget->checkpoint();
                    const double contribution=amount.moles*nasa_properties(find_species(point_data,amount.name),temperature).h_J_mol;
                    if(!std::isfinite(contribution))throw std::runtime_error("MX enthalpy contribution is not representable");
                    hsum+=contribution;hscale+=std::abs(contribution);
                }
                if(!std::isfinite(hsum)||!std::isfinite(hscale) || std::abs(hsum-solved.result.properties.enthalpy_J)>1e-9*(std::max)({1.0,hscale,std::abs(hsum)}))
                    throw std::runtime_error("MX enthalpy failed independent verification");
                detail::verify_mx_trace_properties(solved.result,point_data,point_elements,allow_traces);
                return solved;
                };
                // Adjacent subintervals share endpoints. Reuse only verified
                // states at exactly the same temperature within this point.
                // Each new interval still checks its own active phases.
                detail::TraceProbes mx_traces;
                std::vector<std::pair<double,IdealTPResult>> endpoints;
                size_t replace=0;
                const auto endpoint=[&](double temperature,const MXProducts& products) {
                    mx_budget->checkpoint();
                    for(const auto& entry:endpoints)if(entry.first==temperature)return entry.second;
                    auto value=evaluate_mx(temperature,products);
                    if(endpoints.size()<32)endpoints.emplace_back(temperature,value);
                    else {
                        endpoints[replace]={temperature,value};
                        replace=(replace+1)%endpoints.size();
                    }
                    return value;
                };
                const auto solve_interval=[&](double lo,double hi,InverseDomain domain) {
                    const auto products=products_for(lo,hi);
                    const auto& all_candidates=products.candidates;
                    const auto& all_gases=products.gases;
                    SegmentAttempt root;
                    std::vector<bool> active;
                    const auto probe=[&](double temperature) {
                        auto value=(mx_bas || inverse_overlay_mx) && (temperature==lo || temperature==hi) ?
                            endpoint(temperature,products) : evaluate_mx(temperature,products);
                        if(!job.hp || job.ionized)mx_traces.observe(value.result);
                        if(mx_bas || inverse_overlay_mx) {
                            std::vector<bool> current(1+all_groups.size());
                            for(size_t k=0;k<value.phase_indices.size();++k)
                                if(value.result.amounts[k].moles>0)current[value.phase_indices[k]]=true;
                            if(active.empty())active=std::move(current);
                            else if(current!=active)throw MXPhaseChange{};
                        }
                        return value;
                    };
                    if(job.uv) {
                        UVRequest uv{v,u*1000,lo,hi,point_elements,all_candidates,job.ionized};
                        uv.budget=mx_budget.get();
                        uv.allow_negligible_traces=allow_traces;
                        root.uv=solve_mx_uv_with_evaluator(uv,point_data,all_gases,all_groups,group_ids,probe,200,domain);
                    } else if(job.vs) {
                        VSRequest vs{v,s*1000,lo,hi,point_elements,all_candidates,job.ionized};
                        vs.budget=mx_budget.get();
                        vs.allow_negligible_traces=allow_traces;
                        root.vs=solve_mx_vs_with_evaluator(vs,point_data,all_gases,all_groups,group_ids,probe,200,domain);
                    } else if(job.ionized) {
                        IonMXInverseRequest ion{p*1e6,(job.ps?s:h)*1000,lo,hi,point_elements,all_candidates,mx_budget.get()};
                        ion.allow_negligible_traces=allow_traces;
                        auto found=solve_ion_mx_inverse(ion,job.ps?IonMXProperty::entropy:IonMXProperty::enthalpy,
                            point_data,all_gases,all_groups,group_ids,probe,200,domain);
                        if(job.ps) {
                            auto& value=root.ps.emplace();
                            value.tp_result=std::move(found.tp_result);value.target_entropy_J_per_K=found.target;
                            value.entropy_residual_J_per_K=found.residual;value.entropy_scale_J_per_K=found.scale;
                            value.temperature_bracket_K=found.temperature_bracket_K;value.iterations=found.iterations;
                            value.warnings=std::move(found.warnings);
                        } else {
                            auto& value=root.hp.emplace();
                            value.tp_result=std::move(found.tp_result);value.target_enthalpy_J=found.target;
                            value.enthalpy_residual_J=found.residual;value.energy_scale_J=found.scale;
                            value.temperature_bracket_K=found.temperature_bracket_K;value.hp_iterations=found.iterations;
                            value.enthalpy_provenance=request.hp_request.enthalpy_provenance;value.warnings=std::move(found.warnings);
                        }
                    } else if(job.ps) {
                        PSRequest ps{p*1e6,s*1000,lo,hi,point_elements,all_candidates,false};
                        ps.budget=mx_budget.get();
                        ps.allow_negligible_traces=allow_traces;
                        root.ps=solve_mx_ps_with_evaluator(ps,point_data,all_gases,all_groups,group_ids,probe,200,domain);
                    } else {
                        auto hp=request.hp_request;
                        hp.candidates=products.free;
                        hp.minimum_K=lo;hp.maximum_K=hi;hp.budget=mx_budget.get();
                        root.hp=solve_hp_with_evaluator(hp,point_data,[&](double temperature){return probe(temperature).result;},200,domain);
                    }
                    root.status=SegmentAttemptStatus::root;
                    root.reason.clear();
                    return root;
                };
                const auto check_overlay=[&](const Result& state,DosPoint& checked) {
                    if(!inverse_overlay_mx)return;
                    const double temperature=state.temperature_K;
                    // Reconstruct source-order priority exactly as for a
                    // direct MX state, including FIX and the electron.
                    std::vector<Species> direct;
                    const auto products=products_for(temperature,temperature);
                    astra_catalog->select(temperature,automatic ? opts.candidates : products.candidates,true,direct,
                        checked.astra_intervals,checked.astra_overlays,checked.warnings,free_elements,&result);
                    if(automatic) {
                        auto expected=ionized ? automatic_ion_candidates(free_elements,temperature,temperature,
                            direct,point_removed,mx_budget.get(),variable_gases.empty()?&point_data:&direct,point_fixed) :
                            automatic_candidates(free_elements,temperature,temperature,false,direct,mx_budget.get());
                        apply_exclusions(expected);
                        remove_table_fixed(expected,point_fixed);
                        if(std::set<std::string>(expected.begin(),expected.end())!=
                           std::set<std::string>(products.free.begin(),products.free.end()))
                            throw std::runtime_error("MX Incomp. При найденной температуре изменился набор веществ.");
                    }
                    checked.candidates=products.free;
                    for(const auto& name:products.candidates) {
                        mx_budget->checkpoint();
                        const auto& original=find_species(direct,name);
                        const auto& merged=find_species(point_data,name);
                        const auto* expected=thermo_interval_at(original,temperature);
                        const auto* used=thermo_interval_at(merged,temperature);
                        if(!expected || !used || expected->coefficients!=used->coefficients ||
                           original.charge!=merged.charge || original.atoms!=merged.atoms ||
                           original.condensed!=merged.condensed)
                            throw std::runtime_error("MX Incomp. Не совпадают термоданные для "+name+".");
                    }
                    if(job.ionized)record_ion_overlay(checked,direct,temperature,point_fixed,mx_budget.get(),nullptr,&state);
                };
                if(inverse_mx && !job.hp) {
                    auto root=solve_mx_segments(job,point,bounds.t_min,bounds.t_max,point_data,*mx_budget,solve_interval,mx_candidates,check_overlay);
                    mx_traces.report(point.warnings,inverse_state(root));
                    point.uv_result=std::move(root.uv);
                    point.vs_result=std::move(root.vs);
                    point.ps_result=std::move(root.ps);
                } else {
                    CommandSolvers mx_solvers{
                        [&](const Request&,const std::vector<Species>&){return evaluate_mx(t,products_for(t,t)).result;},
                        [&](const HPRequest& hp,const std::vector<Species>&){
                            auto root=solve_mx_segments(job,point,hp.minimum_K,hp.maximum_K,point_data,*mx_budget,solve_interval,mx_candidates,check_overlay);
                            if(job.ionized)mx_traces.report(point.warnings,inverse_state(root));
                            return std::move(root.hp.value());
                        }};
                    output=execute_single_with_solvers(request,point_data,mx_solvers);
                    if(!resolved.phase_warning.empty()) {
                        point.partial_mx=true;
                        point.warnings.push_back(std::move(resolved.phase_warning));
                    }
                }
            } else {
                CommandSolvers checked=solvers;
                if(astra_root)checked.hp=[&](const HPRequest&,const std::vector<Species>&) {
                    return std::move(astra_root->hp.value());
                };
                else if(interval_chamber)checked.hp=[&](const HPRequest&,const std::vector<Species>&) {
                    return std::move(*interval_chamber);
                };
                else if(segmented_chamber)checked.hp=[&](const HPRequest& hp,const std::vector<Species>& d) {
                    try {return solvers.hp(hp,d);}
                    catch(const HPDataBoundary&) {
                        active_budget->checkpoint();
                        return nozzle_chamber_segments(point,job.frozen_nozzle,hp,d);
                    }
                };
                else if(job.tv)checked.tp=[&](const Request& r,const std::vector<Species>& d) {
                    auto state=solvers.tp(r,d);verify_condensed_tv(state,r,d);return state;
                };
                try {
                    output=execute_single_with_solvers(request,point_data,checked);
                } catch(const HPEnthalpyBelowRange&) {
                    // A chamber colder than the default lower bound cannot
                    // reach the normal PA/area retry inside the nozzle solver.
                    if(!has_nozzle || !job.hp || job.frozen_nozzle || has_tfr ||
                       opts.temperature_bounds_explicit || opts.t_min!=DosOptions{}.t_min ||
                       opts.t_max!=DosOptions{}.t_max || (&point_data!=&nasa_species() && !nosol_from_nasa && !table_nozzle))
                        throw;
                    active_budget->checkpoint();
                    if(table_nozzle)validate_table_nozzle_data(point_data,free_elements,point_fixed,point_removed,300,opts.t_max,active_budget);
                    if(automatic) {
                        auto selected=ionized ? automatic_ion_candidates(free_elements,300,opts.t_max,point_selection,
                            point_removed,active_budget,&point_data,point_fixed) :
                            automatic_candidates(free_elements,300,opts.t_max,false,point_selection,active_budget);
                        exclude_candidates(selected,point_removed,has_fixed_phases);
                        if(selected!=point.candidates)throw;
                    }
                    if(std::any_of(point.candidates.begin(),point.candidates.end(),[&](const auto& name){
                        return find_species(point_data,name).condensed;
                    }))throw;
                    request.hp_request.minimum_K=300;
                    point.warnings.push_back(std::string(has_ratio?"FOTH/DOTH":"PA")+
                        ": энтальпия камеры ниже диапазона 1000–4000 К. Повторный поиск от 300 К в пределах общего времени расчёта.");
                    output=execute_single_with_solvers(request,point_data,checked);
                    cold_chamber=true;
                }
            }
            if(job.tv && !has_mx) {
                const auto& state=*std::get<SingleSnapshot>(output.snapshot->result).tp_result;
                const std::string warning="V,T: объём конденсата не учитывается; заданный объём приближается объёмом газа. Невязка KKT приведена решателем и независимо не пересчитывается.";
                if(state.gas_only_condensed_volume_ignored && std::find(result.warnings.begin(),result.warnings.end(),warning)==result.warnings.end())
                    result.warnings.push_back(warning);
            }
            if(output.snapshot) {
                // The shared deadline is caller-owned and must not escape.
                if(auto* single=std::get_if<SingleSnapshot>(&output.snapshot->result)) {
                    single->request.tp.budget=nullptr;
                    single->request.hp_request.budget=nullptr;
                }
                const auto& warnings=output.snapshot->warnings;
                if(std::find(warnings.begin(),warnings.end(),condensed_volume_warning)!=warnings.end() &&
                   std::find(result.warnings.begin(),result.warnings.end(),condensed_volume_warning)==result.warnings.end())
                    result.warnings.push_back(condensed_volume_warning);
            }
            if(!(has_mx && (job.ps || job.uv || job.vs)))point.output=std::move(output);
            }
            if(table_flow && job.ionized && job.astra_overlay_database) {
                const Result* state=point.shock_result ? &point.shock_result->tp_result : dos_chamber_state(point);
                if(state)record_ion_overlay(point,point_data,state->temperature_K,{},active_budget,
                                            user_snapshot.get(),state);
            }
            if(has_nozzle) {
                if(!job.frozen_nozzle && !has_tfr && !has_ratio)
                    point.nozzle_condition_requests=nozzle_conditions;
#ifdef ETHERMO_DOS_SHOCK_TESTING
                if(testing::before_nozzle) testing::before_nozzle(active_budget);
#endif
                // NoSol copies NASA gases unchanged. Check the original feed
                // before DEL, since a liquid snapshot cannot be extended here.
                const bool unchanged_gases=&data==&nasa_species() ||
                    (nosol_from_nasa && (gas_nozzle || (automatic && job.frozen_nozzle)) &&
                     gas_only_feed(nasa_species(),point_elements,*active_budget));
                const auto* chamber=dos_chamber_state(point);
                if(split_chamber && !job.hp) {
                    if(!chamber)throw std::runtime_error("Сопло. Состояние камеры недоступно.");
                    point.candidates=select_chamber(chamber->temperature_K,chamber->temperature_K);
                }
                // A gas-only NoSol row uses the original NASA polynomials,
                // including the checked join at 6000 K. Never restore phases
                // for a feed that could have a liquid before DEL.
                const bool original_gases=nosol_from_nasa && gas_nozzle && unchanged_gases &&
                    chamber && chamber->temperature_K>=6000 && opts.t_min<=6000;
                const auto& nozzle_data=original_gases ? nasa_species() : point_data;
                execute_dos_nozzle(point,job,opts,v,cold_chamber,gas_nozzle,unchanged_gases,nosol_from_nasa,nozzle_data,result,point_elements,free_elements,
                                   point_selection,automatic,split_chamber,has_tfr,has_throat,has_ratio,nozzle_conditions,active_budget,
                                   alternate_flow ? point_removed : result.excluded_species);
            }
            external_budget.checkpoint();
            // The equilibrium nozzle reports its chamber and exit separately.
            if(allow_traces && !gas_nozzle) {
                const Result* state=point.vs_result ? &point.vs_result->tv_result :
                    point.ps_result ? &point.ps_result->tp_result :
                    point.uv_result ? &point.uv_result->tv_result : nullptr;
                if(!state && point.output && point.output->snapshot) {
                    if(const auto* single=std::get_if<SingleSnapshot>(&point.output->snapshot->result)) {
                        if(single->hp_result)state=&single->hp_result->tp_result;
                        else if(single->tp_result)state=&*single->tp_result;
                    }
                }
                if(state) {
                    auto warning=trace_warning(*state);
                    if(!warning.empty())point.warnings.push_back(std::move(warning));
                }
            }
            if(point.ps_result) {
                const auto& state=point.ps_result->tp_result;
                const bool gas=std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return !a.condensed && a.moles>0;});
                const bool solid=std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return a.condensed && a.moles>0;});
                if(!gas && solid && state.properties.ideal_gas_volume_m3==0 && std::find(result.warnings.begin(),result.warnings.end(),condensed_volume_warning)==result.warnings.end())
                    result.warnings.push_back(condensed_volume_warning);
            }
            if(point.vs_result && !has_mx && point.vs_result->tv_result.gas_only_condensed_volume_ignored)
                point.warnings.push_back("В расчёте V,S учтена энтропия конденсата. Заданный объём относится к газу. Собственный объём конденсата неизвестен.");
            if(mx_bas || (nosol_from_bas && !use_nasa)) {
                double temperature=t;
                if(point.empirical_mx_result)temperature=point.empirical_mx_result->temperature_K;
                else if(point.vs_result)temperature=point.vs_result->tv_result.temperature_K;
                else if(point.ps_result)temperature=point.ps_result->tp_result.temperature_K;
                else if(point.uv_result)temperature=point.uv_result->tv_result.temperature_K;
                else if(job.hp)temperature=std::get<SingleSnapshot>(point.output->snapshot->result).hp_result->tp_result.temperature_K;
                if(job.ionized)point.ion_catalog_kind=local_bas_kind;
                record_bas_sources(point,data,temperature,result,job.ionized,true,mx_bas ? *mx_budget : external_budget);
                if(nosol_from_bas) {
                    // Report the source fit, not the extended working range.
                    const auto original=[&](auto& interval){
                        const auto& row=find_species(liquid_source->bas->species,interval.species);
                        if(!row.condensed)return;
                        interval.minimum_K=row.intervals.back().minimum_K;
                        if(temperature<interval.minimum_K)interval.extrapolated_to_K=temperature;
                    };
                    for(auto& row:point.astra_intervals)original(row);
                    for(auto& row:point.ion_species_sources)original(row);
                }
            } else if (inverse_bas) {
                // Record the fit at the solved temperature, not the initial
                // bracket or an intermediate trial used by the root search.
                const auto& state=point.vs_result ? point.vs_result->tv_result :
                    point.ps_result ? point.ps_result->tp_result :
                    point.uv_result ? point.uv_result->tv_result :
                    std::get<SingleSnapshot>(point.output->snapshot->result).hp_result->tp_result;
                if (job.ionized) point.ion_catalog_kind=local_bas_kind;
                record_bas_sources(point,data,state.temperature_K,result,job.ionized,true,external_budget);
            }
            // Use the source of this point. A mixed grid may return to
            // ASTRA.BAS after a temperature that needed the built-in fits.
            const bool nasa_result=nasa_point && (point.output || point.uv_result || point.ps_result ||
                point.vs_result || point.empirical_mx_result || point.shock_result);
            if(nasa_result && contains("Ca")) {
                if(contains("Ti") && contains("O"))
                    point.warnings.push_back("Для Ca, Ti и O используется база NASA. В ней нет титанатов CaTiO3 и Ca3Ti2O7. Состав может отличаться от DOSBox.");
                if(contains("Cl"))
                    point.warnings.push_back("Для хлоридов кальция используется база NASA. Состав и количества фаз могут отличаться от DOSBox.");
            }
            if(nasa_result && contains("Cl")) {
                const auto selected=[&](std::string_view salt) {
                    const auto matches=[&](std::string_view name){return name.substr(0,name.find('('))==salt;};
                    return std::any_of(point.candidates.begin(),point.candidates.end(),matches) ||
                        std::any_of(point_fixed.begin(),point_fixed.end(),[&](const auto& entry){return matches(entry.first);});
                };
                const bool sodium=selected("NaCl") || selected("Na2Cl2") || selected("Na3Cl3");
                const bool potassium=selected("KCl") || selected("K2Cl2");
                if(sodium || potassium) {
                    const std::string salts=sodium && potassium ? "NaCl и KCl" : sodium ? "NaCl" : "KCl";
                    std::string message="Для "+salts+" используется база NASA. Состав и количества фаз могут отличаться от DOSBox.";
                    if(sodium && !selected("Na3Cl3"))
                        message+=" Во встроенной базе нет Na3Cl3.";
                    if(sodium && potassium && !selected("NaKCl2"))
                        message+=" Во встроенной базе нет NaKCl2.";
                    point.warnings.push_back(std::move(message));
                }
            }
            if (check_xe2 && (!job.astra_user_database || use_nasa) && point.output &&
                std::find(point.candidates.begin(),point.candidates.end(),"Xe") != point.candidates.end()) {
                // Incomp may supply the neutral dimer under an equivalent ASTRA spelling.
                const bool selected_dimer = std::any_of(point_data.begin(),point_data.end(),[&](const Species& species) {
                    return is_xe2(species) && std::find(point.candidates.begin(),point.candidates.end(),species.name) != point.candidates.end();
                });
                if (!selected_dimer) {
                    std::string warning="Состав неполон, поскольку для Xe2 нет термоданных при этой температуре. ";
                    warning+=(nosol_from_nasa || nasa_liquids)
                        ? "В режиме NoSol используется встроенная база NASA, в которой нет Xe2."
                        : "Для расчёта P,T можно задать запись Xe2 через Incomp с подходящим интервалом температур.";
                    point.warnings.push_back(std::move(warning));
                    missing_xe2 = true;
                }
            }
        } catch(const CalculationCancelled& e) {interrupted(e);
        } catch(const AstraIntervalGap& e) {
            point.error=e.what();
            // An uncovered temperature says nothing about the next point.
        } catch(const PurePSLocalFailure& e) {
            if(has_nozzle)point.nozzle_local_ps_failure=std::current_exception();
            point.error=e.what();
        } catch(const NozzlePostLocalFailure& e) {
            if(has_nozzle)point.nozzle_local_ps_failure=std::current_exception();
            point.error=e.what();
        } catch(const ShockFitDiscontinuity& e) {
            // Complete coverage can still conceal a jump between two
            // adjacent private fits. Never bisect WS across that jump.
            ws_coverage_failure=ws_auto && (table_shock || job.shock_catalog);
            if(ws_coverage_failure)point.shock_pressure_trace.reset();
            point.error=e.what();
        } catch(const PartialCoverageError& e) {
            ws_coverage_failure=ws_auto;
            if(has_mx && !checks.original) {
                checks.mx_temperature_misses.insert(i);
                if(automatic && !empirical_mx && !user_astra && &data==&nasa_species())
                    checks.collect_mx(i,e.interior_K,opts);
            }
            if(phase_search || (automatic && (job.hp||job.uv||job.ps||job.vs))) {
                point.error=(ws_auto || uv_auto || empirical_inverse)?e.what():"Неполное покрытие данных; подробности в предупреждениях.";
                if(!ws_auto && !uv_auto && !empirical_inverse)partial_indices.push_back(i);
                if(std::find(coverage_diagnostics.begin(),coverage_diagnostics.end(),e.what())==coverage_diagnostics.end())coverage_diagnostics.push_back(e.what());
            } else point.error=e.what();
        } catch(const EmptyCandidateSet& e) {
            point.error=e.what();
            if(point.inventory_valid && !result.fixed_species.empty())point.error+=remaining_after_fix(inventory.free);
        } catch(const std::exception& e) {
            if(has_mx && automatic && !empirical_mx && !user_astra && &data==&nasa_species() &&
               dynamic_cast<const MXPhaseMismatch*>(&e))
                checks.refine_mx(i,opts);
            if(has_mx && !checks.original &&
               (dynamic_cast<const InverseRootNotBracketed*>(&e) || dynamic_cast<const MXIncompleteSearch*>(&e)))
                checks.mx_temperature_misses.insert(i);
            point.error=e.what();
        }
        if(point.empirical_mx_inverse_trace && point.empirical_mx_inverse_trace->searched_temperature_K[1]==0)
            point.empirical_mx_inverse_trace->searched_temperature_K={selection_min,selection_max};
        // Keep a chamber only with an accepted section. A successful
        // inverse solve alone is not a successful nozzle calculation.
        if(has_nozzle && !point.error.empty() &&
           (point.nozzle_condition_requests.empty() || point.nozzle_sections.empty())) {
            point.output.reset();
            point.uv_result.reset();
            point.vs_result.reset();
            point.ps_result.reset();
        }
        if(uv_auto && calculation_cancelled)uv_auto_cancelled=true;
        if(uv_auto && !has_nozzle && !calculation_cancelled && !missing_products && !point.error.empty() && prepared.error.empty() && prepared.elements) {
            if(nosol_from_nasa && liquid_source->report->carbon_model && (*prepared.elements)[*element_index("C")]>0) {
                point.warnings.push_back("NoSol C(L). Для этого состава автоматическое расширение диапазона V,U отключено.");
            } else if(nosol_from_bas && liquid_source->nasa_points.count(i)) {
                if(nasa_liquids && nasa_liquids->carbon_model)
                    point.warnings.push_back("NoSol C(L): автоматическое расширение диапазона V,U отключено.");
                else if(nasa_liquids && nasa_constraints_checked) {
                    uv_catalogs.emplace(i,std::move(nasa_liquids->species));
                    uv_auto_indices.push_back(i);
                }
            } else uv_auto_indices.push_back(i);
        }
        if(ws_auto && ws_coverage_failure && !calculation_cancelled && !point.error.empty() && point.inventory_valid) {
            try {
                const auto& ws_data=per_flow && nasa_overlay && !point.incomp_bas ? flow_fallback_data : data;
                const auto& excluded=nasa_removed ? *nasa_removed : ws_exclusions;
                const auto& fixed=point.fixed_species.empty()?result.fixed_species:point.fixed_species;
                const auto [lo,hi]=shock_gas_range(inventory.free,*active_budget,ws_data,excluded,fixed);
                ShockRequest request{prepared.p*1e6,prepared.h*1000,prepared.v,0,lo,hi,inventory.total,{},job.ionized && !inventory.specified(),active_budget};
                request.fixed_species=fixed;
                request.allow_condensed=true;
                request.allow_expansion_edges=true;
                request.refine_energy_edges=bounded_catalog_ws;
                request.require_complete_gases=table_shock;
                request.allow_negligible_traces=automatic;
                request.trace_probes=&shock_traces;
                #ifdef ETHERMO_DOS_SHOCK_TESTING
                auto diagnostic=testing::shock_segment_override ? testing::shock_segment_override() : search_shock_segments(request,prepared.shock_target,excluded,ws_data,*active_budget);
                #else
                auto diagnostic=search_shock_segments(request,prepared.shock_target,excluded,ws_data,*active_budget);
                #endif
                // Only internally interrupted searches may retain roots already
                // committed by the search before it stopped. A completed search
                // remains unpublished until this outer checkpoint succeeds.
                try { active_budget->checkpoint(); }
                catch(const CalculationCancelled& e) {
                    if(!diagnostic.interrupted) {
                        for(auto& attempt:diagnostic.attempts) {
                            attempt.result.reset();
                            if(attempt.status==ShockSegmentStatus::found)attempt.status=ShockSegmentStatus::unsearched;
                        }
                    }
                    diagnostic.interrupted=true;
                    if(diagnostic.stop_reason.empty())diagnostic.stop_reason=e.what();
                    point.shock_segment_search=std::move(diagnostic);
                    throw;
                }
                if(diagnostic.skipped_missing_elements)
                    point.warnings.push_back("WS: пропущены участки без данных для части элементов исходного состава. Поиск неполный.");
                if(table_shock && std::any_of(diagnostic.attempts.begin(),diagnostic.attempts.end(),[](const auto& a) {
                    return std::any_of(a.unavailable.begin(),a.unavailable.end(),[&](const auto& name){
                        return std::find(a.omitted_condensed.begin(),a.omitted_condensed.end(),name)==a.omitted_condensed.end();
                    });
                }))point.warnings.push_back("WS: пропущены участки, где нет данных для части подходящих газов таблицы.");
                if(std::any_of(diagnostic.attempts.begin(),diagnostic.attempts.end(),[](const auto& a) {
                    return a.status==ShockSegmentStatus::velocity_unbracketed;
                })) point.warnings.push_back(bounded_catalog_ws ?
                    "WS. На части температурных участков пробы давления не охватили заданный перепад скорости. Между пробами возможны другие решения." :
                    "WS: на части температурных участков 33 пробы давления не охватили заданный перепад скорости. Между пробами возможны другие решения.");
                if(std::any_of(diagnostic.attempts.begin(),diagnostic.attempts.end(),[](const auto& a) {
                    return a.expansion_edges!=0;
                })) point.warnings.push_back("WS: на краях сетки давлений пропущены проверенные состояния с расширением. Поиск неполный.");
                if(std::any_of(diagnostic.attempts.begin(),diagnostic.attempts.end(),[](const auto& a) {
                    return a.status==ShockSegmentStatus::found && a.result && a.result->state.tp_result.gas_only_condensed_volume_ignored;
                })) point.warnings.push_back("WS: равновесие учитывает конденсат. Для расчёта сжатия и внутренней энергии принят объём газа. Объём конденсата не учитывается.");
                if(std::any_of(diagnostic.attempts.begin(),diagnostic.attempts.end(),[](const auto& a) {
                    return a.status==ShockSegmentStatus::found && a.result && a.result->state.used_condensate_only_probe;
                })) point.warnings.push_back("WS: в промежуточных пробах без газа для поиска по энергии принят нулевой объём газа. В конечном состоянии есть газ.");
                // The search stores a root only after verifying its state and
                // velocity. A later numerical failure cannot invalidate it.
                // Keep all attempts, including the original coverage failure.
                point.shock_segment_search=std::move(diagnostic);
                const ShockSegmentAttempt* unique=nullptr;
                for(const auto& attempt:point.shock_segment_search->attempts) {
                    if(attempt.status!=ShockSegmentStatus::found || !attempt.result)continue;
                    if(unique){unique=nullptr;break;}
                    unique=&attempt;
                }
                if(unique) {
                    const auto& solved=unique->result->state.tp_result;
                    if(table_shock && job.ionized && job.astra_overlay_database)
                        record_ion_overlay(point,ws_data,solved.temperature_K,{},active_budget,user_snapshot.get(),&solved);
                    active_budget->checkpoint();
                    point.candidates=unique->candidates;
                    point.shock_velocity_result=*unique->result;
                    point.shock_result=std::move(point.shock_velocity_result->state);
                    point.partial_shock=true;
                    point.shock_segment_search->initial_error.swap(point.error);
                }
            } catch(const CalculationCancelled& e) {
                calculation_cancelled=true;
                stop_reason=e.reason();
                point.error+=std::string("; сегментная диагностика: ")+e.what();
            } catch(const std::exception& e) {point.error+=std::string("; сегментная диагностика: ")+e.what();}
        }
        if(job.shock && automatic) {
            const Result* first=nullptr;
            bool final_traces=false;
            const auto observe=[&](const ShockResult& shock) {
                if(!first)first=&shock.tp_result;
                auto warning=trace_warning(shock.tp_result);
                if(warning.empty())return;
                final_traces=true;
                if(std::find(point.warnings.begin(),point.warnings.end(),warning)==point.warnings.end())
                    point.warnings.push_back(std::move(warning));
            };
            if(point.shock_result)observe(*point.shock_result);
            for(const auto& state:point.shock_candidates)observe(state);
            if(point.shock_segment_search)for(const auto& attempt:point.shock_segment_search->attempts)
                if(attempt.status==ShockSegmentStatus::found && attempt.result)observe(attempt.result->state);
            if(first && !final_traces)shock_traces.report(point.warnings,*first);
        }
        // Multiple MX roots are returned via an exception. Both that path
        // and a single result must pass the shared deadline after reporting.
        if(mx_budget && !stop_reason) {
            try {
#ifdef ETHERMO_DOS_SHOCK_TESTING
                if(testing::before_mx_publish)testing::before_mx_publish(point);
#endif
                mx_budget->checkpoint();
            } catch(const CalculationCancelled& e) {interrupted(e);}
        }
        if(!point.error.empty())point.condensate_tv.reset();
        result.points.push_back(std::move(point));
        const bool shared_deadline=series_nozzle || has_mx || (job.shock && layout.count>1);
        if((cancellation && cancellation->cancelled()) || (shared_deadline && stop_reason)) {
            series_interrupted=shared_deadline;
            for(std::size_t j=i+1;j<layout.count;++j) {
                const auto pending=dos_prepare_point(job,layout,j);
                DosPoint skipped; skipped.index=j; skipped.composition_index=pending.composition_index; skipped.fuel_index=pending.fuel_index;
                skipped.input_elements=pending.fuel_elements;skipped.oxidizer_fuel_ratio=pending.oxidizer_fuel_ratio;
                pending.set_coordinates(job,layout,skipped);
                skipped.error=(stop_reason && *stop_reason==CalculationCancelled::Reason::deadline)?"Calculation deadline exceeded":"Calculation cancelled";
                if(has_mx || job.shock)skipped.skipped=true;
                if (astra_series) {
                    skipped.input_elements = pending.elements;
                    if(!job.composition_catalogs.empty())skipped.catalog=job.composition_catalogs.at(pending.composition_index);
                    skipped.skipped = true;
                }
                result.points.push_back(std::move(skipped));
            }
            break;
        }
    }
    if(checks.original)return result;
    // A table can contain cations even when FIX exhausted the inventory
    // with neutral products in every composition.
    const auto has_astra_electron=[&] {
        return std::any_of(result.points.begin(),result.points.end(),[](const auto& p){
            return std::any_of(p.ion_species_sources.begin(),p.ion_species_sources.end(),
                [](const auto& row){return row.source==astra_electron_reference;});
        });
    };
    if(!uses_ions)result.implicit_astra_electron=false;
    if(uses_ions && job.mx_catalog) {
        // Multiple inverse solutions have individual states but no
        // single temperature at which to record the source intervals.
        result.implicit_astra_electron=has_astra_electron() ||
            std::any_of(result.points.begin(),result.points.end(),[](const auto& p) {
                return p.catalog!=DosPoint::Catalog::nasa &&
                    std::any_of(p.temperature_candidates.begin(),p.temperature_candidates.end(),
                        [](const auto& state){return state.ionized;});
            });
        if(result.implicit_astra_electron)
            result.warnings.push_back(mx_nasa_points.empty() ?
                "MX. Для ионизации с ASTRA.BAS использован электрон ASTRA.4/pc." :
                "MX. В точках с ASTRA.BAS используется электрон ASTRA.4/pc, в точках с NASA используется электрон NASA9.");
    }
    if(inverse_bas && job.ionized)
        result.warnings.push_back(uses_ions ?
            "Во всём поиске температуры используются вещества из ASTRA.BAS и электрон ASTRA.4/pc. Полная эквивалентность DOS ASTRA не установлена." :
            "Во всём поиске температуры используются вещества из ASTRA.BAS. Полная эквивалентность DOS ASTRA не установлена.");
    if(result.implicit_astra_electron && user_astra)
        result.warnings.push_back("В таблице есть положительный ион без строки электрона. Электрон добавлен по коэффициентам ASTRA.4/pc. Неидеальность плазмы не учитывается.");
    else if(uses_ions && job.astra_user_database)
        result.warnings.push_back("Для расчёта ионизации используются ионы и электрон из таблицы задания. Неидеальность плазмы не учитывается.");
    else if(uses_ions && job.astra_overlay_database)
        result.warnings.push_back("Набор ионов ограничен доступными данными. Неидеальность плазмы не учитывается.");
    else if(uses_ions && job.shock_catalog) {
        result.implicit_astra_electron=true;
        result.warnings.push_back("Shock. Для ионизации по ASTRA.BAS используется электрон ASTRA.4/pc. Неидеальность плазмы не учитывается.");
    }
    else if(uses_ions && !ion_bas && !inverse_bas && !job.mx_catalog &&
            (!nosol_from_bas || !liquid_source->nasa_points.empty())) result.warnings.push_back("Ionized ideal-gas model uses a limited NASA9 ion catalog; missing ions and nonideal plasma effects are not included.");
    if(automatic && (automatic_shock_ps || interval_selection || !(job.hp||job.uv||job.ps||job.vs) || !job.fuel_points.empty() || !job.composition_points.empty()) && !result.points.empty()) {
        const auto& first=result.points.front().candidates;
        if(std::all_of(result.points.begin(),result.points.end(),[&](const DosPoint& p){return p.candidates==first;})) result.options.candidates=first;
    }
    // A gas-only selection cannot describe the candidates of WS segments.
    if(ws_auto && std::any_of(result.points.begin(),result.points.end(),[](const auto& p){return bool(p.shock_segment_search);})) {
        result.options.candidates.clear();
        result.warnings.push_back(bounded_catalog_ws ?
            "WS. Поиск ограничен заданным диапазоном температур. Точные границы участков не проверены." :
            "WS: локальный поиск по диапазону данных газов; точные границы и область вне базы не проверены.");
    }
    size_t success=0,partial=0;
    for(const auto& p:result.points) {
        if((!p.error.empty() && !p.nozzle_condition_requests.empty() && !p.nozzle_sections.empty()) ||
           p.empirical_mx_result || p.condensate_tv || (p.partial_entropy && (p.ps_result || p.vs_result)) || (p.shock_result && p.partial_shock) || ((p.output || p.ps_result || p.vs_result || p.uv_result) && p.partial_output()))++partial;
        else if(p.has_full_result())++success;
    }
    result.status=success==result.points.size()?"complete":(success||partial)?"partial":"failed";
    if(job.incomp_base) {
        if(std::any_of(result.points.begin(),result.points.end(),[](const auto& p){return p.incomp_bas;})) {
            result.warnings.push_back("Incomp: основа дополнения — газы и конденсаты ASTRA.BAS. Полная эквивалентность DOSBox не установлена.");
            const bool nasa=std::any_of(result.points.begin(),result.points.end(),[&](const auto& p) {
                return p.inventory_valid && p.catalog!=DosPoint::Catalog::bas && (!p.incomp_bas || p.ion_catalog_kind==ion_bas_kind);
            });
            if(!nasa)result.thermodynamic_data={"user_supplied_astra_unverified",std::nullopt,std::nullopt};
            // A BAS-only implicit electron must not leak into a NASA
            // fallback point. Each point also records its own source.
            if(!result.implicit_astra_electron && job.ionized) {
                result.implicit_astra_electron=std::any_of(result.points.begin(),result.points.end(),[](const auto& p){
                    return p.incomp_bas && std::any_of(p.ion_species_sources.begin(),p.ion_species_sources.end(),
                        [](const auto& row){return row.source==astra_electron_reference;});
                });
            }
        } else result.job.incomp_base.reset();
    }
    if(fallback_bas && std::any_of(result.points.begin(),result.points.end(),[](const DosPoint& p){
        return p.catalog==DosPoint::Catalog::bas && !p.skipped && p.input_elements;
    })) {
        result.warnings.push_back("Для части составов выбрана локальная ASTRA.BAS. Полная эквивалентность DOS ASTRA не установлена.");
        result.warnings.push_back(bas_phase_warning(job.overlay_fallback->rows,result));
    }
    if(allow_bas_switch && job.astra_user_database) {
        const bool nasa=std::any_of(result.points.begin(),result.points.end(),[](const DosPoint& p){
            return p.catalog==DosPoint::Catalog::nasa;
        });
        if(nasa) {
            result.thermodynamic_data=thermodynamic_data_provenance(nasa_species());
            bool bas=false;
            for(auto& point:result.points) {
                if(point.catalog==DosPoint::Catalog::nasa || !point.inventory_valid)continue;
                point.catalog=DosPoint::Catalog::bas;
                bas=true;
            }
            if(bas)result.thermodynamic_data.kind="mixed_pinned_nasa_astra_unverified";
            else {
                result.job.local_astra_catalog_source.clear();
                result.job.local_astra_catalog_sha256.reset();
                result.job.local_astra_index.reset();
                result.job.astra_user_database=false;
                result.job.astra_user_species.reset();
                result.job.composition_catalogs.clear();
            }
        }
        if(result.job.astra_user_database) {
            result.warnings.push_back("Используется локальная ASTRA.BAS. Полная эквивалентность DOS ASTRA не установлена.");
            result.warnings.push_back(bas_phase_warning(*user_snapshot,result));
        }
    }
    if (ion_bas) {
        const bool selected=std::any_of(result.points.begin(),result.points.end(),[](const DosPoint& p) {
            return p.ion_catalog_kind==local_bas_kind;
        });
        if (selected) {
            const bool nasa=std::any_of(result.points.begin(),result.points.end(),[](const auto& p){
                return p.ion_catalog_kind=="NASA9_pinned";
            });
            if(nasa)result.thermodynamic_data.kind=ion_bas_kind;
            else result.thermodynamic_data={local_bas_kind,std::nullopt,std::nullopt};
            result.implicit_astra_electron=has_astra_electron();
            if(result.implicit_astra_electron)
                result.warnings.push_back("Для расчёта ионизации с ASTRA.BAS используется электрон ASTRA.4/pc.");
            result.warnings.push_back("Использована модель идеального газа. Полная эквивалентность DOS ASTRA не установлена.");
            result.warnings.push_back(bas_phase_warning(*ion_bas,result));
            if (result.status=="complete") result.status="partial";
        } else {
            result.job.local_astra_catalog_source.clear();
            result.job.local_astra_catalog_sha256.reset();
            result.warnings.push_back(uses_ions ?
                "Для ионизированного идеального газа использована встроенная база NASA9. Набор заряженных веществ ограничен доступными данными." :
                "Для расчёта использована встроенная база NASA9.");
        }
    }
    if((result.job.astra_user_database || job.astra_overlay_database || inverse_bas || job.mx_catalog || missing_xe2 || missing_chloride) && result.status=="complete")result.status="partial";
    for(const auto& point:result.points) {
        if(point.shock_result && point.shock_pressure_trace && point.shock_pressure_trace->expansion_edges)result.status="partial";
        if(point.shock_segment_search)for(const auto& attempt:point.shock_segment_search->attempts)
            if(attempt.status==ShockSegmentStatus::found && attempt.result)result.status="partial";
    }
    // If every point switched to the same NASA phase, the report header
    // must not advertise an unused BAS name. Mixed series keep overrides.
    if(constrained_bas && result.job.local_astra_catalog_source.empty() && !result.points.empty()) {
        const auto& fixed=result.points.front().fixed_species;
        if(!fixed.empty() && std::all_of(result.points.begin(),result.points.end(),
                [&](const DosPoint& p){return p.fixed_species==fixed;}))
            result.fixed_species=fixed;
    }
    if(series_interrupted || (cancellation && cancellation->cancelled())) return result;
    if(uv_auto && !uv_auto_indices.empty() && !uv_auto_cancelled) {
        for(const auto& diagnostic:coverage_diagnostics)result.warnings.push_back(diagnostic);
        using TPFunction=Result(*)(const Request&,const std::vector<Species>&);
        using HPFunction=HPResult(*)(const HPRequest&,const std::vector<Species>&);
        const auto tp=solvers.tp.target<TPFunction>();const auto hp=solvers.hp.target<HPFunction>();
        if(!tp || !hp || *tp!=&solve || *hp!=&solve_hp) {
            result.warnings.push_back("Автодиапазон V,U недоступен для пользовательских решателей.");
            return result;
        }
        try {
            const auto prepared=nosol_segments ? std::move(astra_inputs) : prepare_segments();
            std::vector<SegmentPointInput> inputs;
            // The outer range is only an envelope. A narrow fit in one
            // composition must not remove a solution in another.
            double lo=std::numeric_limits<double>::infinity(),hi=0;
            std::optional<std::vector<Species>> nasa_uv;
            if(nosol_from_nasa)nasa_uv=data;
            bool extended_liquids=false;
            for(const auto i:uv_auto_indices) {
                special_budget->checkpoint();
                const auto& input=prepared.at(i);
                if(!input.input_error.empty())continue;
                const auto alternate=uv_catalogs.find(i);
                const bool nasa=alternate!=uv_catalogs.end();
                const auto& source=nasa ? alternate->second : data;
                const auto inventory=dos_fixed_inventory(input.element_moles,input.fixed_species,source);
                const auto& free=inventory.free;
                double lower=std::numeric_limits<double>::infinity(),upper=0;
                if(inverse_bas || (nosol_from_bas && !nasa) || inventory.specified()) {
                    // A fully specified mixture has no free atomic species
                    // from which to infer the range. Intersect the actual
                    // fixed rows and any electron with the required data.
                    lower=0;
                    upper=std::numeric_limits<double>::infinity();
                    for(const auto& species:source) {
                        special_budget->checkpoint();
                        if((!input.ionized && species.charge!=0) || !bas_row_needed(species,free,result))continue;
                        if(species.intervals.empty())throw std::runtime_error("V,U: нет интервалов для "+species.name);
                        lower=(std::max)(lower,species.intervals.front().minimum_K);
                        upper=(std::min)(upper,species.intervals.back().maximum_K);
                    }
                } else {
                    for(const auto& species:nasa ? source : selection) {
                        special_budget->checkpoint();
                        if(nasa && std::find(input.excluded_species.begin(),input.excluded_species.end(),species.name)!=input.excluded_species.end())continue;
                        if(species.synthetic || species.condensed || (!input.ionized && species.charge!=0) ||
                           !dos_species_compatible(species.atoms,free))continue;
                        for(const auto& interval:species.intervals) {
                            if(!std::isfinite(interval.minimum_K) || !std::isfinite(interval.maximum_K) || interval.minimum_K<=0 || interval.maximum_K<=interval.minimum_K)
                                throw std::runtime_error("V,U: неверный температурный интервал данных");
                            lower=(std::min)(lower,interval.minimum_K);
                            upper=(std::max)(upper,interval.maximum_K);
                        }
                    }
                }
                if(!(lower>0 && upper>lower && std::isfinite(upper)))continue;
                if(nasa || nasa_uv)
                    extended_liquids|=extend_nosol_uv(nasa ? alternate->second : *nasa_uv,
                        *liquid_source->report,input,free,lower,*special_budget);
                inputs.push_back(input);
                inputs.back().temperature_range_K=std::array<double,2>{lower,upper};
                lo=(std::min)(lo,lower);
                hi=(std::max)(hi,upper);
            }
            if(inputs.empty() || !std::isfinite(lo) || !(hi>lo))throw std::runtime_error("V,U: нет диапазона совместимых газовых данных");
            if(extended_liquids)
                result.warnings.push_back("NoSol V,U: для дополнительного поиска жидкие фазы NASA продолжены с постоянной теплоёмкостью до нижней границы газовых данных.");
            if(inverse_bas && !hot.preferred_uv.empty()) {
                // Check the whole hot grid once, before a long cold scan
                // can consume the V,U deadline. Charge only the time spent
                // checking hints to the shared five-second allowance.
                const auto started=CalculationBudget::Clock::now();
                hot.deadline=checks.deadline;
                suggest_temperature_ranges(result,submitted,opts,supplied_data,solvers,cancellation,hot,true);
                checks.remaining-=std::min(checks.remaining,CalculationBudget::Clock::now()-started);
                special_budget->checkpoint();
            }
            const bool roots=store_dos_segments(result,inputs,lo,hi,nasa_uv ? *nasa_uv : data,
                                                *special_budget,external_budget,&checks,&uv_catalogs);
            result.warnings.push_back(!uv_catalogs.empty() ?
                "NoSol V,U: дополнительный поиск использует базу каждого состава. Найденные решения локальны. Другие корни и устойчивость фаз не проверены." :
                inverse_bas || nosol_from_bas ?
                "V,U: для каждого состава диапазон ограничен пересечением интервалов выбранных веществ ASTRA.BAS. Найденные решения локальны. Другие корни и устойчивость фаз не проверены." :
                "V,U: автоматический диапазон определён газовыми данными каталога; область вне него, другие корни и устойчивость фаз не проверены. Результаты сегментов локальны; предел времени кооперативный.");
            result.status=(success || roots)?"partial":"failed";
        } catch(const std::exception& e) {result.warnings.push_back(std::string("Автодиапазон V,U не завершён: ")+e.what());}
    }
    if(cancellation && cancellation->cancelled()) return result;
    if(!partial_indices.empty() && (job.shock || has_nozzle)) {
        for(const auto& diagnostic:coverage_diagnostics)result.warnings.push_back(diagnostic);
        result.warnings.push_back("Сегментный поиск для сопла и ударной волны пока недоступен.");
    } else if(!partial_indices.empty()) {
        for(const auto& diagnostic:coverage_diagnostics)result.warnings.push_back(diagnostic);
        if(!checks.mx_subranges.empty()) {
            result.warnings.push_back("MX. Для части точек данные NASA не покрывают весь интервал. Подсказки относятся только к проверенным участкам.");
            return result;
        }
        using TPFunction=Result(*)(const Request&,const std::vector<Species>&);
        using HPFunction=HPResult(*)(const HPRequest&,const std::vector<Species>&);
        const auto tp=solvers.tp.target<TPFunction>();const auto hp=solvers.hp.target<HPFunction>();
        if(!tp || !hp || *tp!=&solve || *hp!=&solve_hp) {
            result.warnings.push_back("Сегментный поиск недоступен для пользовательских решателей; стандартный решатель не подменял переданные функции.");
            return result;
        }
        try {
            checks.start();
            CalculationBudget budget(checks.deadline, {}, cancellation);
            const auto prepared=prepare_segments();
            std::vector<SegmentPointInput> inputs;inputs.reserve(partial_indices.size());
            for(const auto i:partial_indices)inputs.push_back(prepared.at(i));
            std::vector<Species> manual;
            if(!automatic) {
                // A manual search must retain all fixed phase records and
                // must never add an unrequested free species.
                std::set<std::string> seen;
                const auto add=[&](const std::string& name) {
                    if(!seen.insert(name).second)throw std::runtime_error("Duplicate candidate: "+name);
                    manual.push_back(find_species(data,name));
                };
                for(const auto& name:result.options.candidates)add(name);
                for(const auto& fixed:result.fixed_species) {
                    const auto group=result.condensed_phases.find(fixed.first);
                    if(group!=result.condensed_phases.end()) {
                        for(const auto& name:group->second)add(name);
                    } else if(!seen.count(fixed.first))add(fixed.first);
                }
                for(auto& input:inputs) {
                    input.manual_candidates=true;
                    input.excluded_species.clear(); // already removed from manual
                }
            }
            budget.checkpoint();
            const bool roots=store_dos_segments(result,inputs,opts.t_min,opts.t_max,automatic?data:manual,budget,external_budget);
            result.warnings.push_back("Сегментный поиск даёт только локальные решения; необследованные границы и остальные области не проверены. Предел времени кооперативный, подготовка не прерывается, а предел памяти — оценочный.");
            result.status=(success || roots)?"partial":"failed";
        } catch(const std::exception& e) {
            result.warnings.push_back(std::string("Сегментный поиск не завершён: ")+e.what());
        }
    }
    return result;
}
static const Result* solved_inverse_state(const DosPoint& point) {
    if(point.uv_result)return &point.uv_result->tv_result;
    if(point.vs_result)return &point.vs_result->tv_result;
    if(point.ps_result)return &point.ps_result->tp_result;
    if(point.output && point.output->snapshot) {
        const auto* single=std::get_if<SingleSnapshot>(&point.output->snapshot->result);
        if(single && single->hp_result)return &single->hp_result->tp_result;
    }
    return nullptr;
}

static void suggest_temperature_ranges(DosResult& result,const DosJob& job,const DosOptions& opts,
        const std::vector<Species>& data,const CommandSolvers& solvers,
        const std::shared_ptr<CancellationState>& cancellation,TemperatureChecks& checks,bool hot_only) {
    const bool nosol_equilibrium=job.no_sol && !job.shock && !job.frozen_nozzle && job.mixtures.empty() &&
        job.nozzle_conditions_MPa.empty() && job.nozzle_exit_pressures_MPa.empty() && !job.nozzle_ratio_kind;
    const bool ideal_mx=!job.mixtures.empty() && !has_nonideal_mx(job);
    if(!(job.hp || job.uv || job.ps || job.vs) || (!ordinary_or_fuel_equilibrium(job) && !nosol_equilibrium && !ideal_mx) ||
       opts.temperature_bounds_explicit || opts.t_min!=DosOptions{}.t_min || opts.t_max!=DosOptions{}.t_max ||
       !opts.candidates.empty() || (cancellation && cancellation->cancelled()))return;
    using TPFunction=Result(*)(const Request&,const std::vector<Species>&);
    using HPFunction=HPResult(*)(const HPRequest&,const std::vector<Species>&);
    const auto tp=solvers.tp.target<TPFunction>();
    const auto hp=solvers.hp.target<HPFunction>();
    if(!tp || !hp || *tp!=&solve || *hp!=&solve_hp)return;
    const auto pending=[&] {return std::any_of(result.points.begin(),result.points.end(),
        [&](const auto& p){return checks.pending(p);});};
    checks.original=&result;
    if(!pending())return;
    checks.start();
    // Keep requests grouped by range, so a grid shares the preparation and
    // the same five-second budget. A band is only offered after a successful
    // run of that point with these exact bounds and the original constraints.
    constexpr TemperatureChecks::Range cold{100,300};
    const TemperatureChecks::Range bands[]={{700,1900},{4000,6000},{300,1000},{6000,10000},
                                           cold,{10000,20000},{1,100},{20000,100000}};
    double minimum=0,maximum=std::numeric_limits<double>::infinity();
    std::vector<std::pair<double,double>> gaps;
    if(result.job.inverse_bas_species) {
        for(const auto& row:*result.job.inverse_bas_species) {
            if(row.intervals.empty())continue;
            minimum=(std::max)(minimum,row.intervals.front().minimum_K);
            maximum=(std::min)(maximum,row.intervals.back().maximum_K);
            double covered=row.intervals.front().maximum_K;
            for(const auto& fit:row.intervals) {
                if(fit.minimum_K>covered)gaps.emplace_back(covered,fit.minimum_K);
                covered=(std::max)(covered,fit.maximum_K);
            }
        }
    }
    // A verified change of active phases may enqueue two subintervals
    // during an MX rerun. Process them breadth first on the same deadline.
    std::vector<TemperatureChecks::Range> ordinary_trials;
    auto& trials=ideal_mx ? checks.mx_trials : ordinary_trials;
    const auto alkali=nosol_equilibrium && job.nosol_catalog && result.job.local_astra_catalog_source=="ASTRA.BAS"
        ? std::optional{nosol_alkali_bounds(*job.nosol_catalog)} : std::nullopt;
    const bool nasa_points=!alkali || std::any_of(result.points.begin(),result.points.end(),[](const DosPoint& p) {
        return p.catalog==DosPoint::Catalog::nasa;
    });
    const bool nosol_nasa_ions=nosol_equilibrium && job.ionized && &data==&nasa_species() && nasa_points;
    const double electron_minimum=nosol_nasa_ions ? find_species(data,"e-").intervals.front().minimum_K : 0;
    for(const auto& [lo,hi]:bands) {
        // A broad band crossing the gas cutoff switches the whole trial
        // to NASA. First check its covered portion with the original BAS
        // model. Keep the broad band for other compositions in the grid.
        if(alkali && (lo<alkali->first || hi>alkali->second)) {
            const double start=std::max(lo,alkali->first),end=std::min(hi,alkali->second);
            if(start<end && (start<opts.t_min || end>opts.t_max))trials.emplace_back(start,end);
        }
        // A mixed NoSol grid can use both catalogs. The NASA electron fit
        // starts just above the BAS cutoff, so verify its own covered band.
        if(lo<electron_minimum && electron_minimum<hi && electron_minimum<opts.t_min)
            trials.emplace_back(electron_minimum,hi);
        const auto lower=(std::max)(lo,minimum), upper=(std::min)(hi,maximum);
        if(lower<upper && (lower<opts.t_min || upper>opts.t_max))trials.emplace_back(lower,upper);
    }
    // A broad retry can still succeed for a mixture that does not need
    // the affected species. Preserve it, then try the covered pieces for
    // unresolved points. Both endpoints of each open gap have data.
    if(!gaps.empty()) {
        std::sort(gaps.begin(),gaps.end());
        const auto count=trials.size();
        for(size_t i=0;i<count;++i) {
            const auto [lo,hi]=trials[i];
            double start=lo;
            for(const auto& [left,right]:gaps) {
                if(left>=hi)break;
                if(right<=start)continue;
                if(start<left && (start<opts.t_min || left>opts.t_max))trials.emplace_back(start,left);
                start=right;
            }
            if(start>lo && start<hi && (start<opts.t_min || hi>opts.t_max))trials.emplace_back(start,hi);
        }
    }
    // A broad entropy trial may straddle a discontinuity of a fixed
    // NASA condensate. Retry within its fits without extrapolating either
    // polynomial. The original job and the shared deadline still apply.
    if(!ideal_mx && (job.ps || job.vs) && &data==&nasa_species() && !result.job.inverse_bas_species &&
       !job.astra_user_database && !job.astra_overlay_database) {
        for(const auto& item:result.fixed_species) {
            if(result.condensed_phases.count(item.first))continue;
            // A NoSol upper BAS polynomial or generated C(L) has no
            // original NASA intervals to split. The ordinary bands below
            // are still verified against the transformed snapshot.
            if(nosol_equilibrium && std::none_of(data.begin(),data.end(),[&](const auto& species){
                return species.name==item.first;
            }))continue;
            const auto& row=find_species(data,item.first);
            if(!row.condensed)continue;
            for(const auto& fit:row.intervals)for(const auto& band:bands) {
                auto lo=(std::max)(fit.minimum_K,band.first);
                auto hi=(std::min)(fit.maximum_K,band.second);
                if(lo>=hi)continue;
                if(thermo_interval_at(row,lo)!=&fit)lo=std::nextafter(lo,hi);
                if(thermo_interval_at(row,hi)!=&fit)hi=std::nextafter(hi,lo);
                const auto interval=std::make_pair(lo,hi);
                if(lo<hi && (lo<opts.t_min || hi>opts.t_max) &&
                   std::find(trials.begin(),trials.end(),interval)==trials.end())
                    trials.push_back(interval);
            }
        }
    }
    // A BAS grid can exhaust its entire hint budget probing cold
    // mixtures before reaching a hot interval with an observed root.
    // Group such retries by their usual covered band. A narrow segment
    // remains available if a wider trial crosses a discontinuity.
    std::vector<TemperatureChecks::Range> priority;
    if(!result.job.inverse_bas_species || nosol_equilibrium)checks.preferred_uv.clear();
    for(auto it=checks.preferred_uv.begin();it!=checks.preferred_uv.end();) {
        auto& range=it->second;
        if(hot_only)range.second=std::min(range.second,maximum);
        const auto band=std::find_if(trials.begin(),trials.end(),[&](const auto& candidate) {
            return range.first<range.second && candidate.first<=range.first && range.second<=candidate.second &&
                   std::none_of(gaps.begin(),gaps.end(),[&](const auto& gap) {
                       return gap.first<candidate.second && gap.second>candidate.first;
                   });
        });
        if(band==trials.end()) {
            it=checks.preferred_uv.erase(it);
            continue;
        }
        range=*band;
        ++it;
        if(std::find(priority.begin(),priority.end(),range)==priority.end())priority.push_back(range);
    }
    const auto segment_begin=trials.size();
    std::set<TemperatureChecks::Range> added(trials.begin(),trials.end());
    for(const auto& item:checks.uv_ranges)
        if(added.insert(item.second).second)trials.push_back(item.second);
    const auto segment_end=trials.size();
    if(result.job.inverse_bas_species)
        for(const auto& band:bands)
            if(band.first<minimum || band.second>maximum)trials.push_back(band);
    // A broad cold retry can start below the gas fits (Ar at 200 K,
    // e- at 298.15 K). Keep the original bands first, then verify the
    // covered part. A gas starting exactly at 300 K, such as O3, may
    // require a separate endpoint. Never drop it from a trial at 300 K.
    // On a BAS job the normal retry must confirm and report any switch
    // to the built-in catalog, just as it does for hot intervals.
    if(!hot_only && !ideal_mx && !job.astra_user_database && !job.astra_overlay_database &&
       nasa_points && is_nasa_catalog(data)) {
        std::set<double> starts;
        bool at_upper=false;
        for(const auto& row:data) {
            if((cancellation && cancellation->cancelled()) || CalculationBudget::Clock::now()>=checks.deadline)break;
            if(row.condensed || row.synthetic || (!job.ionized && row.charge) || row.intervals.empty())continue;
            const double lower=row.intervals.front().minimum_K;
            if(lower<=cold.first || lower>cold.second || starts.count(lower) ||
               (lower==cold.second && at_upper) || !any_compatible_feed(job,row.atoms))continue;
            if(lower==cold.second)at_upper=true;
            else starts.insert(lower);
        }
        for(const double lower:starts) {
            const auto add_cold_trial=[&](double upper) {
                if(lower<upper && added.emplace(lower,upper).second)trials.emplace_back(lower,upper);
            };
            add_cold_trial(cold.second);
            if(at_upper) {
                add_cold_trial(cold.second-1);
                add_cold_trial(std::nextafter(cold.second,lower));
            }
        }
    }
    for(size_t i=0;i<priority.size()+(hot_only ? 0 : trials.size());++i) {
        checks.priority_retry=i<priority.size();
        const auto [lo,hi]=checks.priority_retry ? priority[i] : trials[i-priority.size()];
        checks.segment_retry=i>=priority.size()+segment_begin && i<priority.size()+segment_end;
        if(!pending() || (cancellation && cancellation->cancelled()))return;
        if(CalculationBudget::Clock::now()>=checks.deadline)break;
        DosOptions retry;
        retry.temperature_bounds_explicit=true;
        retry.t_min=lo;
        retry.t_max=hi;
        if(std::none_of(result.points.begin(),result.points.end(),
                        [&](const auto& p){return checks.pending(p,&retry);}))continue;
        try {
            const auto checked=execute_dos_pass(job,retry,data,solvers,cancellation,checks);
            const bool mx_fallback=ideal_mx && result.job.mx_catalog && !checked.job.mx_catalog;
            const bool mx_to_bas=ideal_mx && !result.job.mx_catalog && checked.job.mx_catalog;
            const bool fallback=(mx_fallback || (result.job.inverse_bas_species && !checked.job.inverse_bas_species)) &&
                checked.job.local_astra_catalog_source.empty() && checked.thermodynamic_data.kind=="NASA9_pinned";
            const bool source_changed=checked.job.local_astra_catalog_source!=result.job.local_astra_catalog_source;
            // A band outside BAS coverage can move the whole NoSol grid to
            // NASA. A row already on NASA still uses its original model.
            const bool nosol_nasa_retry=alkali && checked.job.local_astra_catalog_source.empty() &&
                checked.thermodynamic_data.kind=="transformed_NASA9_pinned";
            if(hot_only && (source_changed || !checked.job.inverse_bas_species))continue;
            if(source_changed && !fallback && !nosol_nasa_retry && !mx_to_bas)continue;
            for(const auto& point:checked.points) {
                if(!point.error.empty() || point.skipped || point.index>=result.points.size())continue;
                const auto* state=solved_inverse_state(point);
                if(!state)continue;
                const double t=state->temperature_K;
                const bool narrower=checks.mx_subranges.count({lo,hi})!=0;
                if(!(t>=retry.t_min && t<=retry.t_max) || (!narrower && t>=opts.t_min && t<=opts.t_max))continue;
                auto& original=result.points[point.index];
                if(narrower)original.warnings.push_back("MX. Решение проверено на более узком участке NASA. Другие участки могут содержать решения.");
                if(nosol_nasa_retry && original.catalog!=DosPoint::Catalog::nasa)continue;
                const bool overlay_switch=result.job.astra_overlay_database && original.incomp_bas && !point.incomp_bas;
                auto& hint=original.temperature_hint.emplace(DosPoint::TemperatureHint{lo,hi,t,fallback || overlay_switch,{}});
                // A retry can cover several compositions and both catalogs.
                // Keep its continuation separate from the main search and
                // only report phases evaluated at this particular solution.
                if(checked.no_sol)for(const auto& fit:checked.no_sol->extrapolations) {
                    if(t>=fit.original_minimum_K || t<fit.extrapolated_minimum_K ||
                       std::none_of(state->amounts.begin(),state->amounts.end(),[&](const auto& item) {
                           return item.condensed && item.name==fit.liquid_name;
                       }))continue;
                    hint.extrapolations.push_back(fit);
                    const bool bas=checked.job.nosol_catalog && (fit.liquid_name=="K(c)" || fit.liquid_name=="Na(c)");
                    original.warnings.push_back("NoSol. Для проверки предложенного интервала использована экстраполяция "+
                        fit.liquid_name+" от "+report_coordinate(fit.original_minimum_K)+" до "+
                        report_coordinate(fit.extrapolated_minimum_K)+(bas ?
                            " К по верхнему полиному ASTRA.BAS." : " К по NASA с постоянной теплоёмкостью."));
                }
                if(mx_to_bas || (ideal_mx && result.job.astra_overlay_database && !original.incomp_bas && point.incomp_bas))
                    original.warnings.push_back("MX. При повторе с предложенными границами вместо NASA используется ASTRA.BAS. Состав и свойства могут отличаться.");
                if(fallback || overlay_switch) {
                    original.warnings.push_back(overlay_switch ?
                        "При повторе с предложенными границами основа Incomp меняется с ASTRA.BAS на NASA. Строки дополнения сохраняют приоритет. Состав и свойства могут отличаться." :
                        "При повторе с предложенными границами вместо ASTRA.BAS используется NASA для всего задания. Состав и свойства могут отличаться.");
                    for(const auto& name:checked.missing_nasa_exclusions)
                        original.warnings.push_back("При повторе с предложенными границами DEL="+name+
                            (name.find_first_of("+-")==0 ?
                             " будет пропущено. В NASA нет такого иона." : " будет пропущено. В NASA нет такого газа."));
                }
                if(volume_with_fixed_condensate(job) && lo==700 && hi==1900)
                    original.error+=" При округлении исходных данных решение может оказаться ниже 1000 К. Проверен диапазон 700–1900 К.";
            }
        } catch(const CalculationCancelled&) {
            break;
        } catch(const std::runtime_error&) {
            // A band may be outside the catalog or cross a gap.
        }
    }
    if(!hot_only && pending() && CalculationBudget::Clock::now()>=checks.deadline)
        result.warnings.push_back("Истекло время дополнительного поиска температур. Интервалы проверены не для всех точек.");
}

// A failed full-range selection can start a second, segmented search.
// The reason the latter failed is more useful than the original list of
// table boundaries. Keep the complete diagnostics of the BAS pass intact.
static std::string shock_retry_failure(const DosPoint& point) {
    if(!point.shock_segment_search)return point.error;
    const auto& search=*point.shock_segment_search;
    if(!search.stop_reason.empty())return "Поиск по участкам прерван. "+search.stop_reason;
    std::size_t energy=0,velocity=0;
    std::string reason;
    for(std::size_t i=0;i<search.attempts.size();++i) {
        const auto& attempt=search.attempts[i];
        if(attempt.status==ShockSegmentStatus::sampled_unbracketed)++energy;
        if(attempt.status==ShockSegmentStatus::velocity_unbracketed)++velocity;
        if(attempt.status==ShockSegmentStatus::failed && reason.empty() && !attempt.error.empty()) {
            if(search.plan && i<search.plan->segments.size()) {
                const auto& segment=search.plan->segments[i];
                reason="Участок ("+report_coordinate(segment.lower_K)+", "+report_coordinate(segment.upper_K)+") К. ";
            }
            reason+=attempt.error;
        }
    }
    std::string message;
    if(energy)message="Участков без решения по энергии на сетке давлений — "+std::to_string(energy)+".";
    if(velocity) {
        if(!message.empty())message+=' ';
        message+="Участков, где пробы давления не охватили заданный перепад скорости, — "+std::to_string(velocity)+".";
    }
    if(!reason.empty())message+=(message.empty() ? "" : " ")+reason;
    return message.empty() ? point.error : message;
}

// Both passes use a single installed snapshot and share the original
// Shock deadline. Never combine fits from the two sources within a state.
static DosResult execute_local_shock(const DosJob& input,const DosOptions& opts,
        const CommandSolvers& solvers,const std::shared_ptr<CancellationState>& cancellation) {
    const auto& catalog=*input.shock_catalog;
    TemperatureChecks checks;
    checks.deadline=CalculationBudget::Clock::now()+std::chrono::seconds(input.shock_velocity_m_s?30:5);
    CalculationBudget budget(checks.deadline,{},cancellation);
    budget.checkpoint();
    DosJob local=input;
    local.local_astra_index=catalog.index;
    validate_bas_snapshot(local,catalog.species);
    local.local_astra_catalog_source="ASTRA.BAS";
    local.local_astra_catalog_sha256=catalog.sha256;
    local.inactive_bas_exclusions=catalog.inactive_exclusions;
    local.warnings.insert(local.warnings.end(),catalog.warnings.begin(),catalog.warnings.end());
    if(auto filtered=skip_missing_gases(local,nasa_species(),&budget,catalog.species))
        local=std::move(*filtered);

    // Re-resolve the original DEL list for NASA, including inactive gases.
    const auto nasa_pass=[&](const DosResult* primary) {
        DosJob nasa=input;
        nasa.shock_catalog.reset();
        return execute_dos_pass(nasa,opts,nasa_species(),solvers,cancellation,checks,nullptr,{},primary);
    };
    DosResult result;
    try {
        result=execute_dos_pass(local,opts,catalog.species,solvers,cancellation,checks);
    } catch(const std::runtime_error& e) {
        const auto initial=std::string("Shock. ASTRA.BAS недоступна для этих условий. ")+e.what();
        try {
            auto other=nasa_pass(nullptr);
            other.warnings.push_back(initial+" Использована встроенная база NASA. Результаты могут отличаться от DOSBox.");
            return other;
        } catch(const std::runtime_error& retry) {
            throw std::runtime_error(initial+" Повторный расчёт по NASA невозможен. "+retry.what());
        }
    }
    for(auto& p:result.points)if(!p.skipped && !p.shock_input_error)p.catalog=DosPoint::Catalog::bas;
    result.thermodynamic_data={local_bas_kind,std::nullopt,std::nullopt};
    if(result.status=="complete")result.status="partial";
    result.warnings.push_back("Shock. Использована установленная ASTRA.BAS. Полная эквивалентность DOSBox не подтверждена.");
    result.warnings.push_back(bas_phase_warning(catalog.species,result));
    if((cancellation && cancellation->cancelled()) || CalculationBudget::Clock::now()>=checks.deadline ||
       std::all_of(result.points.begin(),result.points.end(),[](const DosPoint& p){return p.shock_input_error || shock_solution(p);}))return result;

    DosResult other;
    try {other=nasa_pass(&result);}
    catch(const CalculationCancelled& e) {
        result.warnings.push_back(std::string("Shock. Проверка по NASA прервана. ")+e.what());
        return result;
    } catch(const std::runtime_error& e) {
        result.warnings.push_back(std::string("Shock. Повторный расчёт по NASA невозможен. ")+e.what());
        return result;
    }
    const std::string fallback="Shock. В ASTRA.BAS решение не найдено. Использована встроенная база NASA. Результаты могут отличаться от DOSBox.";
    if(other.points.size()==result.points.size() && std::all_of(other.points.begin(),other.points.end(),shock_solution)) {
        other.warnings.push_back(fallback);
        return other;
    }
    bool mixed=false;
    for(auto& retry:other.points) {
        auto& p=result.points.at(retry.index);
        if(p.shock_input_error || shock_solution(p))continue;
        if(!shock_solution(retry)) {
            p.warnings.push_back("Shock. Дополнительная проверка по NASA не дала решения. "+shock_retry_failure(retry));
            continue;
        }
        retry.catalog=DosPoint::Catalog::nasa;
        if(other.fixed_species!=result.fixed_species && retry.fixed_species.empty())retry.fixed_species=other.fixed_species;
        retry.warnings.push_back(fallback);
        p=std::move(retry);
        mixed=true;
    }
    if(mixed) {
        result.status="partial";
        result.options.candidates.clear();
        result.thermodynamic_data=thermodynamic_data_provenance(nasa_species());
        result.thermodynamic_data.kind=ion_bas_kind;
        result.condensed_molar_mass_kg.insert(other.condensed_molar_mass_kg.begin(),other.condensed_molar_mass_kg.end());
        for(const auto& message:other.warnings)
            if(std::find(result.warnings.begin(),result.warnings.end(),message)==result.warnings.end())
                result.warnings.push_back("В точках NASA. "+message);
        if(local.ionized)result.warnings.push_back("Shock. В точках с NASA используется электрон NASA9.");
    }
    return result;
}

DosResult execute_dos(const DosJob& job,const DosOptions& requested,const std::vector<Species>& data,
        const CommandSolvers& solvers,std::shared_ptr<CancellationState> cancellation) {
    // Noion removes charged rows before Inbibl/Incomp validates the manual
    // list. Apply verified exclusions first, including on inverse retries.
    std::optional<DosOptions> filtered;
    if(!job.ionized && !requested.candidates.empty() && !job.supplement_exclusions.empty()) {
        filtered=requested;
        auto& names=filtered->candidates;
        names.erase(std::remove_if(names.begin(),names.end(),[&](const std::string& name){
            return std::any_of(job.supplement_exclusions.begin(),job.supplement_exclusions.end(),
                [&](const auto& entry){return entry.first.charge && entry.second==name;});
        }),names.end());
        if(names.empty())throw std::runtime_error("DEL excludes all available candidate species");
    }
    const auto& opts=filtered ? *filtered : requested;
    if(job.shock_catalog) {
        if(!job.shock || !opts.candidates.empty() || &data!=&nasa_species())
            throw std::runtime_error("Shock: conflicting catalog or manual product list");
        return execute_local_shock(job,opts,solvers,cancellation);
    }
    TemperatureChecks checks;
    auto result=execute_dos_pass(job,opts,data,solvers,cancellation,checks);
    suggest_temperature_ranges(result,job,opts,data,solvers,cancellation,checks);
    return result;
}

std::vector<SegmentPointInput> prepare_dos_segment_inputs(const DosJob& submitted,const std::vector<Species>& data,const CalculationBudget* budget) {
    if(budget)budget->checkpoint();
    const auto filtered=skip_missing_gases(submitted,data,budget);
    const auto& job=filtered ? *filtered : submitted;
    if(!job.mixtures.empty())throw std::runtime_error("Сегментный поиск MX1/MX2 пока не поддерживается");
    DosResult resolved;
    const BasFallback bas{nullptr,job.incomp_base ? job.incomp_base->rows : data};
    resolve_dos_species(job,data,resolved,budget,job.incomp_base ? &bas : nullptr);
    // A verified, inactive DEL belongs in the source report only. Check
    // the actual segment catalog, which can differ after a NASA fallback.
    if(!job.inactive_bas_exclusions.empty() || (job.inverse_bas_species && is_nasa_catalog(data)) ||
       (job.incomp_base && job.astra_overlay_database)) {
        auto& names=resolved.excluded_species;
        names.erase(std::remove_if(names.begin(),names.end(),[&](const auto& name){
            return std::none_of(data.begin(),data.end(),[&](const auto& row){return row.name==name;});
        }),names.end());
    }
    const auto excluded=expanded_exclusions(resolved);
    const auto layout=dos_point_layout(job);
    std::vector<SegmentPointInput> inputs;inputs.reserve(layout.count);
    for(std::size_t i=0;i<layout.count;++i) {
        if(budget)budget->checkpoint();
        const auto p=dos_prepare_point(job,layout,i);
        SegmentPointInput input;input.index=i;input.mode=job.uv?SegmentMode::uv:job.ps?SegmentMode::ps:job.vs?SegmentMode::vs:SegmentMode::hp;
        input.allow_negligible_traces=ordinary_or_fuel_equilibrium(job);
        input.allow_fixed_condensate_volume=volume_with_fixed_condensate(job);
        input.ionized=job.ionized;input.fixed_species=resolved.fixed_species;input.excluded_species=excluded;
        for(const auto& fixed:input.fixed_species) {
            const auto group=resolved.condensed_phases.find(fixed.first);
            if(group!=resolved.condensed_phases.end())input.fixed_condensates.insert(*group);
        }
        input.ionized_overlay=job.ionized && job.astra_overlay_database;
        input.allow_condensed_entropy=(job.ps || job.vs) && ordinary_or_fuel_equilibrium(job);
        input.input_error=p.error;
        if(!job.hp && !job.uv && !job.ps && !job.vs) {
            if(!input.input_error.empty())input.input_error+="; ";
            input.input_error+="Segmented search supports only P,I, V,U, P,S and V,S";
        }
        if(p.elements) {
            input.element_moles=*p.elements;
            try {
                const auto inventory=dos_fixed_inventory(*p.elements,resolved.fixed_species,data);
                input.element_moles=inventory.total;
                if(inventory.specified()) {
                    input.ionized=job.ionized && fixed_charge_present(job);
                    input.ionized_overlay=input.ionized && job.astra_overlay_database;
                    if(job.ps)input.allow_condensed_entropy=true;
                }
            }
            catch(const std::exception& e){if(input.input_error.empty())input.input_error=e.what();}
        }
        // If a mixture failed before applying its axes, retain the original
        // coordinate values independently of the unavailable derived mixture.
        double pressure=p.p,temperature=p.t,enthalpy=p.h,volume=p.v,internal=p.u,entropy=p.s;
        if(!p.error.empty()) {
            const auto axis=[&](const std::string& name,double value) {
                if(name=="P")pressure=value;else if(name=="T")temperature=value;else if(name=="I")enthalpy=value;else if(name=="V")volume=value;else if(name=="U")internal=value;else if(name=="S")entropy=value;
            };
            axis(layout.fuel_thermal?job.fuel_thermal_axis:job.axis,p.first);
            if(layout.two_axes)axis(job.axis2,p.second);
        }
        input.pressure_Pa=pressure*1e6;input.volume_m3=volume;
        input.target_energy_J=(job.uv?internal:enthalpy)*1000;
        if(job.ps || job.vs)input.target_entropy_J_per_K=entropy*1000;
        if(job.tv || job.uv || job.vs)input.coordinates.push_back({"V",volume});else input.coordinates.push_back({"P",pressure});
        if(job.hp)input.coordinates.push_back({"I",enthalpy});else if(job.uv)input.coordinates.push_back({"U",internal});else if(job.ps || job.vs)input.coordinates.push_back({"S",entropy});else input.coordinates.push_back({"T",temperature});
        if(!job.composition_points.empty()) {
            const auto& cp=job.composition_points[p.composition_index];
            for(std::size_t n=0;n<cp.variables.size();++n)if(cp.variables[n])input.coordinates.push_back({"N"+std::to_string(n),*cp.variables[n]});
        }
        if(!job.fuel_points.empty())input.coordinates.push_back({"ALPHA",job.fuel_points[p.fuel_index].alpha});
        inputs.push_back(std::move(input));
    }
    return inputs;
}
// Composition energy metadata must follow an explicitly varying I/U axis.
static std::optional<double> composition_energy_at_point(const DosResult& r,const DosPoint& p,const DosCompositionPoint& cp) {
    if(!cp.energy_kJ_kg)return std::nullopt;
    const auto energy_axis=[&](const std::string& axis) {return (r.job.hp && axis=="I") || (r.job.uv && axis=="U");};
    if(p.value && energy_axis(r.job.axis))return *p.value;
    if(p.value2 && energy_axis(r.job.axis2))return *p.value2;
    return cp.energy_kJ_kg;
}
namespace {
const char* empirical_inverse_status(EmpiricalMXInverseProbeStatus status) {
    switch(status) {
    case EmpiricalMXInverseProbeStatus::unstarted:return "unstarted";
    case EmpiricalMXInverseProbeStatus::started:return "started";
    case EmpiricalMXInverseProbeStatus::ok:return "ok";
    case EmpiricalMXInverseProbeStatus::unavailable:return "unavailable";
    case EmpiricalMXInverseProbeStatus::fatal:return "fatal";
    case EmpiricalMXInverseProbeStatus::cancelled:return "cancelled";
    case EmpiricalMXInverseProbeStatus::deadline:return "deadline";
    }
    return "unknown";
}
std::string empirical_inverse_trace_json(const DosPoint& p) {
    const auto& trace=*p.empirical_mx_inverse_trace;
    std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(12);
    const auto pair=[&](const std::array<double,2>& x){o<<'['<<x[0]<<','<<x[1]<<']';};
    const auto probe=[&](const EmpiricalMXInverseProbe& x){
        o<<"{\"temperature_K\":"<<x.temperature_K<<",\"status\":"<<q(empirical_inverse_status(x.status))<<",\"residual\":";
        if(x.residual)o<<*x.residual;else o<<"null";
        o<<",\"reason\":"<<q(x.reason.data())<<",\"reason_truncated\":"<<(x.reason_truncated?"true":"false")<<'}';
    };
    o<<"{\"requested_temperature_K\":";pair(trace.requested_temperature_K);
    o<<",\"searched_temperature_K\":";pair(trace.searched_temperature_K);
    o<<",\"error\":"<<q(p.error)<<",\"probes\":[";
    for(size_t i=0;i<trace.probes.size();++i){if(i)o<<',';probe(trace.probes[i]);}
    o<<"],\"refinement_count\":"<<trace.refinement_count<<",\"last_refinement\":";probe(trace.refinement);
    if(p.empirical_mx_inverse){const auto& r=*p.empirical_mx_inverse;
        o<<",\"target\":"<<r.target<<",\"residual\":"<<r.residual<<",\"scale\":"<<r.scale<<",\"property\":"
         <<q(r.property==EmpiricalMXInverseProperty::enthalpy?"enthalpy_J_per_kg":r.property==EmpiricalMXInverseProperty::internal_energy?"internal_energy_J_per_kg":"entropy_J_per_kg_K")
         <<",\"final_interval_or_approximate_point_K\":";pair(r.final_bracket_K);
    }
    o<<'}';return o.str();
}
std::string empirical_mx_json(const EmpiricalMXResult& r,unsigned group_id) {
    std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)
      <<"{\"model\":\"experimental-binary-mx\",\"temperature_K\":"<<r.temperature_K
      <<",\"pressure_Pa\":"<<r.pressure_Pa<<",\"gas_volume_m3\":"<<r.gas_volume_m3
      <<",\"volume_model\":\"gas_only_condensed_volume_ignored\",\"gas_only\":"<<(r.gas_only?"true":"false")<<",\"fixed_point_residual\":";
    if(r.fixed_point_residual)o<<*r.fixed_point_residual;else o<<"null";
    const auto pair=[&](const std::optional<std::array<double,2>>& x) {if(x)o<<'['<<(*x)[0]<<','<<(*x)[1]<<']';else o<<"null";};
    o<<",\"eos_residual_relative\":"<<r.eos_residual_relative<<",\"correction_J_mol\":";pair(r.correction_J_mol);
    o<<",\"activity_fixed_point_residual_RT\":";pair(r.activity_fixed_point_residual_RT);
    o<<",\"correction_residual_J_mol\":";pair(r.correction_residual_J_mol);o<<",\"candidate_brackets\":[";
    for(size_t i=0;i<r.candidate_brackets.size();++i){if(i)o<<',';o<<'['<<r.candidate_brackets[i][0]<<','<<r.candidate_brackets[i][1]<<']';}
    o<<"],\"composition_evaluations\":"<<r.composition_evaluations<<",\"sampled_composition_bounds\":";
    pair(r.sampled_composition_bounds);o<<",\"unavailable_composition_probes\":"<<r.unavailable_composition_probes;
    if(r.estimated_hs) {
        const double u=r.estimated_hs->enthalpy_J-r.pressure_Pa*r.gas_volume_m3;
        if(!std::isfinite(u))throw std::runtime_error("Empirical MX internal energy estimate is not representable");
        o<<",\"estimated_properties\":{\"kind\":\"experimental\",\"enthalpy_J_per_kg\":"<<r.estimated_hs->enthalpy_J
         <<",\"entropy_J_per_kg_K\":"<<r.estimated_hs->entropy_J_per_K<<",\"internal_energy_J_per_kg\":"<<u<<'}';
    } else o<<",\"estimated_hs_unavailable_reason\":"<<q(r.estimated_hs_unavailable_reason);
    o<<",\"element_residuals_mol\":{";
    bool first=true;for(size_t i=0;i<element_count;++i)if(r.element_residuals_mol[i]!=0) {if(!first)o<<',';first=false;o<<q(std::string(element_symbols[i]))<<':'<<r.element_residuals_mol[i];}
    o<<"},\"species\":[";
    for(size_t i=0;i<r.amounts.size();++i){if(i)o<<',';const auto& a=r.amounts[i];o<<"{\"name\":"<<q(a.name)<<",\"amount_mol\":"<<a.moles<<",\"phase\":"<<q(a.condensed?"condensed":"gas");if(r.phase_indices.at(i)==1)o<<",\"solution_group\":"<<q("MX"+std::to_string(group_id));o<<'}';}
    o<<"],\"warnings\":[";for(size_t i=0;i<r.warnings.size();++i){if(i)o<<',';o<<q(r.warnings[i]);}o<<"]}";return o.str();
}
std::string dos_shock_json(const ShockResult& s,bool include_state=true) {
    std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)<<'{';
    if(include_state)o<<"\"tp_result\":"<<json(s.tp_result);
    else o<<"\"temperature_K\":"<<s.tp_result.temperature_K;
    o<<",\"internal_energy_J_kg\":"<<s.internal_energy_J_kg
      <<",\"hugoniot_residual_J_kg\":"<<s.hugoniot_residual_J_kg<<",\"energy_scale_J_kg\":"<<s.energy_scale_J_kg;
    if(s.expansion)o<<",\"expansion\":true";
    else o<<",\"particle_velocity_jump_m_s\":"<<s.particle_velocity_jump_m_s<<",\"shock_speed_relative_to_upstream_m_s\":"<<s.shock_speed_m_s;
    o<<(s.used_condensate_only_probe?",\"used_condensate_only_probe\":true":"")
      <<",\"temperature_bracket_K\":["<<s.temperature_bracket_K[0]<<','<<s.temperature_bracket_K[1]<<"],\"iterations\":"<<s.iterations<<",\"warnings\":[";
    for(size_t i=0;i<s.warnings.size();++i){if(i)o<<',';o<<q(s.warnings[i]);}o<<"]}";return o.str();
}
std::string dos_shock_velocity_json(const ShockVelocityResult& s) {
    std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)
      <<"{\"target_particle_velocity_jump_m_s\":"<<s.target_velocity_jump_m_s
      <<",\"velocity_residual_m_s\":"<<s.velocity_residual_m_s
      <<",\"requested_pressure_bracket_Pa\":["<<s.requested_pressure_bracket_Pa[0]<<','<<s.requested_pressure_bracket_Pa[1]
      <<"],\"final_pressure_bracket_Pa\":["<<s.final_pressure_bracket_Pa[0]<<','<<s.final_pressure_bracket_Pa[1]
      <<"],\"iterations\":"<<s.iterations;
    if(s.scanned_pressure_range_Pa)o<<",\"scanned_pressure_range_Pa\":["<<(*s.scanned_pressure_range_Pa)[0]<<','<<(*s.scanned_pressure_range_Pa)[1]<<']';
    o<<",\"warnings\":[";
    for(size_t i=0;i<s.warnings.size();++i){if(i)o<<',';o<<q(s.warnings[i]);}o<<"]}";return o.str();
}
static const char* shock_trace_status(ShockPressureStatus s) {
    switch(s) {
    case ShockPressureStatus::started:return "started";
    case ShockPressureStatus::ok:return "ok";
    case ShockPressureStatus::unbracketed:return "unbracketed";
    case ShockPressureStatus::velocity_unbracketed:return "velocity_unbracketed";
    case ShockPressureStatus::expansion:return "expansion";
    case ShockPressureStatus::fatal:return "fatal";
    case ShockPressureStatus::cancelled:return "cancelled";
    case ShockPressureStatus::deadline:return "deadline";
    }
    return "unknown";
}
static const char* shock_segment_status(ShockSegmentStatus status) {
    switch(status) {
    case ShockSegmentStatus::found:return "found";
    case ShockSegmentStatus::sampled_unbracketed:return "sampled_unbracketed";
    case ShockSegmentStatus::velocity_unbracketed:return "velocity_unbracketed";
    case ShockSegmentStatus::failed:return "failed";
    case ShockSegmentStatus::unsearched:return "unsearched";
    }
    return "unknown";
}
static const char* shock_segment_description(ShockSegmentStatus status,bool bounded_catalog_ws) {
    switch(status) {
    case ShockSegmentStatus::found:return "найдено";
    case ShockSegmentStatus::sampled_unbracketed:
        if(bounded_catalog_ws)return "для проверенных давлений не найден интервал решения по энергии";
        return "на 33 пробах корень энергии не ограничен; между пробами не исследовано";
    case ShockSegmentStatus::velocity_unbracketed:
        if(bounded_catalog_ws)return "не найдена пара давлений, охватывающая заданный перепад скорости. Между пробами возможны другие решения";
        return "на 33 пробах не найдена пара давлений, охватывающая заданный перепад скорости. Между пробами поиск не проводился";
    case ShockSegmentStatus::failed:return "ошибка";
    case ShockSegmentStatus::unsearched:return "не проверен";
    }
    return "неизвестный статус";
}
static const char* shock_trace_stage(ShockPressureStage s) {
    switch(s){case ShockPressureStage::scan:return "scan";case ShockPressureStage::endpoint:return "endpoint";case ShockPressureStage::refinement:return "refinement";}return "unknown";
}
static std::string shock_pressure_trace_json(const ShockPressureTrace& trace) {
    std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17);
    o<<"{\"status\":"<<q(shock_trace_status(trace.status))<<",\"error\":"<<q(trace.error.data())<<",\"error_truncated\":"<<(trace.error_truncated?"true":"false")<<",\"interrupted\":"<<(trace.interrupted?"true":"false")<<",\"dropped\":"<<trace.dropped<<",\"probes\":[";
    for(size_t i=0;i<trace.count && i<trace.probes.size();++i){const auto& p=trace.probes[i];if(i)o<<',';o<<"{\"pressure_Pa\":";if(std::isfinite(p.pressure_Pa))o<<p.pressure_Pa;else o<<"null";o<<",\"stage\":"<<q(shock_trace_stage(p.stage))<<",\"status\":"<<q(shock_trace_status(p.status))<<",\"error\":"<<q(p.error.data())<<",\"error_truncated\":"<<(p.error_truncated?"true":"false")<<'}';}
    return o.str()+"]}";
}
static void print_shock_pressure_trace(std::ostream& o,const ShockPressureTrace& t) {
    o<<"Диагностика WS: "<<shock_trace_status(t.status)<<"; проб="<<t.count<<"; пропущено="<<t.dropped;
    if(t.error[0])o<<"; причина="<<t.error.data();if(t.error_truncated)o<<" [усечено]";o<<'\n';
    for(size_t i=0;i<t.count && i<t.probes.size();++i){const auto& p=t.probes[i];o<<"  P="<<p.pressure_Pa<<" Па; "<<shock_trace_stage(p.stage)<<"; "<<shock_trace_status(p.status);if(p.error[0])o<<"; "<<p.error.data();if(p.error_truncated)o<<" [усечено]";o<<'\n';}
}
std::string dos_shock_segments_json(const ShockSegmentSearch& s) {
    std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17);
    o<<"{\"complete\":false,\"interrupted\":"<<(s.interrupted?"true":"false")<<",\"stop_reason\":"<<q(s.stop_reason);
    if(!s.initial_error.empty())o<<",\"initial_error\":"<<q(s.initial_error);
    if(s.plan) {
        const auto& p=*s.plan;
        const auto names=[&](const std::vector<std::string>& values){o<<'[';for(size_t i=0;i<values.size();++i){if(i)o<<',';o<<q(values[i]);}o<<']';};
        o<<",\"range_K\":["<<p.minimum_K<<','<<p.maximum_K<<"],\"unchecked_boundaries_K\":[";
        for(size_t i=0;i<p.boundaries.size();++i){if(i)o<<',';o<<p.boundaries[i].temperature_K;}o<<"],\"attempted_order\":[";
        for(size_t i=0;i<s.attempted_order.size();++i){if(i)o<<',';o<<s.attempted_order[i];}o<<"],\"segments\":[";
        for(size_t i=0;i<p.segments.size();++i) {
            if(i)o<<',';const auto& segment=p.segments[i];const auto& a=s.attempts.at(i);
            o<<"{\"range_K\":["<<segment.lower_K<<','<<segment.upper_K<<"],\"status\":"<<q(shock_segment_status(a.status))<<",\"candidates\":";
            names(a.candidates);o<<",\"unavailable\":";names(a.unavailable);o<<",\"omitted_condensed\":";names(a.omitted_condensed);o<<",\"error\":"<<q(a.error);
            o<<",\"pressure_trace_omitted\":"<<(a.pressure_trace_omitted?"true":"false");if(a.pressure_trace)o<<",\"pressure_trace\":"<<shock_pressure_trace_json(*a.pressure_trace);
            if(a.expansion_edges)o<<",\"expansion_edges\":"<<a.expansion_edges;
            if(a.status==ShockSegmentStatus::found && a.result)o<<",\"result\":"<<dos_shock_json(a.result->state)<<",\"shock_velocity\":"<<dos_shock_velocity_json(*a.result);
            o<<'}';
        }
        o<<']';
    }
    return o.str()+'}';
}
static std::string local_ps_trace_json(const std::array<double,2>& requested,
        const std::optional<std::array<double,2>>& local,const std::vector<PurePSLocalProbe>& probes) {
    std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17);
    o<<"{\"requested_temperature_K\":["<<requested[0]<<','<<requested[1]<<']';
    if(local)o<<",\"local_temperature_K\":["<<(*local)[0]<<','<<(*local)[1]<<']';
    o<<",\"probes\":[";
    for(size_t i=0;i<probes.size();++i) {if(i)o<<',';const auto& p=probes[i];
        o<<"{\"temperature_K\":"<<p.temperature_K<<",\"successful\":"<<(p.successful?"true":"false")
         <<",\"error\":"<<q(p.error.substr(0,512))
         <<",\"solver\":"<<q(p.solver.substr(0,512))
         <<",\"primary_error\":"<<q(p.primary_error.substr(0,512));
        if(p.entropy_residual_J_per_K)o<<",\"entropy_residual_J_per_K\":"<<*p.entropy_residual_J_per_K;
        o<<",\"active_condensed_phases\":[";
        for(size_t j=0;j<p.active_condensed_phases.size();++j){if(j)o<<',';o<<q(p.active_condensed_phases[j]);}
        o<<"]}";
    }
    o<<"],\"warning\":"<<q("Only sampled local brackets were checked; other roots and states between samples remain unverified.")<<'}';return o.str();
}
static const char* throat_stage(ThroatProbeStage s) {
    switch(s){case ThroatProbeStage::scan:return "scan";case ThroatProbeStage::refine:return "refine";case ThroatProbeStage::center:return "center";case ThroatProbeStage::derivative:return "derivative";}return "unknown";
}
static const char* throat_status(ThroatProbeStatus s) {
    switch(s){case ThroatProbeStatus::started:return "started";case ThroatProbeStatus::ok:return "ok";case ThroatProbeStatus::recoverable:return "recoverable";case ThroatProbeStatus::fatal:return "fatal";case ThroatProbeStatus::cancelled:return "cancelled";case ThroatProbeStatus::deadline:return "deadline";}return "unknown";
}
static const char* temperature_status(LocalProbeStatus s) {
    switch(s){case LocalProbeStatus::unstarted:return "unstarted";case LocalProbeStatus::started:return "started";case LocalProbeStatus::ok:return "ok";case LocalProbeStatus::error:return "error";case LocalProbeStatus::cancelled:return "cancelled";}return "unknown";
}
static const char* temperature_solver(LocalProbeSolver s) {
    switch(s){case LocalProbeSolver::unknown:return "unknown";case LocalProbeSolver::ideal:return "ideal";case LocalProbeSolver::ordinary:return "ordinary";}return "unknown";
}
static void finite_json(std::ostream& out,double x){if(std::isfinite(x))out<<x;else out<<"null";}
static std::string throat_trace_json(const DosPoint& p) {
    std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)<<"{\"condition_index\":"<<*p.nozzle_throat_trace_condition<<",\"omitted\":"<<(p.nozzle_throat_trace_omitted?"true":"false");
    if(const auto& trace=p.nozzle_throat_trace){
        o<<",\"dropped_pressure_probes\":"<<trace->dropped<<",\"interrupted\":"<<(trace->interrupted?"true":"false");
        if(trace->interrupted)o<<",\"interruption_reason\":"<<q(trace->interruption_reason==CalculationCancelled::Reason::deadline?"deadline":"cancelled");
        o<<",\"pressure_probes\":[";
        for(size_t i=0;i<trace->count;++i){if(i)o<<',';const auto& a=trace->probes[i];const auto& l=trace->local_ps[i];
            o<<"{\"pressure_Pa\":";finite_json(o,a.pressure_Pa);o<<",\"stage\":"<<q(throat_stage(a.stage))<<",\"status\":"<<q(throat_status(a.status))<<",\"error\":"<<q(a.error.data())<<",\"error_truncated\":"<<(a.error_truncated?"true":"false");
            if(l.entered){o<<",\"local_ps\":{\"requested_temperature_K\":[";finite_json(o,l.requested_temperature_K[0]);o<<',';finite_json(o,l.requested_temperature_K[1]);o<<"],\"full_error\":"<<q(l.full_error.data())<<",\"truncated_strings\":"<<l.truncated_strings<<",\"inverse_started\":"<<(l.inverse_started?"true":"false")<<",\"inverse_completed\":"<<(l.inverse_completed?"true":"false");
                if(l.bracket_found){o<<",\"bracket_K\":[";finite_json(o,l.bracket_K[0]);o<<',';finite_json(o,l.bracket_K[1]);o<<"],\"bracket_phases\":[";for(size_t side=0;side<2;++side){if(side)o<<',';o<<"{\"names\":[";for(size_t j=0;j<l.phase_count[side] && j<l.bracket_phases[side].size();++j){if(j)o<<',';o<<q(l.bracket_phases[side][j].data());}o<<"],\"dropped\":"<<l.phases_dropped[side]<<'}';}o<<']';}
                o<<",\"temperature_probes\":[";for(size_t j=0;j<l.probes.size();++j){if(j)o<<',';const auto& t=l.probes[j];o<<"{\"status\":"<<q(temperature_status(t.status))<<",\"solver\":"<<q(temperature_solver(t.solver));if(t.status!=LocalProbeStatus::unstarted){o<<",\"temperature_K\":";finite_json(o,t.temperature_K);}if(t.has_residual){o<<",\"entropy_residual_J_per_K\":";finite_json(o,t.entropy_residual_J_per_K);}o<<",\"primary_error\":"<<q(t.primary_error.data())<<",\"error\":"<<q(t.error.data())<<'}';}o<<"]}";
            }o<<'}';
        }o<<']';
    }o<<'}';return o.str();
}
static std::string local_ps_failure_json(const std::exception_ptr& failure) {
    try {std::rethrow_exception(failure);}
    catch(const PurePSLocalFailure& e) {
        std::string cause;
        try {std::rethrow_if_nested(e);} catch(const std::exception& nested) {cause=nested.what();} catch(...) {cause="Non-standard nested exception";}
        auto trace=local_ps_trace_json(e.requested_temperature_K,{},e.probes);
        trace.pop_back();return trace+",\"reason\":"+q(std::string(e.what()).substr(0,512))+",\"nested_cause\":"+q(cause.substr(0,512))+"}";
    }
    catch(const NozzlePostLocalFailure& e) {
        std::string cause;
        try {std::rethrow_if_nested(e);} catch(const std::exception& nested) {cause=nested.what();} catch(...) {cause="Non-standard nested exception";}
        auto trace=local_ps_trace_json(e.trace.requested_temperature_K,e.trace.local_temperature_K,e.trace.probes);
        trace.pop_back();return trace+",\"reason\":"+q(std::string(e.what()).substr(0,512))+",\"nested_cause\":"+q(cause.substr(0,512))+"}";
    }
    catch(...) {throw std::runtime_error("Invalid local P,S failure record");}
}
static void print_local_ps_trace(std::ostream& o,const std::array<double,2>& requested,
        const std::optional<std::array<double,2>>& local,const std::vector<PurePSLocalProbe>& probes) {
    o<<"Локальный P,S: исходный диапазон "<<requested[0]<<"–"<<requested[1]<<" K";
    if(local)o<<"; выбранный "<<(*local)[0]<<"–"<<(*local)[1]<<" K";
    o<<". Другие корни и состояния между пробами не проверены.\n";
    for(const auto& p:probes) {
        o<<"  T="<<p.temperature_K<<" K: "<<(p.successful?"рассчитано":"ошибка");
        if(p.entropy_residual_J_per_K)o<<"; невязка S="<<*p.entropy_residual_J_per_K<<" Дж/(кг K)";
        if(!p.error.empty())o<<"; "<<p.error.substr(0,512);
        o<<"; решатель: "<<(p.solver.empty()?"не определён":p.solver.substr(0,512));
        if(!p.primary_error.empty())o<<"; ошибка основного решателя: "<<p.primary_error.substr(0,512);
        o<<"; конденсат: ";for(const auto& phase:p.active_condensed_phases)o<<phase<<' ';o<<'\n';
    }
}
std::string dos_nozzle_json(const std::vector<DosNozzleSection>& sections,const std::optional<DosFreezeTemperatureInfo>& info) {
    std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)<<"{\"sections\":[";
    for(size_t i=0;i<sections.size();++i) {
        if(i)o<<',';const auto& section=sections[i];const auto& s=section.state;
        const auto write_tfr_detail=[&]() {
            if(section.tfr_critical)o<<",\"critical\":true";
            if(section.reference_enthalpy_J)o<<",\"reference_enthalpy_J\":"<<*section.reference_enthalpy_J;
            if(section.tfr_critical && section.throat_pressure_bracket_Pa)o<<",\"local_pressure_bracket_Pa\":["<<(*section.throat_pressure_bracket_Pa)[0]<<','<<(*section.throat_pressure_bracket_Pa)[1]<<']';
            if(section.tfr_critical_detail) {const auto& d=*section.tfr_critical_detail;
                if(d.requested_area_ratio && d.actual_area_ratio) {o<<",\"area_ratio\":{\"requested\":"<<*d.requested_area_ratio<<",\"actual\":"<<*d.actual_area_ratio<<",\"relative_residual\":"<<(*d.actual_area_ratio / *d.requested_area_ratio-1);
                    if(d.pressure_bracket_Pa)o<<",\"pressure_bracket_Pa\":["<<(*d.pressure_bracket_Pa)[0]<<','<<(*d.pressure_bracket_Pa)[1]<<']';o<<'}';}
            }
        };
        if(section.frozen_result) {
            const auto& f=*section.frozen_result;const auto& x=f.exit;
            o<<"{\"model\":\"frozen\",\"exit_state\":{\"temperature_K\":"<<x.temperature_K<<",\"pressure_Pa\":"<<x.pressure_Pa
             <<",\"enthalpy_J\":"<<x.enthalpy_J<<",\"entropy_J_per_K\":"<<x.entropy_J_per_K<<",\"ideal_gas_volume_m3\":"<<x.ideal_gas_volume_m3<<",\"species\":[";
            for(size_t j=0;j<x.amounts.size();++j){if(j)o<<',';const auto& a=x.amounts[j];o<<"{\"name\":"<<q(a.name)<<",\"amount_mol\":"<<a.moles<<",\"charge\":"<<a.charge<<",\"phase\":"<<q(a.condensed?"condensed":"gas")<<'}';}
            o<<"]},\"entropy_residual_J_per_K\":"<<f.entropy_residual_J_per_K<<",\"velocity_m_s\":"<<f.velocity_m_s
             <<",\"mass_flux_kg_m2_s\":"<<f.mass_flux_kg_m2_s<<",\"specific_area_m2_s_kg\":"<<f.specific_area_m2_s_kg
             <<",\"vacuum_velocity_m_s\":"<<f.vacuum_velocity_m_s<<",\"vacuum_isp_s\":"<<f.vacuum_isp_s
             <<",\"temperature_bracket_K\":["<<f.temperature_bracket_K[0]<<','<<f.temperature_bracket_K[1]<<']';
            write_tfr_detail();
            if(section.frozen_throat_detail) {const auto& d=*section.frozen_throat_detail;
                if(d.requested_area_ratio && d.actual_area_ratio) {o<<",\"area_ratio\":{\"requested\":"<<*d.requested_area_ratio<<",\"actual\":"<<*d.actual_area_ratio<<",\"relative_residual\":"<<(*d.actual_area_ratio / *d.requested_area_ratio-1);
                    if(d.pressure_bracket_Pa)o<<",\"pressure_bracket_Pa\":["<<(*d.pressure_bracket_Pa)[0]<<','<<(*d.pressure_bracket_Pa)[1]<<']';o<<'}';}
            }
            o<<",\"warnings\":[";bool first=true;
            for(const auto& w:f.warnings){if(!first)o<<',';first=false;o<<q(w);}
            if(section.frozen_throat_detail)for(const auto& w:section.frozen_throat_detail->warnings){if(!first)o<<',';first=false;o<<q(w);}
            if(section.tfr_critical_detail)for(const auto& w:section.tfr_critical_detail->warnings){if(!first)o<<',';first=false;o<<q(w);}o<<"]}";continue;
        }
        o<<"{\"exit_state\":"<<json(s.exit.tp_result)<<",\"entropy_residual_J_per_K\":"<<s.exit.entropy_residual_J_per_K
         <<",\"velocity_m_s\":"<<s.velocity_m_s<<",\"mass_flux_kg_m2_s\":"<<s.mass_flux_kg_m2_s
         <<",\"specific_area_m2_s_kg\":"<<s.specific_area_m2_s_kg<<",\"vacuum_velocity_m_s\":"<<s.vacuum_velocity_m_s
         <<",\"vacuum_isp_s\":"<<s.vacuum_isp_s;
        if(s.pure_ps_local)o<<",\"pure_ps_local\":"<<local_ps_trace_json(s.pure_ps_local->requested_temperature_K,s.pure_ps_local->local_temperature_K,s.pure_ps_local->probes);
        if((section.sound_speed_m_s || section.sound_limits) && !section.tfr_critical)
            o<<",\"critical\":true,\"local_pressure_bracket_Pa\":["<<(*section.throat_pressure_bracket_Pa)[0]<<','<<(*section.throat_pressure_bracket_Pa)[1]<<']';
        if(section.sound_limits)
            o<<",\"sound_speed_lower_pressure_m_s\":"<<section.sound_limits->lower_pressure_m_s
             <<",\"sound_speed_higher_pressure_m_s\":"<<section.sound_limits->higher_pressure_m_s;
        else if(section.sound_speed_m_s)o<<",\"sound_speed_m_s\":"<<*section.sound_speed_m_s;
        write_tfr_detail();
        if(section.area_result) {const auto& a=*section.area_result;
            o<<",\"area_ratio\":{\"requested\":"<<a.requested_area_ratio<<",\"actual\":"<<a.actual_area_ratio
             <<",\"relative_residual\":"<<a.relative_residual<<",\"pressure_bracket_Pa\":["<<a.pressure_bracket_Pa[0]<<','<<a.pressure_bracket_Pa[1]
             <<"],\"successful_scan_range_Pa\":["<<a.successful_scan_range_Pa[0]<<','<<a.successful_scan_range_Pa[1]<<"],\"iterations\":"<<a.iterations<<'}';}
        o<<",\"warnings\":[";
        bool first=true;for(const auto& w:s.warnings){if(!first)o<<',';first=false;o<<q(w);}
        for(const auto& w:section.warnings){if(!first)o<<',';first=false;o<<q(w);}
        if(section.area_result)for(const auto& w:section.area_result->warnings){if(!first)o<<',';first=false;o<<q(w);}
        if(section.tfr_critical_detail)for(const auto& w:section.tfr_critical_detail->warnings){if(!first)o<<',';first=false;o<<q(w);}o<<"]}";
    }
    o<<']';
    if(info) {
        o<<",\"freeze_temperature\":{\"pressure_Pa\":";
        if(info->pressure_Pa)o<<*info->pressure_Pa;else o<<"null";
        o<<",\"temperature_K\":";if(info->temperature_K)o<<*info->temperature_K;else o<<"null";
        o<<",\"entropy_residual_J_per_K\":";if(info->entropy_residual_J_per_K)o<<*info->entropy_residual_J_per_K;else o<<"null";
        if(info->pressure_bracket_Pa)o<<",\"pressure_bracket_Pa\":["<<(*info->pressure_bracket_Pa)[0]<<','<<(*info->pressure_bracket_Pa)[1]<<']';
        o<<",\"warnings\":[";for(size_t i=0;i<info->warnings.size();++i){if(i)o<<',';o<<q(info->warnings[i]);}o<<"]}";
    }
    o<<'}';return o.str();
}
}
namespace {
struct InitialDensity {
    std::optional<double> value;
    const char* status;
    std::optional<double> formula_component_density{};
};
template<class Components>
InitialDensity density_from_components(const Components& components, std::optional<double> input_percent_sum) {
    if(components.empty())return {{},"not_applicable"};
    double minimum=(std::numeric_limits<double>::max)(), maximum=0;
    for(const auto& c:components) {
        // A missing density on a zero-mass portion also counts as
        // incomplete. The reported zero must never enter the mean.
        if(!c.density || *c.density==0)return {0.0,"incomplete"};
        if(!std::isfinite(*c.density) || *c.density<0 || !std::isfinite(c.normalized_percent) || c.normalized_percent<0)
            return {{},"unrepresentable"};
        if(c.normalized_percent>0) {
            minimum=(std::min)(minimum,*c.density);
            maximum=(std::max)(maximum,*c.density);
        }
    }
    double sum=0;
    for(const auto& c:components) if(c.normalized_percent>0) {
        const double fraction=input_percent_sum ? c.original_percent / *input_percent_sum : c.normalized_percent/100;
        const double ratio=minimum / *c.density;
        const double term=fraction*ratio;
        // A vanishingly small contribution may underflow without making the
        // harmonic mean unrepresentable; the minimum-density term remains.
        if(fraction<=0 || !std::isfinite(term))return {{},"unrepresentable"};
        sum+=term;
    }
    if(!(sum>0) || !std::isfinite(sum))return {{},"unrepresentable"};
    // The harmonic mean is bounded by the positive-weight densities.
    // Rounding their fractions can otherwise overflow at DBL_MAX.
    if(sum<=minimum/maximum)return {maximum,"available"};
    return {(std::max)(minimum,minimum/sum),"available"};
}
InitialDensity initial_density(const DosJob& job, const DosPoint& point) {
    if (!job.fuel_points.empty()) {
        const double ratio=job.fuel_points.at(point.fuel_index).oxidizer_fuel_ratio;
        std::array<DosComponent,2> parts{};
        parts[0].density=job.fuel->density;
        parts[1].density=job.oxidizer->density;
        parts[0].normalized_percent=100/(1+ratio);
        parts[1].normalized_percent=100*(ratio/(1+ratio));
        return density_from_components(parts,std::nullopt);
    }
    if (!job.composition_points.empty()) {
        const auto& cp = job.composition_points.at(job.composition_points.size() == 1 ? 0 : point.composition_index);
        if (!cp.elements) return {{},"invalid_composition"};
        return density_from_components(cp.components, std::nullopt);
    }
    if (job.mixed_element_moles && std::any_of(job.mixed_element_moles->begin(), job.mixed_element_moles->end(),
                                               [](double n) { return n > 0; })) {
        const auto density = density_from_components(job.components, job.percentage_sum);
        return {{},"incomplete",density.value};
    }
    return density_from_components(job.components, std::nullopt);
}
}
namespace {
void write_astra_json(std::ostream& o, const std::vector<AstraIntervalInfo>& intervals,
                      const std::optional<AstraIntervalInfo>& overlay, const std::vector<AstraOverlayEntry>& overlays) {
    if (!intervals.empty()) {
        o << ",\"astra_intervals\":[";
        for (size_t i = 0; i < intervals.size(); ++i) {
            if (i) o << ',';
            const auto& a = intervals[i];
            o << "{\"species\":" << q(a.species) << ",\"minimum_K\":" << a.minimum_K
              << ",\"maximum_K\":" << a.maximum_K << ",\"active\":" << (a.active ? "true" : "false");
            if (a.extrapolated_to_K) o << ",\"extrapolated_to_K\":" << *a.extrapolated_to_K;
            o << '}';
        }
        o << ']';
    }
    if(overlay) {
        const auto& a=*overlay;
        o<<",\"astra_overlay\":{\"species\":"<<q(a.species)<<",\"minimum_K\":"<<a.minimum_K
         <<",\"maximum_K\":"<<a.maximum_K<<",\"active\":"<<(a.active?"true":"false")
         <<",\"source_standard_pressure_Pa\":101325,\"user_data_verified\":false}";
    }
    if(!overlays.empty()) {
        o<<",\"astra_overlays\":[";
        for(size_t i=0;i<overlays.size();++i) {
            if(i)o<<',';
            const auto& a=overlays[i];
            o<<"{\"species\":"<<q(a.species)<<",\"canonical_species\":"<<q(a.canonical_species)
             <<",\"minimum_K\":"<<a.minimum_K<<",\"maximum_K\":"<<a.maximum_K
             <<",\"active\":"<<(a.active?"true":"false")
             <<",\"kind\":"<<q(a.kind)
             <<",\"source_standard_pressure_Pa\":101325,\"user_data_verified\":false}";
        }
        o<<']';
    }
}
void write_astra_report(std::ostream& o, const std::vector<AstraIntervalInfo>& intervals,
                      const std::optional<AstraIntervalInfo>& overlay, const std::vector<AstraOverlayEntry>& overlays,
                       const std::string& local_source, bool series = false, bool incomp_bas=false) {
    const auto* original=incomp_bas ? "используется исходная запись ASTRA.BAS" : "используется исходная запись NASA";
    for (const auto& a : intervals) {
        o << (local_source.empty() ? "Inbibl" : local_source) << ": " << a.species << ", " << a.minimum_K << "–" << a.maximum_K << " K; ";
        if (a.extrapolated_to_K) o << "экстраполяция до " << *a.extrapolated_to_K
            << (a.species=="Ni(c)" || (local_source=="ASTRA.BAS" && (a.species=="K(c)" || a.species=="Na(c)")) ? " K по последнему полиному" : " K с постоянной теплоёмкостью");
        else o << (a.active ? "запись применяется" : series ? "запись не применяется" : "выбрана другая запись вещества");
        o << ".\n";
    }
    if(overlay) {
        const auto& a=*overlay;
        o<<"Incomp: "<<a.species<<", "<<a.minimum_K<<"–"<<a.maximum_K<<" K; "
         <<(a.active?"пользовательская запись применяется":original)<<".\n";
    }
    for(const auto& a:overlays)
        o<<"Incomp: "<<a.species<<" ("<<a.canonical_species<<"), "<<a.minimum_K<<"–"<<a.maximum_K<<" K; "
         <<(a.kind=="inactive"?"выбрана другая запись вещества":a.kind=="added"?"вещество добавлено":a.kind=="extrapolated"?"экстраполяция пользовательского полинома":a.kind=="omitted"?"вещество недоступно вне интервала":a.active?"пользовательская запись применяется":original)<<".\n";
}

void write_dos_components_json(std::ostream& out, const std::vector<DosComponent>& components, bool normalized,
                               bool specific_internal_energy = false) {
    out << '[';
    for (size_t i = 0; i < components.size(); ++i) {
        const auto& c = components[i];
        if (i) out << ',';
        out << "{\"formula\":" << q(c.formula)
            << ",\"variable\":" << (c.variable ? q("N" + std::to_string(*c.variable)) : "null")
            << ",\"original_percent\":" << c.original_percent << ",\"normalized_percent\":";
        if (normalized) out << c.normalized_percent; else out << "null";
        out << (specific_internal_energy ? ",\"specific_internal_energy_kJ_kg\":" : ",\"input_energy_kJ_kg\":");
        if (c.enthalpy_kJ_kg) out << *c.enthalpy_kJ_kg; else out << "null";
        out << ",\"input_density\":";
        if (c.density) out << *c.density; else out << "null";
        out << '}';
    }
    out << ']';
}
}

// Merge DEL entries resolved separately (disabled ions or local supplement
// gases) with ordinary exclusions without changing either calculation list.
template<class Write>
static void write_exclusions(const DosResult& r,Write write) {
    const auto& extra=r.job.supplement_exclusions;
    auto next=extra.begin();
    for(std::size_t i=0;i<r.excluded_species.size();++i) {
        const auto& entry=r.job.exclusions.at(i);
        while(next!=extra.end() && next->first.source_offset<entry.source_offset) {
            write(next->first.source_name,next->second);
            ++next;
        }
        write(entry.source_name,r.excluded_species[i]);
    }
    for(;next!=extra.end();++next)write(next->first.source_name,next->second);
}

static std::string constraint_label(const DosResult& r,const std::string& id) {
    const auto group=r.condensed_phases.find(id);
    if(group==r.condensed_phases.end())return id;
    std::string label;
    for(const auto& phase:group->second) {
        if(!label.empty())label+=" / ";
        label+=phase;
    }
    return label;
}

static std::map<std::string,double> astra_input_masses(const DosJob& job) {
    std::map<std::string,double> masses;
    const auto collect=[&](const ElementVector& atoms) {
        for(std::size_t e=0;e<element_count;++e)if(atoms[e]>0)
            if(const auto mass=astra_supplemental_mass_g_mol(e))
                masses.emplace(element_symbols[e],*mass);
    };
    collect(job.elements);
    for(const auto& point:job.composition_points)if(point.elements)collect(*point.elements);
    for(const auto& point:job.fuel_points)collect(point.elements);
    return masses;
}

namespace {
struct CompositionSource {
    std::string kind;
    std::string file;
    std::optional<std::string> sha256;
};

CompositionSource composition_source(const DosJob& job,const DosPoint& point) {
    switch(point.catalog) {
    case DosPoint::Catalog::supplement:
        return {point.incomp_bas ? "user_supplied_astra_unverified" : ion_bas_kind,
                job.local_astra_catalog_source,job.local_astra_catalog_sha256};
    case DosPoint::Catalog::bas:
        return {local_bas_kind,"ASTRA.BAS",
                job.overlay_fallback ? job.overlay_fallback->sha256 : job.local_astra_catalog_sha256};
    case DosPoint::Catalog::nasa:
        return {job.nosol_catalog ? "transformed_NASA9_pinned" : "NASA9_pinned",{},{}};
    default:
        return {{},job.local_astra_catalog_source,{}};
    }
}
}

static void write_condensate_tv_json(std::ostream& o,const DosCondensateTV& state) {
    const auto& a=state.properties;
    o<<"{\"model\":\"pure-condensate-tabulated\",\"temperature_K\":"<<state.temperature_K
     <<",\"requested_volume_m3_kg\":"<<state.requested_volume_m3_kg
     <<",\"volume_verified\":false,\"pressure_Pa\":null,\"amount_unit\":\"mol\""
     <<",\"species\":[{\"name\":"<<q(state.name)<<",\"phase\":\"condensed\",\"amount_mol\":"
     <<state.moles<<",\"mass_fraction\":1}],\"element_residuals_mol\":{"<<q(state.element)<<":0}"
     <<",\"properties\":{\"enthalpy_J\":"<<a.enthalpy_J<<",\"entropy_J_per_K\":"<<a.entropy_J_per_K
     <<",\"gibbs_energy_J\":"<<a.gibbs_energy_J<<",\"frozen_heat_capacity_J_per_K\":"<<a.frozen_heat_capacity_J_per_K
     <<",\"ideal_gas_volume_m3\":0,\"material_volume_m3\":null,\"internal_energy_J\":null}"
     <<",\"max_kkt_residual\":null}";
}

static void write_nosol_extrapolations(std::ostream& o,const std::vector<NoSolExtrapolation>& fits) {
    o<<",\"extrapolations\":[";
    for(size_t i=0;i<fits.size();++i) {
        if(i)o<<',';
        const auto& fit=fits[i];
        o<<"{\"liquid\":"<<q(fit.liquid_name)<<",\"original_minimum_K\":"<<fit.original_minimum_K
         <<",\"extrapolated_minimum_K\":"<<fit.extrapolated_minimum_K<<'}';
    }
    o<<']';
}
struct OutletStatus {
    std::optional<std::size_t> section;
    std::string error;
    bool skipped{};
};

static OutletStatus outlet_status(const DosPoint& point,const DosJob& job,std::size_t k) {
    const auto index=point.nozzle_section_indices.empty() ? std::optional<std::size_t>{k} :
                     point.nozzle_section_indices.at(k);
    if(!index && point.nozzle_condition_requests.at(k)==0.)return {{},{},true};
    if(!index && !point.nozzle_condition_errors.empty() && !point.nozzle_condition_errors.at(k).empty())
        return {{},point.nozzle_condition_errors.at(k)};
    if(!index)return {{},invalid_outlet(bool(job.nozzle_ratio_kind))};
    if(*index<point.nozzle_sections.size())return {index,{}};
    // PA can publish a prefix. A failed atomic solve has no verified exits.
    if(*index==point.nozzle_sections.size() && !job.frozen_nozzle && !job.nozzle_ratio_kind)
        return {{},point.error};
    return {};
}

static const char* outlet_kind(const DosJob& job) {
    if(!job.nozzle_ratio_kind)return "PA";
    return *job.nozzle_ratio_kind==DosNozzleRatioKind::area ? "FOTH" : "DOTH";
}

static void write_outlet_status(std::ostream& o,const DosPoint& point,const DosJob& job) {
    o<<",\"nozzle_condition_results\":[";
    for(std::size_t k=0;k<point.nozzle_condition_requests.size();++k) {
        if(k)o<<',';
        const auto& value=point.nozzle_condition_requests[k];
        const auto status=outlet_status(point,job,k);
        o<<"{\"index\":"<<k<<",\"kind\":"<<q(!value ? "KP" : job.nozzle_ratio_kind ? outlet_kind(job) : "pressure");
        if(value)o<<(job.nozzle_ratio_kind ? ",\"requested_ratio\":" : ",\"pressure_MPa\":")<<*value;
        if(status.section)o<<",\"status\":\"ok\",\"section_index\":"<<*status.section;
        else if(status.skipped)o<<",\"status\":\"skipped\"";
        else if(!status.error.empty())o<<",\"status\":\"error\",\"error\":"<<q(status.error);
        else o<<",\"status\":\"unattempted\"";
        o<<'}';
    }
    o<<']';
}

std::string dos_json(const DosResult& r) {
    std::ostringstream o; o.imbue(std::locale::classic()); o<<std::setprecision(17);
    const auto& provenance=r.thermodynamic_data;
    o<<"{\"kind\":\"dos_job\",\"status\":"<<q(r.status)
     <<",\"thermodynamic_data\":{\"kind\":"<<q(provenance.kind)
     <<",\"revision\":"<<(provenance.revision?q(*provenance.revision):"null")
     <<",\"upstream_sha256\":"<<(provenance.upstream_sha256?q(*provenance.upstream_sha256):"null")
     <<",\"standard_pressure_Pa\":"<<provenance.standard_pressure_Pa;
    if(r.job.astra_user_database || provenance.kind==local_bas_kind ||
       ((r.job.inverse_bas_species || r.job.mx_catalog) && !r.job.ionized))
        o<<",\"source_standard_pressure_Pa\":101325,\"user_data_verified\":false";
    if(r.implicit_astra_electron) {
        const auto& fit=astra_default_electron().intervals.front();
        o<<",\"implicit_electron\":{\"source\":"<<q(astra_electron_reference)
         <<",\"minimum_K\":"<<fit.minimum_K<<",\"maximum_K\":"<<fit.maximum_K
         <<",\"source_standard_pressure_Pa\":101325}";
    }
    if (!r.job.local_astra_catalog_source.empty()) o<<",\"local_astra_catalog_source\":"<<q(r.job.local_astra_catalog_source);
    if (r.job.local_astra_catalog_sha256) o<<",\"local_astra_catalog_sha256\":"<<q(*r.job.local_astra_catalog_sha256);
    if(r.job.incomp_base && r.job.incomp_base->sha256)o<<",\"incomp_bas_sha256\":"<<q(*r.job.incomp_base->sha256);
    if ((r.job.ionized_bas_species || r.job.inverse_bas_species || r.job.mx_catalog || r.job.nosol_catalog) && provenance.kind==ion_bas_kind)
        o<<",\"pinned_nasa\":{\"revision\":"<<(provenance.revision?q(*provenance.revision):"null")
         <<",\"sha256\":"<<(provenance.upstream_sha256?q(*provenance.upstream_sha256):"null")
         <<"},\"astra_source_standard_pressure_Pa\":101325";
    write_astra_json(o, r.astra_intervals, r.astra_overlay, r.astra_overlays);
    o<<"},\"input\":{\"encoding\":"<<q(r.encoding)<<",\"source_text\":"<<q(r.job.source);
    if(r.report_input_count>1)
        o<<",\"report_input_index\":"<<r.report_input_index<<",\"report_input_count\":"<<r.report_input_count;
    if(const auto masses=astra_input_masses(r.job);!masses.empty()) {
        o<<",\"astra_atomic_masses_g_mol\":{";
        for(auto it=masses.begin();it!=masses.end();++it) {
            if(it!=masses.begin())o<<',';
            o<<q(it->first)<<':'<<it->second;
        }
        o<<'}';
    }
    o<<",\"element_moles\":";
    if(r.job.composition_points.empty()) {
        o<<'{';bool first_element=true;
        for(size_t i=0;i<element_count;i++) if(i<4 || r.job.elements[i]!=0) {if(!first_element)o<<',';first_element=false;o<<q(std::string(element_symbols[i]))<<':'<<r.job.elements[i];}
        o<<'}';
    } else o<<"null";
    if (r.job.mixed_element_moles) {
        o << ",\"mixed_element_moles\":{";
        bool first = true;
        for (size_t k = 0; k < element_count; ++k) if ((*r.job.mixed_element_moles)[k] != 0) {
            if (!first) o << ',';
            first = false;
            o << q(std::string(element_symbols[k])) << ':' << (*r.job.mixed_element_moles)[k];
        }
        o << "},\"mixed_element_moles_applied\":" << (r.job.composition_points.empty() ? "true" : "false");
        if (r.job.mixed_input_mass_kg) o << ",\"mixed_input_mass_kg\":" << *r.job.mixed_input_mass_kg;
    }
    if (!r.job.components.empty() && r.job.composition_points.empty()) {
        if (r.job.uv)
            o << ",\"component_energy_type\":\"specific_internal_energy\",\"component_energy_unit\":\"kJ/kg\"";
        o << ",\"components\":";
        write_dos_components_json(o, r.job.components, true, r.job.uv);
    }
    o<<",\"basis_kg\":1,\"pressure_unit\":\"MPa\",\"frozen_nozzle\":"<<(r.job.frozen_nozzle?"true":"false");
    if(r.job.energy_series_override) {
        const auto& m=*r.job.energy_series_override;
        o<<",\"component_energy_override\":{\"axis\":"<<q(m.axis)<<",\"unit\":\"kJ/kg\",\"requested_values\":[";
        for(size_t i=0;i<m.requested_values_kJ_kg.size();++i){if(i)o<<',';o<<m.requested_values_kJ_kg[i];}
        o<<"],\"effective_value\":";
        if(m.effective_value_kJ_kg)o<<*m.effective_value_kJ_kg;else o<<"null";
        o<<'}';
    }
    if(r.job.freeze_temperature_K)o<<",\"freeze_temperature_K\":"<<*r.job.freeze_temperature_K;
    if(!r.job.uv && !r.job.ps && !r.job.vs)o<<",\"enthalpy_unit\":\"kJ/kg\"";
    o<<",\"ionized\":"<<(r.job.ionized?"true":"false");
    const auto shock_axis=[&](const char* axis){
        return r.job.shock && (r.job.axis==axis || r.job.fuel_thermal_axis==axis || r.job.axis2==axis || r.job.shock_third_axis==axis);
    };
    if(r.job.tv||r.job.uv||r.job.vs||r.job.shock) {
        o<<",\"volume_unit\":\"m3/kg\"";
        if(!shock_axis("V"))o<<",\"volume_m3_kg\":"<<r.job.volume_m3_kg;
    }
    if(r.job.shock) {
        if(!shock_axis("P"))o<<",\"initial_pressure_MPa\":"<<r.job.pressure_MPa;
        if(!shock_axis("I")) {
            if(r.job.composition_points.empty() && r.job.fuel_points.empty())
                o<<",\"initial_enthalpy_kJ_kg\":"<<r.job.enthalpy_kJ_kg;
            else if(!r.job.energy_series_override)
                o<<",\"input_enthalpy_kJ_kg\":"<<r.job.enthalpy_kJ_kg;
        }
        if(!r.job.shock_targets.empty()) {
            o<<(r.job.shock_final_pressure_MPa?",\"shock_final_pressures_MPa\":[":",\"shock_velocities_m_s\":[");
            for(size_t i=0;i<r.job.shock_targets.size();++i) {if(i)o<<',';o<<r.job.shock_targets[i];}
            o<<']';
        } else if(r.job.shock_final_pressure_MPa)o<<",\"shock_final_pressure_MPa\":"<<*r.job.shock_final_pressure_MPa;
        else if(r.job.shock_velocity_m_s)o<<",\"shock_velocity_m_s\":"<<*r.job.shock_velocity_m_s;
    }
    if(!r.job.nozzle_exit_pressures_MPa.empty()) {o<<",\"nozzle_exit_pressures_MPa\":[";for(size_t i=0;i<r.job.nozzle_exit_pressures_MPa.size();++i){if(i)o<<',';o<<r.job.nozzle_exit_pressures_MPa[i];}o<<']';}
    if(!r.job.nozzle_conditions_MPa.empty()) {o<<",\"nozzle_conditions\":[";for(size_t i=0;i<r.job.nozzle_conditions_MPa.size();++i){if(i)o<<',';if(r.job.nozzle_conditions_MPa[i])o<<*r.job.nozzle_conditions_MPa[i];else o<<q("KP");}o<<']';}
    if(r.job.nozzle_ratio_kind) {o<<",\"nozzle_ratio_kind\":"<<q(*r.job.nozzle_ratio_kind==DosNozzleRatioKind::area?"FOTH":"DOTH")<<",\"nozzle_ratio_conditions\":[";for(size_t i=0;i<r.job.nozzle_ratio_conditions.size();++i){if(i)o<<',';if(r.job.nozzle_ratio_conditions[i])o<<*r.job.nozzle_ratio_conditions[i];else o<<q("KP");}o<<']';}
    if(r.job.uv)o<<",\"internal_energy_unit\":\"kJ/kg\",\"internal_energy_kJ_kg\":"<<r.job.internal_energy_kJ_kg;
    if(r.job.ps||r.job.vs)o<<",\"entropy_unit\":\"kJ/(kg K)\",\"entropy_kJ_kg_K\":"<<r.job.entropy_kJ_kg_K;
    if(!r.job.composition_points.empty())o<<",\"composition_varies_by_point\":"<<(r.job.composition_points.size()>1?"true":"false");
    if(r.job.fuel) {
        const auto component=[&](const char* key,const DosFuelComponent& c) {
            o<<','<<q(key)<<":{\"formula\":"<<q(c.formula)<<",\"energy_kJ_kg\":";
            if(c.energy_kJ_kg)o<<*c.energy_kJ_kg;else o<<"null";
            if(c.density)o<<",\"input_density\":"<<*c.density;
            o<<'}';
        };
        o<<",\"composition_varies_by_point\":"<<(r.job.fuel_points.size()>1?"true":"false");component("fuel",*r.job.fuel);component("oxidizer",*r.job.oxidizer);
    }
    const auto write_constraint=[&](const std::string& source,const std::string& id,bool per_point) {
        o<<"{\"input\":"<<q(source)<<",\"resolved\":"<<q(per_point?id:constraint_label(r,id));
        const auto group=r.condensed_phases.find(id);
        if(!per_point && group!=r.condensed_phases.end()) {
            o<<",\"phases\":[";
            for(size_t i=0;i<group->second.size();++i){if(i)o<<',';o<<q(group->second[i]);}
            o<<']';
        }
    };
    const auto write_fixed=[&](const auto& fixed,bool per_point) {
        for(size_t i=0;i<fixed.size();++i) {
            if(i)o<<',';
            write_constraint(r.job.fixed_species[i].source_name,fixed[i].first,per_point);
            o<<",\"amount_mol_per_kg\":"<<fixed[i].second<<'}';
        }
    };
    o<<"},\"fixed_species\":[";
    write_fixed(r.fixed_species,false);
    o<<"],\"excluded_species\":[";
    bool first_exclusion=true;
    write_exclusions(r,[&](const std::string& source,const std::string& name){
        if(!first_exclusion)o<<',';
        first_exclusion=false;
        write_constraint(source,name,false);
        o<<'}';
    });
    o<<"],\"candidates\":[";
    for(size_t i=0;i<r.options.candidates.size();i++){if(i)o<<',';o<<q(r.options.candidates[i]);}
    o<<"],\"warnings\":[";for(size_t i=0;i<r.warnings.size();i++){if(i)o<<',';o<<q(r.warnings[i]);}o<<']';
    if(r.no_sol) {
        const auto& n=*r.no_sol;
        o<<",\"no_sol\":{\"model\":"<<q(n.model)<<",\"minimum_K\":"<<n.minimum_K<<",\"mappings\":[";
        for(size_t i=0;i<n.mappings.size();++i){if(i)o<<',';o<<"{\"solid\":"<<q(n.mappings[i].solid_name)<<",\"liquid\":"<<q(n.mappings[i].liquid_name)<<'}';}
        o<<']';
        write_nosol_extrapolations(o,n.extrapolations);
        if(n.carbon_model) {const auto& c=*n.carbon_model;
            o<<",\"carbon_model\":{\"source\":"<<q(c.source)<<",\"source_sha256\":"<<q(c.source_sha256)<<",\"license\":"<<q(c.license)
             <<",\"source_url\":"<<q("https://orchid-project.org/data/databases/sgte-binary/AlC-21He-3g.tdb")
             <<",\"license_url\":"<<q("https://creativecommons.org/licenses/by/4.0/")
             <<",\"documentation\":"<<q("docs/research/nosol-carbon-model.md")
             <<",\"method\":"<<q("constant Cp at 5000 K over 200-6000 K; differs from original CALPHAD and ASTRA")
             <<",\"anchor_K\":"<<c.anchor_K<<",\"minimum_K\":"<<c.minimum_K<<",\"maximum_K\":"<<c.maximum_K
             <<",\"anchor_h_J_mol\":"<<c.anchor_h_J_mol<<",\"anchor_s_J_mol_K\":"<<c.anchor_s_J_mol_K<<",\"anchor_cp_J_mol_K\":"<<c.anchor_cp_J_mol_K<<'}';}
        o<<'}';
    }
    if(!r.segment_analysis_json.empty())o<<",\"segment_analysis_range_origin\":"<<q(r.segment_analysis_automatic_range?"catalog":"user_or_default")<<",\"segment_analysis\":"<<r.segment_analysis_json;
    o<<",\"points\":[";
    for(size_t i=0;i<r.points.size();i++) {
        const auto& p=r.points[i];
        if(i)o<<',';
        const auto axes=point_coordinates(r.job,p);
        o<<"{\"index\":"<<p.index<<",\"parameter\":"<<(axes.size()==1?q(axes.front().first):"null")<<",\"value\":";
        if(axes.size()==1)o<<axes.front().second;else o<<"null";
        if(axes.size()>1) {
            o<<",\"parameters\":{";
            for(size_t k=0;k<axes.size();++k) {if(k)o<<',';o<<q(axes[k].first)<<':'<<axes[k].second;}
            o<<'}';
        }
        if(p.shock_target)o<<(r.job.shock_final_pressure_MPa?",\"shock_final_pressure_MPa\":" : ",\"shock_velocity_m_s\":")<<*p.shock_target;
        if(r.job.shock && (!r.job.composition_points.empty() || !axes.empty())) {
            const auto initial=shock_initial_state(r.job,p);
            o<<",\"initial_pressure_MPa\":"<<initial.pressure_MPa<<",\"volume_m3_kg\":"<<initial.volume_m3_kg;
            if(initial.enthalpy_kJ_kg)o<<",\"initial_enthalpy_kJ_kg\":"<<*initial.enthalpy_kJ_kg;
        }
        write_astra_json(o, p.astra_intervals, std::nullopt, p.astra_overlays);
        if(!p.fixed_species.empty()) {
            o<<",\"fixed_species\":[";
            write_fixed(p.fixed_species,true);
            o<<']';
        }
        if(uses_incomp_base(r.job,p))
            o<<",\"incomp_base\":"<<q(p.incomp_bas ? "ASTRA.BAS" : "NASA9_pinned");
        const auto write_ion_sources=[&] {
            o<<",\"species\":[";
            for (std::size_t j=0; j<p.ion_species_sources.size(); ++j) {
                if (j) o<<',';
                const auto& row=p.ion_species_sources[j];
                o<<"{\"species\":"<<q(row.species)<<",\"source\":"<<q(row.source)
                 <<",\"minimum_K\":"<<row.minimum_K<<",\"maximum_K\":"<<row.maximum_K;
                if(row.extrapolated_to_K)o<<",\"extrapolated_to_K\":"<<*row.extrapolated_to_K;
                o<<'}';
            }
            o<<']';
        };
        if(p.catalog!=DosPoint::Catalog::common) {
            const auto source=composition_source(r.job,p);
            o<<",\"thermodynamic_data\":{\"kind\":"<<q(source.kind)
             <<",\"standard_pressure_Pa\":"<<provenance.standard_pressure_Pa;
            if(p.catalog==DosPoint::Catalog::bas)o<<",\"source_standard_pressure_Pa\":101325,\"user_data_verified\":false";
            if(!source.file.empty())o<<",\"local_astra_catalog_source\":"<<q(source.file);
            if(source.sha256)o<<",\"local_astra_catalog_sha256\":"<<q(*source.sha256);
            if(!p.ion_catalog_kind.empty())write_ion_sources();
            o<<'}';
        } else if (!p.ion_catalog_kind.empty()) {
            o<<",\"thermodynamic_data\":{\"kind\":"<<q(p.ion_catalog_kind);
            write_ion_sources();
            o<<'}';
        }
        if (!p.warnings.empty()) {
            o << ",\"warnings\":[";
            for (std::size_t j=0; j<p.warnings.size(); ++j) {
                if (j) o << ',';
                o << q(p.warnings[j]);
            }
            o << ']';
        }
        if(p.temperature_hint) {
            const auto& hint=*p.temperature_hint;
            o<<",\"temperature_hint\":{\"range_K\":["<<hint.lower_K<<','<<hint.upper_K
             <<"],\"scope\":\"point\",\"temperature_K\":"<<hint.temperature_K<<",\"nasa_fallback\":"<<(hint.nasa_fallback?"true":"false");
            if(!hint.extrapolations.empty())write_nosol_extrapolations(o,hint.extrapolations);
            o<<'}';
        }
        if(p.alternative_count()) {
            o<<",\"temperature_candidates\":[";
            for(std::size_t j=0;j<p.alternative_count();++j) {
                if(j)o<<',';
                o<<json(p.alternative(j));
            }
            o<<']';
        }
        if(!p.shock_candidates.empty()) {
            o<<",\"shock_candidates\":[";
            for(std::size_t j=0;j<p.shock_candidates.size();++j) {
                if(j)o<<',';
                o<<dos_shock_json(p.shock_candidates[j],false);
            }
            o<<']';
        }
        if(!r.job.composition_points.empty()) {
        const auto& cp=r.job.composition_points[p.composition_index];
        o<<",\"composition\":{\"variables\":{"; bool first=true;
        for(size_t k=0;k<cp.variables.size();++k)if(cp.variables[k]) {if(!first)o<<',';first=false;o<<q("N"+std::to_string(k))<<':'<<*cp.variables[k];}
        o<<"},\"percentage_sum\":";if(cp.percentage_sum_available)o<<cp.percentage_sum;else o<<"null";
        if(cp.components.empty())o<<",\"variable_unit\":\"mol\"";
        if (r.job.mixed_element_moles) {
            o << ",\"mixed_input_mass_kg\":";
            if (cp.mixed_input_mass_kg) o << *cp.mixed_input_mass_kg; else o << "null";
        }
        o<<",\"components\":";write_dos_components_json(o,cp.components,cp.elements.has_value());
        o<<",\"element_moles\":";if(cp.elements){o<<'{';first=true;for(size_t k=0;k<element_count;++k)if((*cp.elements)[k]!=0){if(!first)o<<',';first=false;o<<q(std::string(element_symbols[k]))<<':'<<(*cp.elements)[k];}o<<'}';}else o<<"null";
        const auto energy=composition_energy_at_point(r,p,cp);
        o<<",\"energy_kJ_kg\":";if(energy)o<<*energy;else o<<"null";o<<",\"energy_type\":"<<(r.job.hp?q("enthalpy"):r.job.uv?q("internal_energy"):"null")<<",\"element_unit\":\"mol/kg\"}";
    }
    if(!r.job.components.empty() || !r.job.fuel_points.empty()) {
        const auto d=initial_density(r.job,p);
        o<<",\"initial_mixture_density\":";
        if(d.value)o<<*d.value;else o<<"null";
        o<<",\"initial_mixture_density_status\":"<<q(d.status);
        if (d.formula_component_density) o << ",\"formula_component_density\":" << *d.formula_component_density;
    }
        if((r.job.hp || r.job.uv) && !r.job.fuel_points.empty()) {
            const auto& energy=r.job.fuel_points.at(p.fuel_index).energy_kJ_kg;
            if(energy)o<<(r.job.hp?",\"fuel_enthalpy_kJ_kg\":":",\"fuel_internal_energy_kJ_kg\":")<<*energy;
        }
        o<<",\"candidates\":["; for(size_t j=0;j<p.candidates.size();++j){if(j)o<<',';o<<q(p.candidates[j]);} o<<']'; if(p.input_elements) {o<<",\"element_moles\":{";bool first=true;for(size_t k=0;k<element_count;++k)if((*p.input_elements)[k]!=0){if(!first)o<<',';first=false;o<<q(std::string(element_symbols[k]))<<':'<<(*p.input_elements)[k];}o<<'}'; if(p.oxidizer_fuel_ratio) o<<",\"oxidizer_fuel_mass_ratio\":"<<*p.oxidizer_fuel_ratio;}
        if(p.condensate_tv) {
            o<<",\"status\":\"partial\",\"result\":";
            write_condensate_tv_json(o,*p.condensate_tv);
        } else if(p.empirical_mx_result)
            o<<",\"status\":\"partial\",\"result\":"<<empirical_mx_json(*p.empirical_mx_result,r.job.mixtures.at(0).id);
        else if(p.shock_result)
            o<<",\"status\":"<<q(p.partial_shock?"partial":"ok")<<",\"result\":"<<dos_shock_json(*p.shock_result);
        else if(p.output || p.vs_result || p.ps_result || p.uv_result) {
            if(!p.error.empty() && !p.nozzle_condition_requests.empty() && !p.nozzle_sections.empty())
                o<<",\"status\":\"partial\",\"error\":"<<q(p.error)<<",\"chamber\":";
            else
                o<<",\"status\":"<<q(p.partial_output() || p.partial_entropy ? "partial" : "ok")<<",\"result\":";
            if(p.vs_result)o<<json(*p.vs_result);
            else if(p.ps_result) {
                const auto& ps=*p.ps_result;
                o<<"{\"tp_result\":"<<json(ps.tp_result)<<",\"target_entropy_J_per_K\":"<<ps.target_entropy_J_per_K
                 <<",\"entropy_residual_J_per_K\":"<<ps.entropy_residual_J_per_K<<",\"entropy_scale_J_per_K\":"<<ps.entropy_scale_J_per_K
                 <<",\"temperature_bracket_K\":["<<ps.temperature_bracket_K[0]<<','<<ps.temperature_bracket_K[1]
                 <<"],\"iterations\":"<<ps.iterations<<",\"warnings\":[";
                for(size_t k=0;k<ps.warnings.size();++k){if(k)o<<',';o<<q(ps.warnings[k]);}
                o<<"]}";
            } else if(p.uv_result)o<<json(*p.uv_result);
            else o<<p.output->text;
        } else o<<",\"status\":"<<q(p.skipped?"skipped":"error")<<",\"error\":"<<q(p.error);
        if(!p.nozzle_sections.empty())o<<",\"nozzle\":"<<dos_nozzle_json(p.nozzle_sections,p.freeze_temperature_info);
        if(!p.nozzle_condition_requests.empty())write_outlet_status(o,p,r.job);
        if(p.nozzle_throat_trace_condition)o<<",\"nozzle_throat_trace\":"<<throat_trace_json(p);if(p.nozzle_local_ps_failure)o<<",\"nozzle_local_ps_failure\":"<<local_ps_failure_json(p.nozzle_local_ps_failure);if(p.empirical_mx_inverse_trace)o<<",\"empirical_mx_inverse\":"<<empirical_inverse_trace_json(p);if(p.shock_pressure_trace)o<<",\"shock_pressure_trace\":"<<shock_pressure_trace_json(*p.shock_pressure_trace);if(p.shock_velocity_result)o<<",\"shock_velocity\":"<<dos_shock_velocity_json(*p.shock_velocity_result);if(p.shock_segment_search)o<<",\"shock_segment_search\":"<<dos_shock_segments_json(*p.shock_segment_search);o<<'}';}o<<"]}"; return o.str();
}
std::string dos_report(const DosResult& r) {
    std::ostringstream o; o.imbue(std::locale::classic()); o<<std::setprecision(12);
    const auto visible = [&](const Amount& x) {return visible_amount(r.job,x);};
    const auto print_mx_fractions=[&](const std::vector<Amount>& amounts,const EmpiricalMXResult* empirical=nullptr) {
        if(r.job.mixtures.empty() || r.job.print_mode!=DosPrintMode::molar)return;
        const auto group=[&](size_t i)->unsigned {
            if(empirical)return empirical->phase_indices.at(i)==1 ? r.job.mixtures.at(0).id : 0;
            return amounts[i].solution_group;
        };
        // Include hidden components in their own solution, never gas
        // or a pure condensate. Each candidate temperature starts afresh.
        std::array<double,3> total{};
        for(size_t i=0;i<amounts.size();++i)
            if(const auto id=group(i))total.at(id)+=amounts[i].moles;
        for(size_t i=0;i<amounts.size();++i) {
            const auto id=group(i);
            const auto& x=amounts[i];
            if(!id || !visible(x))continue;
            o<<"Мольная доля в MX"<<id<<" для "<<x.name<<" = ";
            if(total[id]==0)o<<"не определена";
            else if(x.trace)o<<"следы";
            else o<<x.moles/total[id];
            o<<'\n';
        }
    };
    const bool prc=r.job.print_mode==DosPrintMode::number_density;
    const auto print_prc=[&](const std::vector<Amount>& amounts,double volume,bool nozzle=false,
                             const EmpiricalMXResult* empirical=nullptr) {
        write_prc(o,r.job,amounts,volume,nozzle,empirical);
    };
    const bool technical=r.job.print_technical_units;
    const auto print_nozzle_composition=[&](const std::vector<Amount>& amounts,double volume,double pressure) {
        if(prc) {
            print_prc(amounts,volume,true);
        } else {
            double gas_moles=0;for(const auto& amount:amounts)if(!amount.condensed)gas_moles+=amount.moles;
            if(!(gas_moles>0) || !std::isfinite(gas_moles) || !(volume>0))throw std::runtime_error("Сопло: объём газа недоступен для отчёта");
            const char* composition_unit=r.job.print_mode==DosPrintMode::molar?"моль/кг":r.job.print_mode==DosPrintMode::volume_fraction?"объёмная доля":technical?"ата":"МПа";
            const bool exit_condensed=std::any_of(amounts.begin(),amounts.end(),[](const auto& amount){return amount.condensed && amount.moles>0;});
            if(exit_condensed && r.job.print_mode!=DosPrintMode::molar)
                composition_unit=r.job.print_mode==DosPrintMode::volume_fraction?"газ: объёмная доля; конденсат: массовая доля":technical?"газ: парциальное давление (ата); конденсат: массовая доля":"газ: парциальное давление (МПа); конденсат: массовая доля";
            o<<"\nСОСТАВ ВЫХОДА, "<<composition_unit<<'\n';
            for(const auto& amount:amounts)if(visible(amount)) {
                if(amount.trace) {o<<amount.name<<" [газ] = следы\n";continue;}
                double value=amount.moles;
                if(amount.condensed && (r.job.print_mode==DosPrintMode::volume_fraction || r.job.print_mode==DosPrintMode::partial_pressure)) {
                    const auto it=r.condensed_molar_mass_kg.find(amount.name);
                    if(amount.moles>0 && (it==r.condensed_molar_mass_kg.end() || !it->second || !std::isfinite(*it->second)))throw std::runtime_error("Сопло: молярная масса конденсата недоступна");
                    value=amount.moles>0?amount.moles*(*it->second):0;
                } else if(!amount.condensed && (r.job.print_mode==DosPrintMode::volume_fraction || r.job.print_mode==DosPrintMode::partial_pressure)) value=amount.moles/gas_moles;
                if(!amount.condensed && r.job.print_mode==DosPrintMode::partial_pressure)value*=pressure/(technical?98066.5:1e6);
                if(!std::isfinite(value))throw std::runtime_error("Сопло: состав не представим в выбранных единицах");
                o<<amount.name;
                if(exit_condensed && amount.condensed && r.job.print_mode!=DosPrintMode::molar)o<<" [конденсат, массовая доля]";
                o<<" = "<<value<<'\n';
            }
        }
    };
    const auto& provenance=r.thermodynamic_data;
    o<<"ИСХОДНЫЕ ДАННЫЕ\n";
    if(r.report_input_count>1)
        o<<"Задание ASTRA.RES "<<r.report_input_index<<" из "<<r.report_input_count<<'\n';
    o<<r.job.source<<"\nБазис: 1 кг\n";
    if (r.job.mixed_element_moles) {
        o << "Введённые количества атомов, моль:";
        bool any_amount = false;
        for (size_t i = 0; i < element_count; ++i) if ((*r.job.mixed_element_moles)[i] != 0) {
            o << ' ' << element_symbols[i] << '=' << (*r.job.mixed_element_moles)[i];
            any_amount = true;
        }
        if (!any_amount) o << " 0";
        o << '\n';
        if (r.job.mixed_input_mass_kg) o << "Масса смеси до приведения к 1 кг = " << *r.job.mixed_input_mass_kg << " кг\n";
    }
    write_astra_report(o, r.astra_intervals, r.astra_overlay, r.astra_overlays, r.job.local_astra_catalog_source,
                       false,r.job.incomp_base!=nullptr);
    o
     <<"Термодинамические данные: "<<provenance.kind
     <<"\nИонизация: "<<(r.job.ionized?"включена":"отключена")
     <<"\nСтандартное давление модели, Па = "<<provenance.standard_pressure_Pa
     <<"\nРедакция: "<<(provenance.revision?*provenance.revision:"неизвестно")
     <<(provenance.kind==ion_bas_kind ?
        "\nSHA-256 исходной базы NASA: " : "\nSHA-256 исходных данных: ")
     <<(provenance.upstream_sha256?*provenance.upstream_sha256:"неизвестно");
    if (r.job.local_astra_catalog_sha256) o<<"\nSHA-256 "<<r.job.local_astra_catalog_source<<": "<<*r.job.local_astra_catalog_sha256;
    if(r.job.incomp_base && r.job.incomp_base->sha256)o<<"\nSHA-256 ASTRA.BAS: "<<*r.job.incomp_base->sha256;
    if(r.implicit_astra_electron) {
        const auto& fit=astra_default_electron().intervals.front();
        o<<"\nЭлектрон e- добавлен автоматически по данным "<<astra_electron_reference
         <<", интервал "<<fit.minimum_K<<"–"<<fit.maximum_K<<" К";
    }
    if(const auto masses=astra_input_masses(r.job);!masses.empty()) {
        o<<"\nАтомные массы ASTRA.4/pc, г/моль";
        for(const auto& entry:masses)o<<"  "<<entry.first<<'='<<entry.second;
    }
    o<<"\nЭлементы, моль/кг: ";
    if(r.no_sol) {
        o<<"\nNoSol: "<<r.no_sol->model;
        if(!r.job.shock)o<<"; минимум продолжения, K = "<<r.no_sol->minimum_K;
        for(const auto& m:r.no_sol->mappings)o<<"\n  "<<m.solid_name<<" → "<<m.liquid_name;
        for(const auto& e:r.no_sol->extrapolations)o<<"\n  "<<e.liquid_name<<": "<<e.extrapolated_minimum_K<<"–"<<e.original_minimum_K<<(r.job.nosol_catalog && (e.liquid_name=="K(c)" || e.liquid_name=="Na(c)") ?
            " K, продолжение верхнего полинома ASTRA.BAS" : " K, постоянная Cp");
        if(r.no_sol->carbon_model) {const auto& c=*r.no_sol->carbon_model;
            o<<"\n  C(L): "<<c.source<<"; SHA-256 "<<c.source_sha256<<"; "<<c.license
             <<" (https://creativecommons.org/licenses/by/4.0/); якорь "<<c.anchor_K<<" K, диапазон "<<c.minimum_K<<"–"<<c.maximum_K<<" K"
             <<"; H="<<c.anchor_h_J_mol<<" Дж/моль, S="<<c.anchor_s_J_mol_K<<" и Cp="<<c.anchor_cp_J_mol_K<<" Дж/(моль K)."
             <<" Постоянная Cp отличается от CALPHAD и ASTRA; docs/research/nosol-carbon-model.md";}
        o<<"\nЭлементы, моль/кг: ";
    }
    if(r.job.composition_points.empty()) {
        print_elements(o,r.job.elements);
        if(r.job.fuel)o<<" (первая точка; составы остальных точек приведены ниже)";
    } else o<<"см. по точкам";
    if(!r.excluded_species.empty() || !r.job.supplement_exclusions.empty()) {
        o<<"\nИсключённые вещества: ";
        write_exclusions(r,[&](const std::string& source,const std::string& name){
            o<<source<<" ("<<constraint_label(r,name)<<") ";
        });
    }
    if(!r.fixed_species.empty()) { o<<"\nФиксированные вещества, моль/кг: "; for(size_t i=0;i<r.fixed_species.size();++i) o<<r.job.fixed_species[i].source_name<<" ("<<constraint_label(r,r.fixed_species[i].first)<<") = "<<report_coordinate(r.fixed_species[i].second)<<" "; }
    const auto energy_unit=technical?"ккал/кг":"кДж/кг";
    const double energy_divisor=technical?4.184:1.;
    const auto print_shock_motion=[&](const ShockResult& shock) {
        if(shock.expansion)o<<"Расширение при повышении давления. Скорости не определены.\n";
        else o<<"Перепад скорости вещества, м/с = "<<shock.particle_velocity_jump_m_s
              <<"\nСкорость фронта относительно исходного газа, м/с = "<<shock.shock_speed_m_s<<'\n';
        for(const auto& w:shock.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
    };
    const auto print_gas_fractions=[&](const Result& v) {write_gas_fractions(o,r,v);};
    if(r.job.fuel) {
        o<<"\nГорючее: "<<r.job.fuel->formula<<"; окислитель: "<<r.job.oxidizer->formula;
        for(const auto* c:{&*r.job.fuel,&*r.job.oxidizer}) {
            if(c->energy_kJ_kg)o<<"\nЭнергия "<<c->formula<<", "<<energy_unit<<" = "<<report_coordinate(*c->energy_kJ_kg/energy_divisor);
            if(c->density)o<<"\nВведённая плотность "<<c->formula<<" = "<<report_coordinate(*c->density);
        }
    }
    const bool ordinary_temperature = ordinary_dos_temperature_state(r.job);
    const bool common_candidates = ordinary_temperature && !r.points.empty() && !r.points.front().candidates.empty() &&
        std::all_of(r.points.begin(), r.points.end(), [&](const DosPoint& point) {
            return point.candidates == r.points.front().candidates;
        });
    const char* candidate_label = ordinary_temperature ? "Кандидаты для расчёта — " : "Выбранные вещества и фазы: ";
    o<<'\n'<<candidate_label;
    if (std::any_of(r.points.begin(),r.points.end(),[](const auto& p){return bool(p.shock_segment_search);})) {
        o<<(r.points.size()==1?"см. по температурным участкам WS":"см. по точкам и температурным участкам WS");
    } else if (common_candidates) {
        for (const auto& name : r.points.front().candidates) o<<name<<' ';
    } else if (ordinary_temperature || r.options.candidates.empty()) {
        o<<"см. по точкам";
    } else {
        for (const auto& name : r.options.candidates) o<<name<<' ';
    }
    o << '\n';
    const char* percent_label = r.job.mixed_element_moles ? ", доля от массы всей смеси " : ", нормировано ";
    const char* sum_label = r.job.mixed_element_moles ? "Сумма процентов в записи компонентов: " : "Сумма исходных долей: ";
    const auto print_portion = [&](const DosComponent& c, bool normalized) {
        o << c.formula << ": исходно " << report_coordinate(c.original_percent) << '%';
        if (normalized) o << percent_label << c.normalized_percent << '%';
        if (c.enthalpy_kJ_kg)
            o << (r.job.uv ? ", заданная внутренняя энергия компонента, " : ", заданная энергия компонента, ")
              << energy_unit << " = " << report_coordinate(*c.enthalpy_kJ_kg/energy_divisor);
        if (c.density) o << ", введённая плотность = " << report_coordinate(*c.density);
        o << '\n';
    };
    if (!r.job.components.empty() && r.job.composition_points.empty()) {
        o << sum_label << r.job.percentage_sum << "%\n";
        for (const auto& c : r.job.components) print_portion(c, true);
    }
    if(r.job.energy_series_override) {
        const auto& m=*r.job.energy_series_override;
        o<<"Введённая серия "<<m.axis<<", "<<energy_unit<<": ";
        for(double value:m.requested_values_kJ_kg)o<<report_coordinate(value/energy_divisor)<<' ';
        if(m.effective_value_kJ_kg)
            o<<"\nПрименено "<<m.axis<<", "<<energy_unit<<" = "<<*m.effective_value_kJ_kg/energy_divisor<<'\n';
        else if(!r.job.fuel_points.empty())o<<(r.job.uv?
            "\nПрименена внутренняя энергия смеси FUEL/OX для каждого ALPHA.\n":
            "\nПрименена энтальпия смеси FUEL/OX для каждого ALPHA.\n");
        else o<<"\nПрименено "<<m.axis<<" по энергиям компонентов каждого состава N.\n";
    }
    for(const auto& w:r.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
    for(const auto& p:r.points) {
        o<<(p.condensate_tv?"\nСВОЙСТВА КОНДЕНСАТА — ":"\nХАРАКТЕРИСТИКИ РАВНОВЕСИЯ — ")
         <<(technical?"техническая система":"СИ")<<"\nТочка "<<p.index+1;
        const auto axes=point_coordinates(r.job,p);
        for(auto [axis,value]:axes) {
            const bool pressure=axis=="P" || axis=="PS";
            if(technical && pressure)value=value*1e6/98066.5;
            if(technical && (axis=="I" || axis=="U" || axis=="S"))value/=4.184;
            o<<"  "<<axis<<" = "<<report_coordinate(value);
            if(technical && pressure)o<<" кгс/см²";
            if(axis=="WS")o<<" м/с";
            if(technical && (axis=="I" || axis=="U"))o<<" ккал/кг";
            if(axis=="S")o<<(technical?" ккал/(кг K)":" кДж/(кг K)");
            if(axes.size()>1 || p.shock_third || p.shock_target) {
                if(!technical && pressure)o<<" МПа";
                if(axis=="T")o<<" K";
                if(axis=="V")o<<" м³/кг";
                if(!technical && (axis=="I" || axis=="U"))o<<" кДж/кг";
            }
        }
        o<<'\n';
        const auto source=composition_source(r.job,p);
        if(!source.kind.empty()) {
            o<<"Термоданные точки — "<<(source.file.empty() ? source.kind : source.file)<<'\n';
            if(source.sha256)o<<"SHA-256 "<<source.file<<" = "<<*source.sha256<<'\n';
        }
        if(uses_incomp_base(r.job,p))
            o<<"Основа Incomp — "<<(p.incomp_bas ? "ASTRA.BAS" : "NASA9_pinned")<<'\n';
        write_astra_report(o, p.astra_intervals, std::nullopt, p.astra_overlays, source.file, true,p.incomp_bas);
        for(const auto& fixed:p.fixed_species)o<<"FIX "<<fixed.first<<" = "<<report_coordinate(fixed.second)<<" моль/кг\n";
        if (!p.ion_catalog_kind.empty()) {
            o<<"Термоданные точки: "<<p.ion_catalog_kind<<'\n';
            for (const auto& row : p.ion_species_sources) {
                o<<row.species<<": "<<row.source<<", "<<row.minimum_K<<"–"<<row.maximum_K<<" K";
                if(row.extrapolated_to_K)o<<", экстраполяция до "<<*row.extrapolated_to_K<<" K";
                o<<'\n';
            }
        }
        for (const auto& warning : p.warnings) o << "ПРЕДУПРЕЖДЕНИЕ: " << warning << '\n';
        if(!r.job.composition_points.empty()) {
            const auto& cp=r.job.composition_points[p.composition_index];
            o<<"Переменные состава: ";for(size_t k=0;k<cp.variables.size();++k)if(cp.variables[k])o<<"N"<<k<<" = "<<report_coordinate(*cp.variables[k])<<" ";
            if(cp.components.empty())o<<"моль\n";
            else {
                o<<'\n'<<sum_label;if(cp.percentage_sum_available)o<<cp.percentage_sum<<"%";else o<<"недоступно";o<<'\n';
            }
            if (cp.mixed_input_mass_kg) o << "Масса смеси до приведения к 1 кг = " << *cp.mixed_input_mass_kg << " кг\n";
            for (const auto& c : cp.components) print_portion(c, cp.elements.has_value());
            if(cp.elements){o<<"Элементы смеси, моль/кг: ";print_elements(o,*cp.elements);o<<'\n';}
            const auto energy=composition_energy_at_point(r,p,cp);
            if(energy)o<<(r.job.hp?"I":"U")<<", "<<energy_unit<<" = "<<*energy/energy_divisor<<'\n';
            if(cp.elements && cp.percentage_sum_available && !r.job.mixed_element_moles && std::abs(cp.percentage_sum-100)>1e-10)o<<"ПРЕДУПРЕЖДЕНИЕ: доли нормированы к 100%.\n";
        }
        if (p.skipped) { o << "Точка пропущена: " << p.error << '\n'; continue; }
        if(!r.job.components.empty() || !r.job.fuel_points.empty()) {
            const auto d=initial_density(r.job,p);
            if (d.formula_component_density) {
                o << "Плотность по формульным компонентам (Пл в DOS) = " << *d.formula_component_density;
                if(*d.formula_component_density==0)o<<" (неполные данные)";
                o<<'\n';
            }
            o<<"Плотность исходной смеси (единицы входа не подтверждены) = ";
            if(d.value) {
                o<<*d.value;
                if(*d.value==0)o<<(r.job.fuel_points.empty()?" (неполные данные)":" (неполные данные FUEL/OX)");
            }
            else if(r.job.mixed_element_moles && std::string(d.status)=="incomplete")o<<"недоступно: недостаточно данных о плотности всей смеси";
            else o<<"недоступно: "<<d.status;
            o<<'\n';
        }
        if (!common_candidates && !p.shock_segment_search) {
            o<<candidate_label;
            if (p.candidates.empty()) {
                if(p.alternative_count())o<<"см. состав каждого варианта";
                else if(p.has_segment_solution)o<<"см. состав в разделе «Сегментный поиск» для этой точки";
                else o<<"список отсутствует";
            }
            for (const auto& name : p.candidates) o<<name<<' ';
            o<<'\n';
        }
        if(p.oxidizer_fuel_ratio)o<<"Окислитель/горючее по массе = "<<*p.oxidizer_fuel_ratio<<'\n';
        if((r.job.hp || r.job.uv) && !r.job.fuel_points.empty()) {
            const auto& energy=r.job.fuel_points.at(p.fuel_index).energy_kJ_kg;
            if(energy)o<<(r.job.hp?"Энтальпия":"Внутренняя энергия")<<" смеси FUEL/OX, "<<energy_unit<<" = "<<*energy/energy_divisor<<'\n';
        }
        if(p.input_elements && r.job.composition_points.empty()) {o<<"Элементы смеси, моль/кг: ";print_elements(o,*p.input_elements);o<<'\n';}
        if(r.job.shock) {
            const auto initial=shock_initial_state(r.job,p);
            if(initial.enthalpy_kJ_kg)
                o<<"УДАРНАЯ ВОЛНА: начальное P, "<<(technical?"ата":"МПа")<<" = "<<(technical?initial.pressure_MPa/0.0980665:initial.pressure_MPa)
                 <<"; I, "<<(technical?"ккал/кг":"кДж/кг")<<" = "<<*initial.enthalpy_kJ_kg/energy_divisor
                 <<"; V, м³/кг = "<<initial.volume_m3_kg<<'\n';
        }
        if(p.shock_pressure_trace)print_shock_pressure_trace(o,*p.shock_pressure_trace);
        if(p.shock_segment_search) {
            const auto& search=*p.shock_segment_search;
            o<<"ЧАСТИЧНЫЙ РЕЗУЛЬТАТ — ЛОКАЛЬНАЯ ДИАГНОСТИКА WS: точные границы, другие корни и область вне базы не проверены; полнота и единственность не подтверждены.\n";
            if(p.shock_result)o<<"Проверено одно решение Shock WS. Температура "<<report_coordinate(p.shock_result->tp_result.temperature_K)<<" К.\n";
            if(search.interrupted)o<<"Поиск прерван: "<<search.stop_reason<<'\n';
            if(search.plan) {
                o<<"Диапазон K: "<<search.plan->minimum_K<<" — "<<search.plan->maximum_K<<"; непроверенные границы: ";
                for(const auto& boundary:search.plan->boundaries)o<<boundary.temperature_K<<' ';o<<'\n';
                for(size_t i=0;i<search.attempts.size();++i) {
                    const auto& a=search.attempts[i];const auto& segment=search.plan->segments[i];
                    o<<"Участок "<<i<<" ("<<segment.lower_K<<", "<<segment.upper_K<<") K: "
                     <<shock_segment_description(a.status,r.options.temperature_bounds_explicit && (r.job.astra_overlay_database || p.catalog==DosPoint::Catalog::bas))<<'\n';
                    if(a.expansion_edges)o<<"Пропущено состояний с расширением на краях сетки: "<<a.expansion_edges<<'\n';
                    o<<"Кандидаты: ";for(const auto& name:a.candidates)o<<name<<' ';o<<"\nНедоступны: ";for(const auto& name:a.unavailable)o<<name<<' ';o<<"\nИсключённые конденсаты: ";for(const auto& name:a.omitted_condensed)o<<name<<' ';o<<'\n';
                    if(!a.error.empty())o<<"Причина: "<<a.error<<'\n';
                    if(a.pressure_trace_omitted)o<<"Трасса давления пропущена из-за ограничения памяти.\n";else if(a.pressure_trace)print_shock_pressure_trace(o,*a.pressure_trace);
                    if(a.status==ShockSegmentStatus::found && a.result) {
                        const auto& v=a.result->state;const auto& tp=v.tp_result;
                        const double energy_scale=technical?4184.:1000.;
                        o<<"Локально: P, "<<(technical?"ата":"МПа")<<" = "<<tp.pressure_Pa/(technical?98066.5:1e6)
                         <<"; T, K = "<<tp.temperature_K<<"\nH, "<<(technical?"ккал/кг":"кДж/кг")<<" = "<<tp.properties.enthalpy_J/energy_scale
                         <<"; U, "<<(technical?"ккал/кг":"кДж/кг")<<" = "<<v.internal_energy_J_kg/energy_scale
                         <<"; S, "<<(technical?"ккал/(кг K)":"кДж/(кг K)")<<" = "<<tp.properties.entropy_J_per_K/energy_scale
                         <<"; V газа, м³/кг = "<<tp.properties.ideal_gas_volume_m3
                         <<"\nПерепад скорости вещества, м/с = "<<v.particle_velocity_jump_m_s
                         <<"; скорость фронта относительно исходного газа, м/с = "<<v.shock_speed_m_s
                         <<"\nНевязка энергии, Дж/кг = "<<v.hugoniot_residual_J_kg<<"; невязка скорости, м/с = "<<a.result->velocity_residual_m_s;
                        double gas_moles=0;
                        for(const auto& amount:tp.amounts) {
                            if(!std::isfinite(amount.moles) || amount.moles<0)
                                throw std::runtime_error("Invalid WS composition");
                            if(!amount.condensed)gas_moles+=amount.moles;
                        }
                        if(!(gas_moles>0) || !std::isfinite(gas_moles) || !(tp.pressure_Pa>0) || !std::isfinite(tp.pressure_Pa))
                            throw std::runtime_error("WS requires a finite positive gas amount and pressure");
                        const double volume=tp.properties.ideal_gas_volume_m3;
                        if(r.job.print_mode==DosPrintMode::number_density && (!(volume>0) || !std::isfinite(volume)))
                            throw std::runtime_error("PrC requires a finite positive gas volume");
                        const char* unit=r.job.print_mode==DosPrintMode::molar?"моль/кг":r.job.print_mode==DosPrintMode::volume_fraction?"объёмная доля":r.job.print_mode==DosPrintMode::number_density?"частиц/см³":technical?"ата":"МПа";
                        o<<"\nСостав, "<<unit<<": ";
                        for(const auto& amount:tp.amounts) {
                            if(amount.condensed || !visible(amount))continue;
                            if(amount.trace) {o<<amount.name<<"=следы ";continue;}
                            double value=amount.moles;
                            if(r.job.print_mode==DosPrintMode::volume_fraction || r.job.print_mode==DosPrintMode::partial_pressure)value/=gas_moles;
                            if(r.job.print_mode==DosPrintMode::partial_pressure)value*=tp.pressure_Pa/(technical?98066.5:1e6);
                            if(r.job.print_mode==DosPrintMode::number_density && amount.moles>0) {
                                constexpr double avogadro_per_cm3=6.02214076e17;
                                const double ratio=amount.moles/volume;
                                if(std::isnormal(ratio))value=ratio*avogadro_per_cm3;
                                else if(std::isfinite(ratio))value=std::exp(std::log(amount.moles)-std::log(volume)+std::log(avogadro_per_cm3));
                                else throw std::runtime_error("PrC number density is not representable");
                                if(value<=0)throw std::runtime_error("PrC number density is not representable");
                            }
                            if(!std::isfinite(value))throw std::runtime_error("WS composition value is not representable");
                            o<<amount.name<<'='<<value<<' ';
                        }
                        o<<'\n';
                        const bool by_mass=r.job.print_mode==DosPrintMode::volume_fraction ||
                                           r.job.print_mode==DosPrintMode::partial_pressure;
                        bool heading=false;
                        for(const auto& amount:tp.amounts) {
                            if(!amount.condensed || !visible(amount))continue;
                            if(!heading)o<<"Конденсаты, "<<(by_mass?"массовая доля рабочего тела":"моль/кг")<<": ";
                            heading=true;
                            double value=amount.moles;
                            if(by_mass) {
                                const auto mass=r.condensed_molar_mass_kg.find(amount.name);
                                if(mass==r.condensed_molar_mass_kg.end() || !mass->second)
                                    throw std::runtime_error("WS: неизвестна молярная масса "+amount.name);
                                value*=*mass->second;
                                if(!std::isfinite(value))throw std::runtime_error("Invalid WS condensate mass fraction");
                            }
                            o<<amount.name<<'='<<value<<' ';
                        }
                        if(heading)o<<'\n';
                    }
                }
            }
            // The local section above already includes the state, velocities
            // and composition in the requested units. Print it only once.
            if(p.shock_result)continue;
        }
        if(!p.nozzle_condition_requests.empty()) {
            o<<"УСЛОВИЯ СОПЛА:\n";
            for(size_t k=0;k<p.nozzle_condition_requests.size();++k) {
                o<<"  "<<k+1<<": ";
                const auto& value=p.nozzle_condition_requests[k];
                if(value)o<<outlet_kind(r.job)<<'='<<report_coordinate(*value)<<(r.job.nozzle_ratio_kind ? "" : " МПа");
                else o<<"KP";
                const auto status=outlet_status(p,r.job,k);
                if(status.section)o<<" — рассчитано";
                else if(status.skipped)o<<" — ноль пропущен";
                else if(!status.error.empty())o<<" — ошибка: "<<status.error;
                else o<<" — не выполнено";
                o<<'\n';
            }
        }
        if(p.nozzle_throat_trace_condition) {
            o<<"ДИАГНОСТИКА ГОРЛА: условие "<<*p.nozzle_throat_trace_condition+1<<"; ";
            if(p.nozzle_throat_trace_omitted)o<<"трасса пропущена из-за общего ограничения памяти.\n";
            else if(p.nozzle_throat_trace) {
                const auto& tr=*p.nozzle_throat_trace;o<<"проб давления: "<<tr.count<<", пропущено записей: "<<tr.dropped<<'\n';
                if(tr.interrupted)o<<"Поиск прерван: "<<(tr.interruption_reason==CalculationCancelled::Reason::deadline?"истёк лимит":"отмена")<<'\n';
                for(size_t i=0;i<tr.count;++i){const auto& a=tr.probes[i];const auto& l=tr.local_ps[i];o<<"  P="<<a.pressure_Pa<<" Па; "<<throat_stage(a.stage)<<"; "<<throat_status(a.status);if(a.error[0])o<<"; "<<a.error.data();if(a.error_truncated)o<<" [усечено]";o<<'\n';
                    if(!l.entered)continue;o<<"    P,S: "<<l.requested_temperature_K[0]<<"–"<<l.requested_temperature_K[1]<<" K; "<<l.full_error.data()<<"; усечено строк: "<<l.truncated_strings<<"; inverse="<<l.inverse_started<<'/'<<l.inverse_completed<<'\n';
                    if(l.bracket_found){o<<"    Скобка: "<<l.bracket_K[0]<<"–"<<l.bracket_K[1]<<" K; фазы: ";for(size_t side=0;side<2;++side){o<<'[';for(size_t j=0;j<l.phase_count[side] && j<l.bracket_phases[side].size();++j)o<<l.bracket_phases[side][j].data()<<' ';o<<"пропущено="<<l.phases_dropped[side]<<"] ";}o<<'\n';}
                    for(const auto& t:l.probes){o<<"      "<<temperature_status(t.status)<<" "<<temperature_solver(t.solver);if(t.status!=LocalProbeStatus::unstarted)o<<" T="<<t.temperature_K;if(t.has_residual)o<<" dS="<<t.entropy_residual_J_per_K;if(t.primary_error[0])o<<" primary="<<t.primary_error.data();if(t.error[0])o<<" error="<<t.error.data();o<<'\n';}
                }
            }
        }
        if(p.nozzle_local_ps_failure) {
            try {std::rethrow_exception(p.nozzle_local_ps_failure);}
            catch(const PurePSLocalFailure& e) {print_local_ps_trace(o,e.requested_temperature_K,{},e.probes);
                try {std::rethrow_if_nested(e);}catch(const std::exception& nested){o<<"Причина: "<<std::string(nested.what()).substr(0,512)<<'\n';}catch(...){o<<"Причина: неизвестное исключение\n";}}
            catch(const NozzlePostLocalFailure& e) {print_local_ps_trace(o,e.trace.requested_temperature_K,e.trace.local_temperature_K,e.trace.probes);
                try {std::rethrow_if_nested(e);}catch(const std::exception& nested){o<<"Причина: "<<std::string(nested.what()).substr(0,512)<<'\n';}catch(...){o<<"Причина: неизвестное исключение\n";}}
        }
        if(p.empirical_mx_inverse_trace) {
            const auto& tr=*p.empirical_mx_inverse_trace;
            o<<"Обратный экспериментальный MX: заданный диапазон, K = ["<<tr.requested_temperature_K[0]<<", "<<tr.requested_temperature_K[1]
             <<"]; исследованный диапазон, K = ["<<tr.searched_temperature_K[0]<<", "<<tr.searched_temperature_K[1]<<"]\n";
            for(const auto& probe:tr.probes)if(probe.status!=EmpiricalMXInverseProbeStatus::unstarted)
                o<<"Проба T = "<<probe.temperature_K<<", состояние: "<<empirical_inverse_status(probe.status)
                 <<(probe.reason[0]?", причина: ":"")<<probe.reason.data()<<'\n';
            if(p.empirical_mx_inverse) {const auto& inv=*p.empirical_mx_inverse;
                const bool entropy=inv.property==EmpiricalMXInverseProperty::entropy;
                const char* name=entropy?"энтропия":inv.property==EmpiricalMXInverseProperty::enthalpy?"энтальпия":"внутренняя энергия";
                const char* unit=entropy?"Дж/(кг·К)":"Дж/кг";
                o<<"Целевое значение ("<<name<<"), "<<unit<<" = "<<inv.target<<"; невязка, "<<unit<<" = "<<inv.residual
                 <<"; заключительный интервал или приближённая точка, K = ["<<inv.final_bracket_K[0]<<", "<<inv.final_bracket_K[1]<<"]\n";}
        }
        if(p.condensate_tv) {
            const auto& state=*p.condensate_tv;
            const auto& a=state.properties;
            const double scale=technical?4184.:1000.;
            const auto* unit=technical?"ккал/кг":"кДж/кг";
            const auto* per_k=technical?"ккал/(кг K)":"кДж/(кг K)";
            o<<"ЧАСТИЧНЫЙ РЕЗУЛЬТАТ. Газовая фаза отсутствует.\n"
             <<"T, K = "<<state.temperature_K<<"\nЗаданный V, м³/кг = "<<state.requested_volume_m3_kg
             <<"\nДавление не определено. Физический объём вещества не определён.\n"
             <<"H, "<<unit<<" = "<<a.enthalpy_J/scale<<"\nS, "<<per_k<<" = "<<a.entropy_J_per_K/scale
             <<"\nG, "<<unit<<" = "<<a.gibbs_energy_J/scale<<"\nCp, "<<per_k<<" = "<<a.frozen_heat_capacity_J_per_K/scale
             <<"\nВнутренняя энергия U недоступна.\nСОСТАВ, моль/кг\n"
             <<state.name<<" [конденсированная] = "<<state.moles<<"\nМассовая доля = 1\n";
            if(r.job.print_mode==DosPrintMode::number_density)
                o<<"Для PrC нужна плотность конденсата. Концентрация в частицах на см³ недоступна.\n";
            continue;
        }
        if(p.empirical_mx_result) {
            const auto& m=*p.empirical_mx_result;
            o<<"ЧАСТИЧНЫЙ РЕЗУЛЬТАТ: экспериментальная модель бинарного MX; G/Cp недоступны.\n"
             <<"T, K = "<<m.temperature_K<<"; P, "<<(technical?"кгс/см²":"МПа")<<" = "<<m.pressure_Pa/(technical?98066.5:1e6)<<"; объём газа, м³/кг = "<<m.gas_volume_m3
             <<"\nНевязка EOS = "<<m.eos_residual_relative;
            if(m.fixed_point_residual)o<<"; невязка состава = "<<*m.fixed_point_residual;
            else o<<"; состав жидкого раствора и невязка состава недоступны";
            o<<'\n';
            if(m.estimated_hs) {
                const double u=m.estimated_hs->enthalpy_J-m.pressure_Pa*m.gas_volume_m3;
                if(!std::isfinite(u))throw std::runtime_error("Empirical MX internal energy estimate is not representable");
                const double scale=technical?4184.:1000.;
                o<<"Экспериментальная оценка H, "<<(technical?"ккал/кг":"кДж/кг")<<" = "<<m.estimated_hs->enthalpy_J/scale
                 <<"; U без объёма конденсата = "<<u/scale
                 <<"; S, "<<(technical?"ккал/(кг K)":"кДж/(кг K)")<<" = "<<m.estimated_hs->entropy_J_per_K/scale<<'\n';
            } else o<<"Оценки H/S недоступны: "<<m.estimated_hs_unavailable_reason<<'\n';
            if(prc) {
                print_prc(m.amounts,m.gas_volume_m3,false,&m);
            } else {
                double gas_moles=0;for(const auto& a:m.amounts)if(!a.condensed)gas_moles+=a.moles;
                if(!std::isfinite(gas_moles)||gas_moles<=0)throw std::runtime_error("Cannot report empirical MX without positive gas amount");
                if(r.job.print_mode==DosPrintMode::molar)o<<"СОСТАВ, моль/кг\n";
                else o<<"СОСТАВ: газ — "<<(r.job.print_mode==DosPrintMode::volume_fraction?"объёмная доля":(technical?"парциальное давление, ата":"парциальное давление, МПа"))<<"; конденсат — массовая доля рабочего тела\n";
                for(size_t i=0;i<m.amounts.size();++i) {
                    const auto& a=m.amounts[i];
                    if(!std::isfinite(a.moles)||a.moles<0)throw std::runtime_error("Invalid amount in DOS composition report");
                    if(!r.job.print_full_composition && a.moles<1e-6)continue;
                    double value=a.moles;
                    if(r.job.print_mode!=DosPrintMode::molar) {
                        if(a.condensed) {
                            const auto it=r.condensed_molar_mass_kg.find(a.name);
                            if(a.moles!=0 && (it==r.condensed_molar_mass_kg.end() || !it->second || !std::isfinite(*it->second)))throw std::runtime_error("Condensed species molar mass unavailable: "+a.name);
                            value=a.moles==0?0:a.moles*(*it->second);
                        } else {
                            value=a.moles/gas_moles;
                            if(r.job.print_mode==DosPrintMode::partial_pressure)value*=m.pressure_Pa/(technical?98066.5:1e6);
                        }
                    }
                    if(!std::isfinite(value))throw std::runtime_error("DOS composition value is not representable");
                    o<<a.name;if(m.phase_indices.at(i)==1)o<<" (MX"<<r.job.mixtures.at(0).id<<", раствор)";
                    if(r.job.print_mode==DosPrintMode::molar)o<<(a.condensed?" [конденсированная]":" [газ]");
                    else o<<(a.condensed?" [конденсированная, массовая доля]":r.job.print_mode==DosPrintMode::volume_fraction?" [газ, объёмная доля]":technical?" [газ, ата]":" [газ, МПа]");
                    o<<" = "<<value<<'\n';
                }
            }
            print_mx_fractions(m.amounts,&m);
            for(const auto& warning:m.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<warning<<'\n';
            continue;
        }
        if(!p.output && !p.uv_result && !p.ps_result && !p.vs_result && !p.shock_result) {
            o<<"ОШИБКА: "<<p.error<<'\n';
            if(p.temperature_hint) {
                const auto& hint=*p.temperature_hint;
                const auto precision=o.precision();
                o<<"Проверенный интервал только для этой точки "<<std::setprecision(std::numeric_limits<double>::max_digits10)
                 <<hint.lower_K<<"–"<<hint.upper_K<<" К. При повторном расчёте найдено T = "
                 <<hint.temperature_K<<" К."<<std::setprecision(precision)<<'\n';
            }
            if(p.alternative_count()) {
                o<<"Найденные варианты для уточнения диапазона."
                  <<(r.job.print_mode==DosPrintMode::molar?" Состав в моль/кг.\n":"\n");
                const auto precision=o.precision();
                for(std::size_t i=0;i<p.alternative_count();++i) {
                    const auto& candidate=p.alternative(i);
                    o<<std::setprecision(std::numeric_limits<double>::max_digits10)
                     <<"T = "<<candidate.temperature_K<<" К"<<std::setprecision(precision)
                     <<", P = "<<report_coordinate(candidate.pressure_Pa/(technical?98066.5:1e6))<<(technical?" кгс/см²":" МПа")
                     <<", H = "<<candidate.properties.enthalpy_J/(technical?4184.:1000.)<<' '<<energy_unit<<'\n';
                    if(!p.shock_candidates.empty()) {
                        const auto& shock=p.shock_candidates.at(i);
                        o<<"Невязка ударной адиабаты, "<<(technical?"ккал/кг":"Дж/кг")<<" = "
                         <<shock.hugoniot_residual_J_kg/(technical?4184.:1.)<<'\n';
                        print_shock_motion(shock);
                    }
                    if(!use_molar_output(o,r.job,candidate)) {
                        if(prc)print_prc(candidate.amounts,candidate.properties.ideal_gas_volume_m3);
                        else print_gas_fractions(candidate);
                        continue;
                    }
                    for(const auto& amount:candidate.amounts) {
                        if(amount.trace) {o<<"  "<<amount.name<<"=следы";continue;}
                        if(!visible(amount))continue;
                        o<<"  "<<amount.name<<'='<<amount.moles;
                    }
                    o<<'\n';
                    print_mx_fractions(candidate.amounts);
                }
            }
            continue;
        }
        const CommandSnapshot* snap=p.output ? &*p.output->snapshot : nullptr;
        const SingleSnapshot* single=snap ? &std::get<SingleSnapshot>(snap->result) : nullptr;
        const Result& v=p.shock_result ? p.shock_result->tp_result : p.vs_result ? p.vs_result->tv_result : p.ps_result ? p.ps_result->tp_result : p.uv_result ? p.uv_result->tv_result : (single->hp_result?single->hp_result->tp_result:*single->tp_result); const auto& a=v.properties;
        if(technical) {
            o<<"P, кгс/см² = "<<report_coordinate(v.pressure_Pa/98066.5)<<"\nT, K = "<<report_coordinate(v.temperature_K)
             <<"\nH, ккал/кг = "<<a.enthalpy_J/4184<<"\nU (без объёма конденсатов), ккал/кг = "<<(a.enthalpy_J-v.pressure_Pa*a.ideal_gas_volume_m3)/4184
             <<"\nS, ккал/(кг K) = "<<a.entropy_J_per_K/4184<<"\nG, ккал/кг = "<<a.gibbs_energy_J/4184
             <<"\nCp замороженная, ккал/(кг K) = "<<a.frozen_heat_capacity_J_per_K/4184;
        } else {
            o<<"P, МПа = "<<report_coordinate(v.pressure_Pa/1e6)<<"\nT, K = "<<report_coordinate(v.temperature_K)<<"\nH, кДж/кг = "<<a.enthalpy_J/1000;
            if(a.ideal_gas_volume_m3>0) {
                const bool condensed=v.gas_only_condensed_volume_ignored ||
                    std::any_of(v.amounts.begin(),v.amounts.end(),[](const auto& x){return x.condensed && x.moles>0;});
                o<<(condensed?"\nU (без объёма конденсатов), кДж/кг = ":"\nU расчётная, кДж/кг = ")
                 <<(a.enthalpy_J-v.pressure_Pa*a.ideal_gas_volume_m3)/1000;
            }
            o<<"\nS, кДж/(кг K) = "<<a.entropy_J_per_K/1000<<"\nG, кДж/кг = "<<a.gibbs_energy_J/1000<<"\nCp замороженная, кДж/(кг K) = "<<a.frozen_heat_capacity_J_per_K/1000;
        }
        o<<"\nОбъём идеального газа без объёма конденсированных фаз, м3/кг = "<<a.ideal_gas_volume_m3<<"\nCp равновесная, k, скорость звука: недоступно\n";
        if (ordinary_temperature) {
            const auto count = std::count_if(v.amounts.begin(), v.amounts.end(), visible);
            o<<"Показано "<<count<<" из "<<v.amounts.size()<<" рассчитанных значений. ";
            if (r.job.print_full_composition) o<<"PrFull включает все количества.\n";
            else {
                o<<"Печатаются количества от "<<minimum_printed_mol_kg<<" моль/кг включительно. ";
                if(std::any_of(v.amounts.begin(),v.amounts.end(),[](const auto& x){return x.trace;}))
                    o<<"Следы ниже численного диапазона отмечены отдельно. ";
                o<<"Полный состав доступен в JSON и при <PrFull>.\n";
            }
        }
        if(use_molar_output(o,r.job,v)) {
            o<<"СОСТАВ, моль/кг\n";
            for(const auto& x:v.amounts) if(visible(x)) {
                if(x.trace) {o<<x.name<<" [газ] = следы\n";continue;}
                o<<x.name;
                if(x.solution_group)o<<" (MX"<<x.solution_group<<", раствор)";
                o<<(x.condensed?" [конденсированная]":" [газ]")<<" = "<<x.moles<<'\n';
            }
            print_mx_fractions(v.amounts);
        } else if(prc) {
            print_prc(v.amounts,a.ideal_gas_volume_m3);
        } else {
            print_gas_fractions(v);
        }
        o<<"Невязка KKT = "<<v.max_kkt_residual<<"\nНевязки элементов, моль на базис 1 кг: ";
        const auto* feed=p.input_elements?&*p.input_elements:&r.job.elements;
        if(!r.job.composition_points.empty()) {
            const auto& row_elements=r.job.composition_points.at(p.composition_index).elements;
            if(row_elements)feed=&*row_elements;
        }
        print_elements(o,v.element_residuals_mol,feed);o<<'\n';
        if(v.ionized) o<<"Невязка заряда, моль элементарного заряда = "<<v.charge_residual_mol<<'\n';
        if(single && single->hp_result) {
            const auto& hp=*single->hp_result;
            o<<"Невязка энтальпии, Дж на базис 1 кг = "<<hp.enthalpy_residual_J<<'\n';
            if(hp.requested_temperature_bracket_K && hp.searched_temperature_bracket_K) {
                o<<"Исходный интервал поиска температуры, K = ["<<(*hp.requested_temperature_bracket_K)[0]<<", "<<(*hp.requested_temperature_bracket_K)[1]<<"]\n"
                 <<"Проверенный подынтервал поиска температуры, K = ["<<(*hp.searched_temperature_bracket_K)[0]<<", "<<(*hp.searched_temperature_bracket_K)[1]<<"]\n";
            }
        }
        if(p.shock_result) {
            const auto& shock=*p.shock_result;
            o<<"Внутренняя энергия за фронтом, "<<(technical?"ккал/кг":"Дж/кг")<<" = "<<(technical?shock.internal_energy_J_kg/4184:shock.internal_energy_J_kg)
             <<"\nНевязка ударной адиабаты, "<<(technical?"ккал/кг":"Дж/кг")<<" = "<<(technical?shock.hugoniot_residual_J_kg/4184:shock.hugoniot_residual_J_kg)
             <<'\n';
            if(p.partial_shock)o<<(p.shock_velocity_result?"ЧАСТИЧНЫЙ РЕЗУЛЬТАТ Shock WS\n":"ЧАСТИЧНЫЙ РЕЗУЛЬТАТ Shock PS\n");
            print_shock_motion(shock);
            if(p.shock_velocity_result) {
                const auto& velocity=*p.shock_velocity_result;
                o<<"Заданный WS (перепад скорости вещества), м/с = "<<velocity.target_velocity_jump_m_s
                 <<"\nНевязка WS, м/с = "<<velocity.velocity_residual_m_s
                 <<"\nПроверенная скобка давления, Па = ["<<velocity.requested_pressure_bracket_Pa[0]<<", "<<velocity.requested_pressure_bracket_Pa[1]<<"]\n";
                if(velocity.scanned_pressure_range_Pa)o<<"Диапазон сетки давления, Па = ["<<(*velocity.scanned_pressure_range_Pa)[0]<<", "<<(*velocity.scanned_pressure_range_Pa)[1]<<"]; отдельные пробы могут быть неуспешными.\n";
                for(const auto& w:velocity.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
            }
        }
        if(p.freeze_temperature_info) {
            const auto& info=*p.freeze_temperature_info;
            o<<"Tfr, K = "<<report_coordinate(*r.job.freeze_temperature_K);
            if(info.pressure_Pa && info.temperature_K)o<<"; точка замораживания: P, "<<(technical?"ата":"МПа")<<" = "<<report_coordinate(*info.pressure_Pa/(technical?98066.5:1e6))<<"; T, K = "<<report_coordinate(*info.temperature_K);
            if(info.entropy_residual_J_per_K)o<<"; невязка энтропии, "<<(technical?"ккал/(кг·K)":"Дж/(кг·K)")<<" = "<<*info.entropy_residual_J_per_K/(technical?4184:1);
            o<<'\n';
            for(const auto& warning:info.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<warning<<'\n';
        }
        for(const auto& selected:p.nozzle_sections) {
            if(selected.frozen_result) {
                const auto& f=*selected.frozen_result;const auto& x=f.exit;
                if(selected.tfr_critical)o<<"СОПЛО: КРИТИЧЕСКОЕ СЕЧЕНИЕ (ПРИБЛИЖЕНИЕ ПО ЭНТАЛЬПИИ); ";
                if(selected.reference_enthalpy_J)o<<"Опорная равновесная энтальпия, Дж/кг = "<<*selected.reference_enthalpy_J<<'\n';
                if(selected.tfr_critical_detail && selected.tfr_critical_detail->requested_area_ratio && selected.tfr_critical_detail->actual_area_ratio)
                    o<<"СОПЛО: отношение площади к критической = "<<*selected.tfr_critical_detail->actual_area_ratio<<"; задано = "<<report_coordinate(*selected.tfr_critical_detail->requested_area_ratio)<<'\n';
                if(selected.frozen_throat_detail && selected.frozen_throat_detail->requested_area_ratio && selected.frozen_throat_detail->actual_area_ratio)
                    o<<"СОПЛО: отношение площади к критической = "<<*selected.frozen_throat_detail->actual_area_ratio<<"; задано = "<<report_coordinate(*selected.frozen_throat_detail->requested_area_ratio)<<'\n';
                o<<(selected.frozen_at_temperature?"СОПЛО: СОСТАВ ЗАМОРОЖЕН ПРИ Tfr; P выхода, ":selected.frozen_throat_detail?"СОПЛО: ЗАМОРОЖЕННЫЙ СОСТАВ ГОРЛА; P выхода, ":"СОПЛО: ЗАМОРОЖЕННЫЙ СОСТАВ КАМЕРЫ; P выхода, ")<<(technical?"ата":"МПа")<<" = "<<report_coordinate(x.pressure_Pa/(technical?98066.5:1e6))
                 <<"; T выхода, K = "<<report_coordinate(x.temperature_K)<<"\nЭнтальпия, "<<(technical?"ккал/кг":"кДж/кг")<<" = "<<x.enthalpy_J/(technical?4184:1000)
                 <<"\nЭнтропия, "<<(technical?"ккал/(кг·K)":"Дж/(кг·K)")<<" = "<<x.entropy_J_per_K/(technical?4184:1)
                 <<"\nОбъём газа, м³/кг = "<<x.ideal_gas_volume_m3<<"\nСкорость выхода, м/с = "<<f.velocity_m_s
                 <<"\nМассовый расход на площадь, кг/(м²·с) = "<<f.mass_flux_kg_m2_s<<"\nУдельная площадь, м²·с/кг = "<<f.specific_area_m2_s_kg
                 <<"\nВакуумная эффективная скорость, м/с = "<<f.vacuum_velocity_m_s<<"\nВакуумный удельный импульс, с = "<<f.vacuum_isp_s
                 <<"\nНевязка энтропии, "<<(technical?"ккал/(кг·K)":"Дж/(кг·K)")<<" = "<<f.entropy_residual_J_per_K/(technical?4184:1);
                print_nozzle_composition(x.amounts,x.ideal_gas_volume_m3,x.pressure_Pa);
                for(const auto& w:f.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
                if(selected.frozen_throat_detail)for(const auto& w:selected.frozen_throat_detail->warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
                if(selected.tfr_critical_detail)for(const auto& w:selected.tfr_critical_detail->warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
                continue;
            }
            const auto& section=selected.state;
            const auto& exit=section.exit.tp_result;
            if(selected.sound_speed_m_s && exit.gas_only_condensed_volume_ignored)
                o<<"СОПЛО: ДВУХФАЗНОЕ ПРИБЛИЖЕНИЕ — объём конденсата и скольжение фаз не учитываются; расход, площадь и импульс приближённые.\n";
            o<<((selected.sound_speed_m_s||selected.sound_limits||selected.tfr_critical)?"СОПЛО: КРИТИЧЕСКОЕ СЕЧЕНИЕ; P выхода, ":"СОПЛО: P выхода, ")<<(technical?"ата":"МПа")<<" = "<<report_coordinate(exit.pressure_Pa/(technical?98066.5:1e6))<<"; T выхода, K = "<<report_coordinate(exit.temperature_K)
             <<"\nСкорость выхода, м/с = "<<section.velocity_m_s<<"\nМассовый расход на площадь, кг/(м²·с) = "<<section.mass_flux_kg_m2_s
             <<"\nУдельная площадь, м²·с/кг = "<<section.specific_area_m2_s_kg<<"\nВакуумная эффективная скорость, м/с = "<<section.vacuum_velocity_m_s
             <<"\nВакуумный удельный импульс, с = "<<section.vacuum_isp_s<<"\nНевязка энтропии, "<<(technical?"ккал/(кг·K)":"Дж/(кг·K)")<<" = "<<(technical?section.exit.entropy_residual_J_per_K/4184:section.exit.entropy_residual_J_per_K);
            if(selected.sound_limits)
                o<<"\nСкорость звука со стороны меньшего давления, м/с = "<<selected.sound_limits->lower_pressure_m_s
                 <<"\nСкорость звука со стороны большего давления, м/с = "<<selected.sound_limits->higher_pressure_m_s;
            else if(selected.sound_speed_m_s)o<<(exit.gas_only_condensed_volume_ignored?"\nЭффективная равновесная скорость двухфазной модели, м/с = ":"\nСкорость звука по локальной изоэнтропе, м/с = ")<<*selected.sound_speed_m_s;
            if(selected.reference_enthalpy_J)o<<"\nОпорная равновесная энтальпия, Дж/кг = "<<*selected.reference_enthalpy_J;
            if(selected.tfr_critical_detail && selected.tfr_critical_detail->requested_area_ratio && selected.tfr_critical_detail->actual_area_ratio)
                o<<"\nОтношение площади к критической = "<<*selected.tfr_critical_detail->actual_area_ratio<<"; задано = "<<report_coordinate(*selected.tfr_critical_detail->requested_area_ratio);
            if(selected.area_result) {const auto& area=*selected.area_result;
                o<<"\nОтношение площади к критической = "<<area.actual_area_ratio<<"; задано = "<<report_coordinate(area.requested_area_ratio)<<"; относительная невязка = "<<area.relative_residual;
                for(const auto& w:area.warnings)o<<"\nПРЕДУПРЕЖДЕНИЕ: "<<w;
            }
            print_nozzle_composition(exit.amounts,exit.properties.ideal_gas_volume_m3,exit.pressure_Pa);
            if(section.pure_ps_local)print_local_ps_trace(o,section.pure_ps_local->requested_temperature_K,section.pure_ps_local->local_temperature_K,section.pure_ps_local->probes);
            for(const auto& w:section.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
            for(const auto& w:selected.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
            if(selected.tfr_critical_detail)for(const auto& w:selected.tfr_critical_detail->warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
        }
        if(p.uv_result) {o<<"Целевая внутренняя энергия, Дж на базис 1 кг = "<<p.uv_result->target_internal_energy_J<<"\nНевязка внутренней энергии, Дж = "<<p.uv_result->internal_energy_residual_J<<'\n'; for(const auto& w:p.uv_result->warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';}
        if(p.partial_mx)o<<"ЧАСТИЧНЫЙ РЕЗУЛЬТАТ. Для фазы компонента MX использовано допущение.\n";
        if(p.partial_entropy)o<<"ЧАСТИЧНЫЙ РЕЗУЛЬТАТ. Убывающий участок энтропии Ni(c).\n";
        if(p.ps_result) {o<<"Целевая энтропия, Дж/(кг K) = "<<p.ps_result->target_entropy_J_per_K<<"\nНевязка энтропии, Дж/(кг K) = "<<p.ps_result->entropy_residual_J_per_K<<'\n';for(const auto& w:p.ps_result->warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';}
        if(p.vs_result) {o<<"Целевая энтропия, Дж/(кг K) = "<<p.vs_result->target_entropy_J_per_K<<"\nНевязка энтропии, Дж/(кг K) = "<<p.vs_result->entropy_residual_J_per_K<<'\n';for(const auto& w:p.vs_result->warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';}
        if(snap) for(const auto& w:snap->warnings)
            if(w!=condensed_volume_warning || std::find(r.warnings.begin(),r.warnings.end(),w)==r.warnings.end())
                o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
    }
    if(r.segment_analysis) {
        write_segment_heading(o,*r.segment_analysis,r.segment_analysis_automatic_range);
        write_segment_details(o,*r.segment_analysis,r);
    } else o<<r.segment_analysis_text;
    o<<"\nСтатус: "<<r.status<<'\n';return o.str();
}
std::string command_report(const CommandOutput& out) {
    if(!out.snapshot) throw std::runtime_error("Результат недоступен для отчёта");
    const auto& snap=*out.snapshot;
    std::ostringstream o; o.imbue(std::locale::classic()); o<<std::setprecision(12);
    o<<"РЕЗУЛЬТАТ: "<<snap.kind<<"\nСтатус: "<<snap.status<<'\n';
    for(const auto& w:snap.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
    const auto show=[&](const Result& v,std::optional<double> m) {
        bool mass=m && std::isfinite(*m) && *m>0; double k=mass?*m:1.0; const auto& a=v.properties;
        o<<"P, Па = "<<v.pressure_Pa<<"  T, K = "<<v.temperature_K<<'\n';
        if(mass) o<<"Базис, кг = "<<*m<<"\nH, кДж/кг = "<<a.enthalpy_J/(1000*k)<<"\nS, кДж/(кг K) = "<<a.entropy_J_per_K/(1000*k)<<"\nG, кДж/кг = "<<a.gibbs_energy_J/(1000*k)<<"\nCp замороженная, кДж/(кг K) = "<<a.frozen_heat_capacity_J_per_K/(1000*k)<<"\nОбъём идеального газа без объёма конденсированных фаз, м3/кг = "<<a.ideal_gas_volume_m3/k<<'\n';
        else o<<"Массовый базис недоступен; экстенсивные величины SI\nH, Дж = "<<a.enthalpy_J<<"\nS, Дж/K = "<<a.entropy_J_per_K<<"\nG, Дж = "<<a.gibbs_energy_J<<"\nCp замороженная, Дж/K = "<<a.frozen_heat_capacity_J_per_K<<"\nОбъём идеального газа, м3 = "<<a.ideal_gas_volume_m3<<'\n';
        o<<"Cp равновесная, k, скорость звука: недоступно\nСостав, "<<(mass?"моль/кг":"моль")<<":\n";
        for(const auto& x:v.amounts)o<<x.name<<(x.condensed?" [конденсированная]":" [газ]")<<" = "<<x.moles/k<<'\n';
        o<<"Невязка KKT = "<<v.max_kkt_residual<<"\nНевязки элементов, моль: ";for(double x:v.element_residuals_mol)o<<x<<' ';o<<'\n';
    };
    const auto points=[&](const std::vector<AnalysisPoint>& ps,const char* axis){for(const auto& p:ps){o<<"\nТочка "<<p.index+1; if(axis)o<<"  "<<axis; o<<" = "<<p.axis_value<<'\n';o<<"Выбранные вещества и фазы: ";for(const auto& name:p.candidates)o<<name<<' ';o<<'\n';if(p.hp_result){o<<"Статус: ok\nЦелевая энтальпия, Дж = "<<p.hp_result->target_enthalpy_J<<"\nНевязка энтальпии, Дж = "<<p.hp_result->enthalpy_residual_J<<'\n';for(const auto& w:p.hp_result->warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';show(p.hp_result->tp_result,element_basis_kg(p.element_moles));}else if(p.tp_result){o<<"Статус: ok\n";show(*p.tp_result,element_basis_kg(p.element_moles));}else o<<"Статус: error\nОШИБКА: "<<p.error<<'\n';}};
    const auto mass_inputs=[&](const ParsedCommand& request) {
        if(request.has_mass) for(const auto& c:request.mass.components) {
            o<<"Исходный материал: "<<c.component<<"; масса, кг = "<<c.mass_kg<<"; фаза: "<<(c.phase.empty()?"неизвестно":c.phase)<<"; источник: "<<(c.source.empty()?"неизвестно":c.source)<<"; смесь: "<<(c.mixture?"да":"нет")<<"; пользовательская энтальпия: "<<(c.user_enthalpy_used?"да":"нет")<<'\n';
            if(!c.mixture){o<<"Атомная формула: ";print_elements(o,c.elemental_formula);o<<'\n';}
        }
    };
    if(const auto* s=std::get_if<SingleSnapshot>(&snap.result)) {
        o<<"Выбранные вещества и фазы: "; for(const auto& name:(s->request.hp?s->request.hp_request.candidates:s->request.tp.candidates))o<<name<<' '; o<<"\nРавновесие ограничено выбранными веществами; отсутствие графита не доказывает отсутствия сажи.\n";
        const auto& candidates=s->request.hp?s->request.hp_request.candidates:s->request.tp.candidates;
        if(snap.imported_catalog) {
            o<<"Импортированные записи пользователя; совместимость стандартных состояний не проверена.\nSHA-256: "<<snap.imported_catalog->sha256()<<'\n';
            for(const auto& item:snap.imported_catalog->imports()) {
                o<<"Импорт: "<<item.id<<"; выбран кандидат: "<<(std::find(candidates.begin(),candidates.end(),item.id)!=candidates.end()?"да":"нет")<<"\nИсточник: "<<(item.source.empty()?"неизвестно":item.source)<<"\nЛицензия: "<<(item.license.empty()?"неизвестно":item.license)<<"\nСтандартное состояние: "<<(item.reference_state.empty()?"неизвестно":item.reference_state)<<"\nДиапазоны, K: ";
                if(item.intervals_K.empty()) o<<"неизвестно";
                for(const auto& interval:item.intervals_K)o<<'['<<interval[0]<<", "<<interval[1]<<"] ";o<<'\n';
            }
        }
        mass_inputs(s->request);
        if(s->hp_result) {show(s->hp_result->tp_result,snap.basis_kg);o<<"Невязка энтальпии, Дж = "<<s->hp_result->enthalpy_residual_J<<'\n';}
        else if(s->tp_result)show(*s->tp_result,snap.basis_kg);
        if(s->transport) {
            const auto& t=*s->transport; o<<"Транспортная модель: "<<t.model<<'\n';
            auto property=[&](const char* label,const TransportProperty& p){o<<label<<": "<<p.status; if(p.value)o<<" = "<<*p.value; if(!p.reason.empty())o<<" ("<<p.reason<<')';o<<'\n';};
            property("Вязкость, Па с",t.viscosity); property("Замороженная теплопроводность, Вт/(м K)",t.frozen_thermal_conductivity);
            for(const auto& source:t.sources)o<<"Источник: "<<source.reference<<" "<<source.source_url<<" "<<source.revision<<" "<<source.license<<'\n';
        }
    } else if(const auto* a=std::get_if<AnalysisSnapshot>(&snap.result)) {
        const auto& candidates=a->map_request?a->map_request->candidates:a->request.tp.candidates;
        o<<"Выбранные вещества и фазы: "; if(candidates.empty())o<<"см. по точкам"; for(const auto& name:candidates)o<<name<<' '; o<<'\n';
        mass_inputs(a->request);
        if(a->series_request) {
            if(snap.input_args.empty()) o<<"Исходный ввод недоступен\n";
            else {
                const std::vector<std::string> valued={"--series-axis","--series-start","--series-end","--series-count","--temperature","--pressure-pa","--enthalpy-j","--t-min","--t-max","--mass","--species","--element","--candidates"};
                bool incomplete=false, found=false, user_enthalpies=false;
                size_t mass_count=0; std::vector<std::string> seen;
                for(size_t i=0;i<snap.input_args.size();) {
                    const auto& key=snap.input_args[i++];
                    if(key=="--use-user-enthalpies" || key=="--assume-additive-acid") {if(key=="--use-user-enthalpies")user_enthalpies=true;continue;}
                    if(std::find(valued.begin(),valued.end(),key)==valued.end() || i==snap.input_args.size()) {incomplete=true;break;}
                    seen.push_back(key);
                    const auto& value=snap.input_args[i++];
                    if(key=="--species" || key=="--element" || key=="--mass") {
                        const auto eq=value.find('=');
                        if(eq==std::string::npos || eq==0 || eq+1==value.size()) {incomplete=true;break;}
                        found=true;
                        if(key=="--mass") ++mass_count;
                        o<<"Исходный ввод: "<<key.substr(2)<<"; "<<value.substr(0,eq)<<" = "<<value.substr(eq+1)<<(key=="--mass"?" кг":" моль")<<"; ввод пользователя, не проверено\n";
                    }
                }
                const auto has=[&](const char* key){return std::find(seen.begin(),seen.end(),key)!=seen.end();};
                for(const char* key:{"--series-axis","--series-start","--series-end","--series-count"}) if(!has(key)) incomplete=true;
                if(a->series_request->axis==SeriesAxis::tp_temperature && !has("--pressure-pa")) incomplete=true;
                if(a->series_request->axis==SeriesAxis::tp_pressure && !has("--temperature")) incomplete=true;
                if(a->series_request->axis==SeriesAxis::hp_pressure && ((!has("--enthalpy-j") && !user_enthalpies) || !has("--t-min") || !has("--t-max"))) incomplete=true;
                if(a->request.has_mass && mass_count!=a->request.mass.components.size()) incomplete=true;
                if(incomplete || !found) o<<"Исходный ввод неполон\n";
            }
            const char* axis=a->series_request->axis==SeriesAxis::tp_temperature?"T, K":"P, Па";
            points(a->result.points,axis);
        } else if(a->map_request) points(a->result.points,"x (безразмерная доля)");
        else {o<<"Ось анализа недоступна\n";points(a->result.points,nullptr);}
    }
    else if(const auto* g=std::get_if<GridResult>(&snap.result)) {
        const auto& provenance=g->thermodynamic_data;
        o<<"Термодинамические данные: "<<provenance.kind
         <<"\nСтандартное давление, Па = "<<provenance.standard_pressure_Pa
         <<"\nРедакция: "<<(provenance.revision?*provenance.revision:"неизвестно")
     <<"\nSHA-256 исходных данных: "<<(provenance.upstream_sha256?*provenance.upstream_sha256:"неизвестно")<<'\n';
        for(const auto& p:g->points){o<<"x = "<<p.x<<" T = "<<p.temperature_K<<'\n';points({p.analysis},nullptr);}
    }
    else if(const auto* r=std::get_if<RelaxResult>(&snap.result)) {o<<"Условная координата, не физическое время: "<<r->tau<<"\nG, Дж = "<<r->G_J<<'\n';for(const auto& species:r->species)o<<species.name<<" = "<<species.amount_mol<<" моль\n";if(r->diagnostics.reason)o<<"Причина: "<<*r->diagnostics.reason<<'\n';}
    else if(const auto* catalog=std::get_if<SpeciesCatalogResult>(&snap.result)) {
        for(const auto& e:catalog->entries) {
            o<<"\n"<<e.id<<" ["<<e.phase<<"]\nЗаряд: "<<e.charge<<"\nАтомы: "; print_elements(o,e.atoms);
            o<<"\nДиапазоны, K: ";for(const auto& range:e.intervals_K)o<<'['<<range[0]<<", "<<range[1]<<"] ";
            o<<"\nИсточник: "<<e.source<<"\nURL: "<<(e.source_url?*e.source_url:"недоступно")<<"\nРедакция: "<<(e.revision?*e.revision:"недоступно")
             <<"\nЛицензия: "<<e.license<<"\nСтандартное состояние: "<<e.reference_state<<"\nПроисхождение: "<<e.origin<<"\np0, Па: "<<e.p0_Pa
             <<"\nЕдиницы: T="<<e.units.temperature<<", P="<<e.units.pressure<<", Cp="<<e.units.heat_capacity<<", H="<<e.units.enthalpy<<", S="<<e.units.entropy<<", G="<<e.units.gibbs_energy<<", NASA9="<<e.units.nasa9_basis<<'\n';
        }
        if(snap.imported_catalog)o<<"Импорт SHA-256: "<<snap.imported_catalog->sha256()<<"\nИмпортированные данные предоставлены пользователем; совместимость стандартных состояний не проверена.\n";
    }
    else if(const auto* materials=std::get_if<MaterialsCatalogResult>(&snap.result)) {
        for(const auto& e:materials->materials) {
            o<<"\n"<<e.id<<" ["<<e.phase<<"]\n";
            if(e.mixture) {o<<"Массовые доли: ";for(const auto& part:e.components)o<<part.id<<'='<<part.mass_fraction<<' ';}
            else {o<<"Атомы: ";print_elements(o,e.atoms);}
            o<<"\nЭнтальпия, кДж/кг: ";if(e.enthalpy_kJ_kg)o<<*e.enthalpy_kJ_kg;else o<<"не задана";
            o<<"\nСостояние энтальпии: "<<(e.enthalpy_phase?*e.enthalpy_phase:"не задано")<<"\nИсточник: "<<e.source<<"\nЛицензия: "<<e.license<<'\n';
        }
    }
    return o.str();
}
}
