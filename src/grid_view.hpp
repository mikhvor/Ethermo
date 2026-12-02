#pragma once
#include "phase_grid.hpp"
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace ethermo::grid_view {
enum class Marker { present, below_threshold, excluded_zero_balance, error };
enum class Shape { circle, diamond, cross };
struct Color { unsigned char red, green, blue; };
struct Style { Color color; Shape shape; bool filled; };
inline constexpr Style style(Marker marker) {
    switch (marker) {
    case Marker::present: return {{0,90,160},Shape::circle,true};
    case Marker::below_threshold: return {{0,110,40},Shape::circle,false};
    case Marker::excluded_zero_balance: return {{100,50,120},Shape::diamond,false};
    case Marker::error: return {{180,0,0},Shape::cross,false};
    }
    return {{180,0,0},Shape::cross,false};
}
struct LegendEntry { Marker marker; const wchar_t* text; Style marker_style; };
inline constexpr std::array<LegendEntry,4> legend() {
    return {{{Marker::present,L"присутствует",style(Marker::present)},
             {Marker::below_threshold,L"ниже порога",style(Marker::below_threshold)},
             {Marker::excluded_zero_balance,L"исключена",style(Marker::excluded_zero_balance)},
             {Marker::error,L"ошибка",style(Marker::error)}}};
}
struct Node { unsigned index, t_index, x_index; double temperature_K, x, amount_mol; Marker marker; std::string detail; };
struct View { std::vector<Node> nodes; std::string error; unsigned t_count{}, x_count{}; };
struct Position { int x, y; };
inline Position position(unsigned ti, unsigned xi, unsigned nt, unsigned nx, int width, int height) {
    const int left=85, right=std::max(left,width-25), top=80, bottom=std::max(top,height-50);
    const int x=nx<=1 ? (left+right)/2 : left+static_cast<int>((right-left)*static_cast<double>(xi)/(nx-1));
    const int y=nt<=1 ? (top+bottom)/2 : bottom-static_cast<int>((bottom-top)*static_cast<double>(ti)/(nt-1));
    return {x,y};
}
inline View make_view(const GridResult& grid, const std::string& phase, const std::vector<Species>& data=nasa_species()) {
    View view; view.t_count=static_cast<unsigned>(grid.temperature_axis_K.size()); view.x_count=static_cast<unsigned>(grid.x_axis.size());
    if (std::find(grid.request.candidates.begin(),grid.request.candidates.end(),phase)==grid.request.candidates.end()) { view.error="Selected phase is not in candidates"; return view; }
    auto it=std::find_if(data.begin(),data.end(),[&](const Species& s){return s.name==phase;});
    if(it==data.end() || !it->condensed) {view.error="Selected candidate is not a condensed phase";return view;}
    for(const auto& p:grid.points) {
        Node n{p.index,p.t_index,p.x_index,p.temperature_K,p.x,0,Marker::error,{}};
        if(!p.analysis.tp_result) n.detail=p.analysis.error;
        else {
            auto f=std::find_if(p.analysis.phases.begin(),p.analysis.phases.end(),[&](const PhaseAmount& a){return a.name==phase;});
            if(f==p.analysis.phases.end()) {view.error="Selected phase is missing from node result";view.nodes.clear();return view;}
            n.amount_mol=f->amount_mol;
            if(f->presence=="present") n.marker=Marker::present;
            else if(f->presence=="below_threshold") n.marker=Marker::below_threshold;
            else if(f->presence=="excluded_zero_balance") n.marker=Marker::excluded_zero_balance;
            else {view.error="Unknown phase status";view.nodes.clear();return view;}
            n.detail=f->presence;
        }
        view.nodes.push_back(std::move(n));
    }
    return view;
}
inline std::string node_detail(const Node& n) {
    std::ostringstream o; o<<std::setprecision(10)<<"index="<<n.index<<" T="<<n.temperature_K<<" K x="<<n.x<<" ";
    if(n.marker==Marker::error) o<<"error: "<<n.detail; else o<<n.detail<<" amount="<<n.amount_mol<<" mol";
    return o.str();
}
enum class SaveStatus { saved, cancelled, error };
inline SaveStatus save_utf8(const std::filesystem::path& path, const std::string& bytes, bool cancelled=false) {
    if(cancelled) return SaveStatus::cancelled;
    std::ofstream out(path,std::ios::binary|std::ios::trunc);
    if(!out) return SaveStatus::error;
    out.write(bytes.data(),static_cast<std::streamsize>(bytes.size())); out.close();
    return out ? SaveStatus::saved : SaveStatus::error;
}
}
