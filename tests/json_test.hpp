#pragma once
#include <map>
#include <vector>
#include <string>
#include <cmath>
#include <cctype>
#include <cstdlib>
#include <algorithm>
#include <stdexcept>
struct Json { char type{}; double number{}; std::string text; std::vector<Json> array; std::map<std::string,Json> object; };
struct Reader {
 const std::string& s; size_t p{};
 void space(){while(p<s.size() && std::isspace(static_cast<unsigned char>(s[p]))) ++p;}
 char take(){if(p>=s.size())throw std::runtime_error("incomplete JSON");return s[p++];}
 std::string string(){if(take()!='\"')throw std::runtime_error("JSON string expected");std::string r;while(true){char c=take();if(c=='\"')return r;if(c=='\\'){char e=take();if(e=='\"'||e=='\\'||e=='/')r+=e;else if(e=='n')r+='\n';else if(e=='r')r+='\r';else if(e=='t')r+='\t';else if(e=='u'){unsigned n=0;for(int i=0;i<4;i++){char h=take();n*=16;if(h>='0'&&h<='9')n+=h-'0';else if(h>='a'&&h<='f')n+=h-'a'+10;else if(h>='A'&&h<='F')n+=h-'A'+10;else throw std::runtime_error("invalid JSON unicode escape");}if(n<128)r+=static_cast<char>(n);else if(n<2048){r+=static_cast<char>(0xc0|(n>>6));r+=static_cast<char>(0x80|(n&63));}else{r+=static_cast<char>(0xe0|(n>>12));r+=static_cast<char>(0x80|((n>>6)&63));r+=static_cast<char>(0x80|(n&63));}}else throw std::runtime_error("unsupported JSON escape");}else r+=c;}}
 Json value(){space();Json v;char c=s.at(p);if(c=='{'){v.type='o';take();space();if(s.at(p)=='}'){take();return v;}do{space();auto k=string();space();if(take()!=':')throw std::runtime_error("JSON colon expected");if(!v.object.emplace(k,value()).second)throw std::runtime_error("duplicate JSON key");space();c=take();}while(c==',');if(c!='}')throw std::runtime_error("JSON object end expected");return v;}
 if(c=='['){v.type='a';take();space();if(s.at(p)==']'){take();return v;}do{v.array.push_back(value());space();c=take();}while(c==',');if(c!=']')throw std::runtime_error("JSON array end expected");return v;}
 if(c=='\"'){v.type='s';v.text=string();return v;}if(c=='n' && s.compare(p,4,"null")==0){p+=4;v.type='n';return v;}if(c=='t' && s.compare(p,4,"true")==0){p+=4;v.type='t';return v;}if(c=='f' && s.compare(p,5,"false")==0){p+=5;v.type='f';return v;}
 char* end=nullptr;v.number=std::strtod(s.c_str()+p,&end);if(end==s.c_str()+p || !std::isfinite(v.number))throw std::runtime_error("JSON number expected");p=static_cast<size_t>(end-s.c_str());v.type='d';return v;}
};
Json parse(const std::string& s){Reader r{s};auto v=r.value();r.space();if(r.p!=s.size())throw std::runtime_error("trailing JSON");return v;}
bool comparable(const Json& a,const Json& b,const std::string& key=""){
 if(a.type!=b.type)return false;if(a.type=='d'){if(key=="iterations")return a.number>=1 && a.number<=1000 && std::floor(a.number)==a.number;return std::abs(a.number-b.number)<=1e-10+1e-8*std::max(std::abs(a.number),std::abs(b.number));}
 if(a.type=='s')return a.text==b.text;if(a.type=='a'){if(a.array.size()!=b.array.size())return false;for(size_t i=0;i<a.array.size();++i)if(!comparable(a.array[i],b.array[i]))return false;}
 if(a.type=='o'){if(a.object.size()!=b.object.size())return false;for(const auto& item:a.object){auto it=b.object.find(item.first);if(it==b.object.end()||!comparable(item.second,it->second,item.first))return false;}}return true;
}
