#include "command.hpp"
#include <iostream>
#ifdef _WIN32
#include <windows.h>
#endif

static int run(const std::vector<std::string>& args) {
    try {
        if(args.size()==1 && args[0]=="--help") { std::cout << ethermo::usage(); return 0; }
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
