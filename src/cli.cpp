#include "command.hpp"

#include <iostream>

int main(int argc, char** argv) {
    try {
        std::vector<std::string> args(argv+1, argv+argc);
        if (args.size() == 1 && args[0] == "--help") {
            std::cout << ethermo::usage();
            return 0;
        }
        const auto& data = ethermo::nasa_species();
        const auto output = ethermo::execute_command(args, data);
        std::cout << output.text << '\n';
        return output.exit_code;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << '\n';
        return 2;
    }
}
