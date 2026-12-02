#include "test_sandbox.hpp"
#include <fstream>
#include <future>
#include <sstream>
#include <stdexcept>
#include <string>

static void check(bool value) { if (!value) throw std::runtime_error("sandbox ownership check failed"); }
static std::string read(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
}
int main() {
    try {
        TestSandbox outer;
        const auto first = outer.path()/"ethermo_c3_import_fixture.txt";
        const auto second = outer.path()/std::filesystem::path(u8"ethermo_catalog_Тест_🧪.txt");
        const auto pid = outer.path()/"ethermo-grid-1234.json";
        for (auto path : {first, second, pid}) { outer.reserve_file(path); std::ofstream out(path); out << "sentinel"; check(bool(out)); }
        const auto collision = outer.path()/"collision";
        outer.create_directory(collision);
        std::filesystem::path a, b;
        {
            TestSandbox left(outer.path(), "collision"), right(outer.path(), "collision");
            a=left.path(); b=right.path();
            check(a!=collision && b!=collision && a!=b);
            auto one=std::async(std::launch::async,[&]{ auto p=left.path()/"fixture"; left.reserve_file(p); std::ofstream out(p); out << "a"; });
            auto two=std::async(std::launch::async,[&]{ auto p=right.path()/"fixture"; right.reserve_file(p); std::ofstream out(p); out << "b"; });
            one.get(); two.get();
        }
        check(!std::filesystem::exists(a) && !std::filesystem::exists(b));
        std::filesystem::path failed;
        try { TestSandbox temp(outer.path()); failed=temp.path(); auto p=failed/"file"; temp.reserve_file(p); std::ofstream out(p); out << "own"; throw std::runtime_error("injected"); }
        catch(const std::runtime_error&) {}
        check(!std::filesystem::exists(failed));
        check(read(first)=="sentinel" && read(second)=="sentinel" && read(pid)=="sentinel");
        check(std::filesystem::exists(collision));
        std::filesystem::path collided_root, foreign;
        bool collision_rejected=false;
        std::ostringstream retained;
        auto* old = std::cerr.rdbuf(retained.rdbuf());
        try {
            TestSandbox temp(outer.path()); collided_root=temp.path(); foreign=collided_root/"preexisting";
            { std::ofstream out(foreign); out << "other"; }
            try { temp.reserve_file(foreign); } catch (const std::runtime_error&) { collision_rejected=true; }
            throw std::runtime_error("injected before ownership");
        } catch (const std::runtime_error&) {}
        std::cerr.rdbuf(old);
        check(collision_rejected && read(foreign)=="other");
        check(retained.str().find("Test sandbox retained:")!=std::string::npos);
        outer.track_created(collided_root); outer.track_created(foreign);
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
