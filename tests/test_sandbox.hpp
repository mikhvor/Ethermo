#pragma once
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#ifdef near
#undef near
#endif
#ifdef far
#undef far
#endif
#else
#include <fcntl.h>
#include <unistd.h>
#endif

// Every invocation owns a directory created atomically; cleanup never recurses.
class TestSandbox {
    std::filesystem::path root_;
    std::vector<std::filesystem::path> owned_;
    bool keep_evidence_ = false;
    void validate(const std::filesystem::path& path) const {
        auto relative = path.lexically_relative(root_);
        if (relative.empty() || relative.is_absolute() ||
            std::any_of(relative.begin(), relative.end(), [](const auto& part) { return part == ".."; }))
            throw std::runtime_error("test sandbox path escapes owned directory");
    }
public:
    explicit TestSandbox(const std::filesystem::path& parent = std::filesystem::temp_directory_path(),
                         const std::string& first = {}) {
        std::random_device random;
        for (int i = 0; i < 64; ++i) {
            const auto name = (i == 0 && !first.empty()) ? first :
                "ethermo-test-" + std::to_string(random()) + "-" + std::to_string(random());
            auto candidate = parent / name;
            std::error_code ec;
            if (std::filesystem::create_directory(candidate, ec)) { root_ = candidate; return; }
            if (ec && ec != std::errc::file_exists) throw std::filesystem::filesystem_error("create test sandbox", candidate, ec);
        }
        throw std::runtime_error("unable to allocate unique test sandbox");
    }
    TestSandbox(const TestSandbox&) = delete;
    TestSandbox& operator=(const TestSandbox&) = delete;
    const std::filesystem::path& path() const { return root_; }
    void track_created(const std::filesystem::path& path) {
        validate(path);
        owned_.push_back(path);
    }
    void track_created_file(const std::filesystem::path& path) {
        validate(path);
#ifdef _WIN32
        const DWORD attributes = GetFileAttributesW(path.c_str());
        if (attributes == INVALID_FILE_ATTRIBUTES || (attributes & (FILE_ATTRIBUTE_DIRECTORY | FILE_ATTRIBUTE_REPARSE_POINT)))
            throw std::runtime_error("created output is not an ordinary file in test sandbox");
#endif
        std::error_code ec;
        const auto status = std::filesystem::symlink_status(path, ec);
        if (ec || status.type() != std::filesystem::file_type::regular)
            throw std::runtime_error("created output is not an ordinary file in test sandbox");
        track_created(path);
    }
    void reserve_file(const std::filesystem::path& path) {
        validate(path);
#ifdef _WIN32
        HANDLE file = CreateFileW(path.c_str(), GENERIC_WRITE, 0, nullptr, CREATE_NEW, FILE_ATTRIBUTE_NORMAL, nullptr);
        if (file == INVALID_HANDLE_VALUE) throw std::runtime_error("exclusive test fixture creation failed");
        CloseHandle(file);
#else
        int file = ::open(path.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0600);
        if (file < 0) throw std::runtime_error("exclusive test fixture creation failed");
        ::close(file);
#endif
        try { track_created(path); } catch (...) { std::error_code ec; std::filesystem::remove(path, ec); throw; }
    }
    void create_directory(const std::filesystem::path& path) {
        validate(path);
        if (!std::filesystem::create_directory(path)) throw std::runtime_error("exclusive test directory creation failed");
        try { track_created(path); } catch (...) { std::error_code ec; std::filesystem::remove(path, ec); throw; }
    }
    void keep_evidence() { keep_evidence_ = true; }
    ~TestSandbox() {
        for (auto it = owned_.rbegin(); it != owned_.rend(); ++it) {
            if (keep_evidence_) {
                const auto rel = it->lexically_relative(root_);
                if (!rel.empty() && *rel.begin() == "visual-evidence") continue;
            }
            std::error_code ec;
            std::filesystem::remove(*it, ec);
        }
        std::error_code ec;
        const bool removed = std::filesystem::remove(root_, ec); // succeeds only when empty
        if (!removed || ec) { try { std::cerr << "Test sandbox retained: " << root_.u8string() << "\n"; } catch (...) {} }
    }
};
