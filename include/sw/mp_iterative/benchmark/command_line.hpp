#pragma once
// mp-iterative benchmarking -- the command line of the applications.

#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

namespace sw::mp_iterative::benchmark {

/// Command line: --name value pairs, each name known and given once.
class options {
public:
    /// `defaults` holds every known name; an empty value means "not given".
    options(int argc, char* argv[], std::map<std::string, std::string> defaults) : values_(std::move(defaults)) {
        std::set<std::string> given;
        for (int i = 1; i < argc; i += 2) {
            const std::string key = argv[i];
            const auto it = values_.find(key);
            if (it == values_.end()) throw std::invalid_argument("unknown option: " + key);
            if (i + 1 == argc) throw std::invalid_argument(key + " needs a value");
            if (!given.insert(key).second) throw std::invalid_argument(key + " is given twice");
            it->second = argv[i + 1];
        }
    }
    const std::string& text(const std::string& key) const { return values_.at(key); }
    /// For the options a study can narrow: empty when not given.
    std::string text(const std::string& key, const std::string& otherwise) const {
        return text(key).empty() ? otherwise : text(key);
    }
    double number(const std::string& key) const { return number(key, ""); }
    double number(const std::string& key, const std::string& otherwise) const {
        const std::string s = text(key, otherwise);
        char* end = nullptr;
        errno = 0;
        const double v = std::strtod(s.c_str(), &end);
        if (v == 0 && errno == ERANGE) throw std::invalid_argument(key + ": out of range: " + s);
        if (s.empty() || *end != '\0' || !std::isfinite(v)) throw std::invalid_argument(key + ": not a number: " + s);
        return v;
    }
    int count(const std::string& key, int limit, const std::string& otherwise = "") const {
        const double v = number(key, otherwise);
        if (v < 1 || v > limit || v != std::floor(v)) throw std::invalid_argument(key + ": must be a whole number from 1 to " + std::to_string(limit));
        return static_cast<int>(v);
    }

private:
    std::map<std::string, std::string> values_;
};

} // namespace sw::mp_iterative::benchmark
