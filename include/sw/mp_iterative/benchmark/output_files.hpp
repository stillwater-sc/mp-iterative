#pragma once
// mp-iterative benchmarking -- the files an application writes besides its report.

#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <sw/mp_iterative/benchmark/command_line.hpp>

namespace sw::mp_iterative::benchmark {

/// The files of --trace and --iterates, each open only if it was asked for.
/// --iterates is a CSV without a header: a number and a field in each row, -1
/// for the reference solution, then the iteration.
class output_files {
public:
    explicit output_files(const options& cl) : trace_name_(cl.text("--trace")), iterates_name_(cl.text("--iterates")) {
        one_file_each();          // before a file that is there is overwritten
        open(trace, trace_name_);
        one_file_each();          // a new file has a name only now
        open(iterates, iterates_name_);
        iterates.precision(17);
    }
    bool any() const { return trace.is_open() || iterates.is_open(); }

    /// Does nothing without --iterates.
    void iterate(int k, const std::vector<double>& field) {
        if (!iterates.is_open()) return;
        iterates << k;
        for (const double v : field) iterates << ',' << v;
        iterates << '\n';
    }
    /// Reports what could not be written, which a destructor cannot.
    void close() {
        close(trace, trace_name_);
        close(iterates, iterates_name_);
    }

    std::ofstream trace, iterates;

private:
    void one_file_each() const {
        if (std::filesystem::exists(trace_name_) && std::filesystem::exists(iterates_name_)
            && std::filesystem::equivalent(trace_name_, iterates_name_))
            throw std::invalid_argument("--trace and --iterates need a file each");
    }
    static void open(std::ofstream& file, const std::string& name) {
        if (name.empty()) return;
        file.open(name);
        if (!file) throw std::runtime_error("cannot write to " + name);
    }
    static void close(std::ofstream& file, const std::string& name) {
        if (!file.is_open()) return;
        file.close();
        if (!file) throw std::runtime_error("cannot write to " + name);
    }

    std::string trace_name_, iterates_name_;
};

} // namespace sw::mp_iterative::benchmark
