// estimate_runtime: how long will the applications take in an emulated type?
//
//   calibrate_arithmetic > rates.csv
//   estimate_runtime rates.csv [problem] [scale] [rtol]
//
// Assembles each problem at `scale`, solves it in double for the iteration
// count, and prices that count with cost_model.hpp and the measured rates. CSV
// on stdout: operations per iteration and in total, and predicted seconds for
// each type, naive and with the quire (none for a type without one). A low precision may need more iterations
// than double (docs/applications/cost-model.md lists how many more were seen).
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <sw/mp_iterative/benchmark/application_solver.hpp>

namespace {

using namespace sw::mp_iterative::benchmark;

struct rated_type {
    std::string name;
    arithmetic_rates rates;
};

std::vector<rated_type> read_rates(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::vector<rated_type> out;
    std::string line;
    std::getline(in, line);   // header
    while (std::getline(in, line)) {
        const auto close = line.rfind('"');
        if (line.empty()) continue;
        rated_type t;
        int bits = 0;
        auto& r = t.rates;
        if (line[0] != '"' || close == 0 ||
            std::sscanf(line.c_str() + close + 1, ",%d,%lf,%lf,%lf,%lf,%lf,%lf", &bits, &r.add, &r.mul, &r.div, &r.sqrt,
                        &r.acc_mac, &r.acc_round) != 7)
            throw std::runtime_error("not a calibrate_arithmetic row: " + line);
        t.name = line.substr(1, close - 1);
        out.push_back(t);
    }
    return out;
}

} // namespace

int main(int argc, char* argv[]) try {
    if (argc < 2) {
        std::fprintf(stderr, "usage: estimate_runtime <rates.csv> [problem] [scale] [rtol]\n");
        return 2;
    }
    const auto types = read_rates(argv[1]);
    const std::string problem = argc > 2 ? argv[2] : "all";
    const double scale = argc > 3 ? std::atof(argv[3]) : 1.0, rtol = argc > 4 ? std::atof(argv[4]) : 1e-8;
    std::printf("problem,n,nnz,method,iterations,ops_per_iteration,total_ops,type,naive_seconds,quire_seconds\n");
    int status = 0;
    for (const auto& [name, make] : application_suite(scale, problem)) {
        const auto p = make();
        const auto s = shape_of(p);
        const auto o = solve_application<double>(p, rtol, 100000);
        if (o.error_code != 0) {
            std::fprintf(stderr, "%s: double did not converge in %d iterations, no estimate\n", name.c_str(), o.iterations);
            status = 1;
            continue;
        }
        const auto naive = krylov_iteration_cost(p.method, p.param, s, p.pc, false);
        const auto quire = krylov_iteration_cost(p.method, p.param, s, p.pc, true);
        for (const auto& t : types) {
            std::printf("%s,%.0f,%.0f,%s,%d,%.0f,%.3e,\"%s\",%.3g,", name.c_str(), s.n, s.nnz, krylov_name(p.method),
                        o.iterations, naive.total(), naive.total() * o.iterations, t.name.c_str(),
                        o.iterations * predict_seconds(naive, t.rates));
            if (t.rates.acc_mac > 0) std::printf("%.3g", o.iterations * predict_seconds(quire, t.rates));
            std::printf("\n");
        }
        std::fflush(stdout);
    }
    return status;
} catch (const std::exception& e) {
    std::fprintf(stderr, "estimate_runtime: %s\n", e.what());
    return 1;
}
