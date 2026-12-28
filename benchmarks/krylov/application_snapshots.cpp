// application_snapshots: how each application's solution takes shape.
//
//   application_snapshots <output directory> [problem] [scale] [rtol]
//
// Writes <directory>/<problem>.txt for scripts/plot_krylov_applications.py:
// the grid, method, iterations and tolerance, then for a geometric series of iteration counts k the count, the
// true relative residual, the forward error and the plotted scalar field. The
// last snapshot is the reference solution, with k = -1.
//
// MTL5's solvers have no callback that sees the iterate, and GMRES, IDR(s)
// with smoothing and BiCGSTAB(ell) do not hold it in x mid-cycle, so each
// snapshot is a fresh double solve stopped after k iterations.
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <sw/mp_iterative/benchmark/application_solver.hpp>

namespace {

using namespace sw::mp_iterative::benchmark;

void snapshot(std::FILE* f, const application_problem& p, int k, double residual, double error, std::vector<double> x) {
    remove_nullspace(p, x);
    std::fprintf(f, "%d %.6e %.6e\n", k, residual, error);
    const std::size_t cells = p.grid[0] * p.grid[1] * p.grid[2];
    for (std::size_t i = 0; i < cells; ++i) std::fprintf(f, "%.6e ", x[p.field_offset + i * p.field_stride]);
    std::fprintf(f, "\n");
}

} // namespace

int main(int argc, char* argv[]) try {
    if (argc < 2) {
        std::fprintf(stderr, "usage: application_snapshots <output directory> [problem] [scale] [rtol]\n");
        return 2;
    }
    const std::string directory = argv[1], problem = argc > 2 ? argv[2] : "all";
    const double scale = argc > 3 ? std::atof(argv[3]) : 1.0, rtol = argc > 4 ? std::atof(argv[4]) : 1e-8;
    for (const auto& [name, make] : application_suite(scale, problem)) {
        const auto p = make();
        const auto reference = reference_solution(p);
        const int last = double_iterations(p, rtol);
        std::unique_ptr<std::FILE, int (*)(std::FILE*)> f(std::fopen((directory + "/" + name + ".txt").c_str(), "w"), &std::fclose);
        if (!f) throw std::runtime_error("cannot write to " + directory);
        std::fprintf(f.get(), "%zu %zu %zu %s %d %.10g\n", p.grid[0], p.grid[1], p.grid[2], krylov_name(p.method), last, rtol);
        int previous = 0;
        for (double k = 1; previous < last; k *= 1.25) {
            const int now = std::min(last, static_cast<int>(k));
            if (now == previous) continue;
            const auto o = solve_application<double>(p, 1e-30, now);
            snapshot(f.get(), p, now, o.residual, forward_error(p, o.x, reference), o.x);
            previous = now;
        }
        snapshot(f.get(), p, -1, 0, 0, reference);
        const bool failed = std::ferror(f.get()) != 0;
        if (std::fclose(f.release()) != 0 || failed) throw std::runtime_error("cannot write " + name + ".txt");
        std::printf("%s: %d iterations\n", name.c_str(), last);
    }
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "application_snapshots: %s\n", e.what());
    return 1;
}
