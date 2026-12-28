#pragma once
// mp-iterative benchmarking -- error and residual of an application, iteration
// by iteration.
//
// convergence_history<T>(p, iterations, samples, reference) solves the problem
// without a tolerance, so that the history runs on to the floor of T.

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <functional>
#include <limits>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>

#include <sw/mp_iterative/benchmark/application_solver.hpp>

namespace sw::mp_iterative::benchmark {

struct convergence_point {
    int iteration = 0;
    double solver_residual = 0;      ///< the relative residual norm the solver goes by
    double true_residual = 0;        ///< ||b - A x|| / ||b|| of the double system
    double forward_error = 0;
    double componentwise_error = 0;
};

/// Points in order of the iteration. A solver that breaks down ends the history.
///
/// For cg and minres every iteration, from one solve. The others do not hold
/// their iterate in x, or not between restarts: there about `samples` iterations,
/// each from a solve of its own stopped at that count, spread over `threads`.
template <typename T>
std::vector<convergence_point> convergence_history(const application_problem& p, int iterations, int samples,
                                                   const std::vector<double>& reference, unsigned threads = 1) {
    const auto judge = [&](int k, double believed, const std::vector<double>& x, double residual) {
        return convergence_point{k, believed, residual, forward_error(p, x, reference), componentwise_error(p, x, reference)};
    };
    const double none = 1e-30;   // no tolerance
    const bool one_solve = p.method == krylov_method::cg || p.method == krylov_method::minres;
    std::vector<convergence_point> out;
    std::vector<double> believed, x(p.n());
    std::vector<long double> xl(p.n());
    // One observer type for both kinds of solve: ten solvers compile once per T.
    using observer = std::function<void(int, const mtl::vec::dense_vector<T>&, double)>;
    const auto solve = [&](int limit, observer observe) {
        return solve_application<T, void, T>(p, p.method, p.param, p.pc, none, limit, p.b, std::move(observe));
    };
    const auto full = solve(iterations, [&](int k, const auto& iterate, double r) {
        believed.resize(static_cast<std::size_t>(k) + 1, std::numeric_limits<double>::quiet_NaN());
        believed[static_cast<std::size_t>(k)] = r;
        if (!one_solve) return;
        for (std::size_t i = 0; i < p.n(); ++i) xl[i] = x[i] = static_cast<double>(iterate(i));
        out.push_back(judge(k, r, x, relative(norm2(double_residual(p, xl, p.b)), norm2(p.b))));
    });
    // MTL5's cg scales x while it solves for a very small or large b: then the
    // last x observed is not the one returned, also after a breakdown.
    if (one_solve && x == full.x) return out;

    std::vector<int> counts;
    for (int i = 0; i <= samples; ++i) {
        const int k = static_cast<int>(std::lround(static_cast<double>(full.iterations) * i / samples));
        if (counts.empty() || k != counts.back()) counts.push_back(k);
    }
    out.assign(counts.size(), {});
    std::atomic<std::size_t> next{0};
    std::exception_ptr failure;
    std::mutex guard;
    const auto work = [&] {
        try {
            for (std::size_t i; (i = next++) < counts.size();) {
                const int k = counts[i];
                const auto known = static_cast<std::size_t>(k) < believed.size() ? believed[static_cast<std::size_t>(k)]
                                                                                 : std::numeric_limits<double>::quiet_NaN();
                // basic_iteration needs a limit of 1 or more; iterate 0 is zero.
                if (k == 0) { out[i] = judge(0, known, std::vector<double>(p.n(), 0.0), relative(norm2(p.b), norm2(p.b))); continue; }
                const auto o = solve(k, [](int, const auto&, double) {});
                out[i] = judge(k, known, o.x, o.residual);
            }
        } catch (...) {
            const std::lock_guard lock(guard);
            failure = std::current_exception();
        }
    };
    std::vector<std::thread> pool;
    try {
        for (std::size_t t = 1; t < std::min<std::size_t>(threads, counts.size()); ++t) pool.emplace_back(work);
    } catch (...) {
        // No more threads to be had: those that started, and this one, do the work.
    }
    work();
    for (auto& t : pool) t.join();
    if (failure) std::rethrow_exception(failure);
    return out;
}

} // namespace sw::mp_iterative::benchmark
