// pressure_projection_3d: smoke rises in a closed box. Which pressure keeps the
// fluid from being created or destroyed, and how few bits find it?
//
// One projection of an incompressible flow step, or a hundred steps of one,
// solved with CG in the arithmetic of your choice (epic #58,
// docs/applications/pressure-projection-3d.md). Without arguments it solves the
// standard case in double. `pressure_projection_3d --help` lists the options.
//
// The studies are the epic's test cases, as CSV on stdout:
//
//   nullspace     right-hand sides that a closed box cannot have
//   drift         many more iterations than needed
//   steps         100 time steps, from nothing, from the last pressure, or refined
//   types         how far each number type gets
//   accumulators  naive, FMA and quire, separately in A x and in the dots
//   precond       the preconditioners as the grid is refined
//   bits          the preconditioners in few bits
//   refine        all of CG in few bits, inside double refinement
//   cost          run time predicted by the cost model, and measured
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <sw/mp_iterative/benchmark/cell_multigrid.hpp>
#include <sw/mp_iterative/benchmark/command_line.hpp>
#include <sw/mp_iterative/benchmark/output_files.hpp>
#include <sw/mp_iterative/benchmark/smoke_plume.hpp>
#include <sw/mp_iterative/benchmark/spd_application.hpp>

namespace {

using namespace sw::mp_iterative::benchmark;

constexpr const char* usage = R"(usage: pressure_projection_3d [--option value]...

box        --grid 16            cells per side, 2 or more
           --obstacle 0         radius of a solid sphere above the plume, over the
                                side of the box, at most 0.3
           --leak 0             net inflow: the mean of b over its root mean square
solve      --precond jacobi     none, jacobi, ssor, ic0, multigrid
           --precond-type double  the type that builds and applies it: also
                                posit<8,2>, posit<12,2>, posit<16,2>, posit<20,2>,
                                posit<24,2>, cfloat<8,4>, cfloat<16,5>, cfloat<24,8>,
                                takum<16>, takum<24>. Left out: that of the solve
           --constant remove    remove the free constant in every iteration, or keep
           --type double        double, float, cfloat<40,8>, cfloat<48,11>,
                                posit<32,2>, posit<40,2>, posit<48,2>, posit<56,2>,
                                takum<48>
           --matvec naive       naive, fma, quire: how A x is summed
           --dot naive          the same for the dot products
           --rtol 1e-8          relative residual to stop at; left out, the study
                                steps takes 1e-2, 1e-3, 1e-6 and 1e-9
           --max-iterations 5000
           --inner 1e-2         of each low-precision solve that is repeated, in the
                                studies steps and refine
output     --trace FILE         CSV, one row per iteration
           --iterates FILE      CSV without a header: -1 and the reference solution,
                                then each iteration and its pressures, x fastest
           --study NAME         nullspace, drift, steps, types, accumulators, precond,
                                bits, refine, cost; --type narrows nullspace, drift,
                                steps, types, accumulators and cost, --precond all but
                                precond, bits and cost (which is for jacobi)
)";

const std::vector<std::pair<std::string, precond>> preconds{{"none", precond::none}, {"jacobi", precond::jacobi}, {"ssor", precond::ssor}, {"ic0", precond::ic0}};

/// The box with the grids of its multigrid, made when first asked for.
struct setup {
    setup(projection b, bool mg) : box(std::move(b)), multigrid(mg) {}
    projection box;
    bool multigrid;   ///< in place of solve_options::pc

    const cell_hierarchy& grids() const {
        if (!grids_) grids_ = std::make_shared<cell_hierarchy>(coarsen(box));
        return *grids_;
    }
    /// The options of a solve in `type`, its preconditioner in the same type.
    solve_options in(solve_options o, const std::string& type) const {
        if (multigrid) o.own_precond = make_multigrid(grids(), type);
        return o;
    }

private:
    mutable std::shared_ptr<const cell_hierarchy> grids_;
};

/// Double's iterations without the constant: with it, a leak would leave none to count.
int iterations_in_double(const setup& c, solve_options o) {
    o.mean_free = true;
    return baseline_iterations(c.box.problem, c.in(o, "double"));
}

bool is_low(const std::string& type) { return std::find(low_solve_types.begin(), low_solve_types.end(), type) != low_solve_types.end(); }

/// For solves inside a loop that measures what is left in double. There, entries of
/// b below the range of a short type may become zero; a single solve refuses them.
solve_outcome solve_any(application_problem& p, const solve_options& o, const std::string& type, const std::string& sums) {
    if (!is_low(type)) return solve(p, o, type, sums, sums);
    return with_low_type(type, [&]<typename T>() {
        for (double& v : p.b)
            if (std::abs(v) < static_cast<double>(std::numeric_limits<T>::min())) v = 0;
        return with_accumulator<T>(sums, [&]<typename Acc>() { return solve_spd<T, Acc, Acc>(p, o); });
    });
}

bool can_sum(const std::string& type, const std::string& sums) { return is_low(type) || has_accumulator(type, sums); }

/// The residual without the part that no pressure can remove.
double reachable_residual(const application_problem& p, const std::vector<double>& x) {
    auto r = double_residual(p, std::vector<long double>(x.begin(), x.end()), p.b), b = p.b;
    remove_nullspace(p, r);
    remove_nullspace(p, b);
    return relative(norm2(r), norm2(b));
}

/// |mean of x| over its root mean square without the mean.
double constant_part(const application_problem& p, const std::vector<double>& x) {
    auto rest = x;
    remove_nullspace(p, rest);
    long double sum = 0;
    for (const double v : x) sum += v;
    const double n = static_cast<double>(x.size());
    return relative(std::abs(static_cast<double>(sum)) / n, norm2(rest) / std::sqrt(n));
}

void study_nullspace(std::size_t m, const projection_params& params, const solve_options& o, bool multigrid, const std::string& only) {
    std::printf("leak,type,constant,iterations,residual,reachable_residual,error,constant_part\n");
    auto closed = params;
    closed.leak = 0;
    const auto reference = reference_solution(projection_case(m, closed).problem);
    for (const double leak : {0.0, 1e-12, 1e-9, 1e-6, 1e-3, 1e-1}) {
        closed.leak = leak;
        const setup c{projection_case(m, closed), multigrid};
        auto with = o;
        with.mean_free = true;
        const int base = baseline_iterations(c.box.problem, c.in(with, "double"));
        for (const std::string& type : only.empty() ? std::vector<std::string>{"float", "posit<32,2>", "posit<48,2>", "double"} : std::vector{only})
            for (const bool remove : {false, true}) {
                with.mean_free = remove;
                with.max_iterations = 3 * base;
                const auto& p = c.box.problem;
                const auto r = solve(p, c.in(with, type), type);
                const auto true_residual = relative(norm2(double_residual(p, std::vector<long double>(r.x.begin(), r.x.end()), p.b)), norm2(p.b));
                std::printf("%.0e,\"%s\",%s,%s,%.2e,%.2e,%.2e,%.2e\n", leak, type.c_str(), remove ? "removed" : "kept", iterations(r).c_str(), true_residual,
                            reachable_residual(p, r.x), forward_error(p, r.x, reference), constant_part(p, r.x));
                std::fflush(stdout);
            }
    }
}

// What is left at 1 to 5 times the iterations double needs, with nothing to stop
// the solver but its own failure.
void study_drift(const setup& c, solve_options o, const std::string& only) {
    std::printf("type,sums,constant,times,iteration,reachable_residual,error,constant_part\n");
    const auto& p = c.box.problem;
    const auto reference = reference_solution(p);
    const int base = iterations_in_double(c, o);
    o.rtol = 1e-30;
    o.max_iterations = 5 * base;
    for (const std::string& type : only.empty() ? std::vector<std::string>{"float", "posit<32,2>", "posit<48,2>", "double"} : std::vector{only})
        for (const char* sums : {"naive", "quire"})
            for (const bool remove : {false, true}) {
                if (!has_accumulator(type, sums)) continue;
                o.mean_free = remove;
                const auto row = [&](double times, int k, const std::vector<double>& x) {
                    std::printf("\"%s\",%s,%s,%.1f,%d,%.2e,%.2e,%.2e\n", type.c_str(), sums, remove ? "removed" : "kept", times, k, reachable_residual(p, x),
                                forward_error(p, x, reference), constant_part(p, x));
                    std::fflush(stdout);
                };
                std::vector<double> last;
                int seen = -1;
                solve(p, c.in(o, type), type, sums, sums, [&](int k, const std::vector<double>& x, double) {
                    if (k == seen) return;
                    seen = k;
                    last = x;
                    for (const double times : {1.0, 1.5, 2.0, 3.0, 5.0})
                        if (k == static_cast<int>(times * base)) row(times, k, x);
                });
                if (seen < 5 * base) row(static_cast<double>(seen) / base, seen, last);   // where the solver gave up
            }
}

double distance(const std::vector<double>& a, const std::vector<double>& b) {
    std::vector<double> d(a.size());
    for (std::size_t i = 0; i < a.size(); ++i) d[i] = a[i] - b[i];
    return relative(norm2(d), norm2(b));
}

// A hundred steps, all in double but the projection. Errors are against a run
// projected in double to 1e-12. cold: solved from nothing. warm: for the change
// since the last step. again: warm, and each solve only to `loose`, as often as it takes.
void study_steps(const setup& c, solve_options o, double loose, const std::vector<double>& tolerances, const std::string& only) {
    std::printf("type,tolerance,start,iterations_per_step,steps_above_tolerance,worst_divergence,velocity_error,smoke_error\n");
    struct run { smoke_plume plume; long iterations = 0; int steps = 0, above = 0; double worst = 0; };
    const auto flow = [&](const std::string& type, double rtol, const std::string& start, int limit) {
        run out{smoke_plume(c.box)};
        auto with = c.in(o, type);
        with.max_iterations = limit;
        auto p = c.box.problem;
        while (out.steps < 100 && out.worst < 1) {   // above 1 the projection makes it worse
            out.plume.step(rtol, start != "cold", [&](const std::vector<double>& b, double tolerance) {
                // Of norm near 1, as a refinement hands it on, so that a short type needs no range.
                const double norm = norm2(b), size = std::exp2(std::round(std::log2(norm)));
                p.b = b;
                for (double& v : p.b) v /= size;
                with.rtol = tolerance / norm;
                auto r = solve_any(p, with, type, "naive");
                out.iterations += r.iterations;
                for (double& v : r.x) v *= size;
                return r.x;
            }, start == "again" ? loose : 0.0);
            ++out.steps;
            const double left = out.plume.divergence_left();
            if (!(left <= 1.01 * rtol)) ++out.above;
            out.worst = std::isfinite(left) ? std::max(out.worst, left) : std::numeric_limits<double>::infinity();
        }
        return out;
    };
    const auto all = [](const smoke_plume& plume) {
        std::vector<double> u;
        for (const auto& part : plume.velocity()) u.insert(u.end(), part.begin(), part.end());
        return u;
    };
    const auto exact = flow("double", 1e-12, "cold", o.max_iterations);
    if (exact.above > 0) throw std::runtime_error("double did not converge in every step: raise --max-iterations");
    auto types = low_solve_types;
    types.insert(types.end(), {"float", "posit<32,2>", "double"});
    if (!only.empty()) types = {only};
    for (const double rtol : tolerances)
        for (const char* start : {"cold", "warm", "again"}) {
            const int limit = std::max(20, 5 * static_cast<int>(flow("double", rtol, start, o.max_iterations).iterations / 100));
            for (const auto& type : types) {
                const auto r = flow(type, rtol, start, limit);
                std::printf("\"%s\",%.0e,%s,", type.c_str(), rtol, start);
                if (r.steps < 100) std::printf("diverges in step %d,,,,\n", r.steps);
                else std::printf("%.1f,%d,%.2e,%.2e,%.2e\n", r.iterations / 100.0, r.above, r.worst, distance(all(r.plume), all(exact.plume)),
                                 distance(r.plume.smoke(), exact.plume.smoke()));
                std::fflush(stdout);
            }
        }
}

void study_number_types(const setup& c, solve_options o, const std::string& only) {
    std::printf("type,sums,constant,iterations,residual,error,floor_residual\n");
    const auto& p = c.box.problem;
    const auto reference = reference_solution(p);
    const int base = iterations_in_double(c, o);
    for (const auto& type : study_types(only))
        for (const char* sums : {"naive", "quire"})
            for (const bool remove : {false, true}) {
                if (!has_accumulator(type, sums)) continue;
                o.mean_free = remove;
                const auto [r, floor] = solve_to_floor(p, c.in(o, type), base, type, sums, sums);
                std::printf("\"%s\",%s,%s,%s,%.2e,%.2e,%.2e\n", type.c_str(), sums, remove ? "removed" : "kept", iterations(r).c_str(), r.residual,
                            forward_error(p, r.x, reference), floor);
                std::fflush(stdout);
            }
}

// operations: of all iterations, by the cost model. The time is that of native
// double; that of multigrid includes copies between its vectors and the solver's.
void study_precond(const projection_params& s, solve_options o) {
    std::printf("grid,unknowns,precond,iterations,operations,seconds\n");
    for (const std::size_t m : {8, 16, 32, 64}) {
        const setup c{projection_case(m, s), true};
        const auto& p = c.box.problem;
        const auto row = [&](const char* name, const solve_options& with, op_counts each) {
            const auto r = solve(p, with);
            if (with.mean_free) each += 2.0 * mean_removal_cost(static_cast<double>(p.n()), false);   // from Ap and from M^-1 r
            std::printf("%zu,%zu,%s,%s,%.3g,%.3f\n", m, p.n(), name, iterations(r).c_str(), r.iterations * each.total(), r.seconds);
            std::fflush(stdout);
        };
        for (const auto& [name, pc] : preconds) {
            o.pc = pc;
            row(name.c_str(), o, krylov_iteration_cost(krylov_method::cg, 0, shape_of(p), pc, false));
        }
        row("multigrid", c.in(o, "double"), krylov_iteration_cost(krylov_method::cg, 0, shape_of(p), precond::none, false) + v_cycle_cost(c.grids()));
    }
}

// CG in double around a preconditioner built and applied in the type. In the
// column before the last the type only stores the factor of IC(0).
void study_bits(const setup& c, solve_options o) {
    std::printf("type,jacobi,ssor,ic0,ic0_stored,multigrid\n");
    const auto& p = c.box.problem;
    o.pc = precond::jacobi;
    o.max_iterations = 5 * iterations_in_double({c.box, false}, o);
    for (const char* type : {"posit<8,2>", "cfloat<8,4>", "posit<12,2>", "cfloat<16,5>", "posit<16,2>", "takum<16>", "posit<20,2>", "cfloat<24,8>", "posit<24,2>",
                             "takum<24>", "float", "posit<32,2>", "double"}) {
        std::printf("\"%s\"", type);
        const auto column = [&](auto make) {
            std::string found = "breaks down";
            try {
                auto with = o;
                with.own_precond = make();
                found = iterations(solve(p, with));
            } catch (const std::runtime_error&) {
            }
            std::printf(",%s", found.c_str());
            std::fflush(stdout);
        };
        for (const auto pc : {precond::jacobi, precond::ssor, precond::ic0}) column([&] { return make_rounded(p, pc, type); });
        column([&] { return make_ic0(factor_ic0(p.A, false), type, "double"); });
        column([&] { return make_multigrid(c.grids(), type); });
        std::printf("\n");
    }
}

// Double residuals and updates around CG wholly in the type, each time to `loose`.
// Iterations are those of all inner solves together.
void study_refine(const setup& c, const solve_options& o, double loose) {
    std::printf("type,sums,converged,corrections,iterations,double_iterations,residual\n");
    auto p = c.box.problem;
    if (o.mean_free) remove_nullspace(p, p.b);   // what no pressure can remove
    const int base = iterations_in_double(c, o);
    auto types = low_solve_types;
    types.insert(types.end(), {"float", "posit<32,2>"});
    for (const auto& type : types)
        for (const std::string sums : {"naive", "quire"}) {
            if (!can_sum(type, sums)) continue;
            auto q = p;
            auto inner = c.in(o, type);
            inner.rtol = loose;
            try {
                const auto r = refine_with(p, o.rtol, 5 * base, [&](const std::vector<double>& rhs, int k) {
                    q.b = rhs;
                    inner.max_iterations = k;
                    return solve_any(q, inner, type, sums);
                });
                std::printf("\"%s\",%s,%s,%d,%d,%d,%.2e\n", type.c_str(), sums.c_str(), r.converged ? "yes" : "no", r.outer, r.inner, base, r.residual);
            } catch (const std::invalid_argument&) {
                std::printf("\"%s\",%s,out of range,,,%d,\n", type.c_str(), sums.c_str(), base);
            } catch (const std::runtime_error&) {   // of an incomplete factorization
                std::printf("\"%s\",%s,breaks down,,,%d,\n", type.c_str(), sums.c_str(), base);
            }
            std::fflush(stdout);
        }
}

} // namespace

int main(int argc, char* argv[]) try {
    if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        std::fputs(usage, stdout);
        return 0;
    }
    const options cl(argc, argv, {
        {"--grid", ""}, {"--obstacle", "0"}, {"--leak", "0"}, {"--precond", "jacobi"}, {"--precond-type", ""}, {"--constant", "remove"}, {"--type", ""},
        {"--matvec", ""}, {"--dot", ""}, {"--rtol", ""}, {"--max-iterations", "5000"}, {"--inner", ""}, {"--trace", ""}, {"--iterates", ""}, {"--study", ""}});

    solve_options o;
    const bool multigrid = cl.text("--precond") == "multigrid";
    if (!multigrid) {
        const auto pc = std::find_if(preconds.begin(), preconds.end(), [&](const auto& known) { return known.first == cl.text("--precond"); });
        if (pc == preconds.end()) throw std::invalid_argument("unknown value of --precond: " + cl.text("--precond"));
        o.pc = pc->second;
    }
    if (cl.text("--constant") != "remove" && cl.text("--constant") != "keep") throw std::invalid_argument("--constant: remove or keep, not " + cl.text("--constant"));
    o.mean_free = cl.text("--constant") == "remove";
    o.rtol = cl.number("--rtol", "1e-8");
    o.max_iterations = cl.count("--max-iterations", 100000000);
    const std::string only = cl.text("--type"), type = cl.text("--type", "double"), study = cl.text("--study"), rounded = cl.text("--precond-type");
    const std::string matvec = cl.text("--matvec", "naive"), dot = cl.text("--dot", "naive");
    const std::vector<std::string> studies{"", "nullspace", "drift", "steps", "types", "accumulators", "precond", "bits", "refine", "cost"};
    if (std::find(studies.begin(), studies.end(), study) == studies.end()) throw std::invalid_argument("unknown study: " + study);
    if (study != "steps" || !is_low(type)) with_type(type, [&]<typename T>() {
        if (study == "cost") return;   // it checks them against the types it runs
        for (const auto& name : {matvec, dot}) with_accumulator<T>(name, []<typename>() {});
    });
    if (!study.empty() && study != "cost" && (!cl.text("--matvec").empty() || !cl.text("--dot").empty()))
        throw std::invalid_argument("--matvec and --dot are for a single solve and the study cost");
    if (!rounded.empty()) {
        with_ic0_type(rounded, []<typename T>() {});
        if (!study.empty() || (!multigrid && o.pc == precond::none)) throw std::invalid_argument("--precond-type is for a single solve with a preconditioner");
    }
    const double loose = cl.number("--inner", "1e-2");
    if (!(loose > 0 && loose < 0.5)) throw std::invalid_argument("--inner must be above 0 and below 0.5");
    if (!cl.text("--inner").empty() && study != "steps" && study != "refine") throw std::invalid_argument("--inner is for the studies steps and refine");
    const projection_params s{.obstacle = cl.number("--obstacle"), .leak = cl.number("--leak")};
    const auto m = static_cast<std::size_t>(cl.count("--grid", 256, "16"));

    if (study == "nullspace") return study_nullspace(m, s, o, multigrid, only), 0;
    if (study == "precond") return study_precond(s, o), 0;
    if (study == "cost") {
        if (s.leak > 0) throw std::invalid_argument("--study cost keeps the constant, and cannot solve with a --leak");
        o.pc = precond::jacobi;
        o.mean_free = false;   // not in the model
        const auto grids = cl.text("--grid").empty() ? std::vector<std::size_t>{16, 32} : std::vector{m};
        return study_cost(grids, [&](std::size_t cells) { return projection_case(cells, s).problem; }, o, only, cl.text("--matvec"), cl.text("--dot")), 0;
    }
    const setup c{projection_case(m, s), multigrid};
    const auto& p = c.box.problem;
    if (study == "drift") return study_drift(c, o, only), 0;
    if (study == "steps") return study_steps(c, o, loose, cl.text("--rtol").empty() ? std::vector<double>{1e-2, 1e-3, 1e-6, 1e-9} : std::vector{o.rtol}, only), 0;
    if (study == "types") return study_number_types(c, o, only), 0;
    if (study == "accumulators") return study_accumulators(p, [&](const std::string& t) { return c.in(o, t); }, only, iterations_in_double(c, o)), 0;
    if (study == "bits") return study_bits(c, o), 0;
    if (study == "refine") return study_refine(c, o, loose), 0;

    if (!rounded.empty() && !multigrid) o.own_precond = make_rounded(p, o.pc, rounded);
    else o = c.in(o, rounded.empty() ? type : rounded);
    const auto reference = reference_solution(p);
    output_files out(cl);
    out.iterate(-1, reference);
    if (out.trace.is_open()) out.trace << "iteration,solver_residual,reachable_residual,forward_error,energy_error,constant_part\n";
    const iterate_observer write = [&](int k, const std::vector<double>& x, double believed) {
        out.iterate(k, x);
        if (!out.trace.is_open()) return;
        out.trace << k << ',' << believed << ',' << reachable_residual(p, x) << ',' << forward_error(p, x, reference) << ',' << energy_error(p, x, reference) << ','
                  << constant_part(p, x) << '\n';
    };
    const auto r = solve(p, o, type, matvec, dot, out.any() ? write : iterate_observer{});
    out.close();

    std::printf("%zu x %zu x %zu cells, %zu unknowns, %zu matrix entries\n", m, m, m, p.n(), p.A.nnz());
    std::printf("cg with %s%s in %s, A x %s, dots %s, constant %s: %s after %d iterations, %.3f s\n", cl.text("--precond").c_str(),
                rounded.empty() ? "" : (" in " + rounded).c_str(), type.c_str(), matvec.c_str(), dot.c_str(), o.mean_free ? "removed" : "kept",
                r.error_code == 0 ? "converged" : "did not converge", r.iterations, r.seconds);
    std::printf("divergence left %.2e of what there was%s, error against the reference %.2e, constant part %.1e\n", r.residual,
                s.leak > 0 && o.mean_free ? ", the leak aside" : "", forward_error(p, r.x, reference),
                constant_part(p, r.x));
    return r.error_code == 0 ? 0 : 3;
} catch (const std::invalid_argument& e) {
    std::fprintf(stderr, "pressure_projection_3d: %s\n%s", e.what(), usage);
    return 2;
} catch (const std::exception& e) {
    std::fprintf(stderr, "pressure_projection_3d: %s\n", e.what());
    return 1;
}
