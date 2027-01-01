// reservoir_3d: how much oil does the water push to each well, and how much
// arithmetic does it take to find out?
//
// The pressure of Darcy flow through layered, channelled rock, with an injector
// in the middle and four producers in the corners, solved with CG and IC(0) in
// the arithmetic of your choice (epic #56, docs/applications/reservoir-3d.md).
// Without arguments it solves the standard case in double. `reservoir_3d --help`
// lists the options.
//
// The studies are the epic's test cases, as CSV on stdout:
//
//   order         homogeneous rock against a known solution
//   contrast      permeability contrast 1 to 1e12
//   shale         the barrier with and without its hole, and none
//   types         how far each number type gets
//   scaling       the same with a matrix scaled to a diagonal near 1
//   accumulators  naive, FMA and quire, separately in A x and in the dots
//   precond       IC(0) factored, stored and applied in few bits
//   cost          run time predicted by the cost model, and measured
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <sw/mp_iterative/benchmark/command_line.hpp>
#include <sw/mp_iterative/benchmark/nonsymmetric_solvers.hpp>
#include <sw/mp_iterative/benchmark/output_files.hpp>
#include <sw/mp_iterative/benchmark/spd_application.hpp>
#include <sw/mp_iterative/benchmark/spe10.hpp>

namespace {

using namespace sw::mp_iterative;
using namespace sw::mp_iterative::benchmark;

constexpr const char* usage = R"(usage: reservoir_3d [--option value]...

rock       --grid 16            cells per side; a finer grid is another rock of the same kind
           --contrast 1e10      largest over smallest permeability; as drawn when left out
           --vertical 0.1       vertical over horizontal permeability
           --shale hole         hole, closed, none: the barrier across the middle
           --wells full         full, or upper: they end at the barrier
           --seed 7             another number draws other rock
           --spe10 FILE         spe_perm.dat of SPE10 model 2, in place of all of the above
           --layers 36:40       of SPE10, 1 to 85
report     --drop 100           bar between the injector and the producers
           --viscosity 1        of water and oil alike, cP
           --cell 10            m, the side of a cell; SPE10 has its own
solve      --solver cg          cg, or bicgstab as a cross-check
           --precond ic0        none, jacobi, ic0
           --ic0-factor double  the types that compute the factor of ic0, hold it
           --ic0-store double   and apply it: also posit<4,0>, posit<5,1>, posit<6,1>,
           --ic0-work double    posit<8,1>, posit<8,2>, posit<12,2>, posit<16,2>,
                                posit<20,2>, posit<24,2>, cfloat<8,4>, cfloat<16,5>,
                                cfloat<24,8>, takum<16>, takum<24>
           --ic0-scaled yes     factor the matrix scaled to a diagonal near 1, or no
           --scaled no          yes: solve the system scaled that way
           --type double        double, float, cfloat<40,8>, cfloat<48,11>,
                                posit<32,2>, posit<40,2>, posit<48,2>, posit<56,2>,
                                takum<48>
           --matvec naive       naive, fma, quire: how A x is summed
           --dot naive          the same for the dot products
           --rtol 1e-8          relative residual to stop at
           --max-iterations 5000
output     --trace FILE         CSV, one row per iteration (cg, like --iterates)
           --iterates FILE      CSV without a header: -1 and the reference solution,
                                then each iteration and its pressures, x fastest
           --study NAME         order, contrast, shale, types, scaling, accumulators,
                                precond, cost; --type narrows contrast, types, scaling,
                                accumulators and cost, --grid, --matvec and --dot cost
)";

/// The system in the arithmetic of `type`, with BiCGSTAB and ordinary sums.
solve_outcome solve_bicgstab(const application_problem& p, const spd_options& o, const std::string& type) {
    return with_type(type, [&]<typename T>() -> solve_outcome {
        return solve_nonsymmetric<T>(p, {krylov_method::bicgstab, 1, o.rtol, o.max_iterations}, &chosen_operator<T>::template with<void>, *make_precond<T>(p, o.pc));
    });
}

// Homogeneous rock in the unit cube with p = cos(pi x) cos(pi y) cos(pi z),
// which no flow through the sides allows.
void study_order() {
    std::printf("grid,unknowns,cg_iterations,cg_ic0_iterations,max_error,order\n");
    const auto exact = [](double x, double y, double z) { return std::cos(pi * x) * std::cos(pi * y) * std::cos(pi * z); };
    double previous = 0;
    for (const std::size_t m : {8, 16, 32, 64}) {
        const double h = 1.0 / m;
        const rock r{.cells = {m, m, m}, .k = std::vector<double>(m * m * m, 1.0), .anisotropy = 0.1, .size = {h, h, h}};
        const auto p = darcy_flow(r, {.source = [&](double x, double y, double z) { return 2.1 * pi * pi * exact(x, y, z); }, .pressure = exact}).problem;
        solve_options o{{.pc = precond::ic0, .rtol = 1e-12, .max_iterations = 5000}};
        const auto with = solve(p, o);
        o.pc = precond::none;
        const auto without = solve(p, o);
        double e = 0;
        for (std::size_t i = 0; i < p.n(); ++i)
            e = std::max(e, std::abs(with.x[i] - exact((i % m + 0.5) * h, (i / m % m + 0.5) * h, (i / (m * m) + 0.5) * h)));
        std::printf("%zu,%zu,%s,%s,%.3e,", m, p.n(), iterations(without).c_str(), iterations(with).c_str(), e);
        if (previous > 0) std::printf("%.2f", std::log2(previous / e));
        std::printf("\n");
        std::fflush(stdout);
        previous = e;
    }
}

// The error of the injection rate next to that of the pressures: it is what a
// reservoir engineer asks for.
void type_row(const char* prefix, const reservoir& c, const solve_options& o, int base, const std::string& type, const std::vector<double>& reference) {
    const auto [r, floor] = solve_to_floor(c.problem, o, base, type);
    const double rate = c.rate(0, reference);
    std::printf("%s\"%s\",%s,%.2e,%.2e,%.2e,%.2e\n", prefix, type.c_str(), iterations(r).c_str(), r.residual,
                forward_error(c.problem, r.x, reference), std::abs(c.rate(0, r.x) / rate - 1), floor);
    std::fflush(stdout);
}

void study_contrast(std::size_t m, reservoir_params s, const solve_options& o, const std::string& only) {
    std::printf("contrast,double_jacobi,double_unpreconditioned,type,iterations,residual,forward_error,rate_error,floor_residual\n");
    for (const double c : {1.0, 1e2, 1e4, 1e6, 1e8, 1e10, 1e12}) {
        s.contrast = c;
        const auto problem = reservoir_case(m, s);
        const auto reference = reference_solution(problem.problem);
        const int base = baseline_iterations(problem.problem, o);
        std::string others;
        for (const auto pc : {precond::jacobi, precond::none}) {
            auto other = o;
            other.pc = pc;
            other.max_iterations = 100000;
            others += iterations(solve(problem.problem, other)) + ",";
        }
        char prefix[80];
        std::snprintf(prefix, sizeof prefix, "%.0e,%s", c, others.c_str());
        for (const auto& type : study_types(only)) type_row(prefix, problem, o, base, type, reference);
    }
}

// residual_1e-3 and error_1e-3 are the iterations after which the true residual
// and the forward error stay below 1e-3: the residual gets there first. The last
// two columns split the error at the tolerance by the barrier.
void study_shale(std::size_t m, reservoir_params s, solve_options o) {
    std::printf("shale,wells,precond,iterations,residual,residual_1e-3,error_1e-3,forward_error,error_above,error_below\n");
    o.max_iterations = 100000;
    for (const auto& [barrier, name] : {std::pair{shale::none, "none"}, {shale::hole, "hole"}, {shale::closed, "closed"}})
        for (const bool upper : {false, true}) {
            s.barrier = barrier;
            s.upper_wells = upper;
            const auto p = reservoir_case(m, s).problem;
            const auto reference = reference_solution(p);
            for (const auto& [pc, pc_name] : {std::pair{precond::none, "none"}, {precond::jacobi, "jacobi"}, {precond::ic0, "ic0"}}) {
                o.pc = pc;
                int residual_at = 0, error_at = 0;
                const auto r = solve(p, o, "double", "naive", "naive", [&](int k, const std::vector<double>& x, double) {
                    const std::vector<long double> xl(x.begin(), x.end());
                    if (!(relative(norm2(double_residual(p, xl, p.b)), norm2(p.b)) < 1e-3)) residual_at = k + 1;
                    if (!(forward_error(p, x, reference) < 1e-3)) error_at = k + 1;
                });
                const std::size_t barrier_at = m / 2 * m * m;
                const auto part = [&](std::size_t from, std::size_t to) {
                    long double e = 0, n = 0;
                    for (std::size_t i = from; i < to; ++i) {
                        e += (static_cast<long double>(r.x[i]) - reference[i]) * (static_cast<long double>(r.x[i]) - reference[i]);
                        n += static_cast<long double>(reference[i]) * reference[i];
                    }
                    return static_cast<double>(std::sqrt(e / n));
                };
                const auto reached = [&](int k) { return k > r.iterations ? std::string("no") : std::to_string(k); };
                std::printf("%s,%s,%s,%s,%.2e,%s,%s,%.2e,%.2e,%.2e\n", name, upper ? "upper" : "full", pc_name, iterations(r).c_str(), r.residual,
                            reached(residual_at).c_str(), reached(error_at).c_str(), forward_error(p, r.x, reference), part(0, barrier_at),
                            part(barrier_at, p.n()));
                std::fflush(stdout);
            }
        }
}

void study_number_types(const reservoir& c, solve_options o, const std::string& only, bool scaling) {
    const auto reference = reference_solution(c.problem);
    std::printf("%stype,iterations,residual,forward_error,rate_error,floor_residual\n", scaling ? "scaled," : "");
    for (const bool scaled : {false, true}) {
        if (!scaling && scaled != o.scaled) continue;
        auto with = o;
        with.scaled = scaled;
        const int base = baseline_iterations(c.problem, with);
        for (const auto& type : study_types(only)) type_row(!scaling ? "" : scaled ? "yes," : "no,", c, with, base, type, reference);
    }
}

// CG in double around an IC(0) that is factored, stored or applied in the type,
// or all three, and in double otherwise. "breaks down": a pivot was not positive,
// or the factor did not fit.
void study_precond(const application_problem& p, solve_options o) {
    std::printf("type,scaled,low_precision,iterations\n");
    o.pc = precond::ic0;
    o.max_iterations = 5 * baseline_iterations(p, o);
    for (const char* type : {"posit<4,0>", "posit<5,1>", "posit<6,1>", "posit<8,1>", "posit<8,2>", "cfloat<8,4>", "posit<12,2>", "cfloat<16,5>",
                             "posit<16,2>", "takum<16>", "posit<20,2>", "cfloat<24,8>", "posit<24,2>", "takum<24>", "float", "double"})
        for (const bool scaled : {true, false})
            for (const auto& [name, parts] : {std::pair{"stored", 2}, {"factored", 1}, {"applied", 4}, {"all", 7}}) {
                std::string found = "breaks down";
                try {
                    auto with = o;
                    const auto L = with_ic0_type(parts & 1 ? type : "double", [&]<typename F>() { return factor_ic0<F>(p.A, scaled); });
                    with.own_precond = make_ic0(L, parts & 2 ? type : "double", parts & 4 ? type : "double");
                    found = iterations(solve(p, with));
                } catch (const std::runtime_error&) {
                }
                std::printf("\"%s\",%s,%s,%s\n", type, scaled ? "yes" : "no", name, found.c_str());
                std::fflush(stdout);
            }
}

template <typename T>
T one_of(const options& cl, const std::string& key, const std::vector<std::pair<std::string, T>>& known) {
    for (const auto& [name, value] : known)
        if (cl.text(key) == name) return value;
    throw std::invalid_argument("unknown value of " + key + ": " + cl.text(key));
}

/// "36:40", or one layer.
std::pair<std::size_t, std::size_t> layers_from(const std::string& s) {
    const auto colon = s.find(':');
    const auto number = [&](const std::string& digits) -> std::size_t {
        if (digits.empty() || digits.size() > 3 || digits.find_first_not_of("0123456789") != std::string::npos)
            throw std::invalid_argument("--layers: first:last, not " + s);
        return std::stoul(digits);
    };
    const auto first = number(s.substr(0, colon));
    return {first, colon == std::string::npos ? first : number(s.substr(colon + 1))};
}

} // namespace

int main(int argc, char* argv[]) try {
    if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        std::fputs(usage, stdout);
        return 0;
    }
    const options cl(argc, argv, {
        {"--grid", ""}, {"--contrast", ""}, {"--vertical", ""}, {"--shale", ""}, {"--wells", ""}, {"--seed", ""}, {"--spe10", ""},
        {"--layers", ""}, {"--drop", "100"}, {"--viscosity", "1"}, {"--cell", ""}, {"--solver", "cg"}, {"--precond", "ic0"},
        {"--ic0-factor", ""}, {"--ic0-store", ""}, {"--ic0-work", ""}, {"--ic0-scaled", ""}, {"--scaled", ""}, {"--type", ""},
        {"--matvec", ""}, {"--dot", ""}, {"--rtol", "1e-8"}, {"--max-iterations", "5000"}, {"--trace", ""}, {"--iterates", ""}, {"--study", ""}});

    solve_options o;
    o.pc = one_of<precond>(cl, "--precond", {{"none", precond::none}, {"jacobi", precond::jacobi}, {"ic0", precond::ic0}});
    o.rtol = cl.number("--rtol");
    o.max_iterations = cl.count("--max-iterations", 100000000);
    o.scaled = yes_or_no("--scaled", cl.text("--scaled")).value_or(false);
    const bool bicgstab = one_of<bool>(cl, "--solver", {{"cg", false}, {"bicgstab", true}});
    const std::string only = cl.text("--type"), type = cl.text("--type", "double");
    const std::string matvec = cl.text("--matvec", "naive"), dot = cl.text("--dot", "naive");
    const std::string &factor = cl.text("--ic0-factor"), &store = cl.text("--ic0-store"), &work = cl.text("--ic0-work");
    const auto ic0_scaled = yes_or_no("--ic0-scaled", cl.text("--ic0-scaled"));
    const bool own_ic0 = !factor.empty() || !store.empty() || !work.empty() || ic0_scaled;
    for (const auto& name : {factor, store, work})
        if (!name.empty()) with_ic0_type(name, []<typename T>() {});
    with_type(type, [&]<typename T>() {
        if (cl.text("--study") == "cost") return;   // it checks them against the types it runs
        for (const auto& name : {matvec, dot}) with_accumulator<T>(name, []<typename>() {});
    });
    const double drop = cl.number("--drop"), viscosity = cl.number("--viscosity");
    if (!(drop > 0) || !(viscosity > 0)) throw std::invalid_argument("--drop and --viscosity must be positive");

    const std::string& study = cl.text("--study");
    const std::vector<std::string> studies{"", "order", "contrast", "shale", "types", "scaling", "accumulators", "precond", "cost"};
    if (std::find(studies.begin(), studies.end(), study) == studies.end()) throw std::invalid_argument("unknown study: " + study);
    if (own_ic0 && (!study.empty() || bicgstab || o.pc != precond::ic0 || o.scaled))
        throw std::invalid_argument("the --ic0 options are for a single solve with cg and ic0, and not with --scaled");
    if (bicgstab && (!study.empty() || o.scaled || matvec != "naive" || dot != "naive" || !cl.text("--trace").empty() || !cl.text("--iterates").empty()))
        throw std::invalid_argument("bicgstab is a cross-check: a single solve with naive sums, without --scaled and files");

    if (o.scaled && (study == "order" || study == "precond"))
        throw std::invalid_argument("the study " + study + " does not take --scaled");

    const bool spe10 = !cl.text("--spe10").empty();
    for (const char* key : {"--grid", "--contrast", "--vertical", "--shale", "--wells", "--seed", "--cell"})
        if (spe10 && !cl.text(key).empty()) throw std::invalid_argument(std::string("--spe10 is a rock of its own: leave out ") + key);
    if (!spe10 && !cl.text("--layers").empty()) throw std::invalid_argument("--layers needs --spe10");
    if (spe10 && (study == "order" || study == "contrast" || study == "shale" || study == "cost"))
        throw std::invalid_argument("the study " + study + " makes its own rock: leave out --spe10");

    reservoir_params s;
    if (!cl.text("--contrast").empty()) {
        s.contrast = cl.number("--contrast");
        if (!(s.contrast >= 1)) throw std::invalid_argument("--contrast must be at least 1");
    }
    s.vertical = cl.number("--vertical", "0.1");
    if (!cl.text("--shale").empty())
        s.barrier = one_of<shale>(cl, "--shale", {{"hole", shale::hole}, {"closed", shale::closed}, {"none", shale::none}});
    if (!cl.text("--wells").empty()) s.upper_wells = one_of<bool>(cl, "--wells", {{"full", false}, {"upper", true}});
    s.seed = static_cast<std::uint32_t>(cl.count("--seed", 1000000000, "7"));
    const auto m = static_cast<std::size_t>(cl.count("--grid", 256, "16"));
    const double cell = cl.number("--cell", "10");
    if (!(cell > 0)) throw std::invalid_argument("--cell must be positive");

    if (study == "order") return study_order(), 0;
    if (study == "contrast") return study_contrast(m, s, o, only), 0;
    if (study == "shale") return study_shale(m, s, o), 0;
    if (study == "cost") {
        const auto grids = cl.text("--grid").empty() ? std::vector<std::size_t>{16, 32} : std::vector{m};
        return study_cost(grids, [&](std::size_t cells) { return reservoir_3d(cells, s); }, o, only, cl.text("--matvec"), cl.text("--dot")), 0;
    }
    const auto c = [&] {
        if (!spe10) return reservoir_case(m, s);
        const auto [first, last] = layers_from(cl.text("--layers", "36:40"));
        const auto r = read_spe10(cl.text("--spe10"), first, last);
        return darcy_flow(r, spe10_wells(r));
    }();
    const auto& p = c.problem;
    if (study == "types" || study == "scaling") return study_number_types(c, o, only, study == "scaling"), 0;
    if (study == "accumulators") return study_accumulators(p, o, only), 0;
    if (study == "precond") return study_precond(p, o), 0;

    if (own_ic0) {
        const auto L = with_ic0_type(factor.empty() ? "double" : factor, [&]<typename F>() { return factor_ic0<F>(p.A, ic0_scaled.value_or(true)); });
        o.own_precond = make_ic0(L, store.empty() ? "double" : store, work.empty() ? "double" : work);
    }
    const auto reference = reference_solution(p);
    const double rate = c.rate(0, reference);
    output_files out(cl);
    out.iterate(-1, reference);
    if (out.trace.is_open()) out.trace << "iteration,solver_residual,true_residual,forward_error,energy_error,rate_error\n";
    const iterate_observer write = [&](int k, const std::vector<double>& x, double believed) {
        out.iterate(k, x);
        if (!out.trace.is_open()) return;
        const std::vector<long double> xl(x.begin(), x.end());
        out.trace << k << ',' << believed << ',' << relative(norm2(double_residual(p, xl, p.b)), norm2(p.b)) << ','
                  << forward_error(p, x, reference) << ',' << energy_error(p, x, reference) << ',' << std::abs(c.rate(0, x) / rate - 1) << '\n';
    };
    const auto r = bicgstab ? solve_bicgstab(p, o, type) : solve(p, o, type, matvec, dot, out.any() ? write : iterate_observer{});
    out.close();

    std::printf("%zu x %zu x %zu cells, %zu unknowns, %zu matrix entries\n", p.grid[0], p.grid[1], p.grid[2], p.n(), p.A.nnz());
    std::printf("%s in %s, A x %s, dots %s: %s after %d iterations, %.3f s\n", cl.text("--solver").c_str(), type.c_str(), matvec.c_str(),
                dot.c_str(), r.error_code == 0 ? "converged" : "did not converge", r.iterations, r.seconds);
    std::printf("relative residual %.2e, error against the reference %.2e\n", r.residual, forward_error(p, r.x, reference));
    // Darcy's law in mD, m, bar, cP and m^3/day. The synthetic rock has cells of side 1.
    const double units = 0.00852702 * drop / viscosity * (spe10 ? 1 : cell);
    double produced = 0;
    for (std::size_t w = 1; w < c.wells.size(); ++w) produced -= c.rate(w, r.x);
    std::printf("injected %.4g m^3/day, error %.2e; produced %.4g:", units * c.rate(0, r.x), std::abs(c.rate(0, r.x) / rate - 1), units * produced);
    for (std::size_t w = 1; w < c.wells.size(); ++w) std::printf(" %.3g%%%s", -100 * c.rate(w, r.x) / produced, w + 1 < c.wells.size() ? "," : "");
    std::printf("\n(the producers at (0, 0), (1, 0), (0, 1) and (1, 1))\n");
    return r.error_code == 0 ? 0 : 3;
} catch (const std::invalid_argument& e) {
    std::fprintf(stderr, "reservoir_3d: %s\n%s", e.what(), usage);
    return 2;
} catch (const std::exception& e) {
    std::fprintf(stderr, "reservoir_3d: %s\n", e.what());
    return 1;
}
