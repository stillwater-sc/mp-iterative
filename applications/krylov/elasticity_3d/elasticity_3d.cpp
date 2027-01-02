// elasticity_3d: how far does a porous beam bend, and how much arithmetic does
// it take to find out?
//
// Linear elasticity in trilinear finite elements, a beam clamped at one end and
// pulled down at the other, solved with CG in the arithmetic of your choice
// (epic #57, docs/applications/elasticity-3d.md). Without arguments it solves
// the standard case in double. `elasticity_3d --help` lists the options.
//
// The studies are the epic's test cases, as CSV on stdout:
//
//   patch         a linear displacement, which the elements hold exactly
//   theory        a solid beam against Timoshenko's theory
//   poisson       Poisson's ratio 0 to 0.4999: locking
//   softness      pores as stiff as the beam, to 1e-6 of it
//   length        short beams and slender ones
//   solvers       the preconditioners, with iterations, operations and time
//   types         how far each number type gets, with ordinary and exact sums
//   accumulators  naive, FMA and quire, separately in A x and in the dots
//   precond       the preconditioner in few bits, the rest in double
//   refine        the whole of CG in few bits, inside double refinement
//   cost          run time predicted by the cost model, and measured
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <sw/mp_iterative/benchmark/command_line.hpp>
#include <sw/mp_iterative/benchmark/output_files.hpp>
#include <sw/mp_iterative/benchmark/spd_application.hpp>

namespace {

using namespace sw::mp_iterative;
using namespace sw::mp_iterative::benchmark;

constexpr const char* usage = R"(usage: elasticity_3d [--option value]...

beam       --grid 6             elements in its height and its width
           --length 3           over the height, a whole number
           --poisson 0.3        Poisson's ratio, below 0.5
           --pore 0.3           radius of the soft spheres over the height; 0 for none
           --softness 1e-3      their stiffness over that of the beam
report     --force 1000         N, at the tip
           --modulus 200        GPa, Young's modulus of the beam
           --height 20          mm
solve      --precond jacobi     none, jacobi, block (3 x 3, the unknowns of a node),
                                ssor, ic0 (which breaks down at high Poisson's ratios)
           --precond-type double  the type that builds and applies it: also
                                posit<8,2>, posit<12,2>, posit<16,2>, posit<20,2>,
                                posit<24,2>, cfloat<8,4>, cfloat<16,5>, cfloat<24,8>,
                                takum<16>, takum<24>
           --precond-store double  the type that only holds the factor of ic0, which
                                double computes and --precond-type applies
           --scaled no          yes: solve the system scaled to a diagonal near 1
           --type double        double, float, cfloat<40,8>, cfloat<48,11>,
                                posit<32,2>, posit<40,2>, posit<48,2>, posit<56,2>,
                                takum<48>
           --matvec naive       naive, fma, quire: how A x is summed
           --dot naive          the same for the dot products
           --rtol 1e-8          relative residual to stop at
           --max-iterations 20000
output     --trace FILE         CSV, one row per iteration
           --iterates FILE      CSV without a header: -1 and the reference solution,
                                then each iteration and the displacements of the free
                                nodes, three each, x fastest
           --study NAME         patch, theory, poisson, softness, length, solvers, types,
                                accumulators, precond, refine, cost; --type narrows
                                poisson, softness, length, types, accumulators and cost,
                                --grid, --matvec and --dot all that have a use for it
)";

const std::vector<std::pair<std::string, precond>> preconds{
    {"none", precond::none}, {"jacobi", precond::jacobi}, {"block", precond::block_jacobi}, {"ssor", precond::ssor}, {"ic0", precond::ic0}};

/// How the sums of a run are formed.
struct summation { std::string matvec = "naive", dot = "naive"; };

/// What `solved` returns, or "breaks down" when the preconditioner cannot be built.
template <typename F>
std::string unless_it_breaks_down(F solved) {
    try { return iterations(solved()); } catch (const std::runtime_error&) { return "breaks down"; } catch (const std::domain_error&) { return "breaks down"; }
}

// A displacement linear in x, y and z on the whole surface. Every element then
// has the same strain, and the inner nodes must fall in line.
void study_patch(std::size_t m) {
    std::printf("poisson,unknowns,iterations,max_error\n");
    const auto exact = [m](std::size_t x, std::size_t y, std::size_t z) {
        const double u = static_cast<double>(x) / m, v = static_cast<double>(y) / m, w = static_cast<double>(z) / m;
        return elastic_body::vector3{0.3 * u - 0.2 * v + 0.5 * w, 0.1 * u + 0.4 * v - 0.3 * w, -0.6 * u + 0.2 * v + 0.1 * w};
    };
    for (const double nu : {0.0, 0.3, 0.45, 0.49, 0.499}) {
        elastic_body body{.elements = {m, m, m}, .nu = nu};
        body.held = [&](std::size_t x, std::size_t y, std::size_t z) {
            const auto outside = [m](std::size_t i) { return i == 0 || i == m; };
            return outside(x) || outside(y) || outside(z) ? std::optional(exact(x, y, z)) : std::nullopt;
        };
        const auto s = elasticity(body);
        const auto r = solve(s.problem, {{.rtol = 1e-14, .max_iterations = 20000}});
        double e = 0;
        for (std::size_t i = 0; i < s.unknown.size(); ++i)
            if (const auto at = s.unknown[i]; at >= 0) {
                const auto want = exact(i % (m + 1), i / (m + 1) % (m + 1), i / ((m + 1) * (m + 1)));
                for (std::size_t d = 0; d < 3; ++d) e = std::max(e, std::abs(r.x[static_cast<std::size_t>(at) + d] - want[d]));
            }
        std::printf("%g,%zu,%s,%.2e\n", nu, s.problem.n(), iterations(r).c_str(), e);
    }
}

// The theory takes the clamped section to stay plane and ignores that it cannot
// contract, so the last digits are not its own.
void study_theory(beam_params s, solve_options o) {
    std::printf("length,grid,unknowns,iterations,deflection_over_theory\n");
    s.pore = 0;
    for (const std::size_t length : {3, 10, 20})
        for (const std::size_t m : {1, 2, 4, 8}) {
            s.length = length;
            const auto c = cantilever_case(m, s);
            const auto r = solve(c.problem, o);
            std::printf("%zu,%zu,%zu,%s,%.4f\n", length, m, c.problem.n(), iterations(r).c_str(), c.deflection(r.x) / timoshenko_deflection(m, s));
            std::fflush(stdout);
        }
}

/// deflection_error: of the one number the engineer asks for.
void type_row(const std::string& prefix, const cantilever& c, const solve_options& o, int base, const std::string& type, const summation& sums,
              const std::vector<double>& reference) {
    const auto [r, floor] = solve_to_floor(c.problem, o, base, type, sums.matvec, sums.dot);
    std::printf("%s\"%s\",%s,%s,%s,%.2e,%.2e,%.2e,%.2e\n", prefix.c_str(), type.c_str(), sums.matvec.c_str(), sums.dot.c_str(), iterations(r).c_str(), r.residual,
                forward_error(c.problem, r.x, reference), std::abs(c.deflection(r.x) / c.deflection(reference) - 1), floor);
    std::fflush(stdout);
}
constexpr const char* type_columns = "type,matvec,dot,iterations,residual,forward_error,deflection_error,floor_residual\n";

/// The types for each value of one of the beam's parameters. double_* are the
/// iterations of double with other preconditioners; a type without the sums
/// asked for is left out.
void study_parameter(const std::string& name, std::size_t m, const std::vector<beam_params>& beams, double (*value)(const beam_params&), const solve_options& o,
                     const std::string& only, const summation& sums) {
    std::printf("%s,unknowns,double_none,double_block,double_ssor,double_ic0,solid_over_theory,%s", name.c_str(), type_columns);
    for (const auto& s : beams) {
        const auto c = cantilever_case(m, s);
        const auto reference = reference_solution(c.problem, 100000);
        const int base = baseline_iterations(c.problem, o);
        char prefix[120];
        std::snprintf(prefix, sizeof prefix, "%g,%zu,", value(s), c.problem.n());
        std::string row = prefix;
        for (const auto pc : {precond::none, precond::block_jacobi, precond::ssor, precond::ic0}) {
            auto other = o;
            other.pc = pc;
            row += unless_it_breaks_down([&] { return solve(c.problem, other); }) + ",";
        }
        auto solid = s;
        solid.pore = 0;
        const auto beam = cantilever_case(m, solid);
        std::snprintf(prefix, sizeof prefix, "%.3f,", beam.deflection(solve(beam.problem, o).x) / timoshenko_deflection(m, solid));
        row += prefix;
        for (const auto& type : study_types(only))
            if (has_accumulator(type, sums.matvec) && has_accumulator(type, sums.dot)) type_row(row, c, o, base, type, sums, reference);
    }
}

// operations: of all iterations, by the cost model, which the tests hold against
// a count. The time is that of native double, where memory has its say.
void study_solvers(const std::vector<std::size_t>& grids, const beam_params& s, const solve_options& o) {
    std::printf("grid,unknowns,precond,iterations,operations,seconds,residual\n");
    for (const std::size_t m : grids) {
        const auto p = cantilever_case(m, s).problem;
        for (const auto& [name, pc] : preconds) {
            auto with = o;
            with.pc = pc;
            try {
                const auto r = solve(p, with);
                const double each = krylov_iteration_cost(krylov_method::cg, 0, shape_of(p), pc, false).total();
                std::printf("%zu,%zu,%s,%s,%.3g,%.3g,%.2e\n", m, p.n(), name.c_str(), iterations(r).c_str(), r.iterations * each, r.seconds, r.residual);
            } catch (const std::exception&) {
                std::printf("%zu,%zu,%s,breaks down,,,\n", m, p.n(), name.c_str());
            }
            std::fflush(stdout);
        }
    }
}

/// The error that is left when nothing but A and b are rounded to the type: the
/// exact solution of that system against the one asked for.
double data_error(const application_problem& p, const std::string& type, const std::vector<double>& reference) {
    auto q = p;
    q.A = assembly(p.n(), p.n());
    with_type(type, [&]<typename T>() {
        for (std::size_t i = 0; i < p.n(); ++i) {
            q.b[i] = static_cast<double>(T(p.b[i]));
            for (const auto& [j, v] : p.A.row(i)) q.A.add(i, j, static_cast<double>(T(v)));
        }
    });
    return forward_error(p, reference_solution(q, 100000), reference);
}

void study_number_types(const cantilever& c, const solve_options& o, const std::string& only) {
    const auto reference = reference_solution(c.problem, 100000);
    std::printf("data_error,%s", type_columns);
    const int base = baseline_iterations(c.problem, o);
    for (const auto& type : study_types(only)) {
        char left[24];
        std::snprintf(left, sizeof left, "%.2e,", data_error(c.problem, type, reference));
        for (const char* sums : {"naive", "quire"})
            if (has_accumulator(type, sums)) type_row(left, c, o, base, type, {sums, sums}, reference);
    }
}

const std::vector<std::string> low_types{"posit<8,2>", "cfloat<8,4>", "posit<12,2>", "cfloat<16,5>", "posit<16,2>", "takum<16>",
                                         "posit<20,2>", "cfloat<24,8>", "posit<24,2>", "takum<24>", "float", "posit<32,2>"};

// CG in double around a preconditioner built and applied in the type, on the
// matrix as it is and scaled to a diagonal near 1. In the last column the type
// only stores the factor of IC(0), which double computes and applies.
void study_precond(const application_problem& p, solve_options o) {
    std::printf("type,scaled,jacobi,block,ssor,ic0,ic0_stored\n");
    o.scaled = false; // both are in the table
    const int plain = baseline_iterations(p, o);
    const auto scaled = scaled_by_diagonal(p).first;
    std::vector<std::string> types = low_types;
    types.push_back("double");
    for (const auto& type : types)
        for (const auto* q : {&p, &scaled}) {
            std::printf("\"%s\",%s", type.c_str(), q == &p ? "no" : "yes");
            const auto column = [&](precond pc, auto make) {
                auto with = o;
                with.pc = pc;
                with.max_iterations = 5 * plain;
                std::printf(",%s", unless_it_breaks_down([&] {
                                       with.own_precond = make();
                                       return solve(*q, with);
                                   }).c_str());
                std::fflush(stdout);
            };
            for (const auto pc : {precond::jacobi, precond::block_jacobi, precond::ssor, precond::ic0}) column(pc, [&] { return make_rounded(*q, pc, type); });
            column(precond::ic0, [&] { return make_ic0(factor_ic0(q->A, false), type, "double"); });
            std::printf("\n");
        }
}

/// Calls f.template operator()<T>() for the types of the inner solves, below
/// those solve() knows.
template <typename F>
auto with_inner_type(const std::string& name, F f) {
    using namespace sw::universal;
    if (name == "cfloat<16,5>") return f.template operator()<cfloat<16, 5, std::uint16_t, true>>();
    if (name == "posit<16,2>") return f.template operator()<posit<16, 2>>();
    if (name == "posit<20,2>") return f.template operator()<posit<20, 2>>();
    if (name == "cfloat<24,8>") return f.template operator()<cfloat<24, 8, std::uint32_t, true>>();
    if (name == "posit<24,2>") return f.template operator()<posit<24, 2>>();
    throw std::invalid_argument("unknown type: " + name);
}

/// The matrix with a true zero where there is only the rounding of the assembly,
/// 1e-17 or so, which is below the range of a 16-bit type. The entry itself stays:
/// without its place in the pattern IC(0) is a worse one, and breaks down sooner.
application_problem without_dust(application_problem p) {
    assembly A(p.n(), p.n());
    for (std::size_t i = 0; i < p.n(); ++i)
        for (const auto& [j, v] : p.A.row(i))
            A.add(i, j, std::abs(v) > 1e-14 * std::sqrt(p.A.diagonal(i) * p.A.diagonal(j)) ? v : 0.0);
    p.A = std::move(A);
    return p;
}

// Double residuals and updates around CG wholly in the type, each time to 1e-2.
// Iterations are those of all inner solves together.
void study_refine(application_problem p, solve_options o) {
    if (o.scaled) p = scaled_by_diagonal(std::move(p)).first;
    o.scaled = false;
    std::printf("type,sums,converged,corrections,iterations,double_iterations,residual\n");
    const int base = baseline_iterations(p, o);
    for (const std::string type : {"cfloat<16,5>", "posit<16,2>", "posit<20,2>", "cfloat<24,8>", "posit<24,2>", "float", "posit<32,2>", "cfloat<40,8>", "posit<40,2>"}) {
        const bool small = type == "cfloat<16,5>" || type == "posit<16,2>" || type == "posit<20,2>" || type == "cfloat<24,8>" || type == "posit<24,2>";
        for (const std::string sums : {"naive", "quire"}) {
            if (!small && !has_accumulator(type, sums)) continue;
            auto q = without_dust(p);
            const auto failed = [&](const char* why) { std::printf("\"%s\",%s,%s,,,%d,\n", type.c_str(), sums.c_str(), why, base); };
            refinement_outcome r;
            try {
                r = refine_with(p, o.rtol, 5 * base, [&](const std::vector<double>& rhs, int k) -> solve_outcome {
                q.b = rhs;
                auto inner = o;
                inner.rtol = 1e-2;
                inner.max_iterations = k;
                if (!small) return solve(q, inner, type, sums, sums);
                return with_inner_type(type, [&]<typename T>() {
                    return with_accumulator<T>(sums, [&]<typename Acc>() { return solve_spd<T, Acc, Acc>(q, inner); });
                });
                });
            } catch (const std::invalid_argument&) {
                failed("out of range");
                continue;
            } catch (const std::runtime_error&) { // of an incomplete factorization
                failed("breaks down");
                continue;
            }
            std::printf("\"%s\",%s,%s,%d,%d,%d,%.2e\n", type.c_str(), sums.c_str(), r.converged ? "yes" : "no", r.outer, r.inner, base, r.residual);
            std::fflush(stdout);
        }
    }
}

} // namespace

int main(int argc, char* argv[]) try {
    if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        std::fputs(usage, stdout);
        return 0;
    }
    const options cl(argc, argv, {
        {"--grid", ""}, {"--length", "3"}, {"--poisson", "0.3"}, {"--pore", "0.3"}, {"--softness", "1e-3"}, {"--force", "1000"}, {"--modulus", "200"},
        {"--height", "20"}, {"--precond", "jacobi"}, {"--precond-type", ""}, {"--precond-store", ""}, {"--scaled", ""}, {"--type", ""}, {"--matvec", ""}, {"--dot", ""},
        {"--rtol", "1e-8"}, {"--max-iterations", "20000"}, {"--trace", ""}, {"--iterates", ""}, {"--study", ""}});

    solve_options o;
    const auto pc = std::find_if(preconds.begin(), preconds.end(), [&](const auto& known) { return known.first == cl.text("--precond"); });
    if (pc == preconds.end()) throw std::invalid_argument("unknown value of --precond: " + cl.text("--precond"));
    o.pc = pc->second;
    o.rtol = cl.number("--rtol");
    o.max_iterations = cl.count("--max-iterations", 100000000);
    o.scaled = yes_or_no("--scaled", cl.text("--scaled")).value_or(false);
    const std::string only = cl.text("--type"), type = cl.text("--type", "double"), study = cl.text("--study"), rounded = cl.text("--precond-type"), stored = cl.text("--precond-store");
    const summation sums{cl.text("--matvec", "naive"), cl.text("--dot", "naive")};
    with_type(type, [&]<typename T>() {
        if (!study.empty() && only.empty()) return;   // the studies check them against the types they run
        for (const auto& name : {sums.matvec, sums.dot}) with_accumulator<T>(name, []<typename>() {});
    });
    const std::vector<std::string> studies{"", "patch", "theory", "poisson", "softness", "length", "solvers", "types", "accumulators", "precond", "refine", "cost"};
    if (std::find(studies.begin(), studies.end(), study) == studies.end()) throw std::invalid_argument("unknown study: " + study);
    for (const auto& name : {sums.matvec, sums.dot})
        if (name != "naive" && name != "fma" && name != "quire") throw std::invalid_argument("unknown accumulation: " + name);
    for (const auto& name : {rounded, stored})
        if (!name.empty()) with_ic0_type(name, []<typename T>() {});
    if (!stored.empty() && o.pc != precond::ic0) throw std::invalid_argument("--precond-store is for ic0");
    if (!rounded.empty() || !stored.empty()) {
        if (!study.empty() || o.scaled || o.pc == precond::none) throw std::invalid_argument("--precond-type and --precond-store are for a single solve with a preconditioner, and not with --scaled");
    }
    const double force = cl.number("--force"), modulus = cl.number("--modulus"), height = cl.number("--height");
    if (!(force > 0) || !(modulus > 0) || !(height > 0)) throw std::invalid_argument("--force, --modulus and --height must be positive");

    const beam_params s{.length = static_cast<std::size_t>(cl.count("--length", 1000)), .nu = cl.number("--poisson"), .softness = cl.number("--softness"), .pore = cl.number("--pore")};
    const auto m = static_cast<std::size_t>(cl.count("--grid", 100, "6"));
    const auto several = [&](auto change, auto values) {
        std::vector<beam_params> beams;
        for (const auto v : values) {
            beams.push_back(s);
            change(beams.back(), v);
        }
        return beams;
    };

    if (study == "patch") return study_patch(m), 0;
    if (study == "theory") return study_theory(s, o), 0;
    if (study == "poisson") {
        const auto beams = several([](beam_params& b, double v) { b.nu = v; }, std::vector{0.0, 0.3, 0.45, 0.49, 0.499, 0.4999});
        return study_parameter("poisson", m, beams, [](const beam_params& b) { return b.nu; }, o, only, sums), 0;
    }
    if (study == "softness") {
        const auto beams = several([](beam_params& b, double v) { b.softness = v; }, std::vector{1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6});
        return study_parameter("softness", m, beams, [](const beam_params& b) { return b.softness; }, o, only, sums), 0;
    }
    if (study == "length") {
        const auto beams = several([](beam_params& b, std::size_t v) { b.length = v; }, std::vector<std::size_t>{1, 2, 3, 5, 10, 20});
        return study_parameter("length", m, beams, [](const beam_params& b) { return static_cast<double>(b.length); }, o, only, sums), 0;
    }
    const auto grids = [&](std::vector<std::size_t> usual) { return cl.text("--grid").empty() ? usual : std::vector{m}; };
    if (study == "solvers") return study_solvers(grids({6, 12, 24}), s, o), 0;
    if (study == "cost")
        return study_cost(grids({6, 12}), [&](std::size_t cells) { return elasticity_3d(cells, s); }, o, only, cl.text("--matvec"), cl.text("--dot")), 0;

    const auto c = cantilever_case(m, s);
    const auto& p = c.problem;
    if (study == "types") return study_number_types(c, o, only), 0;
    if (study == "accumulators") return study_accumulators(p, o, only), 0;
    if (study == "precond") return study_precond(p, o), 0;
    if (study == "refine") return study_refine(p, o), 0;

    if (!stored.empty()) o.own_precond = make_ic0(factor_ic0(p.A, false), stored, rounded.empty() ? "double" : rounded);
    else if (!rounded.empty()) o.own_precond = make_rounded(p, o.pc, rounded);
    const auto reference = reference_solution(p, 100000);
    const double down = c.deflection(reference);
    output_files out(cl);
    out.iterate(-1, reference);
    if (out.trace.is_open()) out.trace << "iteration,solver_residual,true_residual,forward_error,energy_error,deflection_error\n";
    const iterate_observer write = [&](int k, const std::vector<double>& x, double believed) {
        out.iterate(k, x);
        if (!out.trace.is_open()) return;
        const std::vector<long double> xl(x.begin(), x.end());
        out.trace << k << ',' << believed << ',' << relative(norm2(double_residual(p, xl, p.b)), norm2(p.b)) << ','
                  << forward_error(p, x, reference) << ',' << energy_error(p, x, reference) << ',' << std::abs(c.deflection(x) / down - 1) << '\n';
    };
    const auto r = solve(p, o, type, sums.matvec, sums.dot, out.any() ? write : iterate_observer{});
    out.close();

    std::printf("%zu x %zu x %zu elements, %zu unknowns, %zu matrix entries\n", m * s.length, m, m, p.n(), p.A.nnz());
    std::printf("cg with %s%s%s in %s, A x %s, dots %s: %s after %d iterations, %.3f s\n", cl.text("--precond").c_str(), rounded.empty() ? "" : " in ", rounded.c_str(),
                type.c_str(), sums.matvec.c_str(), sums.dot.c_str(), r.error_code == 0 ? "converged" : "did not converge", r.iterations, r.seconds);
    std::printf("relative residual %.2e, error against the reference %.2e\n", r.residual, forward_error(p, r.x, reference));
    // From forces in moduli times an element's face to N, GPa and mm.
    const double mm = force / cantilever::force / (modulus * 1e3 * height / static_cast<double>(m));
    std::printf("the tip goes down %.5g mm, error %.2e; a solid beam of this material, by theory: %.5g mm\n", mm * c.deflection(r.x), std::abs(c.deflection(r.x) / down - 1),
                mm * timoshenko_deflection(m, s));
    return r.error_code == 0 ? 0 : 3;
} catch (const std::invalid_argument& e) {
    std::fprintf(stderr, "elasticity_3d: %s\n%s", e.what(), usage);
    return 2;
} catch (const std::exception& e) {
    std::fprintf(stderr, "elasticity_3d: %s\n", e.what());
    return 1;
}
