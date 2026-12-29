// heat_sink_2d: how hot does the chip get, and how much arithmetic does it take
// to find out?
//
// Steady heat conduction through a die, a thermal interface, a copper base and
// fins, solved with CG in the arithmetic of your choice (epic #54,
// docs/applications/heat-sink-2d.md). Without arguments it solves the standard
// case in double. `heat_sink_2d --help` lists the options.
//
// The studies are the epic's test cases, as CSV on stdout:
//
//   order         uniform conductivity against a known solution
//   contrast      material contrast 1 to 1e6
//   solvers       Jacobi, Gauss-Seidel, SOR, steepest descent and CG
//   accumulators  naive, FMA and quire, separately in A x and in the dots
//   cost          run time predicted by the cost model, and measured
//   precond       IC(0) stored in one precision and applied in another
#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <mtl/math/accumulator_traits.hpp>
#include <sw/mp_iterative/accumulator_strategies.hpp>
#include <sw/mp_iterative/benchmark/calibration.hpp>
#include <sw/mp_iterative/benchmark/spd_solvers.hpp>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/takum/takum.hpp>

namespace {

using namespace sw::mp_iterative;
using namespace sw::mp_iterative::benchmark;

constexpr const char* usage = R"(usage: heat_sink_2d [--option value]...

problem    --grid 48            cells per side
           --k-die 150  --k-interface 5  --k-sink 400  --k-air 0.026      W/mK
           --power 1e4          heat in the two hot spots, W/m^3
           --width 1            m
           --fins 5
solve      --solver cg          cg, sd (steepest descent), sor, jacobi
           --precond jacobi     none, jacobi, ic0 (cg and sd)
           --ic0-store double   the type that holds the factor of ic0, and
           --ic0-work double    the type that applies it: also posit<4,0>, posit<5,1>,
                                posit<6,1>, posit<8,1>, posit<8,2>, posit<12,2>,
                                posit<16,2>, posit<20,2>, posit<24,2>, cfloat<8,4>,
                                cfloat<16,5>, cfloat<24,8>, takum<16>, takum<24>
           --ic0-scaled yes     factor the matrix scaled to a diagonal near 1, or no
           --omega 1            of sor; 1 is Gauss-Seidel
           --type double        double, float, cfloat<40,8>, cfloat<48,11>,
                                posit<32,2>, posit<40,2>, posit<48,2>, posit<56,2>,
                                takum<48>
           --matvec naive       naive, fma, quire: how A x is summed
           --dot naive          the same for the dot products
           --rtol 1e-8          relative residual to stop at
           --max-iterations 5000
output     --trace FILE         CSV, one row per iteration
           --iterates FILE      CSV without a header: -1 and the reference solution,
                                then each iteration and its temperatures, row by row
           --study NAME         order, contrast, solvers, accumulators, cost, precond;
                                the types of contrast, accumulators and cost, the grids
                                and accumulators of cost, and the --ic0 options of
                                precond can be narrowed to the one given
)";

/// Command line: --name value pairs, each name known and given once.
class options {
public:
    options(int argc, char* argv[]) {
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
    std::map<std::string, std::string> values_{
        {"--grid", ""}, {"--k-die", "150"}, {"--k-interface", "5"}, {"--k-sink", "400"}, {"--k-air", "0.026"},
        {"--power", "1e4"}, {"--width", "1"}, {"--fins", "5"}, {"--solver", "cg"}, {"--precond", "jacobi"},
        {"--omega", "1"}, {"--type", ""}, {"--matvec", ""}, {"--dot", ""}, {"--ic0-store", ""}, {"--ic0-work", ""}, {"--ic0-scaled", ""}, {"--rtol", "1e-8"},
        {"--max-iterations", "5000"}, {"--trace", ""}, {"--iterates", ""}, {"--study", ""}};
};

/// Calls f.template operator()<T>() for the type called `name`.
template <typename F>
auto with_type(const std::string& name, F f) {
    using namespace sw::universal;
    if (name == "double") return f.template operator()<double>();
    if (name == "float") return f.template operator()<float>();
    if (name == "cfloat<40,8>") return f.template operator()<cfloat<40, 8, std::uint32_t, true>>();
    if (name == "cfloat<48,11>") return f.template operator()<cfloat<48, 11, std::uint32_t, true>>();
    if (name == "posit<32,2>") return f.template operator()<posit<32, 2>>();
    if (name == "posit<40,2>") return f.template operator()<posit<40, 2>>();
    if (name == "posit<48,2>") return f.template operator()<posit<48, 2>>();
    if (name == "posit<56,2>") return f.template operator()<posit<56, 2>>();
    if (name == "takum<48>") return f.template operator()<takum<48>>();
    throw std::invalid_argument("unknown type: " + name);
}

/// The same for the types of the stored and applied IC(0) factor.
template <typename F>
auto with_ic0_type(const std::string& name, F f) {
    using namespace sw::universal;
    if (name == "posit<4,0>") return f.template operator()<posit<4, 0>>();
    if (name == "posit<5,1>") return f.template operator()<posit<5, 1>>();
    if (name == "posit<6,1>") return f.template operator()<posit<6, 1>>();
    if (name == "posit<8,1>") return f.template operator()<posit<8, 1>>();
    if (name == "posit<8,2>") return f.template operator()<posit<8, 2>>();
    if (name == "posit<12,2>") return f.template operator()<posit<12, 2>>();
    if (name == "posit<16,2>") return f.template operator()<posit<16, 2>>();
    if (name == "posit<20,2>") return f.template operator()<posit<20, 2>>();
    if (name == "posit<24,2>") return f.template operator()<posit<24, 2>>();
    if (name == "cfloat<8,4>") return f.template operator()<cfloat<8, 4, std::uint8_t, true>>();
    if (name == "cfloat<16,5>") return f.template operator()<cfloat<16, 5, std::uint16_t, true>>();
    if (name == "cfloat<24,8>") return f.template operator()<cfloat<24, 8, std::uint32_t, true>>();
    if (name == "takum<16>") return f.template operator()<takum<16>>();
    if (name == "takum<24>") return f.template operator()<takum<24>>();
    return with_type(name, f);
}

/// Bits of the type called `name`: the first number in the angle brackets.
int bits_of(const std::string& name) {
    if (name == "double") return 64;
    if (name == "float") return 32;
    return std::stoi(name.substr(name.find('<') + 1));
}

std::shared_ptr<const opaque_precond> make_ic0(ic0_factor L, const std::string& store, const std::string& work) {
    with_ic0_type(store, [&]<typename T>() { round_factor<T>(L); });
    return with_ic0_type(work, [&]<typename T>() -> std::shared_ptr<const opaque_precond> { return std::make_shared<ic0_solver<T>>(L); });
}

/// --ic0-scaled: nothing when not given.
std::optional<bool> yes_or_no(const std::string& s) {
    if (s.empty()) return {};
    if (s != "yes" && s != "no") throw std::invalid_argument("--ic0-scaled: yes or no, not " + s);
    return s == "yes";
}

/// Universal's exact accumulator for the types that have one here.
template <typename T>
struct exact { using type = quire_of_t<T>; };
template <unsigned nbits, unsigned es, typename bt, bool sub, bool max, bool sat>
struct exact<sw::universal::cfloat<nbits, es, bt, sub, max, sat>> {
    using type = sw::universal::quire<sw::universal::cfloat<nbits, es, bt, sub, max, sat>>;
};

/// Calls f.template operator()<Accumulator>() for the strategy called `name`.
template <typename T, typename F>
auto with_accumulator(const std::string& name, F f) {
    if (name == "naive") return f.template operator()<void>();
    if (name == "fma") {
        if constexpr (has_fused_multiply_add<T>) return f.template operator()<mtl::math::fma_accumulator<T>>();
        else throw std::invalid_argument("this type has no fused multiply-add");
    }
    if (name == "quire") {
        if constexpr (!std::is_void_v<typename exact<T>::type>) return f.template operator()<typename exact<T>::type>();
        else throw std::invalid_argument("this type has no quire");
    }
    throw std::invalid_argument("unknown accumulation: " + name);
}

bool has_accumulator(const std::string& type, const std::string& name) {
    return with_type(type, [&]<typename T>() {
        if (name == "fma") return bool(has_fused_multiply_add<T>);
        return name == "naive" || !std::is_void_v<typename exact<T>::type>;
    });
}

template <typename Observer>
solve_outcome solve(const application_problem& p, const spd_options& o, const std::string& type, const std::string& matvec,
                    const std::string& dot, Observer observe) {
    return with_type(type, [&]<typename T>() {
        return with_accumulator<T>(matvec, [&]<typename MatvecAcc>() {
            return with_accumulator<T>(dot, [&]<typename DotAcc>() { return solve_spd<T, MatvecAcc, DotAcc>(p, o, observe); });
        });
    });
}

solve_outcome solve(const application_problem& p, const spd_options& o, const std::string& type = "double",
                    const std::string& matvec = "naive", const std::string& dot = "naive") {
    return solve(p, o, type, matvec, dot, [](int, const auto&, double) {});
}

/// "340", or "no" when the solve stopped without converging.
std::string iterations(const solve_outcome& o) { return o.error_code == 0 ? std::to_string(o.iterations) : "no"; }

/// A run to the tolerance, and the lower of the final residuals of that run and
/// a longer one: application_probe's definition. An iterate on the way can be lower.
struct limits { solve_outcome at_tolerance; double floor; };

// At most 3 times double's iterations to the tolerance. If it got there, on to
// 2.5 times with no tolerance, to see how low the arithmetic goes.
limits solve_to_floor(const application_problem& p, spd_options o, int double_iterations, const std::string& type,
                      const std::string& matvec = "naive", const std::string& dot = "naive") {
    o.max_iterations = 3 * double_iterations;
    limits l{solve(p, o, type, matvec, dot), 0};
    l.floor = l.at_tolerance.residual;
    if (l.at_tolerance.error_code == 0) {
        o.rtol = 1e-30;
        o.max_iterations = 5 * double_iterations / 2;
        l.floor = std::min(l.floor, solve(p, o, type, matvec, dot).residual);
    }
    return l;
}

/// Double's iterations to the tolerance, which set the limits of the other types.
int baseline_iterations(const application_problem& p, const spd_options& o) {
    const auto r = solve(p, o);
    if (r.error_code != 0) throw std::runtime_error("double did not converge in " + std::to_string(r.iterations) + " iterations: raise --max-iterations");
    return r.iterations;
}

/// The types a study covers: all, or the one asked for.
std::vector<std::string> study_types(const std::string& only) {
    if (!only.empty()) return {only};
    return {"float", "posit<32,2>", "cfloat<40,8>", "posit<40,2>", "cfloat<48,11>", "posit<48,2>", "takum<48>", "double"};
}

// Uniform conductivity k with T = f(x) (1 - y^2), f = 1 + 3 x^2 - 2 x^3:
// insulated sides and bottom, ambient at the top.
void study_order() {
    std::printf("grid,unknowns,cg_iterations,cg_jacobi_iterations,max_error,order\n");
    const auto f = [](double x) { return 1 + x * x * (3 - 2 * x); };
    const auto exact = [&](double x, double y) { return f(x) * (1 - y * y); };
    double previous = 0;
    for (const std::size_t m : {16, 32, 64, 128}) {
        auto s = heat_sink_params::uniform(400);
        s.source = [&](double x, double y) { return -400 * ((6 - 12 * x) * (1 - y * y) - 2 * f(x)); };
        const auto p = heat_sink_2d(m, s);
        spd_options o{.rtol = 1e-12, .max_iterations = 5000};
        const auto with = solve(p, o);
        o.pc = precond::none;
        const auto without = solve(p, o);
        double e = 0;
        for (std::size_t j = 0; j < m; ++j)
            for (std::size_t i = 0; i < m; ++i) e = std::max(e, std::abs(with.x[j * m + i] - exact((i + 0.5) / m, (j + 0.5) / m)));
        std::printf("%zu,%zu,%s,%s,%.3e,", m, p.n(), iterations(without).c_str(), iterations(with).c_str(), e);
        if (previous > 0) std::printf("%.2f", std::log2(previous / e));
        std::printf("\n");
        previous = e;
    }
}

void study_contrast(std::size_t m, const spd_options& o, const std::string& only) {
    std::printf("contrast,double_unpreconditioned,type,iterations,residual,forward_error,floor_residual\n");
    for (const double c : {1.0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6}) {
        const auto p = heat_sink_2d(m, heat_sink_params::with_contrast(c));
        const auto reference = reference_solution(p);
        const int base = baseline_iterations(p, o);
        auto plain = o;
        plain.pc = precond::none;
        plain.max_iterations = 100000;
        const auto unpreconditioned = iterations(solve(p, plain));
        for (const auto& type : study_types(only)) {
            const auto [r, floor] = solve_to_floor(p, o, base, type);
            std::printf("%.0e,%s,\"%s\",%s,%.2e,%.2e,%.2e\n", c, unpreconditioned.c_str(), type.c_str(), iterations(r).c_str(),
                        r.residual, forward_error(p, r.x, reference), floor);
            std::fflush(stdout);
        }
    }
}

void study_solvers(const application_problem& p, spd_options o) {
    std::printf("solver,omega,iterations,seconds,residual\n");
    o.max_iterations = 1000000;
    const auto run = [&](const char* name, spd_method method, double omega) {
        o.method = method;
        o.omega = omega;
        const auto r = solve(p, o);
        std::printf("%s,%.3g,%s,%.4f,%.2e\n", name, omega, iterations(r).c_str(), r.seconds, r.residual);
        std::fflush(stdout);
    };
    run("jacobi", spd_method::jacobi, 1);
    run("gauss-seidel", spd_method::sor, 1);
    for (const double w : {1.5, 1.8, 1.9, 1.95, 1.98, 1.99}) run("sor", spd_method::sor, w);
    run("steepest descent", spd_method::steepest_descent, 1);
    run("cg", spd_method::cg, 1);
}

void study_accumulators(const application_problem& p, const spd_options& o, const std::string& only) {
    std::printf("type,matvec,dot,iterations,residual,floor_residual,seconds\n");
    const int base = baseline_iterations(p, o);
    for (const auto& type : study_types(only))
        for (const char* matvec : {"naive", "fma", "quire"})
            for (const char* dot : {"naive", "fma", "quire"}) {
                if (!has_accumulator(type, matvec) || !has_accumulator(type, dot)) continue;
                const auto [r, floor] = solve_to_floor(p, o, base, type, matvec, dot);
                std::printf("\"%s\",%s,%s,%s,%.2e,%.2e,%.3f\n", type.c_str(), matvec, dot, iterations(r).c_str(), r.residual, floor,
                            r.seconds);
                std::fflush(stdout);
            }
}

// The estimate uses only what is known beforehand: double's iteration count, the
// operations of an iteration and the speed of the arithmetic, measured just now.
// time_ratio compares equal iterations: measured time over the model's.
void study_cost(const std::vector<std::size_t>& grids, const heat_sink_params& s, const spd_options& o, const std::string& only,
                const std::string& matvec, const std::string& dot) {
    std::vector<std::pair<std::string, std::string>> sums{{"naive", "naive"}, {"quire", "naive"}, {"quire", "quire"}};
    if (!matvec.empty() || !dot.empty()) sums = {{matvec.empty() ? "naive" : matvec, dot.empty() ? "naive" : dot}};
    const auto types = only.empty() ? std::vector<std::string>{"posit<40,2>", "cfloat<48,11>", "posit<48,2>", "takum<48>", "posit<56,2>"}
                                    : std::vector{only};
    bool possible = false;
    for (const auto& [a, d] : sums) {
        for (const auto& name : {a, d}) {
            if (name == "fma") throw std::invalid_argument("the cost model has no fused multiply-add");
            if (name != "naive" && name != "quire") throw std::invalid_argument("unknown accumulation: " + name);
        }
        for (const auto& type : types) possible = possible || (has_accumulator(type, a) && has_accumulator(type, d));
    }
    if (!possible) throw std::invalid_argument("this type has no quire");
    std::printf("grid,unknowns,type,matvec,dot,double_iterations,iterations,residual,estimated_seconds,seconds,time_ratio\n");
    for (const std::size_t m : grids) {
        const auto p = heat_sink_2d(m, s);
        const int base = baseline_iterations(p, o);
        auto limited = o;
        limited.max_iterations = 3 * base / 2;
        for (const auto& type : types) {
            const auto rates = with_type(type, []<typename T>() { return calibrate<T, typename exact<T>::type>(); });
            for (const auto& [a, d] : sums) {
                if (!has_accumulator(type, a) || !has_accumulator(type, d)) continue;
                const double each = predict_seconds(krylov_iteration_cost(krylov_method::cg, 0, shape_of(p), o.pc, a == "quire", d == "quire"), rates);
                const auto r = solve(p, limited, type, a, d);
                std::printf("%zu,%zu,\"%s\",%s,%s,%d,%s,%.2e,%.3g,%.3g,%.2f\n", m, p.n(), type.c_str(), a.c_str(), d.c_str(),
                            base, iterations(r).c_str(), r.residual, base * each, r.seconds,
                            r.seconds / (r.iterations * each));
                std::fflush(stdout);
            }
        }
    }
}

// The factor is computed in double, rounded to the storage type, and applied in
// the work type. The megabytes are calculated, for a machine that reads the factor
// in the storage type and all else in the type of the solve, without column
// indices. The emulation itself unpacks the factor to the work type once.
void study_precond(const std::size_t m, const application_problem& p, spd_options o, const std::string& type,
                   const std::string& store, const std::string& work, std::optional<bool> scaled) {
    const std::vector<std::string> stores = !store.empty() ? std::vector{store} : std::vector<std::string>{
        "posit<4,0>", "posit<5,1>", "posit<6,1>", "posit<8,1>", "posit<8,2>", "cfloat<8,4>", "posit<12,2>", "double"};
    const std::vector<std::string> works = !work.empty() ? std::vector{work} : std::vector<std::string>{
        "posit<8,1>", "posit<12,2>", "posit<16,2>", "cfloat<16,5>", "takum<16>", "posit<20,2>", "posit<24,2>",
        "cfloat<24,8>", "takum<24>", "float", "double"};
    for (const auto& name : stores) with_ic0_type(name, []<typename T>() {});   // refuse an unknown name before the first solve
    for (const auto& name : works) with_ic0_type(name, []<typename T>() {});
    std::printf("grid,type,precond,store,work,scaled,iterations,residual,model_megabytes\n");
    const auto row = [&](const char* pc, const std::string& s, const std::string& w, const char* yes, const spd_options& with, int pc_bits) {
        const auto r = solve(p, with, type);
        const double bytes = value_bytes_per_iteration(krylov_method::cg, 0, shape_of(p), with.pc, bits_of(type), pc_bits);
        std::printf("%zu,\"%s\",%s,\"%s\",\"%s\",%s,%s,%.2e,%.2f\n", m, type.c_str(), pc, s.c_str(), w.c_str(), yes, iterations(r).c_str(),
                    r.residual, 1e-6 * bytes * r.iterations);
        std::fflush(stdout);
    };
    o.pc = precond::jacobi;
    row("jacobi", type, type, "", o, bits_of(type));
    o.pc = precond::ic0;
    o.max_iterations = 5 * baseline_iterations(p, o);
    row("ic0", type, type, "", o, bits_of(type));
    for (const bool s : {true, false}) {
        if (scaled && *scaled != s) continue;
        const auto L = factor_ic0(p.A, s);
        for (const auto& a : stores)
            for (const auto& b : works) {
                auto with = o;
                try {
                    with.own_precond = make_ic0(L, a, b);
                } catch (const std::runtime_error&) {   // the factor does not fit one of the types
                    std::printf("%zu,\"%s\",ic0,\"%s\",\"%s\",%s,no,,\n", m, type.c_str(), a.c_str(), b.c_str(), s ? "yes" : "no");
                    continue;
                }
                row("ic0", a, b, s ? "yes" : "no", with, bits_of(a));
            }
    }
}

} // namespace

int main(int argc, char* argv[]) try {
    if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        std::fputs(usage, stdout);
        return 0;
    }
    const options cl(argc, argv);
    heat_sink_params s;
    s.k_die = cl.number("--k-die");
    s.k_interface = cl.number("--k-interface");
    s.k_sink = cl.number("--k-sink");
    s.k_air = cl.number("--k-air");
    s.power = cl.number("--power");
    s.width = cl.number("--width");
    s.fins = static_cast<std::size_t>(cl.count("--fins", 1000));
    const auto m = static_cast<std::size_t>(cl.count("--grid", 2048, "48"));

    spd_options o;
    o.method = spd_method_from(cl.text("--solver"));
    const std::string& pc = cl.text("--precond");
    if (pc == "none") o.pc = precond::none;
    else if (pc == "jacobi") o.pc = precond::jacobi;
    else if (pc == "ic0") o.pc = precond::ic0;
    else throw std::invalid_argument("unknown preconditioner: " + pc);
    o.omega = cl.number("--omega");
    o.rtol = cl.number("--rtol");
    o.max_iterations = cl.count("--max-iterations", 100000000);

    const std::string only = cl.text("--type"), type = cl.text("--type", "double");
    const std::string matvec = cl.text("--matvec", "naive"), dot = cl.text("--dot", "naive");
    const std::string& study = cl.text("--study");
    if (!study.empty() && o.method != spd_method::cg) throw std::invalid_argument("the studies choose the solver: leave out --solver");
    if (study == "order") return study_order(), 0;
    if (study == "contrast") return study_contrast(m, o, only), 0;
    if (study == "cost") {
        const auto grids = cl.text("--grid").empty() ? std::vector<std::size_t>{48, 96, 192} : std::vector{m};
        return study_cost(grids, s, o, only, cl.text("--matvec"), cl.text("--dot")), 0;
    }
    const auto p = heat_sink_2d(m, s);
    if (study == "solvers") return study_solvers(p, o), 0;
    if (study == "accumulators") return study_accumulators(p, o, only), 0;
    const std::string &store = cl.text("--ic0-store"), &work = cl.text("--ic0-work");
    const auto scaled = yes_or_no(cl.text("--ic0-scaled"));
    if (study == "precond") return study_precond(m, p, o, type, store, work, scaled), 0;
    if (!study.empty()) throw std::invalid_argument("unknown study: " + study);

    if (!store.empty() || !work.empty() || scaled) {
        if (o.pc != precond::ic0) throw std::invalid_argument("the --ic0 options need --precond ic0");
        o.own_precond = make_ic0(factor_ic0(p.A, scaled.value_or(true)), store.empty() ? "double" : store, work.empty() ? "double" : work);
    }

    const auto reference = reference_solution(p);
    std::ofstream trace, iterates;
    const auto open = [&](std::ofstream& file, const char* option) {
        if (cl.text(option).empty()) return;
        file.open(cl.text(option));
        if (!file) throw std::runtime_error("cannot write to " + cl.text(option));
    };
    const auto close = [&](std::ofstream& file, const char* option) {
        if (!file.is_open()) return;
        file.close();
        if (!file) throw std::runtime_error("cannot write to " + cl.text(option));
    };
    const auto write_iterate = [&](int k, const std::vector<double>& field) {
        iterates << k;
        for (const double v : field) iterates << ',' << v;
        iterates << '\n';
    };
    const auto one_file_each = [&] {
        const auto &a = cl.text("--trace"), &b = cl.text("--iterates");
        if (std::filesystem::exists(a) && std::filesystem::exists(b) && std::filesystem::equivalent(a, b))
            throw std::invalid_argument("--trace and --iterates need a file each");
    };
    one_file_each();          // before a file that is there is overwritten
    open(trace, "--trace");
    one_file_each();          // a new file has a name only now
    open(iterates, "--iterates");
    if (iterates.is_open()) {
        iterates.precision(17);
        write_iterate(-1, reference);
    }
    if (trace.is_open()) {
        trace << "iteration,solver_residual,true_residual,forward_error,energy_error,peak\n";
    }
    std::vector<double> x(p.n());
    std::vector<long double> xl(p.n());
    const auto r = solve(p, o, type, matvec, dot, [&](int k, const auto& iterate, double believed) {
        if (!trace.is_open() && !iterates.is_open()) return;
        for (std::size_t i = 0; i < p.n(); ++i) xl[i] = x[i] = static_cast<double>(iterate(i));
        if (iterates.is_open()) write_iterate(k, x);
        if (!trace.is_open()) return;
        const double peak = *std::max_element(x.begin(), x.end());
        trace << k << ',' << believed << ',' << relative(norm2(double_residual(p, xl, p.b)), norm2(p.b)) << ','
              << forward_error(p, x, reference) << ',' << energy_error(p, x, reference) << ',' << peak << '\n';
    });
    close(trace, "--trace");
    close(iterates, "--iterates");

    std::size_t hot = 0;
    for (std::size_t i = 0; i < p.n(); ++i)
        if (r.x[i] > r.x[hot]) hot = i;
    std::printf("%zu x %zu cells, %zu unknowns, %zu matrix entries\n", m, m, p.n(), p.A.nnz());
    std::printf("%s in %s, A x %s, dots %s: %s after %d iterations, %.3f s\n", cl.text("--solver").c_str(), type.c_str(),
                matvec.c_str(), dot.c_str(), r.error_code == 0 ? "converged" : "did not converge",
                r.iterations, r.seconds);
    std::printf("relative residual %.2e, error against the reference %.2e\n", r.residual, forward_error(p, r.x, reference));
    std::printf("hottest cell %.4g K above ambient, at x = %.3f, y = %.3f of the width\n", r.x[hot], (hot % m + 0.5) / m,
                (hot / m + 0.5) / m);
    return r.error_code == 0 ? 0 : 3;
} catch (const std::invalid_argument& e) {
    std::fprintf(stderr, "heat_sink_2d: %s\n%s", e.what(), usage);
    return 2;
} catch (const std::exception& e) {
    std::fprintf(stderr, "heat_sink_2d: %s\n", e.what());
    return 1;
}
