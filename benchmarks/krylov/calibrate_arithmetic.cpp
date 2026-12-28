// calibrate_arithmetic: nanoseconds per operation of each number type here.
//
//   calibrate_arithmetic [type]     CSV on stdout; type defaults to all
//                                   (a type without a quire has 0 in its columns)
//
// Each operation runs over an array of values spread around 1, as solver
// vectors are, five times; the fastest run counts. Additions in a solver come
// paired with a multiplication, as sum += a * b (each waiting for the last) or
// y += alpha * x, so `add` is the mean time of those two loops less `mul`. The results are the
// arithmetic_rates of cost_model.hpp. Run it on an otherwise idle machine.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <string>
#include <type_traits>
#include <vector>

#include <mtl/math/accumulator_traits.hpp>
#include <sw/mp_iterative/benchmark/cost_model.hpp>

#include "number_types.hpp"

namespace {

using namespace sw::mp_iterative::benchmark;

constexpr std::size_t N = 2048;

/// ns per element of `body`, which works through N elements.
template <typename F>
double measure(F body) {
    using clock = std::chrono::steady_clock;
    double best = 1e30;
    std::size_t repeats = 1;
    for (int run = 0; run < 5;) {
        const auto t0 = clock::now();
        for (std::size_t r = 0; r < repeats; ++r) body();
        const double ns = std::chrono::duration<double, std::nano>(clock::now() - t0).count();
        if (ns < 5e6) { repeats *= 4; continue; }   // too short to time
        best = std::min(best, ns / static_cast<double>(repeats * N));
        ++run;
    }
    return best;
}

/// Makes the compiler treat all of v as read, and memory as changed, so that no
/// result is dropped and no loop is reused by the next repetition.
template <typename T>
void keep(std::vector<T>& v) {
#if defined(__GNUC__) || defined(__clang__)
    __asm__ volatile("" : : "g"(v.data()) : "memory");
#else
    static T* volatile sink;
    sink = v.data();
    std::atomic_signal_fence(std::memory_order_seq_cst);
#endif
}

template <typename T, typename Quire>
arithmetic_rates calibrate() {
    using std::sqrt;
    std::vector<T> a(N), b(N), c(N);
    for (std::size_t i = 0; i < N; ++i) {
        a[i] = T(std::exp2(6 * std::sin(1.0 + static_cast<double>(i * i % 1009))) * (i % 3 ? 1 : -1));
        b[i] = T(std::exp2(6 * std::cos(2.0 + static_cast<double>(i * i % 1013))));
    }
    arithmetic_rates r;
    r.mul  = measure([&] { for (std::size_t i = 0; i < N; ++i) c[i] = a[i] * b[i]; keep(c); });
    const double dot = measure([&] {
        T sum(0);
        for (std::size_t i = 0; i < N; ++i) sum += a[i] * b[i];
        c[N / 2] = sum;
        keep(c);
    });
    const T alpha(0.7);
    const double axpy = measure([&] { for (std::size_t i = 0; i < N; ++i) c[i] = b[i] + alpha * a[i]; keep(c); });
    r.add  = std::max(0.0, (dot + axpy) / 2 - r.mul);
    r.div  = measure([&] { for (std::size_t i = 0; i < N; ++i) c[i] = a[i] / b[i]; keep(c); });
    r.sqrt = measure([&] { for (std::size_t i = 0; i < N; ++i) c[i] = sqrt(b[i]); keep(c); });
    if constexpr (!std::is_void_v<Quire>) {
    using AT = mtl::math::accumulator_traits<Quire, T>;
    r.acc_mac = measure([&] {
        Quire q;
        AT::clear(q);
        for (std::size_t i = 0; i < N; ++i) AT::add_product(q, a[i], b[i]);
        c[N / 2] = AT::template value<T>(q);
        keep(c);
    });
    // Clear, one product and a round-out, less the product.
    const double short_sum = measure([&] {
        Quire q;
        for (std::size_t i = 0; i < N; ++i) {
            AT::clear(q);
            AT::add_product(q, a[i], b[i]);
            c[i] = AT::template value<T>(q);
        }
        keep(c);
    });
    r.acc_round = std::max(0.0, short_sum - r.acc_mac);
    }
    return r;
}

} // namespace

int main(int argc, char* argv[]) try {
    std::printf("type,bits,add_ns,mul_ns,div_ns,sqrt_ns,quire_mac_ns,quire_round_ns\n");
    for_each_number_type(argc > 1 ? argv[1] : "all", []<typename T, typename Quire>(const std::string& name, int bits) {
        const auto r = calibrate<T, Quire>();
        std::printf("\"%s\",%d,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f\n", name.c_str(), bits, r.add, r.mul, r.div, r.sqrt, r.acc_mac, r.acc_round);
        std::fflush(stdout);
    });
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "calibrate_arithmetic: %s\n", e.what());
    return 1;
}
