#pragma once
// The arithmetics the Krylov benchmarks sweep: IEEE types, 40- and 48-bit
// posits, and the IEEE-style floats of the same width they have to beat.

#include <string>

#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/quire/quire.hpp>

namespace sw::mp_iterative::benchmark {

/// Calls f.template operator()<T, Quire>(name, bits) for each type whose name
/// is `filter`, or for all when it is "all". Quire is the exact accumulator.
template <typename F>
void for_each_number_type(const std::string& filter, F f) {
    using namespace sw::universal;
    const auto one = [&]<typename T>(const std::string& name, int bits) {
        if (filter == "all" || filter == name) f.template operator()<T, quire<T>>(name, bits);
    };
    one.template operator()<double>("double", 64);
    one.template operator()<float>("float", 32);
    one.template operator()<cfloat<40, 8, std::uint32_t, true>>("cfloat<40,8>", 40);
    one.template operator()<cfloat<48, 11, std::uint32_t, true>>("cfloat<48,11>", 48);
    one.template operator()<posit<24, 2>>("posit<24,2>", 24);
    one.template operator()<posit<32, 2>>("posit<32,2>", 32);
    one.template operator()<posit<40, 2>>("posit<40,2>", 40);
    one.template operator()<posit<48, 2>>("posit<48,2>", 48);
    one.template operator()<posit<56, 2>>("posit<56,2>", 56);
    one.template operator()<posit<64, 2>>("posit<64,2>", 64);
}

} // namespace sw::mp_iterative::benchmark
