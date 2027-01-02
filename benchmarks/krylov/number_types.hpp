#pragma once
// The arithmetics the Krylov benchmarks sweep: IEEE types and IEEE-style floats,
// the tapered formats (posit, bounded posit, takum), and the logarithmic ones
// (lns, logarithmic takum).
//
// lns<n, r> keeps the base-2 logarithm in fixed point with r fraction bits. The
// layouts here have the range of float (up to 40 bits) or double (48), like the
// cfloat of that width. Universal's 56- and 64-bit lns add takes microseconds, so
// they are left out.

#include <stdexcept>
#include <string>

#include <universal/number/bposit/bposit.hpp>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/quire/quire.hpp>
#include <universal/number/takum/takum.hpp>
#include <universal/number/takum/takum_log.hpp>

#include <sw/mp_iterative/benchmark/accumulator_choice.hpp>

namespace sw::mp_iterative::benchmark {

/// Calls f.template operator()<T, Quire>(name, bits) for each type whose name
/// is `filter`, or for all when it is "all"; throws std::invalid_argument when
/// there is none. Quire is the exact accumulator, or void: most products of lns and of
/// logarithmic takums are not binary fractions, so not exact in one.
template <typename F>
void for_each_number_type(const std::string& filter, F f) {
    using namespace sw::universal;
    bool found = filter == "all";
    const auto with = [&]<typename T, typename Quire>(const std::string& name, int bits) {
        if (filter != "all" && filter != name) return;
        found = true;
        f.template operator()<T, Quire>(name, bits);
    };
    const auto one = [&]<typename T>(const std::string& name, int bits) { with.template operator()<T, quire<T>>(name, bits); };
    const auto found_quire = [&]<typename T>(const std::string& name, int bits) { with.template operator()<T, typename exact_accumulator<T>::type>(name, bits); };
    const auto naive = [&]<typename T>(const std::string& name, int bits) { with.template operator()<T, void>(name, bits); };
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
    one.template operator()<bposit<24, 6, 5>>("bposit<24,6,5>", 24);
    one.template operator()<bposit<32, 6, 5>>("bposit<32,6,5>", 32);
    one.template operator()<bposit<40, 6, 5>>("bposit<40,6,5>", 40);
    one.template operator()<bposit<48, 6, 5>>("bposit<48,6,5>", 48);
    one.template operator()<bposit<56, 6, 5>>("bposit<56,6,5>", 56);
    one.template operator()<bposit<64, 6, 5>>("bposit<64,6,5>", 64);
    found_quire.template operator()<takum<24>>("takum<24>", 24);
    found_quire.template operator()<takum<32>>("takum<32>", 32);
    found_quire.template operator()<takum<40>>("takum<40>", 40);
    found_quire.template operator()<takum<48>>("takum<48>", 48);
    found_quire.template operator()<takum<56>>("takum<56>", 56);
    found_quire.template operator()<takum<64>>("takum<64>", 64);
    naive.template operator()<lns<24, 15, std::uint32_t>>("lns<24,15>", 24);
    naive.template operator()<lns<32, 23, std::uint32_t>>("lns<32,23>", 32);
    naive.template operator()<lns<40, 31, std::uint32_t>>("lns<40,31>", 40);
    naive.template operator()<lns<48, 36, std::uint32_t>>("lns<48,36>", 48);
    naive.template operator()<takum_log<32>>("takum_log<32>", 32);
    naive.template operator()<takum_log<40>>("takum_log<40>", 40);
    naive.template operator()<takum_log<48>>("takum_log<48>", 48);
    if (!found) throw std::invalid_argument("unknown number type: " + filter);
}

} // namespace sw::mp_iterative::benchmark
