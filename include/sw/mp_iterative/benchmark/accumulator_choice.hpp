#pragma once
// mp-iterative benchmarking -- how sums of products are formed, by name.
//
// naive: each product and sum rounds. fma: one rounding per term. quire: exact,
// rounded once at the end. Include Universal's types before use.

#include <stdexcept>
#include <string>
#include <type_traits>

#include <mtl/math/accumulator_traits.hpp>
#include <sw/mp_iterative/accumulator_strategies.hpp>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/takum/takum.hpp>

namespace sw::mp_iterative::benchmark {

/// Universal's exact accumulator for the types that have one here.
template <typename T>
struct exact_accumulator { using type = quire_of_t<T>; };
template <unsigned nbits, unsigned es, typename bt, bool sub, bool max, bool sat>
struct exact_accumulator<sw::universal::cfloat<nbits, es, bt, sub, max, sat>> {
    using type = sw::universal::quire<sw::universal::cfloat<nbits, es, bt, sub, max, sat>>;
};
#if __has_include(<universal/number/takum/fdp.hpp>)   // Universal before 2026-12-29 has no quire for it
/// Of the linear takum only: most products of logarithmic ones are irrational.
template <unsigned nbits, unsigned rbits, typename bt>
struct exact_accumulator<sw::universal::takum<nbits, rbits, bt>> {
    using type = sw::universal::quire<sw::universal::takum<nbits, rbits, bt>>;
};
#endif

/// Calls f.template operator()<Accumulator>() for the strategy called `name`.
template <typename T, typename F>
auto with_accumulator(const std::string& name, F f) {
    if (name == "naive") return f.template operator()<void>();
    if (name == "fma") {
        if constexpr (has_fused_multiply_add<T>) return f.template operator()<mtl::math::fma_accumulator<T>>();
        else throw std::invalid_argument("this type has no fused multiply-add");
    }
    if (name == "quire") {
        if constexpr (!std::is_void_v<typename exact_accumulator<T>::type>) return f.template operator()<typename exact_accumulator<T>::type>();
        else throw std::invalid_argument("this type has no quire");
    }
    throw std::invalid_argument("unknown accumulation: " + name);
}

/// Whether with_accumulator<T> knows `name`.
template <typename T>
bool accumulator_exists(const std::string& name) {
    if (name == "fma") return bool(has_fused_multiply_add<T>);
    return name == "naive" || (name == "quire" && !std::is_void_v<typename exact_accumulator<T>::type>);
}

} // namespace sw::mp_iterative::benchmark
