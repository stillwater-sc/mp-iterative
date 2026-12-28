#pragma once
// mp-iterative benchmarking -- a scalar that counts the arithmetic done on it.
//
// `counted` behaves as a double and tallies every add/sub, mul, div and sqrt in
// a global op_counts. Run an MTL5 solver on it and the tally is the solver's
// actual operation count, whatever the solver does internally (norms, true
// residual checks, rescaling). cost_model.hpp's closed forms are tested against
// it, so they cannot drift from MTL5 without a test failing.
//
// `counting_accumulator` stands in for a quire: it counts fused products and
// round-outs separately, since an emulated quire has its own rates.
//
// The tally is not atomic: run with MTL5_NUM_THREADS=1.

#include <cmath>
#include <compare>
#include <limits>
#include <type_traits>

namespace sw::mp_iterative::benchmark {

/// Scalar operations, by the classes that cost differently in emulation.
struct op_counts {
    double add = 0;       ///< additions and subtractions
    double mul = 0;       ///< multiplications
    double div = 0;       ///< divisions
    double sqrt = 0;      ///< square roots
    double acc_mac = 0;   ///< products added into a super-accumulator (quire)
    double acc_round = 0; ///< super-accumulators rounded to the value type

    double total() const { return add + mul + div + sqrt + acc_mac + acc_round; }

    op_counts& operator+=(const op_counts& o) {
        add += o.add; mul += o.mul; div += o.div; sqrt += o.sqrt;
        acc_mac += o.acc_mac; acc_round += o.acc_round;
        return *this;
    }
    friend op_counts operator+(op_counts a, const op_counts& b) { return a += b; }
    friend op_counts operator-(op_counts a, const op_counts& b) { return a += (-1.0) * b; }
    friend op_counts operator*(double s, op_counts a) {
        a.add *= s; a.mul *= s; a.div *= s; a.sqrt *= s; a.acc_mac *= s; a.acc_round *= s;
        return a;
    }
};

/// The global tally `counted` writes to.
inline op_counts& tally() { static op_counts t; return t; }

class counted {
public:
    constexpr counted() = default;
    constexpr counted(double v) : v_(v) {}
    constexpr explicit operator double() const { return v_; }

    counted& operator+=(counted o) { ++tally().add; v_ += o.v_; return *this; }
    counted& operator-=(counted o) { ++tally().add; v_ -= o.v_; return *this; }
    counted& operator*=(counted o) { ++tally().mul; v_ *= o.v_; return *this; }
    counted& operator/=(counted o) { ++tally().div; v_ /= o.v_; return *this; }
    constexpr counted operator-() const { return counted(-v_); }

    friend counted operator+(counted a, counted b) { return a += b; }
    friend counted operator-(counted a, counted b) { return a -= b; }
    friend counted operator*(counted a, counted b) { return a *= b; }
    friend counted operator/(counted a, counted b) { return a /= b; }
    friend constexpr bool operator==(counted a, counted b) { return a.v_ == b.v_; }
    friend constexpr auto operator<=>(counted a, counted b) { return a.v_ <=> b.v_; }

    friend counted sqrt(counted a) { ++tally().sqrt; return counted(std::sqrt(a.v_)); }
    friend counted abs(counted a) { return counted(std::abs(a.v_)); }

private:
    double v_ = 0;
};

/// The MTL5 accumulator protocol (mtl::math::adl_accumulator).
struct counting_accumulator { double sum = 0; };
inline void accumulator_clear(counting_accumulator& a) { a.sum = 0; }
inline void accumulator_assign(counting_accumulator& a, const counted& v) { a.sum = double(v); }
inline void accumulator_add_product(counting_accumulator& a, const counted& m, const counted& v) {
    ++tally().acc_mac;
    a.sum += double(m) * double(v);
}
template <typename R>
R accumulator_value(const counting_accumulator& a, std::type_identity<R>) {
    ++tally().acc_round;
    return R(a.sum);
}

} // namespace sw::mp_iterative::benchmark

template <>
struct std::numeric_limits<sw::mp_iterative::benchmark::counted> : std::numeric_limits<double> {
    using counted = sw::mp_iterative::benchmark::counted;
    static constexpr counted min() noexcept { return std::numeric_limits<double>::min(); }
    static constexpr counted max() noexcept { return std::numeric_limits<double>::max(); }
    static constexpr counted lowest() noexcept { return std::numeric_limits<double>::lowest(); }
    static constexpr counted epsilon() noexcept { return std::numeric_limits<double>::epsilon(); }
    static constexpr counted infinity() noexcept { return std::numeric_limits<double>::infinity(); }
    static constexpr counted quiet_NaN() noexcept { return std::numeric_limits<double>::quiet_NaN(); }
    static constexpr counted denorm_min() noexcept { return std::numeric_limits<double>::denorm_min(); }
};
