// calibrate_arithmetic: nanoseconds per operation of each number type here.
//
//   calibrate_arithmetic [type]     CSV on stdout; type defaults to all
//                                   (a type without a quire has 0 in its columns)
//
// The results are the arithmetic_rates of cost_model.hpp, measured by
// calibration.hpp. Run it on an otherwise idle machine.
#include <cstdio>
#include <exception>
#include <string>

#include <sw/mp_iterative/benchmark/calibration.hpp>

#include "number_types.hpp"

namespace {

using namespace sw::mp_iterative::benchmark;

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
