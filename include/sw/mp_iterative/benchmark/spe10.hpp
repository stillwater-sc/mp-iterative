#pragma once
// mp-iterative benchmarking -- the rock of SPE10 model 2.
//
// The second model of the tenth SPE comparative solution project (Christie and
// Blunt, SPE 66599, 2001): 60 x 220 x 85 cells of 20 x 10 x 2 feet. Layers 1 to
// 35 are a near-shore sand, 36 to 85 river channels. scripts/fetch_spe10.sh
// fetches the data, which is not in this repository.

#include <cstddef>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <sw/mp_iterative/benchmark/application_problems.hpp>

namespace sw::mp_iterative::benchmark {

/// Layers first to last, counted from 1 at the top, of a file of permeabilities
/// like spe_perm.dat: Kx of all cells, x fastest and z downwards, then Ky, then
/// Kz, in mD. Sizes are in metres. Throws std::runtime_error when the file is
/// not that, or when Kx and Ky differ.
inline rock read_spe10(const std::string& file, std::size_t first, std::size_t last, std::array<std::size_t, 3> cells = {60, 220, 85}) {
    if (first < 1 || last < first || last > cells[2]) throw std::invalid_argument("spe10: layers are 1 to " + std::to_string(cells[2]));
    std::ifstream in(file);
    if (!in) throw std::runtime_error("cannot read " + file + "; scripts/fetch_spe10.sh fetches it");
    const std::size_t layer = cells[0] * cells[1], all = layer * cells[2];
    rock r{.cells = {cells[0], cells[1], last - first + 1}, .size = {6.096, 3.048, 0.6096}};
    std::vector<double> ky;
    for (auto* part : {&r.k, &ky, &r.k_vertical})
        for (std::size_t i = 0; i < all; ++i) {
            double v;
            if (!(in >> v)) throw std::runtime_error(file + ": too few numbers for the permeabilities of SPE10");
            if (i / layer + 1 >= first && i / layer + 1 <= last) part->push_back(v);
        }
    if (r.k != ky) throw std::runtime_error(file + ": Kx and Ky differ");
    return r;
}

/// The wells of a cell block of that size: Peaceman's formula with a radius of 0.1 m.
inline five_spot spe10_wells(const rock& r) {
    const double equivalent = 0.14 * std::hypot(r.size[0], r.size[1]);
    return {.well = 2 * pi / std::log(equivalent / 0.1)};
}

} // namespace sw::mp_iterative::benchmark
