// Exact upper bound for the four-projection crossing problem on a 7-by-7 grid.
// Compile with c++ -std=c++20 -O3 math/check_seven.cpp -o /tmp/check_seven
// and run /tmp/check_seven. All bit operations stay within 49 pixels.
// See check_six.py for proofs of the projection-basis and planar barrier lemmas.

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

using Mask = std::uint64_t;
constexpr int side = 7;
constexpr int cells = side * side;
constexpr int target = 5;
constexpr Mask whole = (Mask{1} << cells) - 1;
constexpr Mask top = (Mask{1} << side) - 1;
constexpr Mask bottom = top << (cells - side);

Mask bit(int i) { return Mask{1} << i; }

using Columns = std::array<Mask, side>;

struct Geometry {
    Columns columns{};
    std::vector<Mask> lines;

    Geometry() {
        std::array<Mask, side> rows{};
        std::array<Mask, 2 * side - 1> rising{}, falling{};
        for (int y = 0; y < side; ++y) {
            for (int x = 0; x < side; ++x) {
                Mask pixel = bit(side * y + x);
                rows[y] |= pixel;
                columns[x] |= pixel;
                rising[x - y + side - 1] |= pixel;
                falling[x + y] |= pixel;
            }
        }
        for (Mask line : rows) lines.push_back(line);
        for (Mask line : columns) lines.push_back(line);
        for (Mask line : rising) lines.push_back(line);
        for (Mask line : falling) lines.push_back(line);
    }

    Mask spread(Mask reached) const {
        Mask across = reached | ((reached & ~columns.front()) >> 1)
                              | ((reached & ~columns.back()) << 1);
        return whole & (across | (across >> side) | (across << side));
    }

    // Minimum number of open pixels on any eight-neighbor top-bottom path.
    // At each cost, flood through all closed pixels reachable for free. The
    // next cost layer may step on one more open pixel, or enter any top pixel.
    int route_count(Mask open) const {
        Mask reached = top & ~open;
        for (int cost = 0; cost <= side; ++cost) {
            while (true) {
                Mask expanded = reached | (spread(reached) & ~open);
                if (expanded == reached) break;
                reached = expanded;
            }
            if (reached & bottom) return cost;
            reached |= top | (spread(reached) & open);
        }
        throw std::logic_error("A straight column must give a finite cut");
    }
};

void extend_barrier(const Geometry& grid, int last, Mask path, Mask forbidden,
                    std::vector<Mask>& walls) {
    if (last / side == side - 1) {
        walls.push_back(path);
        return;
    }
    Mask adjacent = grid.spread(bit(last)) & ~bit(last);
    Mask options = adjacent & ~forbidden;
    while (options) {
        Mask next = options & -options;
        options ^= next;
        // A later visit beside 'last' would introduce a removable chord.
        extend_barrier(grid, std::countr_zero(next), path | next,
                       forbidden | adjacent | next, walls);
    }
}

int binary_rank(const std::vector<Mask>& lines) {
    std::array<Mask, cells> basis{};
    int rank = 0;
    for (Mask row : lines) {
        while (row) {
            int pivot = std::bit_width(row) - 1;
            if (!basis[pivot]) {
                basis[pivot] = row;
                ++rank;
                break;
            }
            row ^= basis[pivot];
        }
    }
    return rank;
}

struct Atom {
    std::array<int, 8> positions;
    int pivot;
};
constexpr std::array<int, 8> signs{1, 1, 1, 1, -1, -1, -1, -1};

std::vector<Atom> make_atoms(const Geometry& grid) {
    const std::array<int, 8> x_offset{1, 3, 0, 2, 2, 0, 3, 1};
    const std::array<int, 8> y_offset{0, 1, 2, 3, 0, 1, 2, 3};
    std::vector<Atom> atoms;
    for (int y = 0; y < side - 3; ++y) {
        for (int x = 0; x < side - 3; ++x) {
            Atom atom{};
            for (int j = 0; j < 8; ++j)
                atom.positions[j] = (y + y_offset[j]) * side + x + x_offset[j];
            atom.pivot = atom.positions[0]; // coefficient +1
            if (*std::min_element(atom.positions.begin(), atom.positions.end()) != atom.pivot ||
                (!atoms.empty() && atom.pivot <= atoms.back().pivot))
                throw std::logic_error("Invalid triangular basis");
            for (Mask line : grid.lines) {
                int sum = 0;
                for (int j = 0; j < 8; ++j)
                    if (line & bit(atom.positions[j])) sum += signs[j];
                if (sum) throw std::logic_error("Invalid zero-sum atom");
            }
            atoms.push_back(atom);
        }
    }
    // Independence above plus a full-rank minor mod 2 proves a basis over Q.
    if (binary_rank(grid.lines) + static_cast<int>(atoms.size()) != cells)
        throw std::logic_error("Incomplete projection basis");
    return atoms;
}

struct Difference { Mask plus, minus; };

void extend_difference(const Geometry& grid, const std::vector<Atom>& atoms,
                       std::size_t index, std::array<int, cells>& delta,
                       std::vector<Difference>& eligible) {
    if (index == atoms.size()) {
        Mask plus = 0, minus = 0;
        for (int i = 0; i < cells; ++i) {
            if (delta[i] == 1) plus |= bit(i);
            if (delta[i] == -1) minus |= bit(i);
        }
        if (!plus) return;
        // A and B have the same number of open pixels in each column. Every
        // route needs its own open pixel in each column, and plus is closed in B.
        for (Mask column : grid.columns)
            if (std::popcount(plus & column) > side - target) return;
        eligible.push_back({plus, minus});
        return;
    }
    const Atom& atom = atoms[index];
    int end = index + 1 < atoms.size() ? atoms[index + 1].pivot : cells;
    for (int value = -1; value <= 1; ++value) {
        int coefficient = value - delta[atom.pivot];
        for (int j = 0; j < 8; ++j)
            delta[atom.positions[j]] += coefficient * signs[j];
        bool valid = true;
        // Later atoms are zero on these entries, so all are now final.
        for (int i = atom.pivot + 1; i < end; ++i)
            if (delta[i] < -1 || delta[i] > 1) valid = false;
        if (valid) extend_difference(grid, atoms, index + 1, delta, eligible);
        for (int j = 0; j < 8; ++j)
            delta[atom.positions[j]] -= coefficient * signs[j];
    }
}

Mask open_pixels(const std::array<std::string_view, side>& rows) {
    Mask result = 0;
    for (int y = 0; y < side; ++y) {
        if (rows[y].size() != side) throw std::logic_error("Invalid witness width");
        for (int x = 0; x < side; ++x) {
            if (rows[y][x] == '#') result |= bit(side * y + x);
            else if (rows[y][x] != '.') throw std::logic_error("Invalid witness pixel");
        }
    }
    return result;
}

int main() {
    Geometry grid;
    Mask open_witness = open_pixels({"#####.#", "##..###", ".######", "##...##",
                                     "######.", "###..##", "#.#####"});
    Mask blocked_witness = open_pixels({"##.####", "##.###.", "###.###", "#.#.#.#",
                                        "###.###", ".###.##", "####.##"});
    for (Mask line : grid.lines)
        if (std::popcount(open_witness & line) != std::popcount(blocked_witness & line))
            throw std::logic_error("Witness scan mismatch");
    if (grid.route_count(open_witness) != 4 || grid.route_count(blocked_witness) != 0)
        throw std::logic_error("Witness route count mismatch");

    auto atoms = make_atoms(grid);
    std::array<int, cells> delta{};
    std::vector<Difference> differences;
    extend_difference(grid, atoms, 0, delta, differences);

    std::vector<Mask> walls;
    for (int start = 0; start < side; ++start)
        extend_barrier(grid, start, bit(start), top, walls);

    std::uint64_t examined = 0;
    for (auto [plus, minus] : differences) {
        for (Mask wall : walls) {
            // B's barrier cannot include its forced-open pixels. The pixels
            // opened on this very barrier already bound the route count in A.
            if ((wall & minus) || std::popcount(wall & plus) < target) continue;
            Mask open = whole & ~(minus | (wall & ~plus));
            bool enough_per_column = true;
            for (Mask column : grid.columns)
                if (std::popcount(open & column) < target) enough_per_column = false;
            if (!enough_per_column) continue;
            ++examined;
            if (grid.route_count(open) >= target)
                throw std::logic_error("Found a five-route counterexample to the upper bound");
        }
    }
    std::cout << "n=7 witness_paths=4,0 eligible_oriented_differences=" << differences.size()
              << " barriers=" << walls.size() << " candidate_pairs=" << examined
              << " max_hidden_paths=4\n";
}
