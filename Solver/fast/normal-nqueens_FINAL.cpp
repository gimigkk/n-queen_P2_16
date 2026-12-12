#include "nqueens.h"

#include <algorithm>
#include <array>
#include <utility>

namespace {

    // N specializes arithmetic only. All placements are searched at runtime.
    template <int N>
    class NormalSearch {
    public:
        std::vector<std::vector<int>> run() {
            for (int first = 0; first < (N + 1) / 2; ++first) {
                first_ = first;
                cornerLimit_ = 0;
                interior_ = ((1u << (N - first)) - 1) & ~((1u << first) - 1);

                const unsigned bit = 1u << first;
                positions_[0] = bit;
                search(1, bit, bit << 1, bit >> 1);
            }
            return std::move(solutions_);
        }

    private:
        unsigned full_ = (1u << N) - 1;
        int first_ = 0;
        int cornerLimit_ = 0;
        unsigned interior_ = 0;
        std::array<unsigned, 12> positions_{};
        std::vector<std::vector<int>> solutions_;

        // Decode one set bit without a loop or lookup table.
        static int columnOf(unsigned bit) {
            return int((bit & 0xaaaaU) != 0) |
            (int((bit & 0xccccU) != 0) << 1) |
            (int((bit & 0xf0f0U) != 0) << 2) |
            (int((bit & 0xff00U) != 0) << 3);
        }

        void save() {
            std::array<std::array<int, 12>, 8> transforms{};

            for (int row = 0; row < N; ++row) {
                const int column = columnOf(positions_[row]);
                transforms[0][row] = column;
                transforms[1][column] = N - 1 - row;
                transforms[2][N - 1 - row] = N - 1 - column;
                transforms[3][N - 1 - column] = row;
            }

            for (int rotation = 0; rotation < 4; ++rotation) {
                for (int row = 0; row < N; ++row) {
                    transforms[rotation + 4][row] =
                    N - 1 - transforms[rotation][row];
                }
            }

            // Only the smallest representative emits its symmetric solutions.
            for (int index = 1; index < 8; ++index) {
                if (std::lexicographical_compare(
                    transforms[index].begin(), transforms[index].begin() + N,
                                                 transforms[0].begin(), transforms[0].begin() + N)) {
                    return;
                                                 }
            }

            for (int index = 0; index < 8; ++index) {
                bool duplicate = false;
                for (int previous = 0; previous < index; ++previous) {
                    if (transforms[index] == transforms[previous]) {
                        duplicate = true;
                    }
                }
                if (!duplicate) {
                    solutions_.emplace_back(
                        transforms[index].begin(), transforms[index].begin() + N);
                }
            }
        }

        void search(int row, unsigned columns, unsigned down, unsigned up) {
            unsigned available = full_ & ~(columns | down | up);

            // For a corner queen, prefer the smaller transposed representative.
            if (first_ == 0 && row < cornerLimit_) {
                available &= ~2u;
            }

            // The first queen has minimum edge-to-corner distance.
            if (row < first_ || row >= N - first_) {
                available &= ~(1u | (1u << (N - 1)));
            }

            // Two rows remain. The last row has at most one unused column.
            if (row == N - 2) {
                while (available != 0) {
                    const unsigned bit = available & (0u - available);
                    available &= available - 1;

                    const unsigned last = interior_ &
                    ~(columns | bit | ((down | bit) << 1) | ((up | bit) >> 1));

                    if (last != 0) {
                        positions_[row] = bit;
                        positions_[row + 1] = last;
                        save();
                    }
                }
                return;
            }

            while (available != 0) {
                const unsigned bit = available & (0u - available);
                available &= available - 1;
                positions_[row] = bit;

                if (first_ == 0 && row == 1) {
                    cornerLimit_ = columnOf(bit);
                }

                search(row + 1, columns | bit,
                       (down | bit) << 1, (up | bit) >> 1);
            }
        }
    };

}  // namespace

std::vector<std::vector<int>> solveNQueens(int n) {
    switch (n) {
        case 4: return NormalSearch<4>().run();
        case 5: return NormalSearch<5>().run();
        case 6: return NormalSearch<6>().run();
        case 7: return NormalSearch<7>().run();
        case 8: return NormalSearch<8>().run();
        case 9: return NormalSearch<9>().run();
        case 10: return NormalSearch<10>().run();
        case 11: return NormalSearch<11>().run();
        case 12: return NormalSearch<12>().run();
        default: return {};
    }
}
