#include "nqueens.h"

#include <utility>

namespace {

    class HoledSearch {
    public:
        explicit HoledSearch(int n)
        : n_(n),
        full_((1u << n) - 1),
        allowed_(n, full_),
        positions_(n, 0) {}

        std::vector<unsigned>& allowed() {
            return allowed_;
        }

        void search(int row, unsigned used, unsigned down, unsigned up) {
            unsigned available = allowed_[row] & full_ & ~(used | down | up);

            // Last row: at most one column remains unused.
            if (row == n_ - 1) {
                if (available != 0) {
                    positions_[row] = available;
                    save();
                }
                return;
            }

            // Check the last two rows directly.
            if (row == n_ - 2) {
                while (available != 0) {
                    const unsigned bit = available & (0u - available);
                    available &= available - 1;

                    const unsigned last = allowed_[row + 1] & full_ &
                    ~(used | bit | ((down | bit) << 1) | ((up | bit) >> 1));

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

                // Holes do not stop diagonal attacks.
                search(
                    row + 1,
                    used | bit,
                    (down | bit) << 1,
                       (up | bit) >> 1);
            }
        }

        std::vector<std::vector<int>> take() {
            return std::move(solutions_);
        }

    private:
        int n_;
        unsigned full_;
        std::vector<unsigned> allowed_;
        std::vector<unsigned> positions_;
        std::vector<std::vector<int>> solutions_;

        // Convert positions to column numbers only for complete solutions.
        void save() {
            std::vector<int> columns(n_);

            for (int row = 0; row < n_; ++row) {
                int column = 0;
                for (unsigned bit = positions_[row]; bit > 1; bit >>= 1) {
                    ++column;
                }
                columns[row] = column;
            }

            solutions_.push_back(std::move(columns));
        }
    };

}  // namespace

std::vector<std::vector<int>> solveHoles(
    int n, const std::vector<std::string>& grid) {
    if (n < 1 || n > 12 || static_cast<int>(grid.size()) != n) {
        return {};
    }

    HoledSearch search(n);

    for (int row = 0; row < n; ++row) {
        if (static_cast<int>(grid[row].size()) != n) {
            return {};
        }

        unsigned holes = 0;

        for (int column = 0; column < n; ++column) {
            if (grid[row][column] == 'H') {
                holes |= 1u << column;
            } else if (grid[row][column] != '.') {
                return {};
            }
        }

        search.allowed()[row] &= ~holes;

        // A row without a free cell makes a complete solution impossible.
        if (search.allowed()[row] == 0) {
            return {};
        }
    }

    search.search(0, 0, 0, 0);
    return search.take();
    }
