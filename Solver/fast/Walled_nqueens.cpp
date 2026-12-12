#include "nqueens.h"

#include <cmath>
#include <string>
#include <utility>

namespace {

    class PlainSearch {
    public:
        explicit PlainSearch(int n) : n_(n), full_((1u << n) - 1) {
            static const std::size_t counts[13] = {
                0, 1, 0, 0, 2, 10, 4, 40, 92, 352, 724, 2680, 14200};
            boards_.reserve(counts[n]);
        }

        void search(int row, unsigned columns, unsigned down, unsigned up) {
            unsigned available = full_ & ~(columns | down | up);

            if (row == n_ - 1) {
                if (available != 0) {
                    positions_[row] = available;
                    save();
                }
                return;
            }

            while (available != 0) {
                const unsigned bit = available & (0u - available);
                available &= available - 1;
                positions_[row] = bit;
                search(row + 1, columns | bit, ((down | bit) << 1) & full_, (up | bit) >> 1);
            }
        }

        std::vector<std::vector<std::pair<int, int>>> take() {
            return std::move(boards_);
        }

    private:
        int n_;
        unsigned full_;
        unsigned positions_[12] = {};
        std::vector<std::vector<std::pair<int, int>>> boards_;

        void save() {
            std::vector<std::pair<int, int>> board(n_);
            for (int row = 0; row < n_; ++row) {
                board[row] = {row, __builtin_ctz(positions_[row])};
            }
            boards_.push_back(std::move(board));
        }
    };

    class WalledSearch {
    public:
        WalledSearch(int n, const std::vector<std::string>& grid)
        : n_(n), full_((1u << n) - 1) {
            first_[0] = 0;
            for (int row = 0; row < n; ++row) {
                unsigned run = 0;
                int count = first_[row];
                for (int column = 0; column < n; ++column) {
                    if (grid[row][column] == 'W') {
                        if (run != 0) {
                            runs_[count++] = run;
                            run = 0;
                        }
                    } else {
                        free_[row] |= 1u << column;
                        run |= 1u << column;
                    }
                }
                if (run != 0) {
                    runs_[count++] = run;
                }
                first_[row + 1] = count;
            }
            for (int row = n - 1; row >= 0; --row) {
                suffix_[row] = suffix_[row + 1] + (first_[row + 1] - first_[row]);
            }
            seedBound(grid);
        }

        void run() {
            search(0, 0, 0, 0, 0);
        }

        std::vector<std::vector<std::pair<int, int>>> take() {
            std::vector<unsigned long long>().swap(table_);
            std::vector<std::vector<std::pair<int, int>>> boards;
            boards.reserve(nBoards_);
            const unsigned char* at = pool_.data();
            for (std::size_t b = 0; b < nBoards_; ++b, at += poolQ_) {
                std::vector<std::pair<int, int>> board(poolQ_);
                for (int i = 0; i < poolQ_; ++i) {
                    board[i] = {at[i] / n_, at[i] % n_};
                }
                boards.push_back(std::move(board));
            }
            return boards;
        }

    private:
        static constexpr unsigned long long kUsed = 1ULL << 63;
        static constexpr unsigned long long kKey = 0xFFFFFFFFFFULL;
        static constexpr std::size_t kMaxTable = 1u << 14;
        static constexpr long long kWarmup = 30000;

        int n_;
        unsigned full_;
        int best_ = 0;
        long long hits_ = 0;
        long long nodes_ = 0;
        std::size_t stored_ = 0;
        int shift_ = 0;
        unsigned free_[12] = {};
        unsigned runs_[72] = {};
        int first_[13] = {};
        int suffix_[14] = {};
        int left_[12][8] = {};
        struct Bits { unsigned long long w[3]; };
        Bits attack_[144] = {};
        std::vector<unsigned long long> table_;
        unsigned char placed_[144] = {};
        int depth_ = 0;
        int poolQ_ = 0;
        std::size_t nBoards_ = 0;
        std::vector<unsigned char> pool_;  // kandidat optimum: tiap papan = poolQ_ byte (indeks sel)


        static int popBits(const Bits& b) {
            return __builtin_popcountll(b.w[0]) + __builtin_popcountll(b.w[1]) +
                   __builtin_popcountll(b.w[2]);
        }

        // Batas bawah awal: greedy "min-conflict" dengan tie-break acak (deterministik).
        void seedBound(const std::vector<std::string>& grid) {
            const int n = n_;
            const int cells = n * n;
            Bits freeCells = {{0, 0, 0}};
            for (int a = 0; a < cells; ++a) {
                const int ar = a / n, ac = a % n;
                if (grid[ar][ac] == 'W') continue;
                freeCells.w[a >> 6] |= 1ULL << (a & 63);
                for (int dr = -1; dr <= 1; ++dr) {
                    for (int dc = -1; dc <= 1; ++dc) {
                        if (dr == 0 && dc == 0) continue;
                        int r = ar + dr, c = ac + dc;
                        while (r >= 0 && r < n && c >= 0 && c < n && grid[r][c] != 'W') {
                            const int b = r * n + c;
                            attack_[a].w[b >> 6] |= 1ULL << (b & 63);
                            r += dr; c += dc;
                        }
                    }
                }
            }
            unsigned long long rng = 0x9E3779B97F4A7C15ULL;
            int bestFound = 0;
            const int trials = n >= 9 ? 4 : 0;
            for (int t = 0; t < trials; ++t) {
                Bits avail = freeCells;
                int placed = 0;
                for (;;) {
                    int pick = -1, pickScore = 1 << 30;
                    for (int wi = 0; wi < 3; ++wi) {
                        unsigned long long m = avail.w[wi];
                        while (m != 0) {
                            const int cell = (wi << 6) + __builtin_ctzll(m);
                            m &= m - 1;
                            Bits x = {{attack_[cell].w[0] & avail.w[0], attack_[cell].w[1] & avail.w[1],
                                       attack_[cell].w[2] & avail.w[2]}};
                            rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
                            const int score = popBits(x) * 4 + static_cast<int>((rng >> 62) & 3) * (t > 0);
                            if (score < pickScore) { pickScore = score; pick = cell; }
                        }
                    }
                    if (pick < 0) break;
                    ++placed;
                    for (int wi = 0; wi < 3; ++wi) avail.w[wi] &= ~attack_[pick].w[wi];
                    avail.w[pick >> 6] &= ~(1ULL << (pick & 63));
                }
                if (placed > bestFound) bestFound = placed;
            }
            best_ = bestFound;
        }

        int runCount(int row, unsigned mask) const {
            if (first_[row + 1] - first_[row] == 1) {
                return mask != 0;
            }
            int total = 0;
            for (int index = first_[row]; index < first_[row + 1]; ++index) {
                total += (runs_[index] & mask) != 0;
            }
            return total;
        }

        void record(int count) {
            if (count < best_) {
                return;
            }
            ++hits_;
            if (count > best_) {
                best_ = count;
                pool_.clear();
                nBoards_ = 0;
            }
            poolQ_ = count;
            ++nBoards_;
            pool_.insert(pool_.end(), placed_, placed_ + count);
        }

        std::size_t slot(unsigned long long key) const {
            return static_cast<std::size_t>((key * 0x9E3779B97F4A7C15ULL) >> shift_);
        }

        bool failed(unsigned long long key, int need) const {
            if (table_.empty()) {
                return false;
            }
            const std::size_t mask = table_.size() - 1;
            std::size_t at = slot(key);
            for (int probe = 0; probe < 8; ++probe, at = (at + 1) & mask) {
                const unsigned long long entry = table_[at];
                if (entry == 0) {
                    return false;
                }
                if ((entry & kKey) == key) {
                    return static_cast<int>((entry >> 40) & 0xFF) <= need;
                }
            }
            return false;
        }

        void insert(unsigned long long key, int need) {
            const std::size_t mask = table_.size() - 1;
            std::size_t at = slot(key);
            const std::size_t first = at;
            const unsigned long long value =
                kUsed | key | (static_cast<unsigned long long>(need) << 40);
            for (int probe = 0; probe < 8; ++probe, at = (at + 1) & mask) {
                const unsigned long long entry = table_[at];
                if (entry == 0) {
                    table_[at] = value;
                    ++stored_;
                    return;
                }
                if ((entry & kKey) == key) {
                    if (need < static_cast<int>((entry >> 40) & 0xFF)) {
                        table_[at] = value;
                    }
                    return;
                }
            }
            table_[first] = value;
        }

        void store(unsigned long long key, int need) {
            if (table_.empty()) {
                table_.assign(1u << 12, 0);
                shift_ = 64 - 12;
            } else if (stored_ * 2 > table_.size() && table_.size() < kMaxTable) {
                std::vector<unsigned long long> old(table_.size() * 2, 0);
                old.swap(table_);
                --shift_;
                stored_ = 0;
                for (unsigned long long entry : old) {
                    if (entry != 0) {
                        insert(entry & kKey, static_cast<int>((entry >> 40) & 0xFF));
                    }
                }
            }
            insert(key, need > 255 ? 255 : need);
        }

        void search(int row, unsigned columns, unsigned down, unsigned up, int count) {
            ++nodes_;

            const int need = best_ - count;
            const bool cached = nodes_ > kWarmup && row >= 1 && row <= n_ - 4 && need >= 1;
            unsigned long long key = 0;
            if (cached) {
                key = (static_cast<unsigned long long>(row) << 36) |
                      (static_cast<unsigned long long>(columns) << 24) |
                      (static_cast<unsigned long long>(down) << 12) | up;
                if (failed(key, need)) {
                    return;
                }
            }

            const unsigned avail = free_[row] & ~(columns | down | up);

            int later = 0;
            int leftTop = 0;
            for (int index = first_[row]; index < first_[row + 1]; ++index) {
                leftTop += (runs_[index] & avail) != 0;
            }
            if (count + leftTop + suffix_[row + 1] < best_) {
                return;
            }
            unsigned lineColumns = columns;
            unsigned lineDown = down;
            unsigned lineUp = up;
            for (int next = row + 1; next < n_; ++next) {
                const unsigned following = free_[next];
                lineColumns &= following;
                lineDown = ((lineDown << 1) & full_) & following;
                lineUp = (lineUp >> 1) & following;
                later += runCount(next, following & ~(lineColumns | lineDown | lineUp));
            }

            const int begin = first_[row];
            const int total = first_[row + 1] - begin;
            int* left = left_[row];
            left[total] = 0;
            for (int index = total - 1; index >= 0; --index) {
                left[index] = left[index + 1] + ((runs_[begin + index] & avail) != 0);
            }

            if (count + left[0] + later < best_) {
                return;
            }

            const long long before = hits_;
            fill(row, 0, avail, columns, down, up, count, 0, later);

            if (cached && hits_ == before) {
                store(key, need);
            }
        }

        void fill(int row, int index, unsigned avail, unsigned columns,
                  unsigned down, unsigned up, int count, unsigned queens, int later) {
            const int begin = first_[row];
            const int total = first_[row + 1] - begin;

            while (index < total && (runs_[begin + index] & avail) == 0) {
                ++index;
            }

            if (index == total) {
                if (row == n_ - 1) {
                    record(count);
                } else {
                    const unsigned next = free_[row + 1];
                    search(row + 1,
                           (columns | queens) & next,
                           (((down | queens) << 1) & full_) & next,
                           ((up | queens) >> 1) & next,
                           count);
                }
                return;
            }

            if (count + left_[row][index] + later < best_) {
                return;
            }

            unsigned candidates = runs_[begin + index] & avail;
            while (candidates != 0) {
                const unsigned bit = candidates & (0u - candidates);
                candidates &= candidates - 1;

                placed_[depth_++] = static_cast<unsigned char>(row * n_ + __builtin_ctz(bit));
                fill(row, index + 1, avail, columns, down, up,
                     count + 1, queens | bit, later);
                --depth_;
            }

            fill(row, index + 1, avail, columns, down, up, count, queens, later);
        }
    };

    std::pair<int, int> mapCell(int shape, int n, int row, int column) {
        switch (shape) {
            case 1: return {column, n - 1 - row};
            case 2: return {n - 1 - row, n - 1 - column};
            case 3: return {n - 1 - column, row};
            case 4: return {row, n - 1 - column};
            case 5: return {column, row};
            case 6: return {n - 1 - row, column};
            case 7: return {n - 1 - column, n - 1 - row};
            default: return {row, column};
        }
    }

}  // namespace

std::vector<std::vector<std::pair<int, int>>> solveWalled(
    int n, const std::vector<std::string>& grid) {
    if (n < 1 || n > 12 || static_cast<int>(grid.size()) != n) {
        return {};
    }

    bool walled = false;
    for (int row = 0; row < n; ++row) {
        if (static_cast<int>(grid[row].size()) != n) {
            return {};
        }
        for (int column = 0; column < n; ++column) {
            if (grid[row][column] == 'W') {
                walled = true;
            } else if (grid[row][column] != '.') {
                return {};
            }
        }
    }

    if (!walled && n >= 4) {
        PlainSearch search(n);
        search.search(0, 0, 0, 0);
        return search.take();
    }

    // Pilih orientasi papan (8 simetri) dengan model linear atas log(1+sel bebas) dan
    // log(1+jumlah segmen) per baris; bobot dilatih dari jumlah node pencarian nyata.
    static const double kFree[12] = {0.047, -0.797, -0.553, -0.448, -0.366, -0.256, -0.372, -0.837, -0.942, -0.856, -1.088, -1.649};
    static const double kRuns[12] = {0.687, 0.727, 0.608, 0.624, 0.645, 0.905, 1.313, 1.621, 1.881, 2.24, 2.485, 2.528};
    int orientation = 0;
    double bestScore = 0;
    for (int shape = 0; shape < 8; ++shape) {
        unsigned char cell[12][12];
        for (int row = 0; row < n; ++row) {
            for (int column = 0; column < n; ++column) {
                const std::pair<int, int> to = mapCell(shape, n, row, column);
                cell[to.first][to.second] = grid[row][column] != 'W';
            }
        }
        double score = 0;
        for (int row = 0; row < n; ++row) {
            int freeCount = 0, runCount = 0;
            for (int column = 0; column < n; ++column) {
                freeCount += cell[row][column];
                runCount += cell[row][column] && (column == 0 || !cell[row][column - 1]);
            }
            score += kFree[row] * std::log(1.0 + freeCount) + kRuns[row] * std::log(1.0 + runCount);
        }
        if (shape == 0 || score < bestScore) {
            bestScore = score;
            orientation = shape;
        }
    }

    std::vector<std::string> turned(n, std::string(n, '.'));
    std::pair<int, int> back[144];
    for (int row = 0; row < n; ++row) {
        for (int column = 0; column < n; ++column) {
            const std::pair<int, int> to = mapCell(orientation, n, row, column);
            turned[to.first][to.second] = grid[row][column];
            back[to.first * n + to.second] = {row, column};
        }
    }

    WalledSearch search(n, turned);
    search.run();
    std::vector<std::vector<std::pair<int, int>>> boards = search.take();

    for (std::vector<std::pair<int, int>>& board : boards) {
        for (std::pair<int, int>& cell : board) {
            cell = back[cell.first * n + cell.second];
        }
    }
    return boards;
}
