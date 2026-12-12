#include <cstdint>
#include <utility>
#include <vector>

#include "nqueens.h"

std::vector<std::vector<int>> solvePreplaced(int n, const std::vector<std::pair<int, int>>& preplaced) {
  std::vector<std::vector<int>> solutions;
  if (n <= 0 || n > 16) return solutions;

  std::vector<int> current(n, -1);
  uint32_t preCol = 0;
  uint32_t preD1 = 0;  // bit (c - r + n - 1)
  uint32_t preD2 = 0;  // bit (r + c)

  for (const auto& q : preplaced) {
    int r = q.first;
    int c = q.second;
    if (r < 0 || r >= n || c < 0 || c >= n) return solutions;
    if (current[r] == c) continue;
    if (current[r] != -1) return solutions;

    uint32_t colBit = 1u << c;
    uint32_t d1Bit = 1u << (c - r + n - 1);
    uint32_t d2Bit = 1u << (r + c);
    if ((preCol & colBit) || (preD1 & d1Bit) || (preD2 & d2Bit)) return solutions;

    current[r] = c;
    preCol |= colBit;
    preD1 |= d1Bit;
    preD2 |= d2Bit;
  }

  const uint32_t allCols = (1u << n) - 1;

  struct Search {
    int n;
    uint32_t allCols;
    uint32_t preD1;
    uint32_t preD2;
    std::vector<int>& current;
    std::vector<std::vector<int>>& solutions;

    void dfs(int r, uint32_t cols, uint32_t d1, uint32_t d2) {
      if (r == n) {
        solutions.push_back(current);
        NQ_SNAPSHOT(nq::queensOf(current), "solution " + std::to_string(solutions.size()));
        return;
      }
      if (current[r] != -1) {
        dfs(r + 1, cols, d1 << 1, d2 >> 1);
        return;
      }

      uint32_t blocked = cols | d1 | d2 | (preD1 >> (n - 1 - r)) | (preD2 >> r);
      uint32_t avail = allCols & ~blocked;

      while (avail) {
        uint32_t bit = avail & -avail;
        avail &= avail - 1;
        int c = __builtin_ctz(bit);
        current[r] = c;
        dfs(r + 1, cols | bit, (d1 | bit) << 1, (d2 | bit) >> 1);
      }
      current[r] = -1;
    }
  };

  Search search{n, allCols, preD1, preD2, current, solutions};
  search.dfs(0, preCol, 0, 0);
  return solutions;
}
