#include <iostream>
#include <metis.h>
#include <vector>
int main() {
  idx_t n, p, m, one = 1, cost;
  if (!(std::cin >> n >> p >> m) || p < 2 || p > n || m < 1)
    return 1;
  std::vector<idx_t> ptr(n + 1), cols(m), part(n);
  for (auto &i : ptr)
    std::cin >> i;
  for (auto &i : cols)
    std::cin >> i;
  if (!std::cin || ptr.back() != m)
    return 1;
  if (METIS_PartGraphKway(&n, &one, ptr.data(), cols.data(), nullptr, nullptr,
                          nullptr, &p, nullptr, nullptr, nullptr, &cost,
                          part.data()) != METIS_OK)
    return 2;
  for (auto i : part)
    std::cout << i << "\n";
}
