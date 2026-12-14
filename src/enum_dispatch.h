// Interface between the R wrapper and the enumerators, which are compiled twice (with
// and without the processor's population-count instruction; enum_hw.cpp and
// enum_generic.cpp). The wrapper chooses at run time.
#ifndef SPARSEIBD_ENUM_DISPATCH_H
#define SPARSEIBD_ENUM_DISPATCH_H
#include <cstdint>
#include <functional>
#include <vector>

struct EnumIn {
  std::vector<int> rep, nrep, ksz, nsize;
  bool repeated_pairs = true;
  std::vector<double> rho, zeta;
  bool keep_values = false, keep_designs = false;
  long long max_designs = -1;
  int method = 0;  // 0 auto, 1 general, 2 replication two
  std::function<void()> interrupt;
};

struct EnumOut {
  long long count = 0;
  std::vector<long long> level_count;
  std::vector<double> best_Q;
  std::vector<std::vector<int>> best_t, best_b;
  std::vector<double> values;
  std::vector<std::vector<int>> designs;
  long long canon_calls = 0, canon_leaves = 0;
  bool truncated = false;
};

EnumOut sibd_enumerate_hw(const EnumIn& in);
EnumOut sibd_enumerate_generic(const EnumIn& in);
std::vector<double> sibd_canonical_form(int N, int J, const uint64_t* tm, const uint64_t* bm, const int* ttype, const int* bclass);

#endif
