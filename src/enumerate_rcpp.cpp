#include <Rcpp.h>
#include "enum_dispatch.h"

static bool has_popcnt() {
#if (defined(__x86_64__) || defined(__i386__)) && defined(__GNUC__) && !defined(__clang__)
  return __builtin_cpu_supports("popcnt");
#else
  return false;
#endif
}

// Designs in which every treatment is replicated twice are generated on the block
// multigraph (enum_r2.h); all others on the treatment-block graph (enum_fast.h).
// [[Rcpp::export(name = ".enumerate_cpp")]]
Rcpp::List enumerate_cpp(Rcpp::IntegerVector rep, Rcpp::IntegerVector nrep,
                         Rcpp::IntegerVector ksz, Rcpp::IntegerVector nsize,
                         bool repeated_pairs, Rcpp::NumericVector rho, Rcpp::NumericVector zeta,
                         bool keep_values, bool keep_designs, double max_designs, int method) {
  EnumIn in;
  in.rep.assign(rep.begin(), rep.end()); in.nrep.assign(nrep.begin(), nrep.end());
  in.ksz.assign(ksz.begin(), ksz.end()); in.nsize.assign(nsize.begin(), nsize.end());
  in.repeated_pairs = repeated_pairs;
  in.rho.assign(rho.begin(), rho.end()); in.zeta.assign(zeta.begin(), zeta.end());
  in.keep_values = keep_values; in.keep_designs = keep_designs;
  in.max_designs = R_finite(max_designs) ? (long long)max_designs : -1;
  in.method = method;
  in.interrupt = []() { Rcpp::checkUserInterrupt(); };
  EnumOut R;
  try {
    R = has_popcnt() ? sibd_enumerate_hw(in) : sibd_enumerate_generic(in);
  } catch (Rcpp::internal::InterruptedException&) {
    throw;
  } catch (std::exception& e) {
    Rcpp::stop(e.what());
  }
  const int ns = (int)in.rho.size();
  Rcpp::List best(ns);
  for (int s = 0; s < ns; ++s) {
    const int m = (int)R.best_t[s].size();
    Rcpp::IntegerMatrix pr(m, 2);
    for (int i = 0; i < m; ++i) { pr(i, 0) = R.best_t[s][i] + 1; pr(i, 1) = R.best_b[s][i] + 1; }
    best[s] = pr;
  }
  Rcpp::NumericMatrix values(keep_values ? ns : 0, keep_values ? (int)R.count : 0);
  if (keep_values) std::copy(R.values.begin(), R.values.end(), values.begin());
  Rcpp::List designs(R.designs.size());
  for (size_t d = 0; d < R.designs.size(); ++d) {
    const std::vector<int>& v = R.designs[d];
    const int m = (int)v.size() / 2;
    Rcpp::IntegerMatrix pr(m, 2);
    for (int i = 0; i < m; ++i) { pr(i, 0) = v[2 * i] + 1; pr(i, 1) = v[2 * i + 1] + 1; }
    designs[d] = pr;
  }
  return Rcpp::List::create(
    Rcpp::Named("count") = (double)R.count,
    Rcpp::Named("level_count") = Rcpp::NumericVector(R.level_count.begin(), R.level_count.end()),
    Rcpp::Named("best_Q") = Rcpp::NumericVector(R.best_Q.begin(), R.best_Q.end()),
    Rcpp::Named("best_pairs") = best,
    Rcpp::Named("values") = values,
    Rcpp::Named("designs") = designs,
    Rcpp::Named("truncated") = R.truncated,
    Rcpp::Named("stats") = Rcpp::NumericVector::create(
      Rcpp::Named("canonical_labellings") = (double)R.canon_calls,
      Rcpp::Named("search_leaves") = (double)R.canon_leaves,
      Rcpp::Named("hardware_popcount") = has_popcnt() ? 1.0 : 0.0));
}

// Canonical form of a design (tests): colours in canonical order, then certificate rows.
// [[Rcpp::export(name = ".canonical_form_cpp")]]
Rcpp::NumericVector canonical_form_cpp(Rcpp::IntegerMatrix pairs, Rcpp::IntegerVector ttype,
                                       Rcpp::IntegerVector bsize) {
  const int N = ttype.size(), J = bsize.size();
  if (N > 64 || J > 64) Rcpp::stop("at most 64 treatments and 64 blocks");
  uint64_t tm[64] = {0}, bm[64] = {0};
  for (int i = 0; i < pairs.nrow(); ++i) {
    const int t = pairs(i, 0) - 1, b = pairs(i, 1) - 1;
    tm[t] |= (uint64_t)1 << b; bm[b] |= (uint64_t)1 << t;
  }
  std::vector<int> tt(ttype.begin(), ttype.end()), bb(bsize.begin(), bsize.end());
  std::vector<double> out = sibd_canonical_form(N, J, tm, bm, tt.data(), bb.data());
  return Rcpp::NumericVector(out.begin(), out.end());
}
