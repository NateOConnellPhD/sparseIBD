// Exhaustive enumeration of connected binary incidence designs, one design per
// isomorphism class, with the package's own canonical labelling (bit sets: at most
// 64 treatments and 64 blocks).
//
// A design is a bipartite graph between treatments and blocks; treatments carry a
// type (replication class) and blocks a size class. Canonical labelling is
// individualisation-refinement on an ordered partition with automorphism pruning;
// leaves are compared with the first and best leaves, so the automorphisms found
// generate the full group (McKay 1981). Generation (class EnumB) follows McKay's
// (1998) canonical construction path, adding blocks in nondecreasing size as nauty's
// genbg does. Designs with every treatment replicated twice use enum_r2.h instead.
#ifndef SPARSEIBD_ENUM_FAST_H
#define SPARSEIBD_ENUM_FAST_H

// Compiled twice, in namespaces given by SIBD_NS: once with the processor's
// population-count instruction and once without (see enum_dispatch.h).
#ifndef SIBD_NS
#define SIBD_NS sibd
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace SIBD_NS {

static inline int popc(uint64_t x) { return __builtin_popcountll(x); }
static inline int ctz(uint64_t x) { return __builtin_ctzll(x); }
static inline uint64_t bit(int i) { return (uint64_t)1 << i; }

enum { MAXS = 64, MAXV = 128 };

struct EnumSpec {
  std::vector<int> rep, nrep;   // replication of each treatment type, and how many
  std::vector<int> ksz, nsize;  // size of each block class, and how many
  bool repeated_pairs = true;   // allow two treatments to share more than one block
  std::vector<double> rho, zeta;// criterion settings
  bool keep_values = false;     // keep every criterion value
  bool keep_designs = false;    // keep every design (treatment, block pairs)
  long long max_designs = -1;   // stop after this many complete designs (-1: no limit)
};

struct EnumResult {
  long long count = 0;
  std::vector<long long> level_count;
  std::vector<double> best_Q;
  std::vector<std::vector<int>> best_t, best_b;
  std::vector<double> values;            // settings x count (settings vary fastest)
  std::vector<std::vector<int>> designs; // per design: t0, b0, t1, b1, ...
  long long canon_calls = 0, canon_leaves = 0, candidates = 0;
  long long st[16] = {0};  // instrumentation
  bool truncated = false;
};

// ------------------------------------------------------------------------------
// Graph of a design as bit sets: tm[t] = blocks of treatment t, bm[b] = treatments
// of block b. Vertices: treatments 0..nt-1, blocks nt..nt+nb-1.
// ------------------------------------------------------------------------------
struct Graph {
  int nt = 0, nb = 0;
  const uint64_t* tm = nullptr;
  const uint64_t* bm = nullptr;
};

struct Part {
  int lab[MAXV], inv[MAXV], cell[MAXV], csize[MAXV];
};

class Canon {
 public:
  Graph G;
  int n = 0;
  Part parts[MAXV + 1];
  int prefix[MAXV + 1];
  int queue[MAXV * 4]; int qn = 0; char inQ[MAXV] = {0};
  int cntv[MAXV], bucket[MAXS + 2], tmp[MAXV];
  int tcells[MAXV]; char cmark[MAXV] = {0};
  // automorphisms
  std::vector<uint8_t> gens;  // ngens x n
  int ngens = 0;
  uint64_t firstCert[MAXS], bestCert[MAXS], curCert[MAXS];
  int firstLab[MAXV], bestLab[MAXV];
  bool haveFirst = false;
  long long leaves = 0;
  // union-find per depth
  int uf[MAXV + 1][MAXV];

  uint64_t adj[MAXV];
  void set(const Graph& g) {
    G = g; n = g.nt + g.nb;
    for (int t = 0; t < g.nt; ++t) adj[t] = g.tm[t];
    for (int b = 0; b < g.nb; ++b) adj[g.nt + b] = g.bm[b];
  }

  inline uint64_t adjmask(int v) const { return adj[v]; }

  // Ordered partition from keys: equal (key, key2) share a cell, cells sorted by key.
  void initial(Part& P, const long long* key, const long long* key2) {
    // keys are small nonnegative integers: counting sort, then sort by key2 inside runs
    long long kmax = 0;
    for (int i = 0; i < n; ++i) kmax = std::max(kmax, key[i]);
    if (kmax < 4 * MAXV) {
      int cnt[4 * MAXV + 1];
      for (int k = 0; k <= kmax + 1; ++k) cnt[k] = 0;
      for (int i = 0; i < n; ++i) cnt[key[i] + 1]++;
      for (int k = 1; k <= kmax + 1; ++k) cnt[k] += cnt[k - 1];
      for (int i = 0; i < n; ++i) P.lab[cnt[key[i]]++] = i;
      bool any2 = false;
      for (int i = 0; i < n; ++i) if (key2[i]) { any2 = true; break; }
      if (any2) {
        int a = 0;
        while (a < n) {
          int b = a + 1;
          while (b < n && key[P.lab[b]] == key[P.lab[a]]) ++b;
          if (b - a > 1) std::sort(P.lab + a, P.lab + b, [&](int x, int y) { return key2[x] < key2[y]; });
          a = b;
        }
      }
    } else {
      for (int i = 0; i < n; ++i) P.lab[i] = i;
      std::sort(P.lab, P.lab + n, [&](int a, int b) { return key[a] != key[b] ? key[a] < key[b] : key2[a] < key2[b]; });
    }
    int start = 0;
    for (int p = 0; p < n; ++p) {
      const int v = P.lab[p];
      if (p > 0 && (key[v] != key[P.lab[p - 1]] || key2[v] != key2[P.lab[p - 1]])) { P.csize[start] = p - start; start = p; }
      P.cell[v] = start; P.inv[v] = p;
    }
    if (n > 0) P.csize[start] = n - start;
    qn = 0;
    for (int s = 0; s < n; s += P.csize[s]) { queue[qn++] = s; inQ[s] = 1; }
    refine(P);
  }

  // Watched refinement (after McKay's refinex in geng): if watch >= 0, stop as soon
  // as watch leaves the last cell (code = -1). code = 1 when the last cell is {watch}.
  int watch = -1, code = 0;

  // Equitable refinement. A splitter cell on one side splits cells on the other side
  // by the number of neighbours in the splitter (popcount of a bit-set intersection).
  void refine(Part& P) {
    int qh = 0;
    const int nt = G.nt;
    while (qh < qn) {
      const int W = queue[qh++]; inQ[W] = 0;
      const int wsz = P.csize[W];
      const bool wBlock = P.lab[W] >= nt;
      uint64_t wm = 0;
      for (int p = W; p < W + wsz; ++p) wm |= bit(wBlock ? P.lab[p] - nt : P.lab[p]);
      // vertices on the other side adjacent to the splitter, and their cells
      uint64_t nbr = 0;
      if (wBlock) { for (uint64_t m = wm; m; m &= m - 1) nbr |= G.bm[ctz(m)]; }
      else        { for (uint64_t m = wm; m; m &= m - 1) nbr |= G.tm[ctz(m)]; }
      const int off = wBlock ? 0 : nt;
      int ntc = 0;
      for (uint64_t m = nbr; m; m &= m - 1) {
        const int c = P.cell[off + ctz(m)];
        if (P.csize[c] > 1 && !cmark[c]) { cmark[c] = 1; tcells[ntc++] = c; }
      }
      if (ntc > 1) std::sort(tcells, tcells + ntc);
      for (int ti = 0; ti < ntc; ++ti) {
        const int c = tcells[ti];
        cmark[c] = 0;
        const int sz = P.csize[c];
        int* L = P.lab + c;
        int cmin = 64, cmax = 0;
        for (int p = 0; p < sz; ++p) { const int k = popc(adjmask(L[p]) & wm); cntv[p] = k; cmin = std::min(cmin, k); cmax = std::max(cmax, k); }
        if (cmin == cmax) continue;
        if (sz <= 12) {
          // stable insertion sort of (count, vertex) by count
          for (int p = 1; p < sz; ++p) {
            const int kv = cntv[p], vv = L[p]; int q = p - 1;
            while (q >= 0 && cntv[q] > kv) { cntv[q + 1] = cntv[q]; L[q + 1] = L[q]; --q; }
            cntv[q + 1] = kv; L[q + 1] = vv;
          }
          int s0 = 0;
          for (int p = 0; p <= sz; ++p) {
            if (p < sz) P.inv[L[p]] = c + p;
            if (p == sz || (p > s0 && cntv[p] != cntv[s0])) {
              P.csize[c + s0] = p - s0;
              for (int q = s0; q < p; ++q) P.cell[L[q]] = c + s0;
              if (!inQ[c + s0]) { inQ[c + s0] = 1; queue[qn++] = c + s0; }
              s0 = p;
            }
          }
        } else {
          for (int q = 0; q <= cmax + 1; ++q) bucket[q] = 0;
          for (int p = 0; p < sz; ++p) bucket[cntv[p] + 1]++;
          for (int q = 1; q <= cmax + 1; ++q) bucket[q] += bucket[q - 1];
          int place[MAXS + 2];
          for (int q = 0; q <= cmax; ++q) place[q] = bucket[q];
          for (int p = 0; p < sz; ++p) tmp[place[cntv[p]]++] = L[p];
          for (int p = 0; p < sz; ++p) { L[p] = tmp[p]; P.inv[tmp[p]] = c + p; }
          for (int q = 0; q <= cmax; ++q) {
            const int s0 = bucket[q], s1 = bucket[q + 1];
            if (s1 == s0) continue;
            P.csize[c + s0] = s1 - s0;
            for (int p = s0; p < s1; ++p) P.cell[L[p]] = c + s0;
            if (!inQ[c + s0]) { inQ[c + s0] = 1; queue[qn++] = c + s0; }
          }
        }
        if (watch >= 0 && c + sz == n) {
          const int lastc = P.cell[P.lab[n - 1]];
          if (P.cell[watch] != lastc) {
            code = -1;
            for (int i = qh; i < qn; ++i) inQ[queue[i]] = 0;
            for (int t2 = ti + 1; t2 < ntc; ++t2) cmark[tcells[t2]] = 0;
            qn = 0; return;
          }
          if (P.csize[lastc] == 1) code = 1;
        }
      }
    }
    qn = 0;
  }

  void individualize(Part& P, int v) {
    const int c = P.cell[v], sz = P.csize[c];
    const int p = P.inv[v], u = P.lab[c];
    P.lab[c] = v; P.lab[p] = u; P.inv[v] = c; P.inv[u] = p;
    P.csize[c] = 1; P.csize[c + 1] = sz - 1;
    for (int q = c + 1; q < c + sz; ++q) P.cell[P.lab[q]] = c + 1;
    qn = 0; queue[qn++] = c; inQ[c] = 1;
    refine(P);
  }

  void certificate(const Part& P, uint64_t* cert) const {
    const int nt = G.nt;
    for (int t = 0; t < nt; ++t) {
      uint64_t row = 0;
      for (uint64_t m = G.tm[t]; m; m &= m - 1) row |= bit(P.inv[nt + ctz(m)] - nt);
      cert[P.inv[t]] = row;
    }
  }

  static int compare(const uint64_t* a, const uint64_t* b, int k) {
    for (int i = 0; i < k; ++i) if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    return 0;
  }

  void addAut(const int* lab1, const int* lab2) {
    bool ident = true;
    for (int p = 0; p < n; ++p) if (lab1[p] != lab2[p]) { ident = false; break; }
    if (ident) return;
    gens.resize((size_t)(ngens + 1) * n);
    uint8_t* g = gens.data() + (size_t)ngens * n;
    for (int p = 0; p < n; ++p) g[lab1[p]] = (uint8_t)lab2[p];
    ngens++;
  }

  void leaf(const Part& P) {
    ++leaves;
    const int nt = G.nt;
    certificate(P, curCert);
    if (!haveFirst) {
      haveFirst = true;
      std::memcpy(firstCert, curCert, sizeof(uint64_t) * nt); std::memcpy(bestCert, curCert, sizeof(uint64_t) * nt);
      std::memcpy(firstLab, P.lab, sizeof(int) * n); std::memcpy(bestLab, P.lab, sizeof(int) * n);
      return;
    }
    if (compare(curCert, firstCert, nt) == 0) addAut(firstLab, P.lab);
    const int c = compare(curCert, bestCert, nt);
    if (c == 0) { if (std::memcmp(bestLab, firstLab, sizeof(int) * n) != 0) addAut(bestLab, P.lab); }
    else if (c < 0) { std::memcpy(bestCert, curCert, sizeof(uint64_t) * nt); std::memcpy(bestLab, P.lab, sizeof(int) * n); }
  }

  int find(int* u, int x) { while (u[x] != x) { u[x] = u[u[x]]; x = u[x]; } return x; }

  void search(int depth) {
    Part& P = parts[depth];
    int tc = -1, tsz = n + 1;
    for (int p = 0; p < n; p += P.csize[p]) if (P.csize[p] > 1 && P.csize[p] < tsz) { tc = p; tsz = P.csize[p]; }
    if (tc < 0) { leaf(P); return; }
    int cand[MAXV];
    for (int i = 0; i < tsz; ++i) cand[i] = P.lab[tc + i];
    int* u = uf[depth];
    for (int i = 0; i < tsz; ++i) u[cand[i]] = cand[i];
    int gdone = 0;
    int explored[MAXV]; int ne = 0;
    for (int i = 0; i < tsz; ++i) {
      const int w = cand[i];
      for (; gdone < ngens; ++gdone) {
        const uint8_t* g = gens.data() + (size_t)gdone * n;
        bool fix = true;
        for (int d = 0; d < depth; ++d) if (g[prefix[d]] != prefix[d]) { fix = false; break; }
        if (!fix) continue;
        for (int k = 0; k < tsz; ++k) {
          const int a = find(u, cand[k]), b = find(u, g[cand[k]]);
          if (a != b) { if (a < b) u[b] = a; else u[a] = b; }
        }
      }
      const int rw = find(u, w);
      bool skip = false;
      for (int k = 0; k < ne; ++k) if (find(u, explored[k]) == rw) { skip = true; break; }
      if (skip) continue;
      explored[ne++] = w;
      Part& Q = parts[depth + 1];
      std::memcpy(&Q, &P, sizeof(Part));
      prefix[depth] = w;
      individualize(Q, w);
      search(depth + 1);
    }
  }

  // From an equitable partition in parts[0].
  void run() { ngens = 0; gens.clear(); haveFirst = false; leaves = 0; search(0); }

  // Orbit representative of v under the group found by the last run.
  void orbits(int* u) {
    for (int v = 0; v < n; ++v) u[v] = v;
    for (int k = 0; k < ngens; ++k) {
      const uint8_t* g = gens.data() + (size_t)k * n;
      for (int v = 0; v < n; ++v) { const int a = find(u, v), b = find(u, g[v]); if (a != b) { if (a < b) u[b] = a; else u[a] = b; } }
    }
  }
};

// Canonical certificate of a complete design (for tests). Returns the colours in
// canonical order followed by the certificate rows.
inline std::vector<double> canonical_form(int N, int Jb, const uint64_t* tm, const uint64_t* bm, const int* ttype, const int* bclass) {
  static Canon C;
  Graph g; g.nt = N; g.nb = Jb; g.tm = tm; g.bm = bm;
  C.set(g);
  long long key[MAXV], key2[MAXV];
  int T = 0; for (int t = 0; t < N; ++t) T = std::max(T, ttype[t] + 1);
  for (int t = 0; t < N; ++t) { key[t] = ttype[t]; key2[t] = 0; }
  for (int b = 0; b < Jb; ++b) { key[N + b] = T + bclass[b]; key2[N + b] = 0; }
  C.initial(C.parts[0], key, key2);
  C.run();
  std::vector<double> out;
  for (int p = 0; p < N + Jb; ++p) out.push_back((double)key[C.bestLab[p]]);
  for (int t = 0; t < N; ++t) { out.push_back((double)(C.bestCert[t] & 0xffffffffULL)); out.push_back((double)(C.bestCert[t] >> 32)); }
  return out;
}

}  // namespace SIBD_NS

#endif

// ==============================================================================
// Second construction (after genbg): blocks are added in nondecreasing order of
// size, so the block removed is always one of largest size; intermediate designs
// need not be connected (a component that can no longer grow is pruned).
// ==============================================================================
#ifndef SPARSEIBD_ENUM_B
#define SPARSEIBD_ENUM_B
namespace SIBD_NS {

class EnumB {
 public:
  EnumSpec S;
  EnumResult R;
  int T = 0, K = 0, N = 0, J = 0, maxK = 0;
  int seqClass[MAXS];          // size class of the k-th block in generation order
  int nt = 0, nb = 0;
  uint64_t tm[MAXS], bm[MAXS];
  int ttype[MAXS], tdeg[MAXS], bsize[MAXS];
  int usedT[MAXS], usedK[MAXS];
  uint64_t openM = 0;
  uint64_t typeM[MAXS];
  // per block: hash of its members' types (fixed once the block exists), the blocks it
  // shares a treatment with, and the blocks it touched when it was added
  uint64_t thash[MAXS], nbrm[MAXS], btouch[MAXS], pw[MAXS];
  int runStart[MAXS];  // first position of the run of equal-size blocks
  Canon canon;
  std::function<void()> interrupt;
  std::vector<double> Cbuf, Xbuf;

  explicit EnumB(const EnumSpec& spec) : S(spec) {
    T = (int)S.rep.size(); K = (int)S.ksz.size();
    if (T == 0 || K == 0 || (int)S.nrep.size() != T || (int)S.nsize.size() != K) throw std::runtime_error("bad specification");
    long long it = 0, ib = 0;
    for (int t = 0; t < T; ++t) { if (S.rep[t] < 1 || S.nrep[t] < 0) throw std::runtime_error("bad replication"); N += S.nrep[t]; it += (long long)S.rep[t] * S.nrep[t]; }
    for (int k = 0; k < K; ++k) { if (S.ksz[k] < 1 || S.nsize[k] < 0) throw std::runtime_error("bad block size"); J += S.nsize[k]; ib += (long long)S.ksz[k] * S.nsize[k]; maxK = std::max(maxK, S.ksz[k]); }
    if (it != ib) throw std::runtime_error("total replication must equal total block size");
    if (N > MAXS || J > MAXS) throw std::runtime_error("exhaustive enumeration supports at most 64 treatments and 64 blocks");
    for (int t = 0; t < T; ++t) if (S.rep[t] > J) throw std::runtime_error("a replication exceeds the number of blocks");
    if (maxK > N) throw std::runtime_error("a block size exceeds the number of treatments");
    // generation order: size classes by increasing size
    std::vector<int> ord(K); std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return S.ksz[a] < S.ksz[b]; });
    int q = 0; for (int k : ord) for (int c = 0; c < S.nsize[k]; ++c) seqClass[q++] = k;
    for (int b = 0; b < J; ++b) runStart[b] = (b > 0 && S.ksz[seqClass[b - 1]] == S.ksz[seqClass[b]]) ? runStart[b - 1] : b;
    { uint64_t p = 1; for (int t = T - 1; t >= 0; --t) { pw[t] = p; p *= 67; } }
    for (int i = 0; i < MAXS; ++i) { thash[i] = 0; nbrm[i] = 0; btouch[i] = 0; }
    for (int i = 0; i < MAXS; ++i) { usedT[i] = 0; usedK[i] = 0; tm[i] = 0; bm[i] = 0; tdeg[i] = 0; typeM[i] = 0; }
    const int ns = (int)S.rho.size();
    R.best_Q.assign(ns, std::numeric_limits<double>::infinity());
    R.best_t.assign(ns, {}); R.best_b.assign(ns, {});
    R.level_count.assign(J + 1, 0);
    tyOff[0] = 0;
    for (int t = 0; t < T; ++t) tyOff[t + 1] = tyOff[t] + S.nrep[t] + 1;
  }
  int tyOff[MAXS + 1];

  void add_block(int k, uint64_t Sm, const int* fresh, int nf) {
    const int b = nb++;
    bsize[b] = k; usedK[k]++;
    uint64_t mem = Sm, touched = 0, th = 0;
    for (uint64_t m = Sm; m; m &= m - 1) {
      const int t = ctz(m);
      touched |= tm[t]; th += pw[ttype[t]];
      tm[t] |= bit(b); if (++tdeg[t] == S.rep[ttype[t]]) openM &= ~bit(t);
    }
    for (int i = 0; i < nf; ++i) {
      const int t = nt++;
      ttype[t] = fresh[i]; tdeg[t] = 1; tm[t] = bit(b); usedT[fresh[i]]++; mem |= bit(t); typeM[fresh[i]] |= bit(t);
      th += pw[fresh[i]];
      if (S.rep[fresh[i]] > 1) openM |= bit(t); else openM &= ~bit(t);
    }
    bm[b] = mem; thash[b] = th; nbrm[b] = touched; btouch[b] = touched;
    for (uint64_t m = touched; m; m &= m - 1) nbrm[ctz(m)] |= bit(b);
  }
  void remove_last_block(uint64_t Sm, int nf) {
    const int b = nb - 1;
    for (uint64_t m = btouch[b]; m; m &= m - 1) nbrm[ctz(m)] &= ~bit(b);
    nbrm[b] = 0; btouch[b] = 0;
    for (int i = 0; i < nf; ++i) { const int t = --nt; usedT[ttype[t]]--; typeM[ttype[t]] &= ~bit(t); tdeg[t] = 0; tm[t] = 0; openM &= ~bit(t); }
    for (uint64_t m = Sm; m; m &= m - 1) { const int t = ctz(m); tm[t] &= ~bit(b); --tdeg[t]; openM |= bit(t); }
    usedK[bsize[b]]--; bm[b] = 0; nb--;
  }

  // The component of block b can no longer grow: none of its treatments is open.
  bool closed_component(int b) const {
    uint64_t visited = bit(b), frontier = visited, trs = 0;
    while (frontier) {
      uint64_t tr = 0;
      for (uint64_t m = frontier; m; m &= m - 1) tr |= bm[ctz(m)];
      tr &= ~trs; trs |= tr;
      if (tr & openM) return false;
      uint64_t nbr = 0;
      for (uint64_t m = tr; m; m &= m - 1) nbr |= tm[ctz(m)];
      nbr &= ~visited; visited |= nbr; frontier = nbr;
    }
    return true;
  }

  bool connected_all() const {
    uint64_t all = nb == 64 ? ~(uint64_t)0 : bit(nb) - 1;
    uint64_t visited = 1, frontier = 1;
    while (frontier) {
      uint64_t tr = 0;
      for (uint64_t m = frontier; m; m &= m - 1) tr |= bm[ctz(m)];
      uint64_t nbr = 0;
      for (uint64_t m = tr; m; m &= m - 1) nbr |= tm[ctz(m)];
      nbr &= all & ~visited; visited |= nbr; frontier = nbr;
    }
    return visited == all;
  }

  // Gale-Ryser: the outstanding incidences fit, without repetition, in the remaining blocks.
  bool feasible() const {
    const int Jrem = J - nb;
    if (Jrem == 0) return true;
    int cnt[MAXS + 1]; for (int i = 0; i <= Jrem; ++i) cnt[i] = 0;
    for (uint64_t m = openM; m; m &= m - 1) {
      const int t = ctz(m); const int d = S.rep[ttype[t]] - tdeg[t];
      if (d > Jrem) return false;
      cnt[d]++;
    }
    for (int ty = 0; ty < T; ++ty) { const int c = S.nrep[ty] - usedT[ty]; if (c > 0) { if (S.rep[ty] > Jrem) return false; cnt[S.rep[ty]] += c; } }
    // capacity of the remaining blocks for k treatments: sum over blocks of min(size, k)
    int ge[MAXS + 2];
    for (int k = 0; k <= maxK + 1; ++k) ge[k] = 0;
    for (int s = 0; s < K; ++s) ge[S.ksz[s]] += S.nsize[s] - usedK[s];
    for (int k = maxK - 1; k >= 1; --k) ge[k] += ge[k + 1];  // blocks of size >= k
    long long lhs = 0, rhs = 0; int k = 0;
    for (int d = Jrem; d >= 1; --d) for (int c = 0; c < cnt[d]; ++c) {
      ++k; lhs += d;
      rhs += (k <= maxK) ? ge[k] : 0;
      if (lhs > rhs) return false;
    }
    return true;
  }

  // Block invariant in two stages, compared in that order: stage 1 hashes the members
  // by type and by open status and the number of distinct neighbouring blocks; stage 2
  // is the sum of squared concurrences with those blocks. binv packs the two so that
  // integer order is that order, and stage 2 is computed only to break stage-1 ties.
  inline uint64_t nbr_blocks(int b) const { return nbrm[b]; }
  inline long long binv1(int b) const {
    uint64_t h = thash[b];
    h = h * 67 + popc(bm[b] & openM);
    h = h * 67 + popc(nbrm[b]);
    return (long long)(h & ((1ULL << 42) - 1));
  }
  inline long long binv2(int b) const {
    long long sq = 0;
    for (uint64_t m = nbr_blocks(b); m; m &= m - 1) { const int c = popc(bm[b] & bm[ctz(m)]); sq += (long long)c * c; }
    return std::min<long long>(sq, (1LL << 20) - 1);
  }
  long long binv(int b) const { return (binv1(b) << 20) | binv2(b); }

  // A parent block that shares no treatment with the new block keeps both stages; they
  // are cached per parent.
  struct BCache { long long v1[MAXS], v2[MAXS]; uint64_t ok1, ok2; };
  inline long long cb1(int b, uint64_t Sm, BCache& C) const {
    if (bm[b] & Sm) return binv1(b);
    if (!(C.ok1 & bit(b))) { C.v1[b] = binv1(b); C.ok1 |= bit(b); }
    return C.v1[b];
  }
  inline long long cb2(int b, uint64_t Sm, BCache& C) const {
    if (bm[b] & Sm) return binv2(b);
    if (!(C.ok2 & bit(b))) { C.v2[b] = binv2(b); C.ok2 |= bit(b); }
    return C.v2[b];
  }
  inline long long child_binv(int b, uint64_t Sm, BCache& C) const { return (cb1(b, Sm, C) << 20) | cb2(b, Sm, C); }

  long long keys[MAXV], keys2[MAXV];

  // Twin classes: treatments of the same type in the same blocks. Members of a class
  // are interchangeable (swapping two is an automorphism), so a new block takes the
  // first c members of a class, and the group acts on candidates through the classes.
  // The child's classes split the parent's by membership in the new block; the fresh
  // treatments form one class per type.
  struct Twins { int nc; int type[MAXS], size[MAXS], first[MAXS], mem[MAXS]; uint64_t tmc[MAXS]; };
  void child_twins(const Twins& W, const uint8_t* cv, const int* fresh, int nf, int b, Twins& X) const {
    X.nc = 0; int pos = 0;
    const uint64_t bb = bit(b);
    for (int c = 0; c < W.nc; ++c) {
      const int x = cv[c], s = W.size[c];
      const int* m = W.mem + W.first[c];
      if (x > 0) {
        const int d = X.nc++;
        X.type[d] = W.type[c]; X.size[d] = x; X.first[d] = pos; X.tmc[d] = W.tmc[c] | bb;
        for (int q = 0; q < x; ++q) X.mem[pos++] = m[q];
      }
      if (x < s) {
        const int d = X.nc++;
        X.type[d] = W.type[c]; X.size[d] = s - x; X.first[d] = pos; X.tmc[d] = W.tmc[c];
        for (int q = x; q < s; ++q) X.mem[pos++] = m[q];
      }
    }
    int t = nt - nf;
    for (int i = 0; i < nf; ) {
      int j = i;
      while (j < nf && fresh[j] == fresh[i]) ++j;
      const int d = X.nc++;
      X.type[d] = fresh[i]; X.size[d] = j - i; X.first[d] = pos; X.tmc[d] = bb;
      for (int q = i; q < j; ++q) X.mem[pos++] = t++;
      i = j;
    }
  }

  // Rule 2: the new block must lie in the orbit of the last vertex of the last cell
  // (blocks of the largest size) of a canonical labelling. Blocks are coloured by size
  // and then by the invariant binv, so the new block must have the largest binv among
  // the blocks of its size. Labelling the twin quotient (below) instead of the design
  // gives the same block orbits: every automorphism of the design permutes twin
  // classes, and every automorphism of the quotient that keeps class types and sizes
  // lifts to the design.
  long long cbv[MAXS];  // child invariants
  // -1 reject, 1 accept (the new block is fixed by every automorphism), 0 needs labelling.
  int accept_pre(uint64_t Sm, BCache& C) {
    const int bnew = nb - 1;
    const int sz = S.ksz[bsize[bnew]];
    // blocks are added in nondecreasing size, so the equal-size blocks are the last ones
    const int lo = runStart[bnew];
    (void)sz;
    if (lo == bnew) return 1;
    const long long i1 = binv1(bnew);
    long long i2 = -1;
    int ties = 0;
    for (int b = lo; b < bnew; ++b) {
      const long long w1 = cb1(b, Sm, C);
      if (w1 > i1) return -1;
      if (w1 < i1) continue;
      if (i2 < 0) i2 = binv2(bnew);
      const long long w2 = cb2(b, Sm, C);
      if (w2 > i2) return -1;
      if (w2 == i2) ties++;
    }
    return ties == 0 ? 1 : 0;
  }

  // Coloured twin quotient of the current design for the canonical labeller: class c
  // (type, size) joins the blocks W.tmc[c]; blocks are coloured by size and bv.
  uint64_t qbm[MAXS];
  void quotient_setup(const Twins& W, const long long* bv) {
    const int nq = W.nc;
    for (int b = 0; b < nb; ++b) qbm[b] = 0;
    for (int c = 0; c < nq; ++c) for (uint64_t m = W.tmc[c]; m; m &= m - 1) qbm[ctz(m)] |= bit(c);
    Graph g; g.nt = nq; g.nb = nb; g.tm = W.tmc; g.bm = qbm;
    canon.set(g);
    const long long off = tyOff[T] + 1;
    for (int c = 0; c < nq; ++c) { keys[c] = tyOff[W.type[c]] + W.size[c]; keys2[c] = 0; }
    for (int b = 0; b < nb; ++b) { keys[nq + b] = off + S.ksz[bsize[b]]; keys2[nq + b] = bv[b] + 1; }
  }
  // Generators of the labeller's group as permutations of the classes, dropping those
  // that fix every class.
  int class_gens(int nq, std::vector<int>& cperm) {
    const int n = canon.n;
    cperm.resize((size_t)canon.ngens * nq);
    int ng = 0;
    for (int k = 0; k < canon.ngens; ++k) {
      const uint8_t* g = canon.gens.data() + (size_t)k * n;
      bool id = true;
      for (int c = 0; c < nq; ++c) if (g[c] != c) { id = false; break; }
      if (id) continue;
      for (int c = 0; c < nq; ++c) cperm[(size_t)ng * nq + c] = g[c];
      ng++;
    }
    return ng;
  }

  // Labelling of the child's quotient. ng_out: -1 group unknown, 0 trivial on classes,
  // > 0 class generators in cperm.
  bool accept_refine(bool last, const Twins& X, uint64_t Sm, BCache& BC, std::vector<int>& cperm, int& ng_out) {
    ng_out = -1;
    const int bnew = nb - 1, nq = X.nc, n = nq + nb, vnew = nq + bnew;
    for (int b = 0; b < bnew; ++b) cbv[b] = child_binv(b, Sm, BC);
    cbv[bnew] = binv(bnew);
    quotient_setup(X, cbv);
    canon.watch = vnew; canon.code = 0;
    Part& P = canon.parts[0];
    canon.initial(P, keys, keys2);
    canon.watch = -1;
    if (canon.code < 0) return false;
    const int xs = P.cell[P.lab[n - 1]];
    if (P.cell[vnew] != xs) return false;
    if (P.csize[xs] == 1) {
      if (!last) {
        bool disc = true;
        for (int p = 0; p < nq; p += P.csize[p]) if (P.csize[p] > 1) { disc = false; break; }
        if (disc) ng_out = 0;
      }
      return true;
    }
    canon.run();
    R.canon_calls++; R.canon_leaves += canon.leaves;
    const int m = canon.bestLab[n - 1];
    int u[MAXV]; canon.orbits(u);
    if (canon.find(u, m) != canon.find(u, vnew)) return false;
    if (!last) ng_out = class_gens(nq, cperm);
    return true;
  }

  double design_Q(double rho, double zeta) {
    const int Nn = nt;
    std::vector<double>& C = Cbuf; std::vector<double>& X = Xbuf;
    C.assign((size_t)Nn * Nn, 0.0);
    for (int b = 0; b < nb; ++b) {
      const double w = 1.0 / (popc(bm[b]) + rho);
      for (uint64_t m1 = bm[b]; m1; m1 &= m1 - 1) { const int i = ctz(m1);
        for (uint64_t m2 = bm[b]; m2; m2 &= m2 - 1) C[(size_t)i * Nn + ctz(m2)] -= w; }
    }
    for (int t = 0; t < Nn; ++t) C[(size_t)t * Nn + t] += tdeg[t] + zeta;
    if (rho == 0.0 && zeta == 0.0) for (auto& c : C) c += 1.0 / Nn;
    for (int j = 0; j < Nn; ++j) {
      double s = C[(size_t)j * Nn + j];
      for (int k = 0; k < j; ++k) s -= C[(size_t)j * Nn + k] * C[(size_t)j * Nn + k];
      if (!(s > 1e-12)) return std::numeric_limits<double>::infinity();
      const double d = std::sqrt(s);
      C[(size_t)j * Nn + j] = d;
      for (int i = j + 1; i < Nn; ++i) {
        double t = C[(size_t)i * Nn + j];
        for (int k = 0; k < j; ++k) t -= C[(size_t)i * Nn + k] * C[(size_t)j * Nn + k];
        C[(size_t)i * Nn + j] = t / d;
      }
    }
    X.assign((size_t)Nn * Nn, 0.0);
    for (int c = 0; c < Nn; ++c) {
      X[(size_t)c * Nn + c] = 1.0 / C[(size_t)c * Nn + c];
      for (int i = c + 1; i < Nn; ++i) {
        double s = 0.0;
        for (int k = c; k < i; ++k) s -= C[(size_t)i * Nn + k] * X[(size_t)k * Nn + c];
        X[(size_t)i * Nn + c] = s / C[(size_t)i * Nn + i];
      }
    }
    double tr = 0.0, sum1 = 0.0;
    for (int i = 0; i < Nn; ++i) {
      double rs = 0.0;
      for (int k = 0; k <= i; ++k) { const double x = X[(size_t)i * Nn + k]; tr += x * x; rs += x; }
      sum1 += rs * rs;
    }
    return tr - sum1 / Nn;
  }

  void complete() {
    if (S.max_designs >= 0 && R.count >= S.max_designs) { R.truncated = true; return; }
    R.count++;
    if (S.keep_designs) {
      std::vector<int> pr;
      for (int t = 0; t < nt; ++t) for (uint64_t m = tm[t]; m; m &= m - 1) { pr.push_back(t); pr.push_back(ctz(m)); }
      R.designs.push_back(std::move(pr));
    }
    for (size_t s = 0; s < S.rho.size(); ++s) {
      const double q = design_Q(S.rho[s], S.zeta[s]);
      if (S.keep_values) R.values.push_back(q);
      if (q < R.best_Q[s] - 1e-12) {
        R.best_Q[s] = q;
        std::vector<int>& bt = R.best_t[s]; std::vector<int>& bb = R.best_b[s];
        bt.clear(); bb.clear();
        for (int t = 0; t < nt; ++t) for (uint64_t m = tm[t]; m; m &= m - 1) { bt.push_back(t); bb.push_back(ctz(m)); }
      }
    }
  }

  void rec_alloc(int ty, int left, int* cur, int& len, std::vector<int>& out, int& count) {
    if (left == 0) { out.insert(out.end(), cur, cur + len); count++; return; }
    if (ty == T) return;
    const int avail = S.nrep[ty] - usedT[ty];
    for (int c = std::min(avail, left); c >= 0; --c) {
      for (int i = 0; i < c; ++i) cur[len++] = ty;
      rec_alloc(ty + 1, left - c, cur, len, out, count);
      len -= c;
    }
  }

  struct Level {
    std::vector<uint64_t> subs; std::vector<uint8_t> cv;  // candidate sets and their class counts
    size_t cvn = 0;                                        // bytes of cv in use
    std::vector<int> reps, alloc, order, u, cperm;
    Twins W;
    BCache bc;
    long long pinv[MAXS];
  };
  std::vector<Level> lv;

  // Choose counts for the open, non-forced classes (oc), adding to need.
  struct Pick { Level* L; const Twins* W; int oc[MAXS], cap[MAXS], suf[MAXS + 1], no; uint8_t c[MAXS]; int nc; };
  void rec_pick(Pick& P, int i, int left, uint64_t Sm, uint64_t used) {
    if (left == 0) {
      Level& L = *P.L;
      L.subs.push_back(Sm);
      const size_t o = L.cvn;
      if (o + P.nc > L.cv.size()) L.cv.resize(2 * (o + P.nc) + 64);
      std::memcpy(L.cv.data() + o, P.c, P.nc);
      L.cvn = o + P.nc;
      return;
    }
    if (i == P.no || P.suf[i] < left) return;
    const int k = P.oc[i];
    const Twins& W = *P.W;
    const int* mem = W.mem + W.first[k];
    const uint64_t tk = W.tmc[k];
    for (int c = std::min(P.cap[i], left); c >= 0; --c) {
      if (left - c > P.suf[i + 1]) break;
      if (c > 0) {
        if (!S.repeated_pairs && (tk & used)) continue;
        uint64_t add = 0;
        for (int q = 0; q < c; ++q) add |= bit(mem[q]);
        P.c[k] = (uint8_t)c;
        rec_pick(P, i + 1, left - c, Sm | add, used | tk);
        P.c[k] = 0;
      } else rec_pick(P, i + 1, left, Sm, used);
    }
  }

  // Orbit representatives (indices into subs) of the candidates under the class
  // permutations.
  void reduce(Level& L, int nc, int ng) {
    const int cnt = (int)L.subs.size();
    L.reps.clear();
    if (ng <= 0 || cnt <= 1) { for (int i = 0; i < cnt; ++i) L.reps.push_back(i); return; }
    const uint8_t* cv = L.cv.data();
    const int* cperm = L.cperm.data();
    L.order.resize(cnt); std::iota(L.order.begin(), L.order.end(), 0);
    std::sort(L.order.begin(), L.order.end(), [&](int a, int b) { return std::memcmp(cv + (size_t)a * nc, cv + (size_t)b * nc, nc) < 0; });
    L.u.resize(cnt); for (int i = 0; i < cnt; ++i) L.u[i] = i;
    auto fnd = [&](int x) { while (L.u[x] != x) { L.u[x] = L.u[L.u[x]]; x = L.u[x]; } return x; };
    uint8_t img[MAXS];
    for (int g = 0; g < ng; ++g) {
      const int* pk = cperm + (size_t)g * nc;
      for (int i = 0; i < cnt; ++i) {
        const uint8_t* xi = cv + (size_t)i * nc;
        for (int c = 0; c < nc; ++c) img[pk[c]] = xi[c];
        if (std::memcmp(img, xi, nc) == 0) continue;
        int lo = 0, hi = cnt;
        while (lo < hi) { const int mid = (lo + hi) / 2; if (std::memcmp(cv + (size_t)L.order[mid] * nc, img, nc) < 0) lo = mid + 1; else hi = mid; }
        if (lo == cnt || std::memcmp(cv + (size_t)L.order[lo] * nc, img, nc) != 0) throw std::runtime_error("internal error: image not found");
        const int a = fnd(i), b = fnd(L.order[lo]);
        if (a != b) { if (a < b) L.u[b] = a; else L.u[a] = b; }
      }
    }
    for (int i = 0; i < cnt; ++i) if (fnd(i) == i) L.reps.push_back(i);
  }

  // The parent's group on its classes, when it is not known from the step that made
  // the parent. If the blocks all have distinct colours, every automorphism fixes every
  // block and therefore every class.
  int quotient_group(Level& L) {
    const Twins& W = L.W;
    for (int b = 0; b < nb; ++b) L.pinv[b] = child_binv(b, 0, L.bc);
    {
      int idx[MAXS]; for (int b = 0; b < nb; ++b) idx[b] = b;
      std::sort(idx, idx + nb, [&](int a, int b) {
        if (S.ksz[bsize[a]] != S.ksz[bsize[b]]) return S.ksz[bsize[a]] < S.ksz[bsize[b]];
        return L.pinv[a] < L.pinv[b]; });
      bool distinct = true;
      for (int q = 1; q < nb; ++q) if (S.ksz[bsize[idx[q]]] == S.ksz[bsize[idx[q - 1]]] && L.pinv[idx[q]] == L.pinv[idx[q - 1]]) { distinct = false; break; }
      if (distinct) return 0;
    }
    quotient_setup(W, L.pinv);
    canon.watch = -1;
    canon.initial(canon.parts[0], keys, keys2);
    {
      const Part& P = canon.parts[0];
      bool disc = true;
      for (int p = 0; p < W.nc; p += P.csize[p]) if (P.csize[p] > 1) { disc = false; break; }
      if (disc) return 0;
    }
    canon.run();
    R.canon_calls++; R.canon_leaves += canon.leaves;
    return class_gens(W.nc, L.cperm);
  }

  // ng: the parent's group on its classes (-1 unknown, 0 trivial, > 0 generators in
  // lv[level].cperm). lv[level].W holds the parent's twin classes.
  void gen(int level, int ng) {
    if (R.truncated) return;
    if (interrupt && (++R.candidates & 0x3fff) == 0) interrupt();
    R.level_count[nb]++;
    if (nb == J) { if (connected_all()) complete(); return; }
    Level& L = lv[level];
    Level& C = lv[level + 1];
    const Twins& W = L.W;
    const int nc = W.nc;
    L.bc.ok1 = L.bc.ok2 = 0;
    const int k = seqClass[nb], ksz = S.ksz[k];
    const int Jrem = J - nb;  // including the block being added
    // classes: open ones; those whose deficit equals the blocks left must all join
    uint64_t need = 0; int nneed = 0;
    Pick P; P.L = &L; P.W = &W; P.no = 0; P.nc = nc;
    for (int c = 0; c < nc; ++c) P.c[c] = 0;
    for (int c = 0; c < nc; ++c) {
      const int t0 = W.mem[W.first[c]];
      if (!(openM & bit(t0))) continue;
      if (S.rep[W.type[c]] - tdeg[t0] >= Jrem) {
        if (!S.repeated_pairs && W.size[c] > 1) return;  // twins would share two blocks
        for (int q = 0; q < W.size[c]; ++q) need |= bit(W.mem[W.first[c] + q]);
        nneed += W.size[c]; P.c[c] = (uint8_t)W.size[c];
      } else { P.oc[P.no] = c; P.cap[P.no] = S.repeated_pairs ? W.size[c] : 1; P.no++; }
    }
    if (nneed > ksz) return;
    uint64_t usedNeed = 0;
    if (!S.repeated_pairs) for (uint64_t m = need; m; m &= m - 1) { const int t = ctz(m); if (tm[t] & usedNeed) return; usedNeed |= tm[t]; }
    P.suf[P.no] = 0;
    for (int i = P.no - 1; i >= 0; --i) P.suf[i] = P.suf[i + 1] + P.cap[i];
    const bool last = (nb + 1 == J);
    for (int j = nneed; j <= std::min(ksz, nneed + P.suf[0]); ++j) {
      const int nf = ksz - j;
      int nalloc = 0; L.alloc.clear();
      { int cur[MAXS]; int len = 0; rec_alloc(0, nf, cur, len, L.alloc, nalloc); }
      if (nalloc == 0) continue;
      L.subs.clear(); L.cvn = 0;
      rec_pick(P, 0, j - nneed, need, usedNeed);
      if (L.subs.empty()) continue;
      if (L.subs.size() > 1 && ng < 0) ng = quotient_group(L);
      reduce(L, nc, ng < 0 ? 0 : ng);
      for (size_t si = 0; si < L.reps.size(); ++si) {
        const int ci = L.reps[si];
        const uint64_t Sm = L.subs[ci];
        for (int a = 0; a < nalloc; ++a) {
          const int* fr = L.alloc.data() + (size_t)a * nf;
          add_block(k, Sm, fr, nf);
          const int pre = accept_pre(Sm, L.bc);
          bool ok = pre >= 0 && feasible() && (last || !closed_component(nb - 1));
          int ngc = -1;
          if (ok && !(last && pre == 1)) {
            child_twins(W, L.cv.data() + (size_t)ci * nc, fr, nf, nb - 1, C.W);
            if (pre == 0) ok = accept_refine(last, C.W, Sm, L.bc, C.cperm, ngc);
            else if (ng == 0) ngc = 0;
          }
          if (ok) gen(level + 1, ngc);
          remove_last_block(Sm, nf);
          if (R.truncated) return;
        }
      }
    }
  }

  void run() { lv.assign(J + 2, Level()); lv[0].W.nc = 0; gen(0, 0); }
};

}  // namespace SIBD_NS
#endif
