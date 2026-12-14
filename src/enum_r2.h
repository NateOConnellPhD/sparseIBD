// Replication-two designs on the block multigraph. When every treatment lies in two
// blocks, a design is a multigraph on the blocks with one edge per treatment, and two
// treatments sharing both of their blocks are parallel edges. Generation adds one
// block at a time: the new block closes open treatments of earlier blocks (open
// treatments are counted per block, since those of one block are interchangeable)
// and opens new ones. Canonical construction path as in enum_fast.h: intermediate
// designs are connected; the block removed is a removable block (not a cut vertex)
// of the largest size, then with the most open treatments, then the largest
// fingerprint, then the last in the canonical labelling.
#ifndef SPARSEIBD_ENUM_R2_H
#define SPARSEIBD_ENUM_R2_H

#include "enum_fast.h"

namespace SIBD_NS {

enum { ML = 8 };  // largest edge multiplicity supported

// Canonical labelling of a vertex-coloured multigraph given by multiplicity layers:
// lay[l][v] = set of w with mult(v, w) > l.
class MCanon {
 public:
  int n = 0, nl = 1;
  const uint64_t (*lay)[MAXS] = nullptr;
  struct P { int lab[MAXS], inv[MAXS], cell[MAXS], csize[MAXS]; };
  P parts[MAXS + 1];
  int prefix[MAXS + 1];
  int queue[MAXS * 4]; int qn = 0; char inQ[MAXS] = {0};
  int cntv[MAXS], tmp[MAXS], tcells[MAXS]; char cmark[MAXS] = {0};
  std::vector<uint8_t> gens; int ngens = 0;
  uint64_t firstCert[ML * MAXS], bestCert[ML * MAXS], curCert[ML * MAXS];
  int firstLab[MAXS], bestLab[MAXS];
  bool haveFirst = false;
  long long leaves = 0;
  int uf[MAXS + 1][MAXS];
  int watch = -1, code = 0;

  inline int count(int v, uint64_t W) const {
    int c = popc(lay[0][v] & W);
    for (int l = 1; l < nl; ++l) { const uint64_t x = lay[l][v] & W; if (!x) break; c += popc(x); }
    return c;
  }

  // key: small nonnegative colours (equal keys share a cell, cells in key order).
  void initial(P& Pt, const int* key) {
    for (int i = 0; i < n; ++i) {
      const int kv = key[i]; int q = i - 1;
      while (q >= 0 && key[Pt.lab[q]] > kv) { Pt.lab[q + 1] = Pt.lab[q]; --q; }
      Pt.lab[q + 1] = i;
    }
    int start = 0;
    for (int p = 0; p < n; ++p) {
      const int v = Pt.lab[p];
      if (p > 0 && key[v] != key[Pt.lab[p - 1]]) { Pt.csize[start] = p - start; start = p; }
      Pt.cell[v] = start; Pt.inv[v] = p;
    }
    if (n > 0) Pt.csize[start] = n - start;
    qn = 0;
    for (int s = 0; s < n; s += Pt.csize[s]) { queue[qn++] = s; inQ[s] = 1; }
    refine(Pt);
  }

  void refine(P& Pt) {
    int qh = 0;
    while (qh < qn) {
      const int W = queue[qh++]; inQ[W] = 0;
      const int wsz = Pt.csize[W];
      uint64_t wm = 0;
      for (int p = W; p < W + wsz; ++p) wm |= bit(Pt.lab[p]);
      uint64_t nbr = 0;
      for (uint64_t m = wm; m; m &= m - 1) nbr |= lay[0][ctz(m)];
      int ntc = 0;
      for (uint64_t m = nbr; m; m &= m - 1) {
        const int c = Pt.cell[ctz(m)];
        if (Pt.csize[c] > 1 && !cmark[c]) { cmark[c] = 1; tcells[ntc++] = c; }
      }
      if (ntc > 1) std::sort(tcells, tcells + ntc);
      for (int ti = 0; ti < ntc; ++ti) {
        const int c = tcells[ti];
        cmark[c] = 0;
        const int sz = Pt.csize[c];
        int* L = Pt.lab + c;
        int cmin = 1 << 30, cmax = 0;
        for (int p = 0; p < sz; ++p) { const int k = count(L[p], wm); cntv[p] = k; cmin = std::min(cmin, k); cmax = std::max(cmax, k); }
        if (cmin == cmax) continue;
        for (int p = 1; p < sz; ++p) {
          const int kv = cntv[p], vv = L[p]; int q = p - 1;
          while (q >= 0 && cntv[q] > kv) { cntv[q + 1] = cntv[q]; L[q + 1] = L[q]; --q; }
          cntv[q + 1] = kv; L[q + 1] = vv;
        }
        int s0 = 0;
        for (int p = 0; p <= sz; ++p) {
          if (p < sz) Pt.inv[L[p]] = c + p;
          if (p == sz || (p > s0 && cntv[p] != cntv[s0])) {
            Pt.csize[c + s0] = p - s0;
            for (int q = s0; q < p; ++q) Pt.cell[L[q]] = c + s0;
            if (!inQ[c + s0]) { inQ[c + s0] = 1; queue[qn++] = c + s0; }
            s0 = p;
          }
        }
        if (watch >= 0 && c + sz == n) {
          const int lastc = Pt.cell[Pt.lab[n - 1]];
          if (Pt.cell[watch] != lastc) {
            code = -1;
            for (int i = qh; i < qn; ++i) inQ[queue[i]] = 0;
            for (int t2 = ti + 1; t2 < ntc; ++t2) cmark[tcells[t2]] = 0;
            qn = 0; return;
          }
        }
      }
    }
    qn = 0;
  }

  void individualize(P& Pt, int v) {
    const int c = Pt.cell[v], sz = Pt.csize[c];
    const int p = Pt.inv[v], u = Pt.lab[c];
    Pt.lab[c] = v; Pt.lab[p] = u; Pt.inv[v] = c; Pt.inv[u] = p;
    Pt.csize[c] = 1; Pt.csize[c + 1] = sz - 1;
    for (int q = c + 1; q < c + sz; ++q) Pt.cell[Pt.lab[q]] = c + 1;
    qn = 0; queue[qn++] = c; inQ[c] = 1;
    refine(Pt);
  }

  void certificate(const P& Pt, uint64_t* cert) const {
    for (int l = 0; l < nl; ++l) for (int v = 0; v < n; ++v) {
      uint64_t row = 0;
      for (uint64_t m = lay[l][v]; m; m &= m - 1) row |= bit(Pt.inv[ctz(m)]);
      cert[l * n + Pt.inv[v]] = row;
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
  void leaf(const P& Pt) {
    ++leaves;
    const int k = nl * n;
    certificate(Pt, curCert);
    if (!haveFirst) {
      haveFirst = true;
      std::memcpy(firstCert, curCert, sizeof(uint64_t) * k); std::memcpy(bestCert, curCert, sizeof(uint64_t) * k);
      std::memcpy(firstLab, Pt.lab, sizeof(int) * n); std::memcpy(bestLab, Pt.lab, sizeof(int) * n);
      return;
    }
    if (compare(curCert, firstCert, k) == 0) addAut(firstLab, Pt.lab);
    const int c = compare(curCert, bestCert, k);
    if (c == 0) { if (std::memcmp(bestLab, firstLab, sizeof(int) * n) != 0) addAut(bestLab, Pt.lab); }
    else if (c < 0) { std::memcpy(bestCert, curCert, sizeof(uint64_t) * k); std::memcpy(bestLab, Pt.lab, sizeof(int) * n); }
  }
  int find(int* u, int x) { while (u[x] != x) { u[x] = u[u[x]]; x = u[x]; } return x; }
  void search(int depth) {
    P& Pt = parts[depth];
    int tc = -1, tsz = n + 1;
    for (int p = 0; p < n; p += Pt.csize[p]) if (Pt.csize[p] > 1 && Pt.csize[p] < tsz) { tc = p; tsz = Pt.csize[p]; }
    if (tc < 0) { leaf(Pt); return; }
    int cand[MAXS];
    for (int i = 0; i < tsz; ++i) cand[i] = Pt.lab[tc + i];
    int* u = uf[depth];
    for (int i = 0; i < tsz; ++i) u[cand[i]] = cand[i];
    int gdone = 0, explored[MAXS], ne = 0;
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
      P& Q = parts[depth + 1];
      std::memcpy(&Q, &Pt, sizeof(P));
      prefix[depth] = w;
      individualize(Q, w);
      search(depth + 1);
    }
  }
  void run() { ngens = 0; gens.clear(); haveFirst = false; leaves = 0; search(0); }
  void orbits(int* u) {
    for (int v = 0; v < n; ++v) u[v] = v;
    for (int k = 0; k < ngens; ++k) {
      const uint8_t* g = gens.data() + (size_t)k * n;
      for (int v = 0; v < n; ++v) { const int a = find(u, v), b = find(u, g[v]); if (a != b) { if (a < b) u[b] = a; else u[a] = b; } }
    }
  }
};

class EnumR2 {
 public:
  EnumSpec S;
  EnumResult R;
  int K = 0, N = 0, J = 0, maxK = 0, nlay = 1;
  int pend_dir = 1;
  // state: blocks 0..nb-1
  int nb = 0, created = 0;
  int bclass[MAXS], stubs[MAXS], usedK[MAXS];
  uint8_t mult[MAXS][MAXS];
  uint64_t lay[ML][MAXS];
  MCanon canon;
  std::function<void()> interrupt;
  std::vector<double> Cbuf, Xbuf;

  explicit EnumR2(const EnumSpec& spec) : S(spec) {
    if (S.rep.size() != 1 || S.rep[0] != 2) throw std::runtime_error("EnumR2 needs every treatment replicated twice");
    K = (int)S.ksz.size(); N = S.nrep[0];
    long long ib = 0;
    for (int k = 0; k < K; ++k) { if (S.ksz[k] < 1 || S.nsize[k] < 0) throw std::runtime_error("bad block size"); J += S.nsize[k]; ib += (long long)S.ksz[k] * S.nsize[k]; maxK = std::max(maxK, S.ksz[k]); }
    if (ib != 2LL * N) throw std::runtime_error("total replication must equal total block size");
    if (J > MAXS) throw std::runtime_error("exhaustive enumeration supports at most 64 blocks");
    if (J < 2) throw std::runtime_error("replication two needs at least two blocks");
    nlay = S.repeated_pairs ? std::min<int>(maxK, ML) : 1;
    if (S.repeated_pairs && maxK > ML) throw std::runtime_error("block sizes above 8 with repeated pairs are not supported");
    for (int i = 0; i < MAXS; ++i) { usedK[i] = 0; stubs[i] = 0; for (int j = 0; j < MAXS; ++j) mult[i][j] = 0; }
    for (int l = 0; l < ML; ++l) for (int i = 0; i < MAXS; ++i) lay[l][i] = 0;
    const int ns = (int)S.rho.size();
    R.best_Q.assign(ns, std::numeric_limits<double>::infinity());
    R.best_t.assign(ns, {}); R.best_b.assign(ns, {});
    R.level_count.assign(J + 1, 0);
  }

  inline uint64_t allB() const { return nb == 64 ? ~(uint64_t)0 : bit(nb) - 1; }

  // x[v] stubs of block v close onto the new block; f new stubs open at it.
  void add_block(int k, const uint8_t* x, int f) {
    const int w = nb++;
    bclass[w] = k; usedK[k]++;
    for (int v = 0; v < w; ++v) {
      const int c = x[v];
      mult[v][w] = mult[w][v] = (uint8_t)c;
      if (!c) continue;
      stubs[v] -= c;
      for (int l = 0; l < c && l < nlay; ++l) { lay[l][v] |= bit(w); lay[l][w] |= bit(v); }
    }
    stubs[w] = f; created += f;
  }
  void remove_last_block(const uint8_t* x) {
    const int w = nb - 1;
    for (int v = 0; v < w; ++v) {
      const int c = x[v];
      mult[v][w] = mult[w][v] = 0;
      if (!c) continue;
      stubs[v] += c;
      for (int l = 0; l < c && l < nlay; ++l) { lay[l][v] &= ~bit(w); lay[l][w] &= ~bit(v); }
    }
    created -= stubs[w];
    for (int l = 0; l < nlay; ++l) lay[l][w] = 0;
    stubs[w] = 0; usedK[bclass[w]]--; nb--;
  }

  // Removable: not a cut vertex of the block graph (open treatments do not connect).
  bool removable(int b) const {
    if (nb == 1) return true;
    const uint64_t target = allB() & ~bit(b);
    uint64_t visited = target & (~target + 1), frontier = visited;
    while (frontier) {
      uint64_t nbr = 0;
      for (uint64_t m = frontier; m; m &= m - 1) nbr |= lay[0][ctz(m)];
      nbr &= target & ~visited;
      visited |= nbr; frontier = nbr;
    }
    return visited == target;
  }
  inline int pkey(int p) const { return pend_dir > 0 ? p : maxK - p; }

  // Blocks that are not cut vertices of the block graph, in one depth-first search.
  uint64_t noncut_all() const {
    if (nb <= 1) return allB();
    int disc[MAXS], low[MAXS], par[MAXS]; uint64_t rest[MAXS];
    for (int v = 0; v < nb; ++v) disc[v] = -1;
    uint64_t art = 0;
    int stk[MAXS], sp = 0, time = 0, rootKids = 0;
    stk[sp++] = 0; disc[0] = low[0] = time++; par[0] = -1; rest[0] = lay[0][0];
    while (sp) {
      const int v = stk[sp - 1];
      if (rest[v]) {
        const int u = ctz(rest[v]); rest[v] &= rest[v] - 1;
        if (disc[u] < 0) {
          par[u] = v; disc[u] = low[u] = time++; rest[u] = lay[0][u]; stk[sp++] = u;
          if (v == 0) rootKids++;
        } else if (u != par[v]) low[v] = std::min(low[v], disc[u]);
      } else {
        --sp;
        if (sp) {
          const int p = stk[sp - 1];
          low[p] = std::min(low[p], low[v]);
          if (p != 0 && low[v] >= disc[p]) art |= bit(p);
        }
      }
    }
    if (rootKids >= 2) art |= 1;
    return allB() & ~art;
  }

  static inline uint64_t mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL; x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL; return x ^ (x >> 31);
  }
  // First fingerprint: the multiset of (multiplicity, size, open treatments) over the
  // block's neighbours. Second: closed walks of lengths 3 and 4 with multiplicities.
  long long inv1(int b) const {
    uint64_t h = 0;
    for (uint64_t m = lay[0][b]; m; m &= m - 1) {
      const int w = ctz(m);
      h += mix(((uint64_t)mult[b][w] << 40) | ((uint64_t)S.ksz[bclass[w]] << 20) | (uint64_t)stubs[w]);
    }
    return (long long)(h >> 1);
  }
  long long walks(int b) const {
    if (nlay == 1) {
      // h2[c] = common neighbours of b and c
      const uint64_t nbb = lay[0][b];
      uint64_t reach = 0;
      for (uint64_t m = nbb; m; m &= m - 1) reach |= lay[0][ctz(m)];
      long long w3 = 0, w4 = 0;
      for (uint64_t m = reach; m; m &= m - 1) {
        const int c = ctz(m); const long long h = popc(nbb & lay[0][c]);
        w4 += h * h; if (nbb & bit(c)) w3 += h;
      }
      return (w3 << 32) + std::min<long long>(w4, 0xffffffffLL);
    }
    long long h2[MAXS];
    uint64_t reach = 0;
    for (uint64_t m = lay[0][b]; m; m &= m - 1) {
      const int c1 = ctz(m); const int w = mult[b][c1];
      for (uint64_t m2 = lay[0][c1]; m2; m2 &= m2 - 1) {
        const int c = ctz(m2);
        if (!(reach & bit(c))) { reach |= bit(c); h2[c] = 0; }
        h2[c] += (long long)w * mult[c1][c];
      }
    }
    long long w3 = 0, w4 = 0;
    for (uint64_t m = reach; m; m &= m - 1) { const int c = ctz(m); w3 += h2[c] * mult[b][c]; w4 += h2[c] * h2[c]; }
    return (w3 << 32) + std::min<long long>(w4, 0xffffffffLL);
  }

  // Colours: removable blocks after the others (when rem is given), then size, open
  // treatments and the fingerprint tier (0, 1, 2).
  int keys[MAXS];
  void make_keys(const char* rem, const int* top, const long long* topW, int ntop) {
    const int big = (maxK + 1) * (maxK + 1);
    for (int v = 0; v < nb; ++v)
      keys[v] = 3 * ((rem && rem[v] ? big : 0) + S.ksz[bclass[v]] * (maxK + 1) + pkey(stubs[v]));
    for (int i = 0; i < ntop; ++i) keys[top[i]] += (int)topW[i];
  }
  void setup() { canon.n = nb; canon.nl = nlay; canon.lay = lay; }

  void canonize() {
    setup();
    make_keys(nullptr, nullptr, nullptr, 0);
    canon.watch = -1;
    canon.initial(canon.parts[0], keys);
    canon.run();
    R.canon_calls++; R.canon_leaves += canon.leaves;
  }

  int top[MAXS]; long long topW[MAXS]; char status[MAXS], rem[MAXS];
  // fixed_out: the new block was singled out by invariants alone, so every automorphism
  // of the child fixes it.
  bool fixed_out = false;
  // The child's non-cut blocks, computed at most once per child (valid when ncValid).
  uint64_t ncChild = 0; bool ncValid = false;
  inline bool removable_c(int b) {
    if (!ncValid) { ncChild = noncut_all(); ncValid = true; }
    return (ncChild >> b) & 1;
  }
  bool accept(const uint8_t* x, uint64_t noncutP, std::vector<uint8_t>& gens_out, int& ngens_out) {
    ngens_out = -1; fixed_out = false; ncValid = false;
    const int bnew = nb - 1;
    const int sb = S.ksz[bclass[bnew]], pb = pkey(stubs[bnew]);
    // status: 1 removable, 0 not, 2 unknown. A parent block that was not a cut vertex
    // stays removable unless the new block hangs on it alone.
    int special = -1;
    if (bnew >= 2) {
      uint64_t nz = lay[0][bnew];
      if (nz && !(nz & (nz - 1))) special = ctz(nz);
    }
    // blocks that outrank the new block (larger size, or equal size and more open
    // treatments) must not be removable; those of equal rank form the top tier
    int tierN = 0, nlate = 0; int tier[MAXS], late[MAXS];
    for (int b = 0; b < bnew; ++b) {
      const int sz = S.ksz[bclass[b]];
      if (sz < sb) { status[b] = 2; continue; }
      const int pk = pkey(stubs[b]);
      if (sz == sb && pk < pb) { status[b] = 2; continue; }
      int st = 2;
      if (bnew == 1) st = 1;
      else if (b == special) st = 0;
      else if (noncutP & bit(b)) st = 1;
      status[b] = st;
      if (sz > sb || pk > pb) { if (st == 1) return false; if (st == 2) late[nlate++] = b; }
      else if (st != 0) tier[tierN++] = b;
    }
    for (int i = 0; i < nlate; ++i) { const int b = late[i]; status[b] = removable_c(b) ? 1 : 0; if (status[b] == 1) return false; }
    {
      int q = 0;
      for (int i = 0; i < tierN; ++i) {
        const int b = tier[i];
        if (status[b] == 2) status[b] = removable_c(b) ? 1 : 0;
        if (status[b] == 1) tier[q++] = b;
      }
      tierN = q;
    }
    if (tierN == 0) { fixed_out = true; return true; }
    const long long a1 = inv1(bnew);
    long long i1[MAXS]; bool tie1 = false;
    for (int i = 0; i < tierN; ++i) { i1[i] = inv1(tier[i]); if (i1[i] > a1) return false; if (i1[i] == a1) tie1 = true; }
    if (!tie1) { fixed_out = true; return true; }
    const long long a2 = walks(bnew);
    bool tie2 = false;
    for (int i = 0; i < tierN; ++i) if (i1[i] == a1) { const long long w = walks(tier[i]); if (w > a2) return false; if (w == a2) tie2 = true; }
    if (!tie2) { fixed_out = true; return true; }
    for (int b = 0; b < bnew; ++b) {
      if (status[b] == 2) status[b] = (b == special && bnew >= 2) ? 0 : (bnew == 1 || (noncutP & bit(b))) ? 1 : removable_c(b) ? 1 : 0;
      rem[b] = status[b];
    }
    rem[bnew] = 1;
    // key2: 2 for top-tier blocks with the largest fingerprints (those equal to the new
    // block's), 1 for the rest of the top tier; the order matches the tests above
    int ntop = 0;
    top[ntop] = bnew; topW[ntop] = 2; ntop++;
    for (int i = 0; i < tierN; ++i) {
      const int b = tier[i];
      const bool mx = (i1[i] == a1) && walks(b) == a2;
      top[ntop] = b; topW[ntop] = mx ? 2 : 1; ntop++;
    }
    setup();
    make_keys(rem, top, topW, ntop);
    MCanon::P& P = canon.parts[0];
    // the new block starts in the last cell; stop as soon as refinement moves it out
    canon.watch = bnew; canon.code = 0;
    canon.initial(P, keys);
    canon.watch = -1;
    if (canon.code < 0) return false;
    const int n = nb;
    const int xs = P.cell[P.lab[n - 1]];
    if (P.cell[bnew] != xs) return false;
    if (P.csize[xs] == 1) {
      bool disc = true;
      for (int p = 0; p < n; p += P.csize[p]) if (P.csize[p] > 1) { disc = false; break; }
      if (disc) { gens_out.clear(); ngens_out = 0; }
      return true;
    }
    canon.run();
    R.canon_calls++; R.canon_leaves += canon.leaves;
    const int m = canon.bestLab[n - 1];
    int u[MAXS]; canon.orbits(u);
    if (canon.find(u, m) != canon.find(u, bnew)) return false;
    gens_out.assign(canon.gens.begin(), canon.gens.begin() + (size_t)canon.ngens * n);
    ngens_out = canon.ngens;
    return true;
  }

  // Completion: open treatments need one more block each, new treatments two; the
  // remaining blocks must take them without putting a treatment twice in one block.
  bool feasible() const {
    const int Jrem = J - nb;
    if (Jrem == 0) return true;
    int open = 0;
    for (int v = 0; v < nb; ++v) open += stubs[v];
    if (open == 0) return false;
    const int fresh = N - created;
    if (fresh > 0 && Jrem < 2) return false;
    // Gale-Ryser with demands: 'fresh' twos then 'open' ones
    long long lhs = 0; int k = 0;
    for (int i = 0; i < fresh + open; ++i) {
      ++k; lhs += (i < fresh) ? 2 : 1;
      long long rhs = 0;
      for (int s = 0; s < K; ++s) rhs += (long long)(S.nsize[s] - usedK[s]) * std::min(S.ksz[s], k);
      if (lhs > rhs) return false;
    }
    return true;
  }

  // Criterion of the complete design: build the incidence and use the Cholesky route.
  int tbl[2 * 64 * 64][2]; // treatment -> (block, block)
  double design_Q(double rho, double zeta, int Nn) {
    std::vector<double>& C = Cbuf; std::vector<double>& X = Xbuf;
    C.assign((size_t)Nn * Nn, 0.0);
    // blocks' member lists
    std::vector<std::vector<int>> mem(nb);
    for (int t = 0; t < Nn; ++t) { mem[tbl[t][0]].push_back(t); mem[tbl[t][1]].push_back(t); }
    for (int b = 0; b < nb; ++b) {
      const double w = 1.0 / (mem[b].size() + rho);
      for (int i : mem[b]) for (int j : mem[b]) C[(size_t)i * Nn + j] -= w;
    }
    for (int t = 0; t < Nn; ++t) C[(size_t)t * Nn + t] += 2 + zeta;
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
    int Nn = 0;
    for (int v = 0; v < nb; ++v) for (int w = v + 1; w < nb; ++w) for (int c = 0; c < mult[v][w]; ++c) { tbl[Nn][0] = v; tbl[Nn][1] = w; Nn++; }
    if (S.keep_designs) {
      std::vector<int> pr;
      for (int t = 0; t < Nn; ++t) { pr.push_back(t); pr.push_back(tbl[t][0]); pr.push_back(t); pr.push_back(tbl[t][1]); }
      R.designs.push_back(std::move(pr));
    }
    for (size_t s = 0; s < S.rho.size(); ++s) {
      const double q = design_Q(S.rho[s], S.zeta[s], Nn);
      if (S.keep_values) R.values.push_back(q);
      if (q < R.best_Q[s] - 1e-12) {
        R.best_Q[s] = q;
        std::vector<int>& bt = R.best_t[s]; std::vector<int>& bb = R.best_b[s];
        bt.clear(); bb.clear();
        for (int t = 0; t < Nn; ++t) { bt.push_back(t); bb.push_back(tbl[t][0]); bt.push_back(t); bb.push_back(tbl[t][1]); }
      }
    }
  }

  // Precheck from the parent: a parent block that stays removable must not outrank
  // the new block (size class k, f new open treatments).
  bool precheck(const uint8_t* x, uint64_t noncut, int k, int f) const {
    if (nb <= 1) return true;
    int cnt = 0, who = -1;
    for (int v = 0; v < nb; ++v) if (x[v]) { cnt++; who = v; }
    const int special = (cnt == 1) ? who : -1;
    const int pf = pkey(f);
    for (uint64_t m = noncut; m; m &= m - 1) {
      const int b = ctz(m);
      if (b == special) continue;
      const int sz = S.ksz[bclass[b]];
      if (sz > S.ksz[k]) return false;
      if (sz == S.ksz[k] && pkey(stubs[b] - x[b]) > pf) return false;
    }
    return true;
  }

  struct Level {
    std::vector<uint8_t> xs;   // candidate closing vectors, nb bytes each
    std::vector<uint8_t> reps;
    std::vector<uint8_t> gens, childGens;
    std::vector<int> order, u;
  };
  std::vector<Level> lv;

  // Orbit representatives of closing vectors under the parent's group.
  void reduce(Level& L, int cnt, const uint8_t* g, int ng) {
    const int n = nb;
    L.reps.clear();
    if (ng <= 0 || cnt <= 1) { L.reps.assign(L.xs.begin(), L.xs.begin() + (size_t)cnt * n); return; }
    L.order.resize(cnt); std::iota(L.order.begin(), L.order.end(), 0);
    auto less = [&](int a, int b) { return std::memcmp(L.xs.data() + (size_t)a * n, L.xs.data() + (size_t)b * n, n) < 0; };
    std::sort(L.order.begin(), L.order.end(), less);
    L.u.resize(cnt); for (int i = 0; i < cnt; ++i) L.u[i] = i;
    auto fnd = [&](int x) { while (L.u[x] != x) { L.u[x] = L.u[L.u[x]]; x = L.u[x]; } return x; };
    uint8_t img[MAXS];
    for (int k = 0; k < ng; ++k) {
      const uint8_t* gk = g + (size_t)k * n;
      for (int i = 0; i < cnt; ++i) {
        const uint8_t* xi = L.xs.data() + (size_t)i * n;
        for (int v = 0; v < n; ++v) img[gk[v]] = xi[v];
        if (std::memcmp(img, xi, n) == 0) continue;
        int lo = 0, hi = cnt;
        while (lo < hi) { const int mid = (lo + hi) / 2; if (std::memcmp(L.xs.data() + (size_t)L.order[mid] * n, img, n) < 0) lo = mid + 1; else hi = mid; }
        if (lo == cnt || std::memcmp(L.xs.data() + (size_t)L.order[lo] * n, img, n) != 0) throw std::runtime_error("internal error: image not found");
        const int a = fnd(i), b = fnd(L.order[lo]);
        if (a != b) { if (a < b) L.u[b] = a; else L.u[a] = b; }
      }
    }
    for (int i = 0; i < cnt; ++i) if (fnd(i) == i) L.reps.insert(L.reps.end(), L.xs.begin() + (size_t)i * n, L.xs.begin() + (size_t)(i + 1) * n);
  }

  // Enumerate closing vectors x with sum j, x[v] <= stubs[v] (<= 1 without repeated
  // pairs), keeping only those that pass the precheck. The precheck is built into the
  // bounds: a parent block that stays removable must not outrank the new block, so a
  // removable block of larger size forbids everything except closing onto that block
  // alone, and a removable block of the same size with more than f open treatments
  // must receive enough of the new block to fall to f, unless it alone receives it.
  struct CloseCtx { Level* L; int* cnt; int vs[MAXS], lo[MAXS], cap[MAXS], suf[MAXS + 1], sufLo[MAXS + 1], nv, nz; uint8_t x[MAXS]; };
  void push(CloseCtx& C) { C.L->xs.insert(C.L->xs.end(), C.x, C.x + nb); (*C.cnt)++; }
  void rec_close(CloseCtx& C, int i, int left) {
    if (i == C.nv) { if (left == 0 && C.nz >= 2) push(C); return; }
    if (C.suf[i] < left || C.sufLo[i] > left) return;
    const int v = C.vs[i];
    const int hi = std::min(C.cap[i], left - C.sufLo[i + 1]);
    for (int c = hi; c >= C.lo[i]; --c) {
      if (left - c > C.suf[i + 1]) break;
      C.x[v] = (uint8_t)c; if (c) C.nz++;
      rec_close(C, i + 1, left - c);
      if (c) C.nz--;
    }
    C.x[v] = 0;
  }
  void closings(Level& L, int j, int k, int f, uint64_t noncut, int& cnt) {
    cnt = 0;
    L.xs.clear();
    const int cap1 = S.repeated_pairs ? 1 << 20 : 1;
    CloseCtx C; C.L = &L; C.cnt = &cnt; C.nv = 0; C.nz = 0;
    for (int v = 0; v < nb; ++v) C.x[v] = 0;
    const bool constrained = nb > 1;
    // larger removable blocks, and lower bounds for same-size removable blocks
    int nbig = 0, big = -1; int need[MAXS];
    for (int v = 0; v < nb; ++v) {
      need[v] = 0;
      if (!constrained || !(noncut & bit(v))) continue;
      const int sz = S.ksz[bclass[v]];
      if (sz > S.ksz[k]) { nbig++; big = v; }
      else if (sz == S.ksz[k] && stubs[v] > f) need[v] = stubs[v] - f;
    }
    // concentrated closings: all j onto one block u (the exempt block)
    for (int u = 0; u < nb; ++u) {
      if (std::min(stubs[u], cap1) < j || j == 0) continue;
      if (nbig > 1 || (nbig == 1 && big != u)) continue;
      bool ok = true;
      for (int v = 0; v < nb && ok; ++v) if (v != u && need[v] > 0) ok = false;
      if (!ok) continue;
      C.x[u] = (uint8_t)j; push(C); C.x[u] = 0;
    }
    if (nbig > 0 || j < 2) return;
    for (int v = 0; v < nb; ++v) if (stubs[v] > 0) {
      const int cp = std::min(stubs[v], cap1);
      if (need[v] > cp) return;
      C.vs[C.nv] = v; C.cap[C.nv] = cp; C.lo[C.nv] = need[v]; C.nv++;
    }
    C.suf[C.nv] = 0; C.sufLo[C.nv] = 0;
    for (int i = C.nv - 1; i >= 0; --i) { C.suf[i] = C.suf[i + 1] + C.cap[i]; C.sufLo[i] = C.sufLo[i + 1] + C.lo[i]; }
    rec_close(C, 0, j);
  }

  void gen(int level, const std::vector<uint8_t>* given, int ngiven, uint64_t ncGiven = 0, bool ncKnown = false) {
    if (R.truncated) return;
    if (interrupt && (++R.candidates & 0x3fff) == 0) interrupt();
    R.level_count[nb]++;
    if (nb == J) { complete(); return; }
    Level& L = lv[level];
    const int n = nb;
    int ng = -1;
    if (nb == 0) ng = 0;
    if (ngiven >= 0) { if (ngiven > 0) L.gens.assign(given->begin(), given->end()); ng = ngiven; }
    const uint64_t noncut = nb > 1 ? (ncKnown ? ncGiven : noncut_all()) : 0;
    int open = 0; for (int v = 0; v < nb; ++v) open += stubs[v];
    for (int k = 0; k < K; ++k) {
      if (usedK[k] >= S.nsize[k]) continue;
      const int ksz = S.ksz[k];
      const int jmin = (nb == 0) ? 0 : 1;
      for (int j = jmin; j <= std::min(ksz, open); ++j) {
        const int f = ksz - j;
        if (created + f > N) continue;
        int cnt = 0;
        if (nb == 0) { L.xs.clear(); cnt = 1; }
        else closings(L, j, k, f, noncut, cnt);
        if (cnt == 0) continue;
        if (cnt > 1 && ng < 0) {
          canonize();
          L.gens.assign(canon.gens.begin(), canon.gens.begin() + (size_t)canon.ngens * n);
          ng = canon.ngens;
        }
        if (nb == 0) L.reps.clear(); else reduce(L, cnt, L.gens.data(), ng < 0 ? 0 : ng);
        const int nrep = nb == 0 ? 1 : (int)(L.reps.size() / n);
        for (int r = 0; r < nrep; ++r) {
          uint8_t xr[MAXS];
          for (int v = 0; v < nb; ++v) xr[v] = L.reps[(size_t)r * n + v];
          add_block(k, xr, f);
          int ngc = -1;
          if (feasible() && accept(xr, noncut, L.childGens, ngc)) {
            // A child whose new block is fixed by every automorphism has, restricted to the
            // parent, automorphisms of the parent; with a trivial parent group it has none.
            if (ngc < 0 && fixed_out && ng == 0) ngc = 0;
            gen(level + 1, ngc > 0 ? &L.childGens : nullptr, ngc, ncChild, ncValid);
          }
          remove_last_block(xr);
          if (R.truncated) return;
        }
      }
    }
  }

  void run() { lv.assign(J + 2, Level()); gen(0, nullptr, -1); }
};

}  // namespace SIBD_NS
#endif
