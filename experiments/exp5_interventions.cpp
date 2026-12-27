#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
using namespace std;
using Vec = array<int, 128>;
constexpr int INF = 10000000;
int ix(int bit) { return countr_zero((unsigned)bit); }
struct Totals {
  long long p = 0, q = 0, assignment = 0, uni = 0, demand = 0, bothinf = 0,
            eq = 0, strict = 0, onlydel = 0, hybdiff = 0, erasediff = 0,
            erbetter = 0;
  int maxgap = 0;
};
uint64_t state = 320261203;
int draw(int k) {
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return (state >> 32) % k;
}
void check(bool cond) {
  if (!cond)
    throw runtime_error("oracle mismatch");
}
void run(int n, const unsigned char *p, Totals (&st)[2]) {
  int N = 1 << n, all = N - 1;
  Vec original_ok{}, original_nonunit{}, cost[2]{}, del[2], erase[2], hyb[2],
      pred[2];
  int w[2][7], adj[7]{}, component[7]{};
  for (int i = 0; i < n; i++) {
    w[0][i] = 1;
    w[1][i] = draw(7);
  }
  for (int mask = 1; mask < N; mask++)
    for (int r = 0; r < 2; r++)
      cost[r][mask] = cost[r][mask & (mask - 1)] + w[r][ix(mask & -mask)];
  for (int r = 0; r < 2; r++) {
    del[r].fill(INF);
    erase[r].fill(INF);
    hyb[r].fill(INF);
    pred[r].fill(INF);
  }
  for (int E = 0; E < N; E++) {
    int R = all ^ E;
    Vec lifted{}, product{}, ok{};
    int heavy = 0;
    for (int M = R;; M = (M - 1) & R) {
      for (int H = E;; H = (H - 1) & E) {
        lifted[M] += p[M | H];
        if (!H)
          break;
      }
      if (!M)
        break;
    }
    for (int b = R; b; b &= b - 1)
      if (lifted[b & -b] != 1)
        heavy |= b & -b;
    ok[0] = 1;
    product[0] = 1;
    // Ascending submasks guarantee that all immedate submasks have been
    // checked.
    for (int K = 0;; K = (K - R) & R) {
      if (K) {
        int x = K & -K;
        product[K] = product[K ^ x] * lifted[x];
        ok[K] = lifted[K] == product[K];
        for (int b = K; b && ok[K]; b &= b - 1)
          ok[K] &= ok[K ^ (b & -b)];
      }
      if (!E) {
        original_ok[K] = ok[K];
        original_nonunit[K] = K & heavy;
      }
      for (int r = 0; r < 2; r++)
        st[r].assignment++;
      if (ok[K] && K) {
        int unit = K & ~heavy, must = K & heavy;
        for (int A = unit;; A = (A - 1) & unit) {
          int S = must | A;
          if (S)
            for (int r = 0; r < 2; r++) {
              int c = cost[r][all ^ K];
              hyb[r][S] = min(hyb[r][S], c);
              if (!E)
                del[r][S] = min(del[r][S], c);
              if (R == K)
                erase[r][S] = min(erase[r][S], c);
            }
          if (!A)
            break;
        }
      }
      if (K == R)
        break;
    }
  }
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++)
      if (p[(1 << i) | (1 << j)]) {
        adj[i] |= 1 << j;
        adj[j] |= 1 << i;
      }
  for (int i = 0; i < n; i++) {
    int C = 1 << i, q = C;
    while (q) {
      int b = q & -q;
      q ^= b;
      int grow = adj[ix(b)] & ~C;
      C |= grow;
      q |= grow;
    }
    component[i] = C;
  }
  for (int r = 0; r < 2; r++) {
    auto &t = st[r];
    t.p++;
    for (int S = 1; S < N; S++) {
      t.q++;
      int C = component[ix(S & -S)];
      if (has_single_bit((unsigned)S))
        pred[r][S] = cost[r][all ^ S];
      if (!(S & ~C) && original_ok[C] && !(original_nonunit[C] & ~S))
        pred[r][S] = min(pred[r][S], cost[r][all ^ C]);
      auto d = del[r][S], e = erase[r][S], h = hyb[r][S];
      t.erasediff += e != pred[r][S];
      t.hybdiff += h != d;
      t.erbetter += e < d;
      if (d == INF && e == INF)
        t.bothinf++;
      else if (d < INF && e == INF)
        t.onlydel++;
      else if (e == d)
        t.eq++;
      else if (e > d) {
        t.strict++;
        t.maxgap = max(t.maxgap, e - d);
      }
      check(h == d && e == pred[r][S] && e >= d);
    }
    int best = INF, via = INF;
    for (int K = 0; K < N; K++) {
      bool all_records = true;
      for (int S = K; S; S = (S - 1) & K)
        if (!original_ok[K] || (original_nonunit[K] & ~S)) {
          all_records = false;
          break;
        }
      bool unit_clique = !original_nonunit[K];
      for (int b = K; b && unit_clique; b &= b - 1) {
        int x = b & -b;
        unit_clique &= !(K & ~(adj[ix(x)] | x));
      }
      bool character = popcount((unsigned)K) <= 1 || unit_clique;
      check(character == all_records);
      t.uni++;
      if (all_records)
        best = min(best, cost[r][all ^ K]);
      if (character)
        via = min(via, cost[r][all ^ K]);
    }
    check(best == via);
    for (int sample = 0; sample < 5; sample++) {
      int rec[4] = {}, q = 1 + draw(4), P = 0, I = all;
      for (int j = 0; j < q; j++) {
        rec[j] = 1 + draw(N - 1);
        P |= rec[j];
        I &= rec[j];
      }
      int truth = INF;
      for (int K = P;; K = (K + 1) | P) {
        bool works = original_ok[K];
        for (int j = 0; j < q; j++)
          works &= !(original_nonunit[K] & ~rec[j]);
        if (works)
          truth = min(truth, cost[r][all ^ K]);
        if (K == all)
          break;
      }
      int guess = (original_nonunit[P] & ~I) ? INF : del[r][P];
      check(guess == truth);
      t.demand++;
    }
  }
}
int main() {
  ifstream in("polynomials.bin", ios::binary);
  check(bool(in));
  Totals s[2];
  unsigned char p[128];
  for (int n; (n = in.get()) != EOF;) {
    in.read((char *)p, 1 << n);
    check(bool(in));
    run(n, p, s);
  }
  for (int r = 0; r < 2; r++) {
    auto t = s[r];
    cout << "reg=" << r << " polynomials=" << t.p << " records=" << t.q
         << " mixed_assignments=" << t.assignment << " universal_K=" << t.uni
         << " demand_families=" << t.demand << " both_infinite=" << t.bothinf
         << " equal_finite=" << t.eq << " strict_finite=" << t.strict
         << " only_deletion_finite=" << t.onlydel
         << " erasure_cheaper=" << t.erbetter << " max_finite_gap=" << t.maxgap
         << " hybrid_difference=" << t.hybdiff
         << " component_difference=" << t.erasediff << "\n";
  }
}
