// Exact integer frontiers and minimum feasible budgets for E6.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <climits>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <sched.h>
#include <set>
#include <sstream>
#include <sys/resource.h>
#include <tuple>
#include <unordered_map>
#include <vector>
using namespace std;
namespace frontiers {
#ifdef FRONTIER_BENCH
constexpr int DIM = 31;
std::array<uint64_t, DIM> gate_trials{}, leaf_inserts{};
// Count each admitted gate candidate passed to the dominance/deduplication table.
#define FRONTIER_TRIAL(b) (++gate_trials[b])
#else
constexpr int DIM = 11;
#define FRONTIER_TRIAL(b) ((void)0)
#endif
using Hist = array<int, DIM>;
struct Entry {
  Hist q{};
  int w = 0;
  bool operator==(Entry const &y) const { return w == y.w && q == y.q; }
};
struct Hash {
  size_t operator()(Entry const &e) const {
    size_t x = e.w + 3;
    for (int v : e.q)
      x = (x * 1000003u) ^ v;
    return x ^ (x >> 29);
  }
};
using Table = unordered_map<Entry, int, Hash>;
using Group = tuple<int, int, int>;
map<Group, unique_ptr<Table>> memo;
void insert(Table &out, Entry const &e, int a) {
  auto [i, fresh] = out.emplace(e, a);
  if (!fresh && a < i->second)
    i->second = a;
}
int external(int s) { return s >= 2 ? -1 : 0; }
int separated(int sl, int sr, int wl, int wr) {
  if (sl && sr)
    return -1;
  return sl ? wl : sr ? wr : max(wl, wr);
}
Table const &dp(int b, int s, int u) {
  Group g{b, s, u};
  auto &ptr = memo[g];
  if (ptr)
    return *ptr;
  ptr = make_unique<Table>();
  Table &out = *ptr;
  if (b < s + u || s + u == 0)
    return out;
  if (s + u == 1) {
    Entry e;
    e.w = (!s && b == 1);
    e.q[s ? 0 : 1] = b;
    insert(out, e, 0);
    return out;
  }
  for (int sl = 0; sl <= s; sl++)
    for (int ul = 0; ul <= u; ul++) {
      int sr = s - sl, ur = u - ul, nl = sl + ul, nr = sr + ur;
      if (!nl || !nr || make_pair(sl, ul) > make_pair(sr, ur))
        continue;
      // Addition. Both occupied sides give a vanishing slice.
      if (!sl || !sr) {
        for (int bl = nl; bl <= b - nr; bl++) {
          int br = b - bl;
          if (sl == sr && ul == ur && bl > br)
            continue;
          if (s) { // The inactive side can always be homogeneous linear of
                   // constant zero.
            auto const &act = sl ? dp(bl, sl, ul) : dp(br, sr, ur);
            for (auto const &[e, a] : act) {
              FRONTIER_TRIAL(b);
              insert(out, e, a);
            }
          } else
            for (auto const &[l, al] : dp(bl, sl, ul))
              for (auto const &[r, ar] : dp(br, sr, ur)) {
                Entry e;
                e.w = max(l.w, r.w);
                for (int j = 1; j <= max(ul, ur); j++)
                  e.q[j] = l.q[j] + r.q[j];
                FRONTIER_TRIAL(b);
                insert(out, e, al + ar);
              }
        }
      }
      // Product, with arbitrary positive integer child constants and free root
      // padding.
      for (int ar = 1; ar * nl + nr <= b; ar++)
        for (int al = 1; ar * nl + al * nr <= b; al++) {
          for (int bl = nl; ar * bl + al * nr <= b; bl++) {
            int rem = b - ar * bl;
            if (rem % al)
              continue;
            int br = rem / al;
            if (sl == sr && ul == ur && make_pair(bl, al) > make_pair(br, ar))
              continue;
            auto const &left = dp(bl, sl, ul), &right = dp(br, sr, ur);
            for (auto const &[l, aminl] : left)
              if (aminl <= al)
                for (auto const &[r, aminr] : right)
                  if (aminr <= ar) {
                    Entry e;
                    int wl = ar == 1 ? l.w : external(sl),
                        wr = al == 1 ? r.w : external(sr);
                    e.w = al == 1 && ar == 1 ? (wl < 0 || wr < 0 ? -1 : wl + wr)
                                             : separated(sl, sr, wl, wr);
                    for (int i = 0; i <= ul; i++) {
                      int x = (i == 0 && !sl) ? al : l.q[i];
                      if (!x)
                        continue;
                      for (int j = 0; j <= ur; j++) {
                        int y = (j == 0 && !sr) ? ar : r.q[j];
                        if (i + j > 0 || s)
                          e.q[i + j] += x * y;
                      }
                    }
                    FRONTIER_TRIAL(b);
                    insert(out, e, al * ar);
                  }
          }
        }
    }
  return out;
}
struct Query {
  int a, b, s, u, d;
  Hist q{};
};
int code(int w, int u) {
  return w < 0 ? 4 : 1 << min(2, u - w);
} // only used through direct target booleans below
int run(int argc, char **argv) {

  ifstream f(argc > 1 ? argv[1] : "profiles.tsv");
  string line;
  map<Group, map<pair<int, Hist>, int>> groups;
  while (getline(f, line)) {
    istringstream in(line);
    Query z;
    in >> z.a >> z.b >> z.s >> z.u >> z.d;
    if (!in)
      continue;
    assert(z.u >= 0 && z.u < DIM);
    for (int i = 0; i <= z.u; i++)
      in >> z.q[i];
    auto &mask = groups[{z.b, z.s, z.u}][{z.a, z.q}];
    mask |= z.d < 0 ? 8 : 1 << min(z.d, 2);
  }
  ofstream out(argc > 2 ? argv[2] : "classifications.tsv");
  const int limits = argc > 3 ? stoi(argv[3]) : 1000;
  for (auto const &[g, queries] : groups) {
    auto [b, s, u] = g;
    bool active = false;
    for (auto const &[tag, dm] : queries)
      if ((dm & 3) || ((dm & 7) && s > 1)) {
        active = true;
        break;
      }
    if (!active || b > limits)
      continue;
    auto const &tab = dp(b, s, u);
    // Index bad alternatives. For each observed key retain min root constant
    // for equality, and for strict upper thresholds retain highest response
    // among alternatives.
    using K = array<int, 6>;
    std::map<K, array<int, 3>> eq, mx;
    std::map<Hist, array<int, 3>> allrad;
    auto minput = [](array<int, 3> &v, int i, int a) {
      if (!v[i] || a < v[i])
        v[i] = a;
    };
    auto add = [&](Hist const &q, int w, int amin) {
      int a = max(amin, 1);
      array<bool, 3> bad{w < u, w < u - 1 || w < 0, w < 0};
      if (!bad[0] && !bad[1] && !bad[2])
        return;
      auto &v = allrad[q];
      for (int i = 0; i < 3; i++)
        if (bad[i])
          minput(v, i, a);
      for (int r : {2, 3, 4, 6}) {
        int cr = 0;
        for (int i = 0; i <= min(r, u); i++)
          cr += q[i];
        for (int dim = 1; dim <= 3; dim++) {
          K base{r, dim, dim >= 2 ? q[0] : -1, dim >= 3 ? q[1] : -1, 0, 0};
          auto &mv = mx[base];
          base[4] = cr;
          auto &ev = eq[base];
          for (int i = 0; i < 3; i++)
            if (bad[i]) {
              mv[i] = max(mv[i], cr + 1);
              minput(ev, i, a);
            }
        }
      }
    };
    // At s>=2 a zero slice is achievable for all feasible b via linear sum.
    if (s >= 2) {
      Hist zero{};
      add(zero, -1, 1);
    }
    for (auto const &[e, a] : tab)
      add(e.q, e.w, a);
    for (auto const &[key, dm] : queries) {
      auto const &[a, q] = key;
      if (q[0]) {
        bool hit = false;
        for (int w = -1; w <= u; w++) {
          auto it = tab.find(Entry{q, w});
          if (it != tab.end() && max(1, it->second) <= a &&
              (dm & (w < 0 ? 8 : 1 << min(2, u - w))))
            hit = true;
        }
        assert(hit);
      }
      for (int r : {2, 3, 4, 6}) {
        int cr = 0;
        for (int i = 0; i <= min(r, u); i++)
          cr += q[i];
        out << b << ' ' << s << ' ' << u << ' ' << a << ' ';
        for (int i = 0; i <= u; i++)
          out << q[i] << ' ';
        out << r;
        for (int dim = 1; dim <= 3; dim++) {
          K base{r, dim, dim >= 2 ? q[0] : -1, dim >= 3 ? q[1] : -1, 0, 0};
          auto mv = mx[base];
          base[4] = cr;
          auto ev = eq[base];
          int thr = 0, exact = 0, known = 0;
          for (int i = 0; i < 3; i++) {
            if (cr >= mv[i])
              thr |= 1 << i;
            if (!ev[i])
              exact |= 1 << i;
            if (!ev[i] || ev[i] > a)
              known |= 1 << i;
          }
          out << ' ' << thr << ' ' << exact << ' ' << known;
        }
        auto v = allrad[q];
        int exact = 0, known = 0;
        for (int i = 0; i < 3; i++) {
          if (!v[i])
            exact |= 1 << i;
          if (!v[i] || v[i] > a)
            known |= 1 << i;
        }
        out << ' ' << exact << ' ' << known << '\n';
      }
    }
    out.flush();
    cerr << b << " " << s << " " << u << " signatures " << tab.size()
         << " memo " << memo.size() << '\n';
  }
  return 0;
}
void dump_small() {
  for (int n = 1; n <= 3; n++)
    for (int b = n; b <= 6; b++)
      for (int s = 1; s <= n; s++) {
        int u = n - s;
        for (auto const &[e, a] : dp(b, s, u)) {
          cout << b << ' ' << s << ' ' << u << ' ' << e.w << ' ' << max(1, a);
          for (int j = 0; j <= u; j++)
            cout << ' ' << e.q[j];
          cout << '\n';
        }
        if (s >= 2) {
          cout << b << ' ' << s << ' ' << u << " -1 1";
          for (int j = 0; j <= u; j++)
            cout << " 0";
          cout << '\n';
        }
      }
}

} // namespace frontiers

namespace legacy {
using Q = array<int, 7>;
struct E {
  Q q{};
  int s = 0, u = 0, d = 0;
  bool operator==(E const &r) const {
    return q == r.q && s == r.s && u == r.u && d == r.d;
  }
};
struct Hash {
  size_t operator()(E const &e) const {
    size_t h = e.d + 4 * (e.u + 3 * e.s);
    for (int x : e.q)
      h = (h * 1000003) ^ x;
    return h ^ (h >> 25);
  }
};
using Map = unordered_map<E, int, Hash>;
void ins(Map &m, E const &e, int a) {
  auto [it, f] = m.emplace(e, a);
  if (!f && it->second > a)
    it->second = a;
}
int plusd(int a, int b) { return max(a, b) == 3 ? 3 : min(2, a + b); }
int ext(E const &e, int scalar) {
  return scalar == 1 ? e.d : e.s >= 2 ? 3 : e.u;
}
int badjoin(E const &l, E const &r, int dl, int dr) {
  if (l.s && r.s)
    return 3;
  if (l.s)
    return plusd(dl, r.u);
  if (r.s)
    return plusd(dr, l.u);
  return min(plusd(dl, r.u), plusd(dr, l.u));
}
int run(int argc, char **argv) {

  int B = stoi(argv[1]);
  vector<Map> dp(B + 1);
  using Key = array<int, 5>;
  map<Key, array<int, 3>> query;
  ifstream input(argc > 2 ? argv[2] : "profiles.tsv");
  string line;
  while (getline(input, line)) {
    istringstream is(line);
    int a, b, s, u, d;
    is >> a >> b >> s >> u >> d;
    vector<int> v(u + 1);
    for (auto &x : v)
      is >> x;
    if (!v[0] || (argc <= 2 && d < 0))
      continue;
    for (int r : {2, 3, 4, 6}) {
      int cr = 0;
      for (int i = 0; i <= min(r, u); i++)
        cr += v[i];
      int h = u ? v[1] : 0;
      for (int dim = 1; dim <= 3; dim++)
        query[{r, dim, dim >= 2 ? v[0] : -1, dim >= 3 ? h : -1, cr}];
    }
  }
  vector<set<int>> needed(7);
  for (auto const &[k, _] : query)
    needed[k[0]].insert(k[4]);
  ofstream out(argc > 3 ? argv[3] : "legacy_min.tsv");
  for (int b = 1; b <= B; b++) {
    Map &m = dp[b];
    E l;
    l.s = 1;
    l.q[0] = b;
    ins(m, l, 0);
    l = {};
    l.u = 1;
    l.d = (b != 1);
    l.q[1] = b;
    ins(m, l, 0);
    for (int bl = 1; bl <= b / 2; bl++) {
      int br = b - bl;
      for (auto const &[l, al] : dp[bl])
        for (auto const &[r, ar] : dp[br]) {
          if (l.s && r.s)
            continue;
          E e;
          e.s = min(2, l.s + r.s);
          e.u = min(2, l.u + r.u);
          e.d = badjoin(l, r, l.d, r.d);
          if (l.s || r.s)
            e.q = l.s ? l.q : r.q;
          else
            for (int i = 1; i <= 6; i++)
              e.q[i] = l.q[i] + r.q[i];
          ins(m, e, al + ar);
        }
    }
    for (int ar = 1; ar < b; ar++)
      for (int al = 1; ar + al <= b; al++)
        for (int bl = 1; ar * bl + al <= b; bl++) {
          int remain = b - ar * bl;
          if (remain % al)
            continue;
          int br = remain / al;
          if (make_pair(bl, al) > make_pair(br, ar))
            continue;
          for (auto const &[l, ml] : dp[bl])
            if (ml <= al)
              for (auto const &[r, mr] : dp[br])
                if (mr <= ar) {
                  E e;
                  e.s = min(2, l.s + r.s);
                  e.u = min(2, l.u + r.u);
                  int dl = ext(l, ar), dr = ext(r, al);
                  e.d = al == 1 && ar == 1 ? plusd(dl, dr)
                                           : badjoin(l, r, dl, dr);
                  for (int i = 0; i <= 6; i++) {
                    int x = (!i && !l.s) ? al : l.q[i];
                    if (!x)
                      continue;
                    for (int j = 0; j + i <= 6; j++) {
                      if (!e.s && !i && !j)
                        continue;
                      int y = (!j && !r.s) ? ar : r.q[j];
                      e.q[i + j] += x * y;
                    }
                  }
                  ins(m, e, al * ar);
                }
        }
    for (auto const &[e, a] : m)
      if (e.s && e.d) {
        int cr = e.q[0];
        for (int r = 1; r <= 6; r++) {
          cr += e.q[r];
          if (!needed[r].count(cr))
            continue;
          for (int dim = 1; dim <= 3; dim++) {
            Key k{r, dim, dim >= 2 ? e.q[0] : -1, dim >= 3 ? e.q[1] : -1, cr};
            auto it = query.find(k);
            if (it == query.end())
              continue;
            auto &v = it->second;
            for (int i = 0; i < 3; i++)
              if (e.d > i && !v[i]) {
                v[i] = b;
                for (int x : k)
                  out << x << ' ';
                out << i << ' ' << b << '\n';
              }
          }
        }
      }
    out.flush();
    cerr << b << " " << m.size() << '\n';
  }
  return 0;
}
} // namespace legacy

namespace legacy_inverse {
using V = array<long long, 7>;
using State = pair<int, int>;
using Split = array<int, 5>; // 0 addition, 1 product; left constant/budget,
                             // right constant/budget
map<State, vector<Split>> splitcache;
const vector<Split> &splits(int a, int l) {
  State key{a, l};
  if (splitcache.count(key))
    return splitcache[key];
  auto &out = splitcache[key];
  if (a > 1)
    for (int al = 1; al < a; al++)
      for (int ll = 1; ll < l; ll++) {
        int ar = a - al, lr = l - ll;
        if (make_pair(ll, al) <= make_pair(lr, ar))
          out.push_back({0, al, ll, ar, lr});
      }
  for (int al = 1; al <= a; al++)
    for (int ar = 1; al * ar <= a; ar++)
      for (int ll = 1; ar * ll + al <= l; ll++) {
        int rem = l - ar * ll;
        if (rem % al)
          continue;
        int lr = rem / al;
        if (make_pair(ll, al) <= make_pair(lr, ar))
          out.push_back({1, al, ll, ar, lr});
      }
  return out;
}
map<State, vector<V>> polys;
const vector<V> &enumerate(int a, int l) {
  State key{a, l};
  if (polys.count(key))
    return polys[key];
  set<V> pool;
  V z{};
  z[0] = a;
  z[1] = l;
  pool.insert(z);
  if (a && l > 1) {
    for (V p : enumerate(a, l - 1)) {
      p[1]++;
      pool.insert(p);
    }
    for (auto sp : splits(a, l)) {
      auto [op, al, ll, ar, lr] = sp;
      for (auto const &p : enumerate(al, ll))
        for (auto const &q : enumerate(ar, lr)) {
          V x{};
          x[0] = a;
          x[1] = l;
          for (int j = 2; j <= 6; j++) {
            if (op)
              for (int i = 0; i <= j; i++)
                x[j] += p[i] * q[j - i];
            else
              x[j] = p[j] + q[j];
          }
          pool.insert(x);
        }
    }
  }
  auto &out = polys[key];
  out.assign(pool.begin(), pool.end());
  return out;
}
using K = tuple<int, int, V, long long>;
map<K, bool> memo;
bool possible(int a, int l, V w, long long H) {
  if (!H)
    return true;
  if (H < 0 || !a || l < 2)
    return false;
  long long mx = 0, bin = l, g = 0;
  for (int i = 2; i <= 6; i++) {
    if (i > l)
      w[i] = 0;
    bin = bin * (l - i + 1) / i;
    mx += bin * w[i];
    g = gcd(g, w[i]);
  }
  if (H > mx || !g || H % g)
    return false;
  if (g > 1) {
    H /= g;
    for (auto &y : w)
      y /= g;
  }
  K key{a, l, w, H};
  auto it = memo.find(key);
  if (it != memo.end())
    return it->second;
  if (l <= 7) {
    for (auto const &p : enumerate(a, l))
      if (inner_product(p.begin(), p.end(), w.begin(), 0LL) == H)
        return memo[key] = true;
    return memo[key] = false;
  }
  // A zero-constant branch is homogeneous linear, and costs one unit at a time.
  if (possible(a, l - 1, w, H))
    return memo[key] = true;
  for (auto sp : splits(a, l)) {
    auto [op, al, ll, ar, lr] = sp;
    for (auto const &p : enumerate(al, ll)) {
      long long base = 0;
      V nw = w;
      if (op) {
        nw = {};
        for (int j = 0; j <= 6; j++)
          for (int i = 0; i + j <= 6; i++)
            nw[j] += w[i + j] * p[i];
        base = nw[0] * ar + nw[1] * lr;
        nw[0] = nw[1] = 0;
      } else
        base = inner_product(p.begin(), p.end(), w.begin(), 0LL);
      if (possible(ar, lr, nw, H - base))
        return memo[key] = true;
    }
  }
  return memo[key] = false;
}
int run() {

  ifstream in("legacy_hard.tsv");
  string line;
  while (getline(in, line)) {
    istringstream is(line);
    int b, r, dim, c, m, cr, num;
    is >> b >> r >> dim >> c >> m >> cr >> num;
    bool found = false;
    for (int n = 0; n < num; n++) {
      int rr, a, l, h;
      is >> rr >> a >> l >> h;
      assert(rr == r);
      if (found)
        continue;
      V w{};
      for (int j = 2; j <= r; j++)
        w[j] = 1;
      found = possible(a, l, w, h);
    }
    cout << b << " 2 " << r << ' ' << dim << ' ' << c << ' ' << m << ' ' << cr
         << ' ' << !found << endl;
  }
  // Exhaustive equality with direct vector enumeration for bounded small
  // states.
  int cases = 0;
  for (int a = 1; a <= 3; a++)
    for (int l = 1; l <= 10; l++)
      for (int r = 2; r <= 6; r++) {
        V w{};
        for (int j = 2; j <= r; j++)
          w[j] = 1;
        set<int> vals;
        for (auto const &p : enumerate(a, l))
          vals.insert(inner_product(p.begin(), p.end(), w.begin(), 0LL));
        for (int h = 0; h <= 1 + *vals.rbegin(); h++) {
          assert(possible(a, l, w, h) == bool(vals.count(h)));
          cases++;
        }
      }
  cerr << "pure_inverse_checks " << cases << " memo " << memo.size() << endl;
  return 0;
}
} // namespace legacy_inverse
#ifndef FRONTIER_BENCH
int main(int argc, char **argv) {
  if (argc < 2) {
    cerr << "Expected mode: conditioned, legacy, inverse, or small\n";
    return 2;
  }
  const string mode = argv[1];
  if (mode == "conditioned" && argc >= 4)
    return frontiers::run(argc - 1, argv + 1);
  if (mode == "legacy" && argc >= 3)
    return legacy::run(argc - 1, argv + 1);
  if (mode == "inverse")
    return legacy_inverse::run();
  if (mode == "small") {
    frontiers::dump_small();
    return 0;
  }
  return 2;
}
#endif
