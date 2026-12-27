// Linux benchmark of the E6 recurrence. Compile this translation unit alone.
#define FRONTIER_BENCH
#include "exp6_frontiers.cpp"

namespace {
using namespace frontiers;
struct Witness {
  int s, u, a, w;
  Hist q{};
};

// Linux's high-water mark for this executable, in KiB.
long peak_kib() {
  std::ifstream in("/proc/self/status");
  std::string line;
  while (std::getline(in, line))
    if (line.rfind("VmHWM:", 0) == 0)
      return std::stol(line.substr(6));
  throw std::runtime_error("Missing Linux VmHWM");
}

// The E6 implementation stores the protected zero slice implicitly.
int minimum_constant(int b, int s, int u, const Entry &e) {
  if (s >= 2 && e.w == -1 && e.q == Hist{})
    return 1;
  const auto &table = dp(b, s, u);
  auto it = table.find(e);
  return it == table.end() ? INT_MAX : std::max(1, it->second);
}

int benchmark(int limit, const char *file) {
  if (limit < 2 || limit > 30) return 2; // DIM and signed-coefficient domain
  std::ifstream input(file);
  if (!input) return 2;
  std::map<int, std::vector<Witness>> witnesses;
  int b;
  Witness x;
  while (input >> b >> x.s >> x.u >> x.a >> x.w) {
    x.q.fill(0);
    for (int j = 0; j <= x.u; ++j) input >> x.q[j];
    witnesses[b].push_back(x);
  }
  uint64_t total_entries = 0, total_unique = 0;
  std::cout << "b,states,protected_states,cumulative_budget_entries,cumulative_unique_states,"
               "gate_merge_trials,implicit_zero_states,dp_ms,peak_rss_kib,oracle_rows,"
               "certificate_checks,certificate_positives,false_positives\n";
  for (b = 1; b <= limit; ++b) {
    uint64_t states = 0, protected_states = 0, implicit = 0;
    auto start = std::chrono::steady_clock::now();
    for (int n = 1; n <= b; ++n) {
      for (int s = 0; s <= n; ++s) {
        auto count = dp(b, s, n - s).size() + (s >= 2);
        states += count;
        if (s > 0) protected_states += count;
        implicit += (s >= 2);
      }
    }
    double ms = std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - start).count();
    long peak = peak_kib();
    // Previous budget tables already exist. Count distinct keys without allocating
    // a second copy of the frontier. This scan lies outside the DP timer.
    for (int n = 1; n <= b; ++n) {
      for (int s = 0; s <= n; ++s) {
        if (s >= 2 && n == b) ++total_unique;
        for (const auto &[e, a] : dp(b, s, n - s)) {
          bool fresh = true;
          for (int prev = b - 1; prev >= n && fresh; --prev)
            fresh = !dp(prev, s, n - s).contains(e);
          total_unique += fresh;
        }
      }
    }
    total_entries += states;
    uint64_t checks = 0, positives = 0, fp = 0;
    for (const auto &obs : witnesses[b]) {
      assert(minimum_constant(b, obs.s, obs.u, Entry{obs.q, obs.w}) <= obs.a);
      bool bad[3] = {};
      for (int w = -1; w <= obs.u; ++w) {
        if (minimum_constant(b, obs.s, obs.u, Entry{obs.q, w}) > obs.a) continue;
        bad[0] |= (w != obs.u);
        bad[1] |= (w < 0 || obs.u - w > 1);
        bad[2] |= (w < 0);
      }
      bool actual[] = {obs.w == obs.u, obs.w >= 0 && obs.u - obs.w <= 1, obs.w >= 0};
      for (int target = 0; target < 3; ++target) {
        ++checks;
        positives += !bad[target];
        fp += !bad[target] && !actual[target];
      }
    }
    assert(checks && !fp);
    std::cout.precision(12);
    std::cout << b << ',' << states << ',' << protected_states << ',' << total_entries
              << ',' << total_unique << ',' << gate_trials[b] << ',' << implicit << ','
              << ms << ',' << peak << ',' << witnesses[b].size() << ',' << checks << ','
              << positives << ',' << fp << std::endl;
  }
  return 0;
}
}
int main(int argc, char **argv) {
  return argc == 3 ? benchmark(std::stoi(argv[1]), argv[2]) : 2;
}
