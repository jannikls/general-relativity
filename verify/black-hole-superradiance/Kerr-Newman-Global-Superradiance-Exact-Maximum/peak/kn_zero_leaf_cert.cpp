// Kerr-Newman zero-leaf certificate. Every output line is a checked certificate or an explicit count.
#include "search.hpp"
#include "surface.hpp"
#include "stationary.hpp"
#include <map>
using namespace std;
using grproof::require;
using Key = array<int, 4>;
constexpr int shards = 48, nrows = 220479, nroots = 216;
static_assert(shards == atlas::counts[0] * atlas::counts[1] * atlas::counts[2]);
using radial::I;
struct Root {
  Key key;
  ray::Box t;
};
void read_boxes(istream &in, vector<Root> &jobs) {
  constexpr double tick = 0x1p-20;
  for (int i = 0; i < nroots; i++) {
    Key k;
    for (auto &j : k)
      require(bool(in >> j), "key");
    auto interval = [&]() {
      int u, v;
      require(bool(in >> u >> v) && u >= 0 && u < v && v < 1048576, "range");
      return I(u * tick, v * tick);
    };
    ray::Box t{interval(), interval(), interval(), interval()};
    require(t.x.l >= 104. / 256 && t.x.h <= 116. / 256 && t.b.l > 0 && t.b.h <= .18 &&
                t.c.h <= .32 && t.d.l > .042 && t.d.h < .078 && (i == 0 || jobs.back().key < k),
            "domain");
    jobs.push_back({k, t});
  }
}
void arithmetic() {
  require(fegetround() == FE_TONEAREST && feclearexcept(FE_ALL_EXCEPT) == 0, "rounding");
}
void finish() {
  require(!fetestexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW), "exception flags");
}
void projection(istream &in, int job, const vector<Root> &boxes) {
  using namespace radial;
  arithmetic();
  int n;
  require(bool(in >> n) && n == 416, "lattice");
  vector<double> dict;
  for (int i = 0; i < n; i++) {
    uint64_t k;
    require(bool(in >> k) && k <= (uint64_t(1) << 63) && uint64_t(double(k)) == k, "dyadic");
    dict.push_back(double(k) * 0x1p-63);
  }
  map<Key, ray::Box> sheet;
  for (auto &row : boxes)
    sheet.emplace(row.key, row.t);
  string data;
  int num = (nrows + shards - 1 - job) / shards;
  require(bool(in >> data) && int(data.size()) == 16 * num, "leaf count");
  size_t ptr = 0;
  int parts = 0;
  for (int i = 0; i < num; i++) {
    auto v = [&]() {
      int a = data[ptr++] - 42, b = data[ptr++] - 42;
      return dict.at(a * 85 + b);
    };
    auto field = [&]() {
      double a = v(), b = v();
      require(0 < a && a < b && b <= 1, "endpoint");
      return I(a, b);
    };
    I x = field(), L = field(), s = field(), d = field();
    int bin = int(256 * x.l);
    require(bin >= 104 && bin <= 115 && x.h <= (bin + 1) / 256., "bin");
    I b = L * s * (1 - 2 * x) / (2 * x), loss = (1 - 2 * x) * (1 - s) - x * sq(b);
    auto y = [](I t, I z) { return 2 * z / (1 - 2 * t + rt(sq(1 - 2 * t) + 4 * t * z)); };
    double u = max(0., y(x.l, max(0., loss.l)).l), w = y(x.h, max(0., loss.h)).h;
    require(u <= w && w < 1, "spin");
    I c(max(0., (I(u) * (2 - I(u)) - sq(b)).l), max(0., (I(w) * (2 - I(w)) - sq(b)).h));
    require(b.l > 0 && c.h >= c.l && c.h < .32, "charge");
    int cnt = 0;
    for (int j = int(b.l * 32); j <= int(b.h * 32); j++)
      for (int k = int(c.l * 16); k <= int(c.h * 16); k++) {
        auto t = sheet.at({bin, j, k, int(d.l < .05)});
        auto inside = [](I a, I z) { return a.l <= z.l && z.l <= z.h && z.h <= a.h; };
        require(inside(t.x, x) && inside(t.d, d) &&
                    inside(t.b, {max(b.l, j / 32.), min(b.h, (j + 1) / 32.)}) &&
                    inside(t.c, {max(c.l, k / 16.), min(c.h, (k + 1) / 16.)}),
                "uncovered fragment");
        cnt++;
        parts++;
      }
    require(cnt > 0, "skipped row");
  }
  finish();
  cout << "L " << job << " " << num << " " << parts << "\n";
}
void run(istream &in, int job) {
  using namespace atlas;
  if (job == shards) {
    Precision bits(144);
    string s;
    require(bool(in >> s) && s.size() == 7 * nn, "height table");
    V values;
    for (size_t i = 0; i < s.size(); i += 7) {
      long y = 0;
      for (int k = 0; k < 7; k++) {
        int z = s[i + k] - 42;
        require(z >= 0 && z < 85, "digit");
        y = 85 * y + z;
      }
      values.push_back(R(y) / power(10, 20));
    }
    cout << stationary(in) << "\n";
    cout << Proof().prove(std::move(values)) << "\n";
    return;
  }
  require(job >= 0 && job < shards, "shard");
  vector<Root> boxes;
  read_boxes(in, boxes);
  projection(in, job, boxes);
  for (int i = job; i < nroots; i += shards) {
    arithmetic();
    ray::Solver r;
    r.visit(boxes[i].t);
    finish();
    require(!r.remain && 1 + r.splits == r.empty + r.real + r.imag + r.atlas,
            "unresolved radial root");
    cout << "R " << i << " " << r.tests << " " << r.fails << " " << r.splits << " " << r.empty
         << " " << r.real << " " << r.imag << " " << r.atlas << " " << r.shrink << " " << r.remain
         << "\n";
  }
  require(patch(job) > R(".015"), "Rouche gap");
  cout << "D " << job << " 1 gap>0.015\n";
  vector<Node> nodes;
  for (int i = job; i < nn; i += shards) {
    Node v;
    require(bool(in >> v.idx >> v.x >> v.y) && v.idx == i && v.x > 0 && v.y > 0 &&
                v.y < 3000000000000000L,
            "sample");
    nodes.push_back(v);
  }
  auto ok = parallel_for_deterministic(nodes.size(), 8, [&](size_t i) {
    Node v = nodes[i];
    R r = test(v);
    R rounding = abs(R((v.y + 50) / 100) / power(10, 20) - frequency(v).im());
    require(r + rounding < R("2e-20"), "sample error");
    return 1;
  });
  cout << "N " << job << " " << ok.size() << " error<2e-20\n";
}
int main(int argc, char **argv) {
  try {
    require(argc == 2, "pass a shard");
    istringstream input(argv[1]);
    int job;
    require(bool(input >> job), "job");
    run(input, job);
    input >> ws;
    require(input.eof(), "trailing data");
    flint_cleanup_master();
  } catch (const exception &e) {
    cerr << "OPEN " << e.what() << endl;
    return 1;
  }
}
