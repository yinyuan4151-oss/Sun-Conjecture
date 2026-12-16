// Coverage of the real log N axis after the first 32 moments.
// Standard C++17. Floating point is used only for elapsed time.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;
using i64 = int64_t;
constexpr i64 scale = 1000000000000LL;
constexpr i64 weight_unit = scale / 1000;
constexpr int D = 12000;

struct Interval {
    i64 left, right;
};

struct Prime {
    int p, rank, largest;
    i64 logp;
    vector<int> excluded;
};

struct Band {
    i64 logp;
    int weight;
    vector<Interval> offsets;
};

vector<Prime> table;
vector<Interval> limits;
map<int, i64> thresholds;

void require(bool ok, const char *message) {
    if (!ok) throw runtime_error(message);
}

void read_input() {
    i64 sc;
    int cap, degree;
    cin >> sc >> cap >> degree;
    require(cin && sc == scale && cap == 1800 && degree == D, "invalid header");
    limits.resize(cap + 1);
    for (auto &x : limits) {
        cin >> x.left >> x.right;
        require(cin && -2 * scale < x.left && x.left < x.right &&
                x.right < 8 * scale, "offset bounds");
    }
    for (int i = 0; i < 5; ++i) {
        int m;
        i64 t;
        cin >> m >> t;
        require(cin && t > 0, "threshold");
        thresholds[m] = t;
    }
    int prev = 0;
    while (true) {
        Prime a{};
        cin >> a.p;
        require(bool(cin), "truncated input");
        if (a.p == 0) break;
        require(a.p > prev && a.p >= 7 && a.p <= 58000, "prime order");
        prev = a.p;
        int n;
        cin >> a.logp >> a.rank >> a.largest >> n;
        require(cin && a.logp > scale && a.logp < 12 * scale &&
                n >= 0 && n <= cap && a.rank >= 1 && a.rank <= 32 &&
                a.largest >= 0 && a.largest <= a.p / 5, "invalid prime row");
        a.excluded.resize(n);
        for (int &c : a.excluded) {
            cin >> c;
            require(cin && c >= 1 && c <= cap, "excluded digit");
        }
        table.push_back(std::move(a));
    }
}

vector<Band> select_bands(int known, int cmax, bool simple, int top) {
    vector<Band> data;
    for (const auto &p : table) {
        if (p.p > top) continue;
        if (simple && (p.p <= 30000 || p.largest < 2 || i64(p.largest) * (p.p - 1) <= 5 * D))
            continue;
        Band b{p.logp, int(p.logp / weight_unit), {}};
        // For c>0 the rank test needs c+rank+1 known columns.
        // For c=0 the recorded rank through 32 suffices.
        int last = min({cmax, p.p / 5 - 1, known - 1 - p.rank});
        if (simple) last = min(last, p.largest - 1);
        for (int c = 0; c <= last; ++c) {
            if (find(p.excluded.begin(), p.excluded.end(), c) == p.excluded.end())
                b.offsets.push_back(limits[c]);
        }
        if (!b.offsets.empty()) data.push_back(std::move(b));
    }
    return data;
}

// Each weight covers a contiguous set of cells lying strictly inside
// an open band for (prime p, exponent ell, top digit c). The checks on
// first, past, previous prove containment and exclude double counting.
// There are fewer than 58000 possible primes of weight below 12000,
// so partial sums and differences fit in a signed 32-bit integer.
template<i64 step>
void cover(int begin, int end, int known, int target, int cmax,
           bool simple = false, int top = 58000) {
    auto t0 = chrono::steady_clock::now();
    auto data = select_bands(known, cmax, simple, top);
    constexpr int chunk = 524288;
    vector<int32_t> diff(chunk + 1);
    int min_score = numeric_limits<int>::max();
    i64 first_min = -1, total = 0;
    static_assert(scale % step == 0);
    const i64 start = begin * scale / step, stop = end * scale / step;

    for (i64 base = start; base < stop; base += chunk) {
        const i64 limit = min(stop, base + chunk);
        const int len = int(limit - base);
        fill_n(diff.begin(), len + 1, 0);
        for (const auto &b : data) {
            const i64 p = b.logp;  // floor(scale * log p)
            const auto &x = b.offsets;
            i64 previous = base;
            // Ignore exponents whose last band ends before this chunk.
            i64 ell = max<i64>(1, (base * step - x.back().right) / p);
            for (; ell * p + x.front().left < limit * step; ++ell) {
                const i64 upper = ell * p, lower = ell * (p + 1);
                if (upper + x.back().right < (base + 1) * step) continue;
                for (const auto &q : x) {
                    const i64 L = lower + q.left, U = upper + q.right;
                    const i64 first = max(base, (L + step - 1) / step);
                    const i64 past = min(limit, U / step);
                    if (first >= past) continue;
                    require(first >= previous && first * step >= L &&
                            past * step <= U, "overlap or bad endpoint");
                    previous = past;
                    diff[first - base] += b.weight;
                    diff[past - base] -= b.weight;
                }
            }
        }
        int score = 0;
        for (int i = 0; i < len; ++i) {
            score += diff[i];
            if (score < min_score) {
                min_score = score;
                first_min = base + i;
            }
        }
        require(score + diff[len] == 0, "unbalanced difference array");
        total += len;
    }
    require(total == stop - start && first_min >= start && first_min < stop,
            "cell count");
    cout << "log N in [" << begin << "," << end << "], " << known << " -> "
         << (target == 0 ? "lambda" : to_string(target)) << ", cells=" << total << ", minimum weight x 1000=" << min_score
         << ", first minimum at x*10^12=" << first_min * step
         << ", seconds=" << chrono::duration<double>(chrono::steady_clock::now() - t0).count()
         << endl;
    // Compare after division, with an extra unit of slack.
    require(i64(min_score) > thresholds.at(target) / weight_unit + 1,
            "insufficient prime weight");
}

int main(int argc, char **argv) try {
    ios::sync_with_stdio(false);
    read_input();
    string task = argc >= 2 ? argv[1] : "all";
    if (task == "all" || task == "short") {
        cover<scale / 10000>(23, 200, 32, 200, 16, false, 20000);
        cover<scale / 10000>(23, 200, 200, 1200, 165);
        cover<scale / 50000>(23, 200, 1200, 2000, 1165);
        cover<scale / 50000>(23, 200, 2000, 3125, 1800);
    }
    if (task == "all" || task == "long") {
        cover<scale / 40>(200, 97000, 32, 200, 16, false, 20000);
        cover<scale / 400>(200, 97000, 200, 3125, 150);
    }
    if (task == "all" || task == "lambda") {
        cover<scale / 50000>(23, 200, 3125, 0, 1800, true);
        cover<scale / 200>(200, 97000, 3125, 0, 32, true);
    }
    require(task == "all" || task == "short" || task == "long" || task == "lambda",
            "unknown task");
    cout << "Verified " << task << " interval checks." << endl;
    return 0;
} catch (const exception &e) {
    cerr << "Verification failed. " << e.what() << endl;
    return 1;
}
