// Independent fixed-digit traversal and right-to-left cumulative sums.
// See audit_grid.py for preparation of the data using only the standard library.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>

using i64 = std::int64_t;
constexpr i64 scale = 1000000000000LL;

struct Prime {
    i64 logarithm;
    int weight;
    std::vector<int> digits;
};

template <int density>
void check(i64 start, i64 end, int required, i64 witness,
           const std::vector<std::pair<i64, i64>> &offsets,
           const std::vector<Prime> &ps) {
    constexpr i64 width = scale / density;
    static_assert(width * density == scale);
    constexpr i64 block = 262144;
    std::vector<int> delta(block + 1);
    int least = 1000000000;
    i64 where = -1;
    i64 cells = 0;
    for (i64 hi = end * density; hi > start * density; hi -= block) {
        const i64 lo = std::max(hi - block, start * density);
        std::fill(delta.begin(), delta.end(), 0);
        for (const Prime &p : ps) {
            i64 q = p.logarithm;
            for (int c : p.digits) {
                auto [a, b] = offsets[c];
                // An interval with endpoints ell*(q+1)+a and ell*q+b
                // must intersect this block in more than a single point.
                const i64 emin = 1 + (lo * width - b) / q;
                const i64 emax = (hi * width - a - 1) / (q + 1);
                assert(emin >= 1);
                i64 left = emin * (q + 1) + a - 1, right = emin * q + b;
                for (i64 exponent = emin; exponent <= emax; ++exponent) {
                    i64 last = std::min(hi, right / width);
                    i64 base = std::max(lo, 1 + left / width);
                    if (base < last) {
                        delta[last - lo] += p.weight;
                        delta[base - lo] -= p.weight;
                    }
                    left += q + 1;
                    right += q;
                }
            }
        }
        int mass = 0;
        for (i64 j = hi; j > lo; --j) {
            mass += delta[j - lo];
            if (mass <= least) {
                least = mass;
                where = (j - 1) * width;
            }
        }
        assert(mass + delta[0] == 0);
        cells += hi - lo;
    }
    assert(cells == (end - start) * density);
    std::cout << "Rechecked " << cells << " cells. Least weight x 1000 = "
              << least << " at " << where << "." << std::endl;
    assert(where == witness && least == required);
}

int main() {
    std::ios::sync_with_stdio(false);
    int tests;
    std::cin >> tests;
    assert(tests == 8);
    while (tests--) {
        int a, b, n, target, size;
        i64 witness;
        std::cin >> a >> b >> n >> target >> witness >> size;
        assert(std::cin && size >= 1 && size <= 1801);
        std::vector<std::pair<i64, i64>> offsets(size);
        for (auto &x : offsets) std::cin >> x.first >> x.second;
        std::vector<Prime> ps;
        while (true) {
            Prime p{};
            std::cin >> p.logarithm;
            assert(std::cin);
            if (p.logarithm == 0) break;
            int length;
            std::cin >> p.weight >> length;
            assert(std::cin && length <= size && length > 0);
            p.digits.resize(length);
            for (int &c : p.digits) {
                std::cin >> c;
                assert(std::cin && c >= 0 && c < size);
            }
            ps.emplace_back(std::move(p));
        }
        switch (n) {
            case 40: check<40>(a, b, target, witness, offsets, ps); break;
            case 200: check<200>(a, b, target, witness, offsets, ps); break;
            case 400: check<400>(a, b, target, witness, offsets, ps); break;
            case 10000: check<10000>(a, b, target, witness, offsets, ps); break;
            case 50000: check<50000>(a, b, target, witness, offsets, ps); break;
            default: return 1;
        }
    }
}
