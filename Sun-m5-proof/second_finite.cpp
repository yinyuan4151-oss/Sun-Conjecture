// A second check of Section 2. Read the data from second_finite.py.
// Interval method: a bipartite graph is necessary, since each vertex is
// colored by the factor missing the last edge. Disjointness forces opposite
// colors. Single indices use a direct search through the valuation levels.
#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

using Z = std::int64_t;
using std::vector;
using std::min;
using std::max;

void check(bool yes) {
    if (!yes) throw std::runtime_error("second finite check");
}

struct Prime {
    Z p, q, u;
    vector<bool> allowed;
    Z start, stop;
};

vector<Prime> ps;
vector<vector<int8_t>> cache;

void read() {
    Z p = -1;
    while (std::cin >> p && p) {
        int r;
        std::cin >> r;
        check(std::cin && p > 5 && (ps.empty() || p > ps.back().p));
        check(p <= 158114 && r >= 0 && r <= p/5);
        Z q = p/5, u = 2*p/5;
        vector<bool> allowed(q+1, r == 0);
        allowed[0] = true;
        int sum = 0;
        for (int j = 0; j < r; ++j) {
            int k;
            std::cin >> k;
            check(std::cin && k > 0 && k <= q - sum);
            for (int i = sum; i >= 0; --i)
                if (allowed[i]) allowed[i+k] = true;
            sum += k;
        }
        check(!r || sum == q);
        Z last = min((3*p*p-1)/5, 2*(u*p+q) - (p+1)*q - 1);
        ps.push_back({p,q,u,std::move(allowed),(u+1)*p,last});
    }
    check(std::cin && p == 0 && !ps.empty());
    cache.assign(ps.size(), vector<int8_t>(ps.size()));
}

// Compare two increasing sequences directly by advancing the smaller term.
// In particular this uses no Chinese remainder calculation.
bool overlap(Z a, Z b, Z count, Z c, Z e, Z length) {
    Z hi = min(a + b*count, c + e*length);
    if (!a) a += b;
    if (!c) c += e;
    if (a < c) a += (c-a)/b*b;
    if (c < a) c += (a-c)/e*e;
    while (a <= hi && c <= hi) {
        if (a == c) return true;
        if (a < c) a += b;
        else c += e;
    }
    return false;
}

bool incompatible(int i, int j) {
    if (i < j) std::swap(i,j);
    auto &v = cache[i][j];
    if (v != 0) return v == 1;
    const auto &a = ps[i], &b = ps[j];
    v = 1;
    for (int k = 0; k != 2; ++k)
        for (int l = 0; l != 2; ++l)
            if (overlap(k*(a.u-a.q)*a.p,a.p+1,a.q, l*(b.u-b.q)*b.p,b.p+1,b.q)) {
                v = -1;
                return false;
            }
    return true;
}

struct Colors {
    vector<int> parent, parity;
    explicit Colors(int n) : parent(n), parity(n,0) {
        std::iota(parent.begin(),parent.end(),0);
    }
    int root(int i) {
        if (parent[i] == i) return i;
        int a = parent[i], b = root(a);
        parity[i] ^= parity[a];
        return parent[i] = b;
    }
    bool separate(int i, int j) {
        int a = root(i), b = root(j);
        if (a == b) return parity[i] != parity[j];
        parent[a] = b;
        parity[a] = parity[i] ^ parity[j] ^ 1;
        return true;
    }
};

// Largest possible endpoint attainable with an odd cycle of disjoint sets.
Z odd_cycle(Z n) {
    static vector<std::pair<Z,int>> bands;
    bands.clear();
    auto it = std::upper_bound(ps.begin(),ps.end(),5*n,
                  [](Z y, const Prime &a) { return y < 3*a.p*a.p; });
    for (; it != ps.end() && it->start <= n; ++it) {
        Z r = n % it->p;
        if (n <= it->stop && r <= it->q)
            bands.emplace_back(min(n - r + it->q,it->stop),int(it-ps.begin()));
    }
    int size = int(bands.size());
    if (size < 3) return n-1;
    std::sort(bands.begin(),bands.end(),std::greater<>());
    Colors colors(size);
    for (int i = 0; i < size; ++i)
        for (int j = 0; j < i; ++j)
            if (incompatible(bands[i].second,bands[j].second) &&
                !colors.separate(i,j)) return bands[i].first;
    return n-1;
}

// For every pair (i,j) with i=floor(5k/p^2), j=floor(5(k mod p)/p),
// find the largest k <= n in the corresponding rectangle. At each height
// only the rightmost point can matter to a strictly positive slope.
vector<Z> offsets(Z n, const Prime &a) {
    Z p = a.p;
    std::array<Z,9> last;
    last.fill(-1);
    for (Z i = 0; i < 5; ++i) {
        Z low = (i*p*p+4)/5;
        if (low > n) break;
        Z high = min(n, ((i+1)*p*p-1)/5);
        for (Z j = 0; j < 5; ++j) {
            Z l = (j*p+4)/5, h = ((j+1)*p-1)/5;
            if (high < l) continue;
            Z block = (high-l)/p;
            Z k = min(high,block*p+h);
            if (k >= low) last[i+j] = max(last[i+j], k);
        }
    }
    check(last[0] == (p+1)*a.q);
    int y = int(5*n/p/p + 5*(n%p)/p);
    check(y > 0 && y <= 8 && last[y] == n);
    // Walk the hull from n toward the left, taking the largest
    // slope. Ties choose the longest segment.
    vector<Z> result{0};
    while (y) {
        int dest = 0;
        for (int j = 1; j < y; ++j) {
            if (last[j] < 0) continue;
            check(last[j] < last[y]);
            if ((y-j)*(last[y]-last[dest]) > (y-dest)*(last[y]-last[j]))
                dest = j;
        }
        Z w = last[y]-last[dest];
        Z copies = std::gcd(w, Z(y-dest));
        std::size_t before = result.size();
        for (Z k = 1; k <= copies; ++k)
            for (std::size_t j = 0; j < before; ++j) {
                Z t = result[j] + k*(w/copies);
                result.push_back(t);
            }
        y = dest;
    }
    return result;
}

// For two primes intersect the allowed translates of the horizontal
// progressions before listing the small-factor candidates. A digit i in
// the first progression must satisfy (p+1)i = v-u modulo (r+1).
Z inverse(Z a, Z b) {
    Z x = 1, y = 0, m = b;
    while (b) {
        Z q = a/b;
        a -= q*b; std::swap(a,b);
        x -= q*y; std::swap(x,y);
    }
    check(a == 1);
    return ((x % m)+m)%m;
}

vector<Z> intersection(Z n, const Prime &a, const Prime &b) {
    Z s = a.p+1, t = b.p+1, g = std::gcd(s,t), m = t/g;
    Z c = inverse(s/g,m);
    check((s/g*c-1)%m == 0);
    auto U = offsets(n,a), V = offsets(n,b);
    vector<Z> result;
    for (Z u : U) for (Z v : V) {
        if ((v-u)%g) continue;
        Z initial = ((c*((v-u)/g))%m + m)%m;
        for (Z i = initial; i <= a.q; i += m) {
            Z d = s*i + u;
            check((d-v)%t == 0);
            Z j = (d-v)/t;
            if (d > 0 && 2*d <= n && j >= 0 && j <= b.q &&
                a.allowed[i] && b.allowed[j]) result.push_back(d);
        }
    }
    return result;
}

bool point(Z n) {
    // The largest valid primes have fewer positive slopes.
    auto it = std::upper_bound(ps.begin(),ps.end(),n,
                  [](Z y, const Prime &a){ return y < a.start; });
    if (it-ps.begin() < 2 || (it-2)->p*(it-2)->p <= n) return false;
    it -= 2;
    auto degrees = intersection(n,*it,*(it+1));
    while (!degrees.empty() && it != ps.begin()) {
        --it;
        if (it->p*it->p <= n) break;
        Z stride = it->p+1;
        auto b = offsets(n,*it);
        auto bad = [&b, stride, it](Z d){
            for (Z tail : b) {
                Z t = d-tail;
                if (t >= 0 && t <= it->q*stride && t%stride == 0 &&
                    it->allowed[t/stride]) return false;
            }
            return true;
        };
        degrees.erase(std::remove_if(degrees.begin(),degrees.end(),bad),degrees.end());
    }
    return degrees.empty();
}

int main() {
    std::ios::sync_with_stdio(false);
    read();
    constexpr Z stop = 10000000000LL;
    Z n = 2, intervals = 0, covered = 0, points = 0, missing = 0;
    Z mark = 1000000;
    while (n <= stop) {
        if (n >= mark) {
            std::cerr << "Through " << n << ". Odd cycles " << intervals << ", individual checks " << points << ", remaining " << missing << ".\n";
            mark *= 10;
        }
        Z top = min(stop,odd_cycle(n));
        if (top >= n) {
            ++intervals;
            covered += top+1-n;
            n = top+1;
            continue;
        }
        if (point(n)) ++points;
        else {
            ++missing;
            std::cout << n << '\n';
            if (n > 2000) {
                std::cerr << "Unresolved n=" << n << '\n';
                return 1;
            }
        }
        ++n;
    }
    check(1+covered+points+missing == stop && n == stop+1);
    std::cerr << "Odd cycles: " << covered << " indices in " << intervals
              << " intervals. Individual polygons: " << points
              << ". Left for full-degree reductions: " << missing << ".\n";
    return 0;
}
