// MA3516 pilot. Two equal-output searches for bounded (quadruple, m, n).
// Compile against the official ratpoints 2.1.3 library and GMP.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <gmp.h>

extern "C" {
#include "ratpoints.h"
}

using Int = long long;
using Quad = std::array<int, 4>;
using Products = std::array<int, 6>;
using Record = std::array<int, 6>;
using Records = std::set<Record>;
using Clock = std::chrono::steady_clock;

struct Box {
    int entries, parameters, gaps;
};

struct Result {
    Records records;
    int ratpointsCalls = 0;
};

struct Watch {
    const Record& wanted;
    Clock::time_point start;
    double seconds = -1;
};

Int floor_root(Int n) {
    Int root = static_cast<Int>(std::sqrt(static_cast<double>(n)));
    while ((root + 1) * (root + 1) <= n) ++root;
    while (root * root > n) --root;
    return root;
}

bool is_square(Int n) {
    if (n < 0) return false;
    const Int root = floor_root(n);
    return root * root == n;
}

bool allowed_parameter(Int n) {
    // No four distinct nonzero entries can support a shift congruent to 2 mod 4.
    return n != 0 && (n % 4 != 2 && n % 4 != -2);
}

Quad canonical(const Quad& q) {
    Quad opposite{-q[3], -q[2], -q[1], -q[0]};
    return std::max(q, opposite);
}

Products products(const Quad& q) {
    return {q[0]*q[1], q[0]*q[2], q[0]*q[3], q[1]*q[2], q[1]*q[3], q[2]*q[3]};
}

bool supports(const Products& ps, int n) {
    return std::all_of(ps.begin(), ps.end(), [n](int p) { return is_square(p+n); });
}

void insert_record(Records& records, const Quad& q, int m, int n, Watch* watch = nullptr) {
    const Record record{q[0], q[1], q[2], q[3], m, n};
    records.insert(record);
    if (watch && watch->seconds < 0 && record == watch->wanted)
        watch->seconds = std::chrono::duration<double>(Clock::now() - watch->start).count();
}

std::vector<Int> lower_labels(int h, Int largestLabel) {
    std::vector<Int> labels;
    for (Int f = 1; f*f <= h; ++f) {
        if (h % f) continue;
        const Int difference = h/f - f;
        if (difference % 2) continue;
        const Int root = difference/2;
        if (root*root <= largestLabel) labels.push_back(root*root);
    }
    return labels;
}

struct Line {
    Int p, q;
    Int sum() const { return p+q; }
    Int intercept() const { return p*q; }
    bool fits(Int m, Int productBound) const {
        return p != m && q != m && std::abs(p-m) <= productBound
                               && std::abs(q-m) <= productBound;
    }
};

void reconstruct(const Line& first, const Line& second, const Line& third,
                 int m, int h, int entryBound, Records& records, Watch* watch = nullptr) {
    const Int pi = (first.p-m)*(first.q-m);
    for (Int x : {first.p-m, first.q-m}) {
        for (Int y : {second.p-m, second.q-m}) {
            for (Int z : {third.p-m, third.q-m}) {
                const __int128 numerator = static_cast<__int128>(x)*y*z;
                if (numerator % pi) continue;
                const __int128 a_squared = numerator/pi;
                if (a_squared <= 0 || a_squared > static_cast<Int>(entryBound)*entryBound) continue;
                const Int a = floor_root(static_cast<Int>(a_squared));
                if (a*a != a_squared || x%a || y%a || z%a) continue;
                if (std::max({a, std::abs(x/a), std::abs(y/a), std::abs(z/a)}) > entryBound)
                    continue;
                Quad q{static_cast<int>(a), static_cast<int>(x/a),
                       static_cast<int>(y/a), static_cast<int>(z/a)};
                std::sort(q.begin(), q.end());
                if (std::adjacent_find(q.begin(), q.end()) == q.end())
                    insert_record(records, canonical(q), m, m+h, watch);
            }
        }
    }
}

Result fixed_gap(const Box& box) {
    Result out;
    const Int productBound = box.entries*box.entries;
    const Int last_gap = std::min<Int>(box.gaps, 2LL * box.parameters);
    for (int h = 1; h <= last_gap; ++h) {
        const auto labels = lower_labels(h, productBound+box.parameters-h);
        if (labels.size() < 3) continue;
        std::vector<Line> lines;
        for (size_t i = 0; i < labels.size(); ++i)
            for (size_t j = i; j < labels.size(); ++j) lines.push_back({labels[i], labels[j]});

        std::vector<std::pair<Int, size_t>> intersections;
        for (size_t i = 0; i+2 < lines.size(); ++i) {
            intersections.clear();
            for (size_t j = i+1; j < lines.size(); ++j) {
                const Int denominator = lines[i].sum()-lines[j].sum();
                if (denominator == 0) continue;
                const Int numerator = lines[i].intercept()-lines[j].intercept();
                if (numerator % denominator) continue;
                const Int m = numerator/denominator;
                if (m < -box.parameters || m+h > box.parameters ||
                    !allowed_parameter(m) || !allowed_parameter(m+h)) continue;
                if (lines[i].fits(m, productBound) && lines[j].fits(m, productBound))
                    intersections.emplace_back(m, j);
            }
            std::sort(intersections.begin(), intersections.end());
            for (size_t j = 0; j+1 < intersections.size(); ++j) {
                const auto [m, left] = intersections[j];
                for (size_t k = j+1; k < intersections.size() && intersections[k].first == m; ++k)
                    reconstruct(lines[i], lines[left], lines[intersections[k].second],
                                static_cast<int>(m), h, box.entries, out.records);
            }
        }
    }
    return out;
}

struct PointCheck {
    const Quad& q;
    const Products& ps;
    Records& records;
    int m, low, high;
    Watch* watch = nullptr;

    void test(int n) const {
        if (n >= low && n <= high && allowed_parameter(n) && supports(ps, n))
            insert_record(records, q, m, n, watch);
    }
};

int receive_point(long numerator, long denominator, const mpz_t, void* data, int*) {
    if (denominator == 1) static_cast<PointCheck*>(data)->test(static_cast<int>(numerator));
    return 1;
}

class Ratpoints {
    mpz_t coefficients[7];
    ratpoints_interval domain[8] = {};
    ratpoints_args args = {};
public:
    Ratpoints() {
        for (auto& c : coefficients) mpz_init(c);
        args.degree = 6;
        find_points_init(&args);
    }
    ~Ratpoints() {
        find_points_clear(&args);
        for (auto& c : coefficients) mpz_clear(c);
    }
    Ratpoints(const Ratpoints&) = delete;
    Ratpoints& operator=(const Ratpoints&) = delete;

    void enumerate(PointCheck& check) {
        Products ordered = check.ps;
        std::sort(ordered.begin(), ordered.end());
        for (auto& c : coefficients) mpz_set_ui(c, 0);
        mpz_set_ui(coefficients[0], 1);
        int degree = 0;
        for (size_t i = 0; i < ordered.size();) {
            const int p = ordered[i];
            size_t j = i+1;
            while (j < ordered.size() && ordered[j] == p) ++j;
            // Removing square factors preserves nonzero square values. Check roots separately.
            if (j-i > 1) check.test(-p);
            if ((j-i)%2 != 0) {
                mpz_set(coefficients[degree+1], coefficients[degree]);
                for (int k = degree; k >= 1; --k) {
                    mpz_mul_si(coefficients[k], coefficients[k], p);
                    mpz_add(coefficients[k], coefficients[k], coefficients[k-1]);
                }
                mpz_mul_si(coefficients[0], coefficients[0], p);
                ++degree;
            }
            i = j;
        }
        if (degree == 0)
            throw std::logic_error("Distinct quadruple products cannot all have even multiplicity");

        args.cof = coefficients;
        args.degree = degree;
        args.height = std::max({1, std::abs(check.low), std::abs(check.high)});
        domain[0] = {check.low-0.25, check.high+0.25};
        args.domain = domain;
        args.num_inter = 1;
        args.b_low = 1;
        args.b_high = 1;
        args.sp1 = args.sp2 = args.num_primes = args.max_forbidden = -1;
        args.array_size = 0;
        args.sturm = -1;  // All individual factors are nonnegative in the integer interval.
        args.flags = RATPOINTS_NO_Y;
        if (find_points_work(&args, receive_point, &check) < 0)
            throw std::runtime_error("ratpoints rejected a bounded point search");
    }
};

Result graph_first(const Box& box) {
    Result out;
    Ratpoints ratpoints;  // Reused for the duration of this complete search.
    const int B = box.entries;
    const int maxProduct = B*B;
    const int vertices = 2*B+1;
    using Edge = std::pair<int, int>;
    std::vector<std::vector<Edge>> factors(2*maxProduct+1);
    for (int a = -B; a <= B; ++a)
        if (a != 0)
            for (int b = a+1; b <= B; ++b)
                if (b != 0) factors[a*b+maxProduct].emplace_back(a+B, b+B);

    std::vector<std::vector<int>> forward(vertices);
    std::vector<int> common;
    for (int m = -box.parameters; m < box.parameters; ++m) {
        if (!allowed_parameter(m) || maxProduct+m < 0) continue;
        for (auto& neighbors : forward) neighbors.clear();
        for (int r = 0; r*r <= maxProduct+m; ++r) {
            const int product = r*r-m;
            if (product < -maxProduct) continue;
            for (auto [a, b] : factors[product+maxProduct]) forward[a].push_back(b);
        }
        for (auto& neighbors : forward) std::sort(neighbors.begin(), neighbors.end());
        for (int a = 0; a < vertices; ++a) {
            for (auto b = forward[a].begin(); b != forward[a].end(); ++b) {
                common.clear();
                std::set_intersection(b+1, forward[a].end(), forward[*b].begin(),
                                      forward[*b].end(), std::back_inserter(common));
                for (auto c = common.begin(); c != common.end(); ++c) {
                    for (auto d = c+1; d != common.end(); ++d) {
                        if (!std::binary_search(forward[*c].begin(), forward[*c].end(), *d))
                            continue;
                        Quad q{a-B, *b-B, *c-B, *d-B};
                        if (q != canonical(q)) continue;
                        const auto ps = products(q);
                        const int low = std::max(m+1, -*std::min_element(ps.begin(), ps.end()));
                        const int high = std::min(box.parameters, m+box.gaps);
                        if (low > high) continue;
                        PointCheck check{q, ps, out.records, m, low, high};
                        ratpoints.enumerate(check);
                        ++out.ratpointsCalls;
                    }
                }
            }
        }
    }
    return out;
}

#ifndef MA3516_SEARCH_LIBRARY
int main(int argc, char** argv) {
    if (argc != 5 && argc != 6) {
        std::cerr << "Usage: quadruple_sweep B N H extra_repeats [graph-first]\n";
        return 2;
    }
    try {
        const Box box{std::stoi(argv[1]), std::stoi(argv[2]), std::stoi(argv[3])};
        const int repeats = std::stoi(argv[4]);
        // The pilot caps keep fixed-width label and reconstruction arithmetic exact.
        if (box.entries < 1 || box.entries > 2000 || box.parameters < 1 ||
            box.parameters > 200000 || box.gaps < 1 || box.gaps > 200000 || repeats < 0)
            throw std::invalid_argument("Benchmark bounds exceed supported range");
        const bool graph_runs_first = argc == 6 && std::string(argv[5]) == "graph-first";
        if (argc == 6 && !graph_runs_first) throw std::invalid_argument("Unknown search order");
        Result fixed, oracle;
        const auto measure = [&](Result (*search)(const Box&), Result& out) {
            const auto start = Clock::now();
            out = search(box);
            return std::chrono::duration<double>(Clock::now() - start).count();
        };
        double fixed_elapsed, graph_elapsed;
        if (graph_runs_first) {
            graph_elapsed = measure(graph_first, oracle);
            fixed_elapsed = measure(fixed_gap, fixed);
        } else {
            fixed_elapsed = measure(fixed_gap, fixed);
            graph_elapsed = measure(graph_first, oracle);
        }
        const Records& expected = fixed.records;
        std::cout << "first_run," << std::setprecision(10) << fixed_elapsed << ','
                  << graph_elapsed << ',' << expected.size() << ','
                  << oracle.ratpointsCalls << std::endl;
        if (expected != oracle.records) {
            std::cerr << "Record disagreement: fixed-gap " << expected.size()
                      << ", graph-first " << oracle.records.size() << '\n';
            for (const auto& r : expected)
                if (!oracle.records.count(r))
                    std::cerr << "Missing " << r[0] << ',' << r[1] << ',' << r[2]
                              << ',' << r[3] << ',' << r[4] << ',' << r[5] << '\n';
            throw std::runtime_error("Complete record sets differ");
        }
        for (const auto& r : expected) {
            const Products ps = products({r[0], r[1], r[2], r[3]});
            if (!supports(ps, r[4]) || !supports(ps, r[5]))
                throw std::runtime_error("Record failed independent square checks");
            std::cout << "record";
            for (int x : r) std::cout << ',' << x;
            std::cout << '\n';
        }
        for (int i = 0; i < repeats; ++i) {
            const auto time_it = [&](const char* label, Result (*search)(const Box&)) {
                const auto start = std::chrono::steady_clock::now();
                const auto result = search(box);
                const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now()-start;
                if (result.records != expected) throw std::runtime_error("Repeat record mismatch");
                std::cout << "timing," << box.entries << ',' << box.parameters << ',' << box.gaps
                          << ',' << (i+1) << ',' << label << ',' << std::setprecision(10)
                          << elapsed.count() << ',' << result.records.size() << ','
                          << result.ratpointsCalls << std::endl;
            };
            if (i%2 == 0) {
                time_it("fixed_gap", fixed_gap);
                time_it("graph_ratpoints", graph_first);
            } else {
                time_it("graph_ratpoints", graph_first);
                time_it("fixed_gap", fixed_gap);
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
#endif

