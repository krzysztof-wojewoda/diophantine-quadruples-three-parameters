#include <algorithm>
#include <array>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmp.h>

extern "C" {
#include "ratpoints.h"
}

using Int = long long;
using Wide = __int128;
using Quad = std::array<int, 4>;
using Products = std::array<Int, 6>;
using Clock = std::chrono::steady_clock;

Int root(Int n) {
    Int r = static_cast<Int>(std::sqrt(static_cast<double>(n)));
    while (static_cast<Wide>(r + 1) * (r + 1) <= n) ++r;
    while (static_cast<Wide>(r) * r > n) --r;
    return r;
}

Products products(const Quad& q) {
    const Int a = q[0], b = q[1], c = q[2], d = q[3];
    return {a*b, a*c, a*d, b*c, b*d, c*d};
}

bool supports(const Products& ps, Int n) {
    for (Int p : ps) {
        if (p + n < 0) return false;
        const Int r = root(p + n);
        if (r*r != p+n) return false;
    }
    return true;
}

Quad canonical(const Quad& q) {
    return std::max(q, Quad{-q[3], -q[2], -q[1], -q[0]});
}

bool allowed(Int n) {
    return n != 0 && n % 4 != 2 && n % 4 != -2;
}

struct Watch {
    Quad wanted;
    Int lower, upper;
    Clock::time_point start;
    double hit = -1;
    Int cliques = 0, calls = 0;

    bool observe(const Quad& q, Int n1, Int n2) {
        if (q != wanted || n1 != lower || n2 != upper) return false;
        hit = std::chrono::duration<double>(Clock::now() - start).count();
        return true;
    }
};

struct Line {
    Int p, q;
    Int sum() const { return p + q; }
    Wide intercept() const { return static_cast<Wide>(p) * q; }
    bool fits(Int m, Int bound) const {
        return p != m && q != m && std::abs(p-m) <= bound && std::abs(q-m) <= bound;
    }
};

bool reconstruct(const Line& first, const Line& second, const Line& third,
                 Int m, Int h, int bound, Watch& watch) {
    const Wide pi = static_cast<Wide>(first.p-m) * (first.q-m);
    for (Int x : {first.p-m, first.q-m}) {
        for (Int y : {second.p-m, second.q-m}) {
            for (Int z : {third.p-m, third.q-m}) {
                const Wide numerator = static_cast<Wide>(x) * y * z;
                if (numerator % pi != 0) continue;
                const Wide a_squared = numerator/pi;
                if (a_squared < 1 || a_squared > static_cast<Int>(bound)*bound) continue;
                const Int a = root(static_cast<Int>(a_squared));
                if (a*a != a_squared || x%a || y%a || z%a) continue;
                if (std::max({std::abs(x/a), std::abs(y/a), std::abs(z/a)}) > bound) continue;
                Quad q{static_cast<int>(a), static_cast<int>(x/a),
                       static_cast<int>(y/a), static_cast<int>(z/a)};
                std::sort(q.begin(), q.end());
                if (std::adjacent_find(q.begin(), q.end()) == q.end() &&
                    watch.observe(canonical(q), m, m+h)) return true;
            }
        }
    }
    return false;
}

bool fixed_gap(int bound, Int cap, Int h, Watch& watch) {
    const Int max_product = static_cast<Int>(bound)*bound;
    std::vector<Int> labels;
    for (Int f = 1; f*f <= h; ++f) {
        if (h % f != 0) continue;
        const Int difference = h/f-f;
        if (difference%2 != 0) continue;
        const Int u = difference/2;
        if (u*u <= max_product+cap-h) labels.push_back(u*u);
    }
    std::vector<Line> lines;
    for (size_t i = 0; i < labels.size(); ++i)
        for (size_t j = i; j < labels.size(); ++j) lines.push_back({labels[i], labels[j]});

    std::vector<std::pair<Int, size_t>> intersections;
    for (size_t i = 0; i + 2 < lines.size(); ++i) {
        intersections.clear();
        for (size_t j = i + 1; j < lines.size(); ++j) {
            const Int divisor = lines[i].sum() - lines[j].sum();
            if (divisor == 0) continue;
            const Wide difference = lines[i].intercept() - lines[j].intercept();
            if (difference % divisor != 0) continue;
            const Wide m = difference/divisor;
            if (m < -cap || m > cap-h) continue;
            const Int n1 = static_cast<Int>(m);
            if (allowed(n1) && allowed(n1+h) && lines[i].fits(n1, max_product) &&
                lines[j].fits(n1, max_product)) intersections.emplace_back(n1, j);
        }
        std::sort(intersections.begin(), intersections.end());
        for (size_t j = 0; j + 1 < intersections.size(); ++j) {
            const auto [m, left] = intersections[j];
            for (size_t k = j + 1; k < intersections.size() && intersections[k].first == m; ++k)
                if (reconstruct(lines[i], lines[left], lines[intersections[k].second], m, h, bound, watch))
                    return true;
        }
    }
    return false;
}

std::vector<int> primes_through(int bound) {
    std::vector<bool> composite(bound+1);
    std::vector<int> primes;
    for (int p = 2; p <= bound; ++p) {
        if (composite[p]) continue;
        primes.push_back(p);
        for (Int j = static_cast<Int>(p)*p; j <= bound; j += p) composite[j] = true;
    }
    return primes;
}

void divisors_of(Int value, const std::vector<int>& primes, std::vector<Int>& divisors) {
    divisors.assign(1, 1);
    for (Int p : primes) {
        if (p*p > value) break;
        if (value%p != 0) continue;
        const size_t count = divisors.size();
        Int power = 1;
        do {
            value /= p;
            power *= p;
            for (size_t j = 0; j < count; ++j) divisors.push_back(divisors[j]*power);
        } while (value%p == 0);
    }
    if (value > 1) {
        const size_t count = divisors.size();
        for (size_t j = 0; j < count; ++j) divisors.push_back(divisors[j]*value);
    }
}

struct PointCheck {
    const Quad& q;
    const Products& ps;
    Int first, low, high;
    Watch& watch;
    Int offset = 0;

    bool test(Int n) const {
        return n >= low && n <= high && allowed(n) && supports(ps, n) && watch.observe(q, first, n);
    }
};

int point_callback(long numerator, long denominator, const mpz_t, void* raw, int* quit) {
    const auto& check = *static_cast<PointCheck*>(raw);
    if (denominator == 1 && check.test(check.offset + numerator)) *quit = 1;
    return 1;
}

class RatpointsSearch {
    mpz_t coefficients[7], constant;
    ratpoints_interval domain[8] = {};
    ratpoints_args args = {};

public:
    RatpointsSearch() {
        for (auto& coefficient : coefficients) mpz_init(coefficient);
        mpz_init(constant);
        args.degree = 6;
        find_points_init(&args);
    }

    ~RatpointsSearch() {
        find_points_clear(&args);
        for (auto& coefficient : coefficients) mpz_clear(coefficient);
        mpz_clear(constant);
    }

    bool search(PointCheck& check) {
        auto ordered = check.ps;
        std::sort(ordered.begin(), ordered.end());
        std::vector<Int> factors;
        for (size_t i = 0; i < ordered.size();) {
            size_t j = i+1;
            while (j < ordered.size() && ordered[j] == ordered[i]) ++j;
            if (j-i > 1 && check.test(-ordered[i])) return true;
            if ((j-i)%2 != 0) factors.push_back(ordered[i]);
            i = j;
        }
        if (factors.empty()) throw std::logic_error("Expected at least one odd-multiplicity product");

        // Search consecutive intervals in x = n2 - offset to fit Windows C long.
        const Int width = LONG_MAX;
        for (Int lo = check.low; lo <= check.high;) {
            const Int hi = lo + std::min(check.high-lo, width-1);
            check.offset = lo + (hi-lo)/2;
            for (auto& coefficient : coefficients) mpz_set_ui(coefficient, 0);
            mpz_set_ui(coefficients[0], 1);
            int degree = 0;
            for (Int p : factors) {
                const auto value = std::to_string(p + check.offset);
                mpz_set_str(constant, value.c_str(), 10);
                mpz_set(coefficients[degree+1], coefficients[degree]);
                for (int k = degree; k >= 1; --k) {
                    mpz_mul(coefficients[k], coefficients[k], constant);
                    mpz_add(coefficients[k], coefficients[k], coefficients[k-1]);
                }
                mpz_mul(coefficients[0], coefficients[0], constant);
                ++degree;
            }
            args.cof = coefficients;
            args.degree = degree;
            args.height = static_cast<long>(std::max<Int>(1, hi-check.offset));
            domain[0] = {lo-check.offset-0.25, hi-check.offset+0.25};
            args.domain = domain;
            args.num_inter = 1;
            args.b_low = args.b_high = 1;
            args.sp1 = args.sp2 = args.num_primes = args.max_forbidden = -1;
            args.array_size = 0;
            args.sturm = -1;
            args.flags = RATPOINTS_NO_Y;
            ++check.watch.calls;
            if (find_points_work(&args, point_callback, &check) < 0)
                throw std::runtime_error("ratpoints rejected a translated interval");
            if (check.watch.hit >= 0) return true;
            lo = hi+1;
        }
        return false;
    }
};

bool divisor_parameters(PointCheck& check, const std::vector<int>& primes, std::vector<Int>& divisors) {
    auto ordered = check.ps;
    std::sort(ordered.begin(), ordered.end());
    Int low = 0, gap = std::numeric_limits<Int>::max();
    for (size_t i = 1; i < ordered.size(); ++i) {
        const Int difference = ordered[i] - ordered[i-1];
        if (difference > 0 && difference < gap) {
            low = ordered[i-1];
            gap = difference;
        }
    }
    divisors_of(gap, primes, divisors);
    for (Int f : divisors) {
        const Int g = gap/f;
        if (g < f || (g-f)%2 != 0) continue;
        const Int u = (g-f)/2;
        const Wide candidate = static_cast<Wide>(u)*u-low;
        if (candidate >= check.low && candidate <= check.high && check.test(static_cast<Int>(candidate)))
            return true;
    }
    return false;
}

struct CliqueTiming {
    double enumeration_seconds, second_parameter_seconds;
    Int calls;
    bool recovered;
};

struct GraphProfile {
    double graph_seconds = 0, ratpoints_setup_seconds = 0;
    std::vector<CliqueTiming> cliques;
};

bool graph_first(int bound, Int cap, Int first, bool use_ratpoints, Watch& watch,
                 GraphProfile* profile = nullptr) {
    const Int max_product = static_cast<Int>(bound)*bound;
    const int vertices = 2*bound+1;
    const auto primes = primes_through(static_cast<int>(root(2*max_product)));
    std::vector<std::vector<int>> forward(vertices);
    std::vector<Int> divisors;
    for (Int r = 0; r*r <= max_product+first; ++r) {
        const Int p = r*r-first;
        if (p == 0 || p < -max_product) continue;
        const Int magnitude = std::abs(p);
        divisors_of(magnitude, primes, divisors);
        for (Int x : divisors) {
            const Int y = magnitude/x;
            if (x > y || y > bound) continue;
            if (p < 0) {
                forward[bound-y].push_back(static_cast<int>(bound+x));
                if (x != y) forward[bound-x].push_back(static_cast<int>(bound+y));
            } else if (x != y) {
                forward[bound+x].push_back(static_cast<int>(bound+y));
                forward[bound-y].push_back(static_cast<int>(bound-x));
            }
        }
    }
    for (auto& neighbors : forward) std::sort(neighbors.begin(), neighbors.end());
    const auto graph_ready = profile ? Clock::now() : Clock::time_point{};
    RatpointsSearch ratpoints;
    std::vector<int> common;
    auto enumeration_start = profile ? Clock::now() : Clock::time_point{};
    if (profile) {
        profile->graph_seconds = std::chrono::duration<double>(graph_ready-watch.start).count();
        profile->ratpoints_setup_seconds = std::chrono::duration<double>(enumeration_start-graph_ready).count();
    }
    for (int a = 0; a < vertices; ++a) {
        for (auto b = forward[a].begin(); b != forward[a].end(); ++b) {
            common.clear();
            std::set_intersection(b+1, forward[a].end(), forward[*b].begin(),
                                  forward[*b].end(), std::back_inserter(common));
            for (auto c = common.begin(); c != common.end(); ++c) {
                for (auto d = c+1; d != common.end(); ++d) {
                    if (!std::binary_search(forward[*c].begin(), forward[*c].end(), *d)) continue;
                    const Quad q{a-bound, *b-bound, *c-bound, *d-bound};
                    if (q != canonical(q)) continue;
                    const Products ps = products(q);
                    PointCheck check{q, ps, first, first+1, cap, watch};
                    ++watch.cliques;
                    if (use_ratpoints && watch.cliques % 128 == 0)
                        std::cerr << "processed_cliques," << watch.cliques << ",ratpoints_calls," << watch.calls
                                  << ",seconds," << std::chrono::duration<double>(Clock::now()-watch.start).count() << '\n';
                    const auto second_start = profile ? Clock::now() : Clock::time_point{};
                    const Int previous_calls = watch.calls;
                    const bool recovered = use_ratpoints ? ratpoints.search(check)
                                                        : divisor_parameters(check, primes, divisors);
                    if (profile) {
                        const auto second_end = Clock::now();
                        profile->cliques.push_back({
                            std::chrono::duration<double>(second_start-enumeration_start).count(),
                            std::chrono::duration<double>(second_end-second_start).count(),
                            watch.calls-previous_calls,
                            recovered
                        });
                        enumeration_start = Clock::now();
                    }
                    if (recovered) return true;
                }
            }
        }
    }
    return false;
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: quadruple_large_control pilot|large fixed|ratpoints|divisors|paired|profile-ratpoints repeats\n";
        return 2;
    }
    try {
        const std::string control = argv[1], method = argv[2];
        const bool pilot = control == "pilot";
        if (!pilot && control != "large") throw std::invalid_argument("Unknown control");
        const Quad q = pilot ? Quad{-1,7,64,119} : Quad{-29791,77841,100625,216000};
        const Int first = pilot ? 128 : 6448694400LL;
        const Int second = pilot ? 848 : 9977486400LL;
        const Int gap = second-first;
        const int bound = q.back();
        const int repeats = std::stoi(argv[3]);
        if (repeats < 1 || !supports(products(q), first) || !supports(products(q), second))
            throw std::runtime_error("Invalid control or repeat count");
        std::cout << std::setprecision(10);
        for (int run = 1; run <= repeats; ++run) {
            const auto measure = [&](const std::string& name) {
                GraphProfile profile;
                const bool profiling = name == "profile-ratpoints";
                Watch watch{q, first, second, Clock::now()};
                const bool recovered = name == "fixed" ? fixed_gap(bound, second, gap, watch)
                    : graph_first(bound, second, first, name != "divisors", watch, profiling ? &profile : nullptr);
                if (!recovered || watch.hit < 0) throw std::runtime_error("Failed to recover the target");
                std::cout << control << ',' << run << ',' << name << ',' << bound << ',' << second
                          << ',' << (name == "fixed" ? gap : first) << ',' << watch.hit
                          << ',' << watch.cliques << ',' << watch.calls << std::endl;
                if (profiling) {
                    std::cout << "setup," << profile.graph_seconds << ',' << profile.ratpoints_setup_seconds << '\n';
                    for (size_t index = 0; index < profile.cliques.size(); ++index) {
                        const auto& timing = profile.cliques[index];
                        std::cout << "clique," << index+1 << ',' << timing.enumeration_seconds << ','
                                  << timing.second_parameter_seconds << ',' << timing.calls << ',' << timing.recovered << '\n';
                    }
                }
            };
            if (method == "paired") {
                if (run%2 == 1) { measure("fixed"); measure("ratpoints"); }
                else { measure("ratpoints"); measure("fixed"); }
            } else if (method == "fixed" || method == "ratpoints" || method == "divisors" || method == "profile-ratpoints") {
                measure(method);
            } else throw std::invalid_argument("Unknown method");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
