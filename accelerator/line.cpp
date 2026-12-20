// SPDX-License-Identifier: GPL-3.0-or-later
// FrobInt rational transport. Specialize at an exact point before clearing
// row denominators. Each polynomial on a line is interned, even across orders.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>
#include <flint/arb.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/gr.h>
#include <flint/nfloat.h>
#include <flint/acb.h>

using namespace std;
using Clock = chrono::steady_clock;
static void check(bool ok, const char *text) {
    if (!ok)
        throw runtime_error(text);
}
static void valid(int rc) {
    check(rc == 0, "FLINT arithmetic failure");
}
static double elapsed(Clock::time_point t) {
    return chrono::duration<double>(Clock::now() - t).count();
}
template <class T> T readnum() {
    T t;
    check(bool(cin >> t), "truncated input");
    return t;
}
static string readstr() {
    return readnum<string>();
}
static int count_in(int hi) {
    auto x = readnum<int>();
    check(x >= 0 && x <= hi, "unexpected size");
    return x;
}
struct Int {
    fmpz_t z;
    Int() { fmpz_init(z); }
    Int(const Int &o) : Int() { fmpz_set(z, o.z); }
    Int &operator=(const Int &o) {
        fmpz_set(z, o.z);
        return *this;
    }
    ~Int() { fmpz_clear(z); }
};
struct Rat {
    fmpq_t q;
    Rat() { fmpq_init(q); }
    explicit Rat(const string &s) : Rat() {
        check(fmpq_set_str(q, s.c_str(), 10) == 0 && !fmpz_is_zero(fmpq_denref(q)), "rational required");
        fmpq_canonicalise(q);
    }
    Rat(const Rat &o) : Rat() { fmpq_set(q, o.q); }
    Rat &operator=(const Rat &o) {
        fmpq_set(q, o.q);
        return *this;
    }
    ~Rat() { fmpq_clear(q); }
};
struct Poly {
    fmpq_poly_t v;
    Poly() { fmpq_poly_init(v); }
    Poly(const Poly &o) : Poly() { fmpq_poly_set(v, o.v); }
    Poly(Poly &&o) noexcept : Poly() { fmpq_poly_swap(v, o.v); }
    Poly &operator=(Poly o) {
        fmpq_poly_swap(v, o.v);
        return *this;
    }
    ~Poly() { fmpq_poly_clear(v); }
    int len() const { return fmpq_poly_length(v); }
    string key() const {
        auto s = fmpq_poly_get_str(v);
        string k(s);
        flint_free(s);
        return k;
    }
};
static Poly quotient(const Poly &a, const Poly &b) {
    Poly t;
    check(fmpq_poly_divides(t.v, a.v, b.v), "non-exact row division");
    return t;
}
static Poly product(const Poly &a, const Poly &b) {
    Poly t;
    fmpq_poly_mul(t.v, a.v, b.v);
    return t;
}

// Fast scanner for the sparse rational input format. Only monomials with
// nonnegative exponents and integer/rational coefficients are accepted.
struct Reader {
    string_view xs;
    size_t i = 0;
    char peek() const { return i == xs.size() ? '\0' : xs.at(i); }
    void take(char c) {
        check(peek() == c, "bad monomial array");
        i++;
    }
    int power() {
        check(peek() >= '0' && peek() <= '9', "nonnegative exponent required");
        int x = 0;
        while (peek() >= '0' && peek() <= '9') {
            x = 10 * x + (xs[i++] - '0');
            check(x <= 512, "degree above 512");
        }
        return x;
    }
    string_view coeff() {
        take('"');
        size_t p = i;
        while (peek() && peek() != '"')
            i++;
        auto v = xs.substr(p, i - p);
        take('"');
        return v;
    }
};
struct Term {
    int a, b;
    string_view c;
};
struct Pull {
    // Select one polynomial variable as the line coordinate and fix the other,
    // or substitute two affine functions of a common parameter.
    char ax;
    Rat factor;
    vector<Int> up, vp;
    vector<Poly> xp, bp;
    Pull(char a, const vector<string> &coord) : ax(a), factor(coord.at(0)) {
        if (ax == 't') {
            for (int j : {0, 1}) {
                vector<Poly> &ps = j == 0 ? xp : bp;
                ps.resize(2);
                fmpq_poly_one(ps[0].v);
                for (int l = 0; l <= 1; l++) {
                    Rat q(coord[1 + 2 * j + l]);
                    fmpq_poly_set_coeff_fmpq(ps[1].v, l, q.q);
                }
            }
        } else {
            check(ax == 'x' || ax == 'z', "axis");
            Rat u(coord.at(1));
            up.resize(2);
            vp.resize(2);
            fmpz_one(up[0].z);
            fmpz_one(vp[0].z);
            fmpz_set(up[1].z, fmpq_numref(u.q));
            fmpz_set(vp[1].z, fmpq_denref(u.q));
        }
    }
    vector<Term> terms;
    vector<Int> powtab;
    vector<Int> buckets;
    static void ensure(vector<Int> &p, int d) {
        while (int(p.size()) <= d) {
            p.emplace_back();
            fmpz_mul(p.back().z, p[p.size() - 2].z, p[1].z);
        }
    }
    static void extend(vector<Poly> &p, int d) {
        while (int(p.size()) <= d)
            p.push_back(product(p.back(), p[1]));
    }
    Poly parse(Reader &s) {
        terms.clear();
        int amax = 0, bmax = 0;
        bool rational = false;
        s.take('[');
        while (s.peek() != ']') {
            if (!terms.empty())
                s.take(',');
            s.take('[');
            int a = s.power();
            s.take(',');
            int b = s.power();
            s.take(',');
            auto c = s.coeff();
            s.take(']');
            if (ax == 'z')
                swap(a, b);
            amax = max(amax, a);
            bmax = max(bmax, b);
            rational |= (c.find('/') != string_view::npos);
            terms.push_back({a, b, c});
        }
        s.take(']');
        Poly y;
        if (ax == 't') {
            extend(xp, amax);
            extend(bp, bmax);
            vector<Poly> buckets(amax + 1);
            for (auto &e : terms) {
                Rat v(string(e.c));
                Poly t;
                fmpq_poly_scalar_mul_fmpq(t.v, bp[e.b].v, v.q);
                fmpq_poly_add(buckets[e.a].v, buckets[e.a].v, t.v);
            }
            for (int i = 0; i <= amax; i++) {
                auto p = product(xp[i], buckets[i]);
                fmpq_poly_add(y.v, y.v, p.v);
            }
            return y;
        }
        ensure(up, bmax);
        ensure(vp, bmax);
        if (int(powtab.size()) <= bmax)
            powtab.resize(bmax + 1);
        for (int i = 0; i <= bmax; i++)
            fmpz_mul(powtab[i].z, up[i].z, vp[bmax - i].z);
        if (rational) {
            vector<Rat> acc(amax + 1);
            for (auto &e : terms) {
                Rat v(string(e.c));
                fmpq_mul_fmpz(v.q, v.q, powtab[e.b].z);
                fmpq_add(acc[e.a].q, acc[e.a].q, v.q);
            }
            for (int i = 0; i <= amax; i++)
                fmpq_poly_set_coeff_fmpq(y.v, i, acc[i].q);
        } else {
            if (int(buckets.size()) <= amax)
                buckets.resize(amax + 1);
            for (int i = 0; i <= amax; i++)
                fmpz_zero(buckets[i].z);
            Int temp;
            for (auto &e : terms) {
                const auto t = e.c;
                if (t.size() <= 18) {
                    bool neg = t.size() && t.front() == '-';
                    check(t.size() > size_t(neg), "empty integer");
                    long c = 0;
                    for (size_t j = neg; j < t.size(); j++) {
                        unsigned d = t[j] - '0';
                        check(d <= 9, "bad integer");
                        c = 10 * c + d;
                    }
                    fmpz_addmul_si(buckets[e.a].z, powtab[e.b].z, neg ? -c : c);
                } else {
                    check(fmpz_set_str(temp.z, string(t).c_str(), 10) == 0, "bad integer");
                    fmpz_addmul(buckets[e.a].z, powtab[e.b].z, temp.z);
                }
            }
            for (int i = 0; i <= amax; i++)
                fmpq_poly_set_coeff_fmpz(y.v, i, buckets[i].z);
        }
        fmpq_poly_scalar_div_fmpz(y.v, y.v, vp[bmax].z);
        return y;
    }
};
struct Edge {
    int col, k;
    int weight_id;
};
struct Row {
    int d = -1;
    vector<Edge> edges;
    // Product of the row denominator and a partial sum is assembled as
    // (D / D_group) * sum_j (D_group * A_ij) Y_j for wide rows.
    struct Group {
        int first, end, multiplier;
    };
    vector<Group> groups;
};
struct Line {
    int n;
    vector<Poly> pol;
    vector<Row> rows;
    vector<int> dens;
    vector<int> selected;
    vector<vector<int>> blocks;
    // Strongly connected components in dependency order. A block can use
    // every coefficient of an earlier block, but only the preceding Taylor
    // orders of its own unknowns. Keep traversal iterative for large inputs.
    void decompose() {
        vector<vector<int>> parents(n);
        for (int i = 0; i < n; ++i)
            for (auto e : rows[i].edges)
                parents[e.col].push_back(i);
        vector<int> seen(n), post;
        vector<pair<int, size_t>> stack;
        for (int root = 0; root < n; root++) {
            if (seen[root])
                continue;
            stack.emplace_back(root, 0);
            seen[root] = 1;
            while (!stack.empty()) {
                int i = stack.back().first;
                auto &k = stack.back().second;
                if (k == parents[i].size()) {
                    post.push_back(i);
                    stack.pop_back();
                } else {
                    int j = parents[i][k++];
                    if (!seen[j]) {
                        seen[j] = 1;
                        stack.emplace_back(j, 0);
                    }
                }
            }
        }
        for (auto it = post.rbegin(); it != post.rend(); ++it) {
            if (!seen[*it])
                continue;
            auto &block = blocks.emplace_back();
            block.push_back(*it);
            seen[*it] = 0;
            for (size_t k = 0; k < block.size(); k++) {
                for (auto e : rows[block[k]].edges) {
                    if (seen[e.col]) {
                        seen[e.col] = 0;
                        block.push_back(e.col);
                    }
                }
            }
        }
    }
    map<string, int> ids;
    int intern(Poly p) {
        auto r = ids.emplace(p.key(), int(pol.size()));
        if (r.second)
            pol.push_back(move(p));
        return r.first->second;
    }
    explicit Line(int dim) : n(dim), rows(n) {}
    void read() {
        auto t = Clock::now();
        string ax = readstr();
        check(ax == "x" || ax == "z" || ax == "t", "axis");
        vector<string> params(ax == "t" ? 5 : 2);
        for (auto &x : params)
            x = readstr();
        Pull pull(ax[0], params);
        int nf = count_in(500000), ne = count_in(10000000), ns = count_in(n);
        for (int i = 0; i < ns; i++)
            selected.push_back(count_in(n - 1));
        vector<pair<int, int>> rat;
        rat.reserve(nf);
        map<string, int> denom_memo;
        for (int k = 0; k < nf; k++) {
            string blob = readstr();
            Reader s{blob};
            s.take('[');
            Poly a = pull.parse(s);
            s.take(',');
            auto ds = string_view(blob).substr(s.i);
            auto it = denom_memo.find(string(ds));
            int raw;
            if (it == denom_memo.end()) {
                Poly b = pull.parse(s);
                s.take(']');
                check(s.i == s.xs.size(), "trailing input");
                check(b.len() > 0, "path lies on a pole");
                raw = intern(move(b));
                denom_memo.emplace(string(ds), raw);
            } else
                raw = it->second;
            Poly g;
            fmpq_poly_gcd(g.v, a.v, pol[raw].v);
            Poly d = quotient(pol[raw], g);
            a = quotient(a, g);
            Rat lc;
            fmpq_poly_get_coeff_fmpq(lc.q, d.v, d.len() - 1);
            fmpq_poly_scalar_div_fmpq(a.v, a.v, lc.q);
            fmpq_poly_scalar_mul_fmpq(a.v, a.v, pull.factor.q);
            fmpq_poly_make_monic(d.v, d.v);
            int i = intern(move(a)), j = intern(move(d));
            rat.emplace_back(i, j);
        }
        // The common denominator of two rational slopes may exceed a machine
        // word. Keep exact weights outside the hot series loop.
        map<string, int> weight_ids;
        vector<Int> weights;
        for (int e = 0; e < ne; e++) {
            int i = count_in(n - 1), j = count_in(n - 1), k = count_in(nf - 1);
            auto [it, init] = weight_ids.emplace(readstr(), int(weights.size()));
            if (init) {
                weights.emplace_back();
                check(fmpz_set_str(weights.back().z, it->first.c_str(), 10) == 0, "integer weight required");
            }
            if (!fmpz_is_zero(weights[it->second].z) && pol[rat[k].first].len())
                rows[i].edges.push_back({j, k, it->second});
        }
        map<pair<int, int>, int> lcms, quotients;
        map<tuple<int, int, int>, int> shifted;
        Poly one;
        fmpq_poly_one(one.v);
        int oneid = intern(one);
        set<int> ds;
        long width = 0, edges = 0;
        for (auto &r : rows) {
            int d = oneid;
            for (auto e : r.edges) {
                int f = rat[e.k].second;
                if (f == d || f == oneid)
                    continue;
                if (d == oneid) {
                    d = f;
                    continue;
                }
                auto [it, init] = lcms.emplace(minmax(d, f), 0);
                if (init) {
                    Poly l;
                    fmpq_poly_lcm(l.v, pol[d].v, pol[f].v);
                    it->second = intern(move(l));
                }
                d = it->second;
            }
            r.d = d;
            ds.insert(d);
            edges += r.edges.size();
            long flat = 0, split = 0;
            map<int, vector<Edge>> byden;
            for (auto e : r.edges) {
                auto [num, den] = rat[e.k];
                flat += pol[num].len() + pol[d].len() - pol[den].len();
                split += pol[num].len();
                byden[den].push_back(e);
            }
            for (const auto &[den, members] : byden) {
                int gap = pol[d].len() - pol[den].len();
                if (gap)
                    split += gap + 3;
            }
            if (split * 10 < flat * 9) {
                r.edges.clear();
                for (auto &[den, members] : byden) {
                    int gap = pol[d].len() - pol[den].len();
                    if (gap && (members.size() - 1) * gap > 3)
                        continue;
                    r.edges.insert(r.edges.end(), members.begin(), members.end());
                    members.clear();
                }
                for (auto &[den, members] : byden) {
                    if (members.empty())
                        continue;
                    int start = int(r.edges.size());
                    r.edges.insert(r.edges.end(), members.begin(), members.end());
                    auto [jt, must] = quotients.emplace(make_pair(d, den), 0);
                    if (must)
                        jt->second = intern(quotient(pol[d], pol[den]));
                    width += pol[jt->second].len();
                    r.groups.push_back({start, int(r.edges.size()), jt->second});
                }
            }
            int direct = r.groups.empty() ? int(r.edges.size()) : r.groups[0].first;
            int edge_num = 0;
            for (auto &e : r.edges) {
                auto [num, den] = rat[e.k];
                int target = edge_num++ < direct ? d : den;
                auto [it, init] = shifted.emplace(make_tuple(target, e.k, e.weight_id), 0);
                if (init) {
                    auto [jt, must] = quotients.emplace(make_pair(target, den), 0);
                    if (must)
                        jt->second = target == den ? oneid : intern(quotient(pol[target], pol[den]));
                    Poly p = product(pol[num], pol[jt->second]);
                    const auto &weight = weights[e.weight_id];
                    if (!fmpz_is_one(weight.z))
                        fmpq_poly_scalar_mul_fmpz(p.v, p.v, weight.z);
                    it->second = intern(move(p));
                }
                e.k = it->second;
                width += pol[e.k].len();
            }
        }
        dens.assign(ds.begin(), ds.end());
        // Remove unused intermediate polynomials before converting to floats.
        vector<int> remap(pol.size(), -1);
        vector<Poly> keep;
        auto put = [&](int &i) {
            if (remap[i] < 0) {
                remap[i] = keep.size();
                keep.push_back(move(pol[i]));
            }
            i = remap[i];
        };
        for (auto &i : dens)
            put(i);
        for (auto &r : rows) {
            put(r.d);
            for (auto &g : r.groups)
                put(g.multiplier);
            for (auto &e : r.edges)
                put(e.k);
        }
        pol = move(keep);
        decompose();
        ids.clear();
        int max_degree = 0;
        for (const auto &p : pol)
            max_degree = max(max_degree, p.len() - 1);
        for (auto &r : rows)
            for (auto &g : r.groups)
                for (int j = g.first; j < g.end; j++)
                    max_degree = max(max_degree, pol[r.edges[j].k].len() + pol[g.multiplier].len() - 2);
        cout << "READY " << dens.size() << ' ' << pol.size() << ' ' << edges << ' ' << width << ' '
             << elapsed(t) << ' ' << max_degree << "\n";
        for (int i : dens)
            cout << pol[i].key() << "\n";
        cout << flush;
    }
};
// Fixed precision FLINT nfloat. On real segments Y may still be complex.
// Use two real convolution sums, without separately expanding A_ij / d_i.
using Ptr = ulong *;
struct Arena {
    vector<ulong> mem;
    size_t s;
    Arena(size_t width, size_t n) : mem(width * n), s(width) {}
    Ptr operator()(size_t i) { return mem.data() + i * s; }
};
struct Solver {
    Line &line;
    int bits, n, w, cap, words;
    gr_ctx_t ctx, rctx;
    vector<int> base, len;
    Arena input, cv, series, dseries, aux;
    Arena reversed;
    bool sparse = false;
    bool sample = false;
    vector<string> probes;
    void load(Arena &dest, bool at_one) {
        Rat q;
        Int one;
        fmpz_one(one.z);
        Poly p;
        for (size_t k = 0; k < line.pol.size(); k++) {
            fmpq_poly_set(p.v, line.pol[k].v);
            if (at_one)
                _fmpz_poly_taylor_shift(fmpq_poly_numref(p.v), one.z, len[k]);
            for (int j = 0; j < len[k]; j++) {
                fmpq_poly_get_coeff_fmpq(q.q, p.v, j);
                valid(nfloat_set_fmpq(dest(base[k] + j), q.q, rctx));
            }
        }
    }
    Solver(Line &l, int b, int N)
        : line(l), bits(b), n(l.n), w(2 + (b + 63) / 64), cap(N + 1), words(0), input(w, 0), cv(w, 0),
          series(w, 2 * n * cap), dseries(w, 2 * n * cap), aux(w, 32 + 4 * n), reversed(w, 0) {
        valid(nfloat_complex_ctx_init(ctx, bits, 0));
        valid(nfloat_ctx_init(rctx, bits, 0));
        check(NFLOAT_CTX_DATA_NLIMBS(ctx) == w && NFLOAT_CTX_DATA_NLIMBS(rctx) == w, "FLINT limb width");
        for (auto &p : line.pol) {
            base.push_back(words);
            len.push_back(p.len());
            words += p.len();
        }

        cv = Arena(2 * w, words);
    }
    ~Solver() {
        gr_ctx_clear(ctx);
        gr_ctx_clear(rctx);
    }
    void number(Ptr x, const string &s) {
        if (s.find('/') != string::npos) {
            Rat a(s);
            valid(nfloat_set_fmpq(x, a.q, rctx));
        } else {
            arb_t a;
            arb_init(a);
            check(!arb_set_str(a, s.c_str(), bits + 32) && arb_is_finite(a), "finite number required");
            valid(nfloat_set_arf(x, arb_midref(a), rctx));
            arb_clear(a);
        }
    }
    void emit(Ptr x, int digits) {
        if (NFLOAT_IS_ZERO(x)) {
            cout << "0";
            return;
        }
        arb_t a;
        arb_init(a);
        valid(nfloat_get_arf(arb_midref(a), x, rctx));
        char *s = arb_get_str(a, digits, ARB_STR_NO_RADIUS);
        cout << s;
        flint_free(s);
        arb_clear(a);
    }
    void pairout(Ptr x, Ptr y, int digits) {
        emit(x, digits);
        cout << ' ';
        emit(y, digits);
        cout << '\n';
    }
    void init() {
        for (int i = 0; i < 2 * n; i++)
            number(aux(32 + i), readstr());
    }
    template <bool real> void step(Ptr center, Ptr h, int order, int digits, int save, bool at_one) {
        Arena &source = at_one ? reversed : input;
        if (source.mem.empty()) {
            source = Arena(w, words);
            load(source, at_one);
        }
        const int stride = real ? 1 : 2;
        auto tab = [&](int k, int j = 0) { return cv.mem.data() + size_t(base[k] + j) * stride * w; };
        auto y = [&](int i, int j = 0) { return series((2 * i) * cap + j * stride); };
        auto dy = [&](int i, int j = 0) { return dseries((2 * i) * cap + j * stride); };
        auto imag = [&](Ptr p) { return p + (real ? cap : 1) * w; };
        auto mult = [&](Ptr d, Ptr a, Ptr b) {
            if constexpr (real)
                valid(nfloat_mul(d, a, b, rctx));
            else
                valid(nfloat_complex_mul(d, a, b, ctx));
        };
        auto add = [&](Ptr d, Ptr a, Ptr b) {
            if constexpr (real)
                valid(nfloat_add(d, a, b, rctx));
            else
                valid(nfloat_complex_add(d, a, b, ctx));
        };
        auto conv = [&](Ptr acc, Ptr coeff, Ptr state, int L, bool sub, int mask) {
            if constexpr (real) {
                if (mask & 1) {
                    valid(_nfloat_vec_dot_rev(aux(8), acc, sub, coeff, state, L, rctx));
                    memcpy(acc, aux(8), w * sizeof(ulong));
                }
                if (mask & 2) {
                    valid(_nfloat_vec_dot_rev(aux(9), acc + w, sub, coeff, imag(state), L, rctx));
                    memcpy(acc + w, aux(9), w * sizeof(ulong));
                }
            } else {
                valid(_nfloat_complex_vec_dot_rev(aux(8), acc, sub, coeff, state, L, ctx));
                memcpy(acc, aux(8), 2 * w * sizeof(ulong));
            }
        };
        // t from 0 to 1. Shift each distinct polynomial once at c+h*t.
        Ptr tmp = aux(4), acc = aux(6);
        int longest = *max_element(len.begin(), len.end());
        Arena powers(stride * w, longest);
        valid(nfloat_one(powers(0), rctx));
        if constexpr (!real)
            valid(nfloat_zero(powers(0) + w, rctx));
        for (int j = 1; j < longest; ++j)
            mult(powers(j), powers(j - 1), h);

        for (int k = 0; k < int(len.size()); k++) {
            int m = len[k];
            for (int j = 0; j < m; j++) {
                valid(nfloat_set(tab(k, j), source(base[k] + j), rctx));
                if constexpr (!real)
                    nfloat_zero(tab(k, j) + w, rctx);
            }
            for (int j = m - 2; j >= 0; j--)
                for (int l = j; l < m - 1; l++) {
                    mult(tmp, tab(k, l + 1), center);
                    add(tab(k, l), tab(k, l), tmp);
                }
            for (int j = 1; j < m; ++j) {
                mult(tmp, tab(k, j), powers(j));
                memcpy(tab(k, j), tmp, stride * w * sizeof(ulong));
            }
        }
        for (int i = 0; i < n; i++) {
            valid(nfloat_set(y(i), aux(32 + 2 * i), rctx));
            valid(nfloat_set(imag(y(i)), aux(32 + 2 * i + 1), rctx));
            Ptr q = tab(line.rows[i].d);
            if constexpr (real)
                valid(nfloat_inv(aux(32 + 2 * n + 2 * i), q, rctx));
            else
                valid(nfloat_complex_inv(aux(32 + 2 * n + 2 * i), q, ctx));
        }
        int group_count = 0;
        vector<int> group_start(n);
        for (auto &block : line.blocks) {
            int need = 0;
            for (int i : block) {
                group_start[i] = need;
                need += line.rows[i].groups.size();
            }
            group_count = max(group_count, need);
        }
        Arena partials(w, size_t(2) * group_count * cap);
        auto t1 = Clock::now();
        // Clip each factor relative to its OWN largest coefficient. The
        // dynamic range of another row or of the final result is irrelevant.
        // Look back from the end, never stop at a gap inside a series.
        // Parent series are complete before visiting each descendant SCC.
        auto degree = [&](Ptr p, int degree, bool both) {
            if (!sparse)
                return degree;
            long scale[2] = {NFLOAT_EXP_ZERO, NFLOAT_EXP_ZERO};
            for (int j = 0; j <= degree; ++j, p += stride * w) {
                scale[0] = max(scale[0], NFLOAT_EXP(p));
                if (both)
                    scale[1] = max(scale[1], NFLOAT_EXP(imag(p)));
            }
            for (long &s : scale)
                if (s != NFLOAT_EXP_ZERO)
                    s -= bits + 8;
            for (; degree >= 0; --degree) {
                p -= stride * w;
                if (NFLOAT_EXP(p) > scale[0] || (both && NFLOAT_EXP(imag(p)) > scale[1]))
                    break;
            }
            return degree;
        };
        vector<int> mask(n), upto(n, order), computed(n, order), size(len);
        vector<int> window(n, max(8, longest));
        if (sparse)
            for (int k = 0; k < int(len.size()); ++k)
                size[k] = 1 + degree(tab(k), len[k] - 1, !real);
        auto edge_product = [&](Ptr dst, const Edge &e, int m) {
            int lo = max(0, m - upto[e.col]);
            int hi = min(m + 1, size[e.k]);
            if (hi > lo)
                conv(dst, tab(e.k, lo), y(e.col, m + 1 - hi), hi - lo, false, mask[e.col]);
        };
        vector<int> end_group(group_count);
        vector<char> local(n);
        vector<long> scale(2 * n);
        for (const auto &block : line.blocks) {
            // Real coefficients cannot mix a real and an imaginary input.
            int live = real ? 0 : 3;
            if constexpr (real) {
                for (int i : block) {
                    live |= (!NFLOAT_IS_ZERO(y(i))) | ((!NFLOAT_IS_ZERO(imag(y(i)))) << 1);
                    for (auto e : line.rows[i].edges)
                        live |= mask[e.col];
                }
            }
            for (int i : block)
                mask[i] = live;
            vector<int> direct_end;
            int external = -1, lag = 0;
            if (sparse) {
                for (int i : block)
                    local[i] = 1;
                for (int i : block) {
                    const auto &r = line.rows[i];
                    lag = max(lag, len[r.d] - 1);
                    int gi = 0;
                    for (int j = 0; j < int(r.edges.size()); j++) {
                        if (gi < int(r.groups.size()) && j == r.groups[gi].end)
                            ++gi;
                        auto &e = r.edges[j];
                        int width = size[e.k];
                        if (gi < int(r.groups.size()) && j >= r.groups[gi].first)
                            width += size[r.groups[gi].multiplier] - 1;
                        if (local[e.col])
                            lag = max(lag, width);
                        else if (upto[e.col] >= 0)
                            external = max(external, upto[e.col] + width);
                    }
                }
                for (int i : block)
                    local[i] = 0;
            }
            int last = 0;
            for (int i : block) {
                scale[2 * i] = NFLOAT_EXP(y(i, 0));
                scale[2 * i + 1] = NFLOAT_EXP(imag(y(i, 0)));
            }
            for (int i : block) {
                const auto &row = line.rows[i];
                auto end_degree = [&](int a, int b) {
                    int last_m = -1;
                    for (int j = a; j < b; ++j) {
                        auto &e = row.edges[j];
                        if (upto[e.col] >= 0)
                            last_m = max(last_m, upto[e.col] + size[e.k] - 1);
                    }
                    return last_m;
                };
                direct_end.push_back(
                    end_degree(0, row.groups.empty() ? int(row.edges.size()) : row.groups[0].first));
                int g = group_start[i];
                for (auto &group : row.groups)
                    end_group[g++] = end_degree(group.first, group.end);
            }
            for (int m = 0; m < order; m++) {
                int ii = 0;
                for (int i : block) {
                    const auto &row = line.rows[i];
                    nfloat_complex_zero(acc, ctx);
                    int end = row.groups.empty() ? int(row.edges.size()) : row.groups[0].first;
                    if (m <= direct_end[ii++])
                        for (int j = 0; j < end; ++j) {
                            auto &e = row.edges[j];
                            edge_product(acc, e, m);
                        }
                    int group = group_start[i];
                    for (auto &g : row.groups) {
                        int stop = end_group[group];
                        auto v = partials(size_t(2) * group++ * cap);
                        int lo = max(0, m - stop), hi = min(m + 1, size[g.multiplier]);
                        if (lo >= hi)
                            continue;
                        if (m <= stop) {
                            auto buf = aux(12);
                            nfloat_complex_zero(buf, ctx);
                            for (int j = g.first; j < g.end; j++)
                                edge_product(buf, row.edges[j], m);
                            auto dest = v + size_t(stride) * w * m;
                            valid(nfloat_set(dest, buf, rctx));
                            valid(nfloat_set(imag(dest), buf + w, rctx));
                        }
                        conv(acc, tab(g.multiplier, lo), v + size_t(stride) * w * (m + 1 - hi), hi - lo,
                             false, live);
                    }
                    if constexpr (real) {
                        mult(tmp, acc, h);
                        mult(tmp + w, acc + w, h);
                    } else
                        mult(tmp, acc, h);
                    memcpy(acc, tmp, 2 * w * sizeof(ulong));
                    int L = min(m, len[row.d] - 1);
                    if (L)
                        conv(acc, tab(row.d, 1), dy(i, m - L), L, true, live);
                    Ptr inv = aux(32 + 2 * n + 2 * i);
                    if constexpr (real) {
                        mult(tmp, acc, inv);
                        mult(tmp + w, acc + w, inv);
                    } else
                        mult(tmp, acc, inv);
                    valid(nfloat_set(dy(i, m), tmp, rctx));
                    valid(nfloat_set(imag(dy(i, m)), tmp + w, rctx));
                    valid(nfloat_div_ui(y(i, m + 1), tmp, m + 1, rctx));
                    valid(nfloat_div_ui(imag(y(i, m + 1)), tmp + w, m + 1, rctx));
                    if (sparse) {
                        auto rr = NFLOAT_EXP(y(i, m + 1)), im = NFLOAT_EXP(imag(y(i, m + 1)));
                        scale[2 * i] = max(scale[2 * i], rr);
                        scale[2 * i + 1] = max(scale[2 * i + 1], im);
                        if ((rr != NFLOAT_EXP_ZERO && rr >= scale[2 * i] - bits - 8) ||
                            (im != NFLOAT_EXP_ZERO && im >= scale[2 * i + 1] - bits - 8))
                            last = m + 1;
                    }
                }
                // All retained forcing from predecessor blocks must have
                // arrived. Cover the entire local recurrence, including any
                // grouped product. This is a working-precision heuristic.
                if (sparse && m + 1 - max(external, last) >= max(8, lag)) {
                    for (int i : block) {
                        computed[i] = m + 1;
                        window[i] = max(8, lag);
                    }
                    break;
                }
            }
            if (sparse)
                for (int i : block)
                    upto[i] = degree(y(i), computed[i], true);
        }
        // Per component tail estimate in the coordinates of the transport.
        // A sparse polynomial can give long gaps of exact zero coefficients.
        // Check a full recurrence window so no delayed term is overlooked.
        long worst = -1000000, peak = -1000000;
        for (int i = 0; i < n; i++) {
            long tail = -1000000, mag = 0;
            for (int j = 0; j < 2; j++) {
                Ptr p = aux(32 + 2 * i + j);
                nfloat_zero(p, rctx);
                for (int k = computed[i]; k >= 0; k--) {
                    Ptr v = j ? imag(y(i, k)) : y(i, k);
                    if (!NFLOAT_IS_ZERO(v)) {
                        peak = max<long>(peak, NFLOAT_EXP(v));
                        if (k > computed[i] - window[i])
                            tail = max<long>(tail, NFLOAT_EXP(v));
                    }
                    valid(nfloat_add(p, p, v, rctx));
                }
                if (!NFLOAT_IS_ZERO(p))
                    mag = max<long>(mag, NFLOAT_EXP(p) - 1);
            }
            worst = max(worst, tail - mag);
        }
        cout << "STEP " << worst << " " << peak << " " << elapsed(t1) << '\n';
        // Send only requested values. Keep Taylor arrays in the worker.
        // On real segments negative t evaluates backwards in the same disc.
        if (sample) {
            for (const auto &s : probes) {
                check(real, "sampling requires a real segment");
                Rat t(s);
                check(fmpq_cmp_si(t.q, -1) >= 0 && fmpq_cmp_si(t.q, 1) <= 0, "sample outside step");
                valid(nfloat_set_fmpq(aux(12), t.q, rctx));
                for (int i : line.selected) {
                    for (int im = 0; im < 2; ++im) {
                        auto sum = aux(14 + im);
                        valid(nfloat_zero(sum, rctx));
                        for (int j = computed[i]; j >= 0; --j) {
                            auto a = y(i, j);
                            valid(nfloat_mul(tmp, sum, aux(12), rctx));
                            valid(nfloat_add(sum, tmp, im ? imag(a) : a, rctx));
                        }
                    }
                    pairout(aux(14), aux(15), digits);
                }
            }
        } else if (save) {
            for (int i : line.selected)
                for (int j = 0; j <= order; j++)
                    pairout(y(i, j), imag(y(i, j)), digits);
        }
    }
    void run() {
        init();
        const Rat half("1/2");
        int nstep = count_in(5000), digits = count_in(1250), save = count_in(1);
        for (int j = 0; j < nstep; j++) {
            // Turn cancellation at u = 1 into evaluation near zero. Shift
            // integer coefficients and the centre exactly, before rounding.
            Rat c(readstr());
            bool at_one = fmpq_cmp(c.q, half.q) > 0 && fmpq_cmp_si(c.q, 1) <= 0;
            if (at_one)
                fmpq_sub_ui(c.q, c.q, 1);
            valid(nfloat_set_fmpq(aux(0), c.q, rctx));
            for (int i = 1; i < 4; i++)
                number(aux(i), readstr());
            int order = count_in(cap - 1);
            check(order >= 10, "order too small");
            if (sample) {
                probes.resize(count_in(100000));
                for (auto &s : probes)
                    s = readstr();
            }
            if (NFLOAT_IS_ZERO(aux(1)) && NFLOAT_IS_ZERO(aux(3)))
                step<true>(aux(0), aux(2), order, digits, save, at_one);
            else
                step<false>(aux(0), aux(2), order, digits, save, at_one);
            if (sample)
                cout << flush;
        }
        cout << "END\n";
        if (!sample)
            for (int i = 0; i < n; i++)
                pairout(aux(32 + 2 * i), aux(33 + 2 * i), digits);
        cout << flush;
    }
};

int main() try {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    string cmd;
    while (cin >> cmd) {
        if (cmd == "QUIT")
            break;
        check(cmd == "LINE", "expected LINE");
        Line line(count_in(100000));
        line.read();
        while (cin >> cmd) {
            if (cmd == "DONE")
                break;
            check(cmd == "SOLVE" || cmd == "SAMPLE" || cmd == "SAMPLE_FULL", "expected SOLVE");
            int bits = count_in(4096), order = count_in(4096);
            check(bits >= 64 && order >= 10, "bad precision");
            Solver solve(line, bits, order);
            solve.sample = cmd != "SOLVE";
            solve.sparse = cmd == "SAMPLE";
            solve.run();
        }
    }
    return 0;
} catch (const exception &e) {
    cout << "ERROR " << e.what() << endl;
    return 1;
}
