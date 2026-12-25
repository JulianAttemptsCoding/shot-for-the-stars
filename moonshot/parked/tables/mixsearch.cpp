// mixsearch.cpp - large codes in F2^m x F3^n (mixed binary/ternary Hamming space) with minimum distance d.
// A code is searched as a union of orbits of a group G of isometries (coordinate permutations inside each block,
// sign changes of ternary coordinates, translations). Orbits with internal distance >= d are the vertices of a
// conflict graph (edge = some pair of points closer than d); a code is an independent set, its size the sum of
// orbit sizes. Search: tabu swap search (insert the vertex with the best gain, drop its neighbours, forbid their
// return for a while), with random kicks on stagnation. The trivial group is always tried first when it fits;
// groups that gave the best codes are searched again for longer.
// usage: mixsearch m n d seconds seed outprefix [key=value ...]
//   target=K stop at size K   omax=30000 most vertices in a graph   cap=2e7 most edges stored as lists (else bit matrix)
//   mi=200000 iterations without gain before the next group   tg=20 most seconds per group   triv=1 allow trivial group
// Writes outprefix.best (one word per line: m binary, then n ternary digits) and outprefix.log on every gain. Resumable.
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64; typedef uint32_t u32;
static int M, T, D; static long long NP, N3; static long long P3[21]; static vector<u32> tpk; static u32 BMASK;
static u64 rs; static inline u64 rn() { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs * 0x2545F4914F6CDD1DULL; }
static inline long long rnd(long long n) { return n <= 1 ? 0 : (long long)((rn() >> 1) % (u64)n); }
static double now() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 pk(long long p) { return ((u64)(p & BMASK) << 32) | tpk[p >> M]; }
static inline int dist(u64 a, u64 b) { u64 x = a ^ b, t = x & 0xFFFFFFFFULL; return __builtin_popcountll(x >> 32) + __builtin_popcountll((t | (t >> 1)) & 0x55555555ULL); }
struct Gen { array<uint8_t, 20> bp{}; array<uint8_t, 16> tp{}, tm{}, ta{}; u32 bx = 0;
    bool operator==(const Gen& o) const { return bp == o.bp && tp == o.tp && tm == o.tm && ta == o.ta && bx == o.bx; }
    string key() const { string s((const char*)bp.data(), 20); s.append((const char*)tp.data(), 16); s.append((const char*)tm.data(), 16); s.append((const char*)ta.data(), 16); s.append((const char*)&bx, 4); return s; } };
static Gen ident() { Gen g; for (int i = 0; i < 20; i++) g.bp[i] = i; for (int j = 0; j < 16; j++) { g.tp[j] = j; g.tm[j] = 1; g.ta[j] = 0; } return g; }
static u32 permBits(const Gen& g, u32 b) { u32 r = 0; for (int i = 0; i < M; i++) if (b >> i & 1) r |= 1u << g.bp[i]; return r; }
static Gen mul(const Gen& a, const Gen& b) { // first a, then b
    Gen r = ident(); for (int i = 0; i < M; i++) r.bp[i] = b.bp[a.bp[i]]; r.bx = permBits(b, a.bx) ^ b.bx;
    for (int j = 0; j < T; j++) { int k = a.tp[j], l = b.tp[k]; r.tp[j] = l; r.tm[l] = b.tm[l] * a.tm[k] % 3; r.ta[l] = (b.tm[l] * a.ta[k] + b.ta[l]) % 3; } return r; }
static string desc(const Gen& g) { ostringstream s; s << "b["; for (int i = 0; i < M; i++) s << (int)g.bp[i] << " "; s << "]^" << g.bx << " t["; for (int j = 0; j < T; j++) s << (int)g.tp[j] << " ";
    s << "]*"; for (int j = 0; j < T; j++) s << (int)g.tm[j]; s << "+"; for (int j = 0; j < T; j++) s << (int)g.ta[j]; return s.str(); }
template <class A> static void randPerm(A& p, int n) { // random cycle type: identity, uniform, one full cycle, or equal cycles
    vector<int> o(n); iota(o.begin(), o.end(), 0); for (int i = n - 1; i > 0; i--) swap(o[i], o[rnd(i + 1)]); for (int i = 0; i < n; i++) p[i] = i; if (n < 2) return;
    int mode = (int)rnd(5); if (mode == 0) return; if (mode == 1) { for (int i = 0; i < n; i++) p[i] = o[i]; return; }
    int len = mode == 2 ? n : 2 + (int)rnd(n - 1); for (int i = 0; i + len <= n; i += len) for (int k = 0; k < len; k++) p[o[i + k]] = o[i + (k + 1) % len]; }
static Gen randGen() { Gen g = ident(); randPerm(g.bp, M); randPerm(g.tp, T); if (M && rnd(2)) g.bx = (u32)rn() & BMASK;
    if (rnd(2)) for (int j = 0; j < T; j++) g.tm[j] = 1 + rnd(2); if (rnd(2)) for (int j = 0; j < T; j++) g.ta[j] = rnd(3); return g; }
static Gen power(Gen g, int maxOrd) { // random power of g whose order is a random divisor (>= 2) of the order of g, at most maxOrd
    Gen I = ident(), h = g; int o = 1; while (!(h == I) && o < 5000) { h = mul(h, g); o++; } vector<int> q; for (int k = 2; k <= o && k <= maxOrd; k++) if (o % k == 0) q.push_back(k);
    if (q.empty()) return I; int e = o / q[rnd(q.size())]; Gen r = I; for (int i = 0; i < e; i++) r = mul(r, g); return r; }
static Gen trans(int minw) { Gen g = ident(); for (int k = 0; k < 500; k++) { bool two = M >= minw && rnd(2); g.bx = M ? (u32)rn() & BMASK : 0; int w = __builtin_popcount(g.bx); for (int j = 0; j < T; j++) { g.ta[j] = two ? 0 : rnd(3); w += g.ta[j] != 0; }
        if (!two && rnd(2)) { w -= __builtin_popcount(g.bx); g.bx = 0; } if (w >= minw) return g; } return ident(); }
static int closure(const vector<Gen>& gens, int cap) { unordered_set<string> seen; vector<Gen> q{ident()}; seen.insert(q[0].key()); for (size_t i = 0; i < q.size(); i++) for (auto& g : gens) { Gen h = mul(q[i], g); if (seen.insert(h.key()).second) { Gen t0 = ident(); if (h.bp == t0.bp && h.tp == t0.tp && h.tm == t0.tm) { int wgt = __builtin_popcount(h.bx); for (int j = 0; j < T; j++) wgt += h.ta[j] != 0; if (wgt < D) return cap + 1; } q.push_back(h); if ((int)q.size() > cap) return cap + 1; } } return (int)q.size(); }
struct Graph { int n = 0; bool bits = false; size_t wd = 0; vector<u64> mat; vector<long long> off; vector<uint16_t> adj; vector<int> w;
    template <class F> inline void nb(int v, F f) const { if (bits) { const u64* r = &mat[(size_t)v * wd]; for (size_t i = 0; i < wd; i++) { u64 x = r[i]; while (x) { f((int)(i * 64 + __builtin_ctzll(x))); x &= x - 1; } } } else for (long long e = off[v]; e < off[v + 1]; e++) f((int)adj[e]); } };
static const int BIG = 1 << 28;
struct Tabu { const Graph& G; int n; vector<int> key, tabu; vector<char> inS, bestS; long long W = 0, bestW = 0; int cnt = 0; vector<int> rem;
    Tabu(const Graph& g) : G(g), n(g.n), key(g.w), tabu(g.n, 0), inS(g.n, 0) {}
    void drop(int x) { inS[x] = 0; W -= G.w[x]; cnt--; key[x] = G.w[x]; int wx = G.w[x]; G.nb(x, [&](int u) { key[u] += wx; }); }
    void add(int v, int it, int ten) { if (key[v] < G.w[v]) { rem.clear(); G.nb(v, [&](int u) { if (inS[u]) rem.push_back(u); }); for (int x : rem) { drop(x); tabu[x] = it + ten + (int)rnd(10 + cnt / 4); } }
        inS[v] = 1; W += G.w[v]; cnt++; int wv = G.w[v]; G.nb(v, [&](int u) { key[u] -= wv; }); key[v] = -BIG; }
    long long run(double tl, long long target, long long mi) { double t0 = now(); int it = 0; long long last = 0, llast = 0, lbest = 0; long long kick = max<long long>(3000, mi / 20);
        for (;;) { it++; if ((it & 255) == 0 && now() - t0 > tl) break; if (it > 2000000000) break;
            const int* K = key.data(); const int* B = tabu.data(); int b = -BIG, all = -BIG;
            for (int v = 0; v < n; v++) { int k = K[v]; all = k > all ? k : all; k = B[v] <= it ? k : -BIG; b = k > b ? k : b; }
            bool asp = all > b && W + all > bestW; int want = asp ? all : b; if (want == -BIG) { fill(tabu.begin(), tabu.end(), 0); if (all == -BIG) break; continue; }
            int s = (int)rnd(n), v = -1; for (int i = s; i < n; i++) if (K[i] == want && (asp || B[i] <= it)) { v = i; break; } if (v < 0) for (int i = 0; i < s; i++) if (K[i] == want && (asp || B[i] <= it)) { v = i; break; }
            add(v, it, 7);
            if (W > lbest) { lbest = W; llast = it; } if (W > bestW) { bestW = W; bestS = inS; last = it; if (bestW >= target) break; }
            if (it - last > mi) break;
            if (it - llast > kick) { int k = 1 + (int)rnd(max(2, cnt / 8)); while (k--) { int x = (int)rnd(n); if (!inS[x]) add(x, it, 7); } lbest = W; llast = it; } }
        return bestW; } };
int main(int argc, char** argv) {
    if (argc < 7) { fprintf(stderr, "usage: mixsearch m n d seconds seed outprefix [key=value...]\n"); return 2; }
    M = atoi(argv[1]); T = atoi(argv[2]); D = atoi(argv[3]); double total = atof(argv[4]); rs = strtoull(argv[5], 0, 10) * 0x9E3779B97F4A7C15ULL + 88172645463325252ULL; if (!rs) rs = 1; for (int i = 0; i < 20; i++) rn(); string outp = argv[6];
    map<string, double> kv = {{"omax", 30000}, {"cap", 2e7}, {"mi", 200000}, {"tg", 20}, {"target", 1e15}, {"triv", 1}};
    for (int i = 7; i < argc; i++) { string s = argv[i]; size_t e = s.find('='); if (e != string::npos) kv[s.substr(0, e)] = atof(s.substr(e + 1).c_str()); }
    if (T > 15 || M > 20 || D < 2) return 2; P3[0] = 1; for (int i = 1; i <= 20; i++) P3[i] = P3[i - 1] * 3; BMASK = (1u << M) - 1; N3 = P3[T]; NP = N3 << M; tpk.resize(N3);
    for (long long t = 0; t < N3; t++) { u32 v = 0; long long x = t; for (int j = 0; j < T; j++) { v |= (u32)(x % 3) << (2 * j); x /= 3; } tpk[t] = v; }
    long long omax = min(65000LL, (long long)kv["omax"]), target = (long long)kv["target"]; int R = D - 1;
    vector<vector<vector<pair<int, int>>>> tpat(R + 1); { vector<pair<int, int>> cur; function<void(int)> rec = [&](int s) { tpat[cur.size()].push_back(cur); if ((int)cur.size() == R) return; for (int p = s; p < T; p++) for (int dl = 1; dl <= 2; dl++) { cur.push_back({p, dl}); rec(p + 1); cur.pop_back(); } }; rec(0); }
    vector<vector<u32>> bm(R + 1); for (u32 x = 0; x < (1u << M); x++) { int c = __builtin_popcount(x); if (c <= R) bm[c].push_back(x); }
    long long ball = 0; for (int j = 0; j <= R; j++) for (int i = 0; i + j <= R; i++) ball += (long long)tpat[j].size() * bm[i].size();
    long long gbest = 0; { ifstream f(outp + ".best"); string s; while (getline(f, s)) if (s.size() > 1) gbest++; }
    vector<int> par(NP), orb(NP); auto root = [&](int x) { while (par[x] != x) { par[x] = par[par[x]]; x = par[x]; } return x; };
    double t0 = now(); int groups = 0, tried = 0; int smin = (int)((NP + omax - 1) / omax), smax = (int)min<long long>(500, max<long long>(max(8, 4 * smin), min<long long>(target, 500)));
    struct Rec { long long b; vector<Gen> g; int runs; }; vector<Rec> top; bool first = true; double tNew = 0, tRe = 0;
    while (now() - t0 < total && gbest < target) { tried++;
        vector<Gen> gens; int again = -1; double tg0 = now();
        if (first && smin <= 1 && kv["triv"] > 0) {}
        else if (!top.empty() && tRe < tNew) { again = 0; while (again + 1 < (int)top.size() && rnd(2)) again++; gens = top[again].g; }
        else { int f = (int)rnd(8); bool ok = false;
            for (int k = 0; k < 400 && !ok; k++) {
                if (f <= 1) gens = {power(randGen(), smax)}; else if (f == 2) gens = {power(randGen(), 12), trans(D)}; else if (f == 3) gens = {power(randGen(), 7), power(randGen(), 7)};
                else if (f == 4) gens = {trans(D), trans(D)}; else if (f == 5) gens = {trans(D), trans(D), power(randGen(), 7)}; else if (f == 6) gens = {trans(D), power(randGen(), 4), power(randGen(), 4)}; else gens = {trans(D), trans(D), trans(D)};
                int c = closure(gens, smax); ok = c >= max(2, smin) && c <= smax; }
            if (!ok) continue; }
        first = false;
        for (long long p = 0; p < NP; p++) par[p] = (int)p;
        for (auto& g : gens) { vector<u32> bmap(1u << M); for (u32 b = 0; b < (1u << M); b++) bmap[b] = permBits(g, b) ^ g.bx; for (long long t = 0; t < N3; t++) { u32 tk = tpk[t]; long long t2 = 0; for (int j = 0; j < T; j++) { int k = g.tp[j]; t2 += P3[k] * ((g.tm[k] * ((tk >> (2 * j)) & 3) + g.ta[k]) % 3); }
                for (u32 b = 0; b < (1u << M); b++) { int x = root((int)((t << M) | b)), y = root((int)((t2 << M) | bmap[b])); if (x != y) { if (x < y) par[y] = x; else par[x] = y; } } } }
        int no = 0; for (long long p = 0; p < NP; p++) orb[p] = par[p] == p ? no++ : -1; for (long long p = 0; p < NP; p++) if (orb[p] < 0) orb[p] = orb[root((int)p)];
        vector<int> st(no + 1, 0), mem(NP); for (long long p = 0; p < NP; p++) st[orb[p] + 1]++; for (int o = 0; o < no; o++) st[o + 1] += st[o]; { vector<int> pos(st.begin(), st.end() - 1); for (long long p = 0; p < NP; p++) mem[pos[orb[p]]++] = (int)p; }
        vector<int> id(no, -1), adm; long long apts = 0; for (int o = 0; o < no; o++) { u64 r = pk(mem[st[o]]); bool ok = true; for (int k = st[o] + 1; k < st[o + 1] && ok; k++) ok = dist(r, pk(mem[k])) >= D; if (ok) { id[o] = (int)adm.size(); adm.push_back(o); apts += st[o + 1] - st[o]; } }
        int na = (int)adm.size(); if (na < 1 || na > omax || apts <= gbest) continue;
        Graph G; G.n = na; G.w.resize(na); for (int a = 0; a < na; a++) G.w[a] = st[adm[a] + 1] - st[adm[a]];
        double est = (double)na * min((double)na, (double)ball * apts / NP); G.bits = est * 16 > (double)na * na || est > kv["cap"]; if (G.bits) { G.wd = (na + 63) / 64; G.mat.assign(G.wd * na, 0); } else { G.off.assign(na + 1, 0); G.adj.reserve((size_t)(est * 1.05) + na); }
        vector<int> stamp(na, -1); bool useBall = ball <= apts;
        for (int a = 0; a < na; a++) { auto edge = [&](int c) { if (G.bits) G.mat[(size_t)a * G.wd + c / 64] |= 1ULL << (c & 63); else G.adj.push_back((uint16_t)c); }; int r = mem[st[adm[a]]]; stamp[a] = a;
            if (useBall) { u32 b = r & BMASK; long long t = r >> M; u32 tk = tpk[t]; for (int j = 0; j <= R; j++) for (auto& pat : tpat[j]) { long long t2 = t; for (auto& q : pat) { int y = (tk >> (2 * q.first)) & 3; t2 += ((y + q.second) % 3 - y) * P3[q.first]; }
                        for (int i = 0; i + j <= R; i++) for (u32 mk : bm[i]) { int c = id[orb[(t2 << M) | (b ^ mk)]]; if (c >= 0 && stamp[c] != a) { stamp[c] = a; edge(c); } } } }
            else { u64 x = pk(r); for (int c = 0; c < na; c++) if (c != a) { int o = adm[c]; for (int k = st[o]; k < st[o + 1]; k++) if (dist(x, pk(mem[k])) < D) { edge(c); break; } } }
            if (!G.bits) G.off[a + 1] = (long long)G.adj.size(); }
        Tabu S(G); double left = total - (now() - t0), build = now() - tg0; double slice = max(0.3, build); if (again >= 0) slice = min(kv["tg"], slice * (double)(2LL << min(top[again].runs, 12)));
        long long b = S.run(max(0.2, min(left, slice)), target, (long long)(kv["mi"] * (again >= 0 ? 10 : 1))); groups++; (again >= 0 ? tRe : tNew) += now() - tg0;
        if (again >= 0) { top[again].runs++; top[again].b = max(top[again].b, b); if (top[again].runs > 10 && top.size() > 3) top.erase(top.begin() + again); } else top.push_back({b, gens, 0});
        stable_sort(top.begin(), top.end(), [](const Rec& x, const Rec& y) { return x.b > y.b; }); if (top.size() > 12) top.resize(12);
        if (b > gbest) { vector<int> code; for (int a = 0; a < na; a++) if (S.bestS[a]) for (int k = st[adm[a]]; k < st[adm[a] + 1]; k++) code.push_back(mem[k]);
            int md = 99; for (size_t i = 0; i < code.size(); i++) for (size_t j = i + 1; j < code.size(); j++) md = min(md, dist(pk(code[i]), pk(code[j]))); if (md < D || (long long)code.size() != b) { fprintf(stderr, "SELF-CHECK FAILED %zu %d\n", code.size(), md); return 3; }
            { ofstream o(outp + ".tmp"); for (int p : code) { string s; for (int i = 0; i < M; i++) s += char('0' + (p >> i & 1)); u32 tk = tpk[p >> M]; for (int j = 0; j < T; j++) s += char('0' + ((tk >> (2 * j)) & 3)); o << s << "\n"; } } remove((outp + ".best").c_str()); rename((outp + ".tmp").c_str(), (outp + ".best").c_str());
            gbest = b; ofstream lg(outp + ".log", ios::app); lg << b << "," << fixed << setprecision(1) << now() - t0 << " s,seed " << argv[5] << ",vertices " << na << ",group " << (gens.empty() ? "trivial" : ""); for (auto& g : gens) lg << desc(g) << " ; "; lg << "\n"; } }
    printf("RESULT N(%d,%d,%d) best %lld groups %d time %.1f\n", M, T, D, gbest, groups, now() - t0); return 0; }
