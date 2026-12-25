// mixsearch.cpp - search for large codes in F2^m x F3^n (mixed binary/ternary Hamming space)
// with minimum distance d, using prescribed automorphism groups.
//
// Method: pick a random group G of isometries (coordinate permutations inside each block, sign changes
// of ternary coordinates, translations). Compute the orbits of G on all 2^m 3^n points. Keep orbits
// whose internal minimum distance is >= d. Two kept orbits conflict if some pair of their points is at
// distance < d. A code that is a union of orbits is an independent set in this conflict graph, and its
// size is the sum of the orbit sizes. Find a heavy independent set with iterated local search
// ((1,2)-swaps, (w,1)-swaps, random forced insertions; Andrade-Resende-Werneck / Nogueira et al. style).
//
// usage: mixsearch m n d seconds seed outprefix [key=value ...]
//   keys: omin omax (admissible orbit count window), tg (seconds per group), cap (max edges),
//         fam (bitmask of group families: 1 trivial, 2 one generator, 4 one generator + translation,
//         8 two generators), target (stop when reached), stall (ILS iterations before restoring best)
// Writes outprefix.best (one codeword per line: m binary digits then n ternary digits) whenever the
// best size improves, and appends a line per group to outprefix.log. Resumable: if outprefix.best exists,
// its size is read and only larger codes overwrite it.
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64;
typedef uint32_t u32;

static int M, T, D;
static long long NP;
static long long P3[21];
static vector<u32> tpk;
static u32 BMASK;
static mt19937_64 rng;

static inline u64 pk(long long p) { return ((u64)(p & BMASK) << 32) | tpk[p >> M]; }
static inline int dist(u64 a, u64 b) {
    u64 x = a ^ b; u64 t = x & 0xFFFFFFFFULL;
    return __builtin_popcountll(x >> 32) + __builtin_popcountll((t | (t >> 1)) & 0x55555555ULL);
}
static double now() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }
static long long rnd(long long n) { return (long long)(rng() % (u64)n); }

struct Gen { vector<int> bp; u32 bx = 0; vector<int> tp, tm, ta; };

static long long applyGen(const Gen& g, long long p) {
    u32 b = (u32)(p & BMASK); u32 tk = tpk[p >> M];
    u32 nb = 0;
    for (int i = 0; i < M; i++) if (b >> i & 1) nb |= 1u << g.bp[i];
    nb ^= g.bx;
    long long nt = 0;
    for (int j = 0; j < T; j++) {
        int y = (tk >> (2 * j)) & 3; int k = g.tp[j];
        int z = (g.tm[k] * y + g.ta[k]) % 3;
        nt += z * P3[k];
    }
    return (nt << M) | nb;
}

static string genDesc(const Gen& g) {
    ostringstream s; s << "b[";
    for (int i = 0; i < M; i++) s << g.bp[i] << (i + 1 < M ? "," : "");
    s << "]^" << g.bx << " t[";
    for (int j = 0; j < T; j++) s << g.tp[j] << (j + 1 < T ? "," : "");
    s << "]*";
    for (int j = 0; j < T; j++) s << g.tm[j];
    s << "+";
    for (int j = 0; j < T; j++) s << g.ta[j];
    return s.str();
}

static vector<int> randPerm(int n, int mode) {
    vector<int> p(n); iota(p.begin(), p.end(), 0);
    if (n <= 1 || mode == 0) return p;
    if (mode == 1) { shuffle(p.begin(), p.end(), rng); return p; }
    // mode 2: product of random cycles of chosen lengths (a random full cycle when mode==3)
    vector<int> order(n); iota(order.begin(), order.end(), 0); shuffle(order.begin(), order.end(), rng);
    int i = 0;
    while (i < n) {
        int len = (mode == 3) ? n : 1 + (int)rnd(n - i);
        if (i + len > n) len = n - i;
        for (int k = 0; k < len; k++) p[order[i + k]] = order[i + (k + 1) % len];
        i += len;
    }
    return p;
}

static Gen randGen() {
    Gen g;
    int mb = (int)rnd(4), mt = (int)rnd(4);
    g.bp = randPerm(M, mb); g.tp = randPerm(T, mt);
    g.bx = (rnd(2) && M > 0) ? (u32)(rng() & BMASK) : 0;
    g.tm.assign(T, 1); g.ta.assign(T, 0);
    if (rnd(2)) for (int j = 0; j < T; j++) g.tm[j] = 1 + (int)rnd(2);
    if (rnd(2)) for (int j = 0; j < T; j++) g.ta[j] = (int)rnd(3);
    return g;
}

static Gen transGen(int minw) {
    // translation by a random vector of weight >= minw (if possible)
    Gen g; g.bp.resize(M); iota(g.bp.begin(), g.bp.end(), 0); g.tp.resize(T); iota(g.tp.begin(), g.tp.end(), 0);
    g.tm.assign(T, 1); g.ta.assign(T, 0);
    for (int tries = 0; tries < 1000; tries++) {
        g.bx = M ? (u32)(rng() & BMASK) : 0; int w = __builtin_popcount(g.bx);
        for (int j = 0; j < T; j++) { g.ta[j] = (int)rnd(3); w += g.ta[j] != 0; }
        if (w >= minw) break;
    }
    return g;
}

// ---------------- maximum weight independent set: iterated local search ----------------
struct MWIS {
    int n; const vector<long long>& off; const vector<int>& adj; const vector<int>& w;
    vector<char> inS, inF, in12, inO; vector<int> tight, sx; vector<long long> nbw; long long W = 0;
    vector<int> fq, q12, oq; bool weighted;
    MWIS(int n_, const vector<long long>& o, const vector<int>& a, const vector<int>& w_)
        : n(n_), off(o), adj(a), w(w_), inS(n_, 0), inF(n_, 0), in12(n_, 0), inO(n_, 0), tight(n_, 0), sx(n_, 0), nbw(n_, 0) {
        weighted = false;
        for (int v = 1; v < n; v++) if (w[v] != w[0]) weighted = true;
    }
    bool adjacent(int a, int b) const {
        if (off[a + 1] - off[a] > off[b + 1] - off[b]) swap(a, b);
        return binary_search(adj.begin() + off[a], adj.begin() + off[a + 1], b);
    }
    void pushF(int v) { if (!inF[v]) { inF[v] = 1; fq.push_back(v); } }
    void push12(int v) { if (!in12[v]) { in12[v] = 1; q12.push_back(v); } }
    void pushO(int v) { if (weighted && !inO[v]) { inO[v] = 1; oq.push_back(v); } }
    void insert(int v) {
        inS[v] = 1; W += w[v];
        for (long long e = off[v]; e < off[v + 1]; e++) {
            int u = adj[e]; tight[u]++; nbw[u] += w[v]; sx[u] ^= v;
            if (tight[u] == 1) push12(v);
        }
    }
    void remove(int v) {
        inS[v] = 0; W -= w[v];
        for (long long e = off[v]; e < off[v + 1]; e++) {
            int u = adj[e]; tight[u]--; nbw[u] -= w[v]; sx[u] ^= v;
            if (tight[u] == 0) pushF(u); else if (tight[u] == 1) push12(sx[u]);
            pushO(u);
        }
        if (tight[v] == 0) pushF(v);
    }
    void recompute() {
        fill(tight.begin(), tight.end(), 0); fill(nbw.begin(), nbw.end(), 0); fill(sx.begin(), sx.end(), 0); W = 0;
        for (int v = 0; v < n; v++) if (inS[v]) {
            W += w[v];
            for (long long e = off[v]; e < off[v + 1]; e++) { int u = adj[e]; tight[u]++; nbw[u] += w[v]; sx[u] ^= v; }
        }
        fq.clear(); q12.clear(); oq.clear();
        fill(inF.begin(), inF.end(), 0); fill(in12.begin(), in12.end(), 0); fill(inO.begin(), inO.end(), 0);
        for (int v = 0; v < n; v++) { if (!inS[v] && tight[v] == 0) pushF(v); if (inS[v]) push12(v); }
    }
    vector<int> L;
    void improve(int locked) {
        for (;;) {
            bool any = false;
            while (!fq.empty()) {
                int k = (int)rnd(fq.size()); int v = fq[k]; fq[k] = fq.back(); fq.pop_back(); inF[v] = 0;
                if (!inS[v] && tight[v] == 0) { insert(v); any = true; }
            }
            while (!oq.empty()) {
                int v = oq.back(); oq.pop_back(); inO[v] = 0;
                if (inS[v] || w[v] <= nbw[v]) continue;
                bool ok = true;
                for (long long e = off[v]; e < off[v + 1]; e++) if (adj[e] == locked && inS[locked]) { ok = false; break; }
                if (!ok) continue;
                for (long long e = off[v]; e < off[v + 1]; e++) if (inS[adj[e]]) remove(adj[e]);
                insert(v); any = true;
            }
            while (!q12.empty() && fq.empty()) {
                int k = (int)rnd(q12.size()); int x = q12[k]; q12[k] = q12.back(); q12.pop_back(); in12[x] = 0;
                if (!inS[x] || x == locked) continue;
                L.clear();
                for (long long e = off[x]; e < off[x + 1]; e++) { int u = adj[e]; if (!inS[u] && tight[u] == 1) L.push_back(u); }
                if (L.size() < 2) continue;
                shuffle(L.begin(), L.end(), rng);
                bool done = false;
                size_t lim = min<size_t>(L.size(), 64);
                for (size_t i = 0; i < lim && !done; i++)
                    for (size_t j = i + 1; j < L.size() && !done; j++) {
                        int a = L[i], b = L[j];
                        if ((long long)w[a] + w[b] <= w[x]) continue;
                        if (adjacent(a, b)) continue;
                        remove(x); insert(a); insert(b); done = true;
                    }
                if (done) any = true;
            }
            if (!any && fq.empty() && q12.empty() && oq.empty()) break;
        }
    }
    // returns best weight; best set in bestS
    vector<char> bestS; long long bestW = 0;
    long long run(double tlimit, long long target, long long stall) {
        double t0 = now();
        // initial greedy in random order
        vector<int> ord(n); iota(ord.begin(), ord.end(), 0); shuffle(ord.begin(), ord.end(), rng);
        if (weighted) stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return w[a] > w[b]; });
        for (int v : ord) if (!inS[v] && tight[v] == 0) insert(v);
        for (int v = 0; v < n; v++) if (inS[v]) push12(v);
        improve(-1);
        bestS = inS; bestW = W;
        long long it = 0, lastImp = 0;
        while (true) {
            it++;
            if ((it & 63) == 0 && now() - t0 > tlimit) break;
            if (bestW >= target) break;
            // perturb: force 1 (sometimes more) random non-solution vertices
            int k = 1;
            if (rnd(2 * (it - lastImp) + 1) == 0) k = 1 + (int)rnd(3);
            int locked = -1;
            for (int r = 0; r < k; r++) {
                int v = -1;
                for (int tries = 0; tries < 50; tries++) { int c = (int)rnd(n); if (!inS[c]) { v = c; break; } }
                if (v < 0) break;
                for (long long e = off[v]; e < off[v + 1]; e++) if (inS[adj[e]]) remove(adj[e]);
                insert(v); locked = v;
            }
            improve(locked);
            if (W > bestW) { bestW = W; bestS = inS; lastImp = it; }
            else if (it - lastImp > stall) {  // restore best and continue from there
                inS = bestS; recompute(); improve(-1); lastImp = it;
                if (W > bestW) { bestW = W; bestS = inS; }
            }
        }
        return bestW;
    }
};

// ---------------- main ----------------
int main(int argc, char** argv) {
    if (argc < 7) { fprintf(stderr, "usage: mixsearch m n d seconds seed outprefix [key=value...]\n"); return 2; }
    M = atoi(argv[1]); T = atoi(argv[2]); D = atoi(argv[3]);
    double total = atof(argv[4]); u64 seed = strtoull(argv[5], 0, 10); string outp = argv[6];
    map<string, double> kv = { {"omin", 50}, {"omax", 20000}, {"tg", 10}, {"cap", 3e7}, {"fam", 14}, {"target", 1e18}, {"stall", 20000} };
    for (int i = 7; i < argc; i++) { string s = argv[i]; size_t e = s.find('='); if (e != string::npos) kv[s.substr(0, e)] = atof(s.substr(e + 1).c_str()); }
    rng.seed(seed * 1000003ULL + 12345);
    if (T > 16 || M > 20) { fprintf(stderr, "too large\n"); return 2; }
    P3[0] = 1; for (int i = 1; i <= 20; i++) P3[i] = P3[i - 1] * 3;
    BMASK = (M == 32) ? 0xFFFFFFFFu : ((1u << M) - 1);
    long long N3 = P3[T]; NP = N3 << M;
    tpk.resize(N3);
    for (long long t = 0; t < N3; t++) { u32 v = 0; long long x = t; for (int j = 0; j < T; j++) { v |= (u32)(x % 3) << (2 * j); x /= 3; } tpk[t] = v; }
    long long omin = (long long)kv["omin"], omax = (long long)kv["omax"], target = (long long)kv["target"], stall = (long long)kv["stall"];
    double tg = kv["tg"], cap = kv["cap"]; int fam = (int)kv["fam"];

    // ball patterns: ternary patterns (pos,delta) by weight, binary masks by weight
    int R = D - 1;
    vector<vector<vector<pair<int, int>>>> tpat(R + 1);
    {
        // enumerate subsets of ternary positions of size <= R with deltas 1/2
        vector<pair<int, int>> cur;
        function<void(int)> rec = [&](int start) {
            tpat[cur.size()].push_back(cur);
            if ((int)cur.size() == R) return;
            for (int p = start; p < T; p++) for (int dl = 1; dl <= 2; dl++) { cur.push_back({p, dl}); rec(p + 1); cur.pop_back(); }
        };
        rec(0);
    }
    vector<vector<u32>> bmask(R + 1);
    for (u32 x = 0; x < (1u << M); x++) { int c = __builtin_popcount(x); if (c <= R) bmask[c].push_back(x); }
    long long ballSize = 0;
    for (int j = 0; j <= R; j++) for (int i = 0; i + j <= R; i++) ballSize += (long long)tpat[j].size() * bmask[i].size();

    // existing best
    long long globalBest = 0;
    { ifstream f(outp + ".best"); string s; while (getline(f, s)) if (!s.empty()) globalBest++; }
    fprintf(stderr, "N(%d,%d,%d): %lld points, ball(%d) = %lld, existing best %lld\n", M, T, D, NP, R, ballSize, globalBest);

    vector<int> par(NP), orb(NP);
    auto findr = [&](int x) { while (par[x] != x) { par[x] = par[par[x]]; x = par[x]; } return x; };
    double tstart = now();
    int groupNo = 0;
    while (now() - tstart < total && globalBest < target) {
        groupNo++;
        // ----- choose a group -----
        vector<Gen> gens; string fdesc;
        vector<int> fams; for (int b = 0; b < 4; b++) if (fam >> b & 1) fams.push_back(b);
        int f = fams[rnd(fams.size())];
        if (f == 0) { fdesc = "trivial"; }
        else if (f == 1) { gens.push_back(randGen()); fdesc = "one"; }
        else if (f == 2) { gens.push_back(randGen()); gens.push_back(transGen(D)); fdesc = "one+trans"; }
        else { gens.push_back(randGen()); gens.push_back(randGen()); fdesc = "two"; }
        // ----- orbits -----
        for (long long p = 0; p < NP; p++) par[p] = (int)p;
        for (auto& g : gens) for (long long p = 0; p < NP; p++) {
            int a = findr((int)p), b = findr((int)applyGen(g, p));
            if (a != b) { if (a < b) par[b] = a; else par[a] = b; }
        }
        int nor = 0;
        vector<int> rootId(0);
        for (long long p = 0; p < NP; p++) { if (par[p] == p) orb[p] = nor++; }
        for (long long p = 0; p < NP; p++) orb[p] = orb[findr((int)p)];
        vector<int> osz(nor, 0), rep(nor, -1);
        for (long long p = 0; p < NP; p++) { osz[orb[p]]++; if (rep[orb[p]] < 0) rep[orb[p]] = (int)p; }
        // admissibility: distance from rep to other members >= D
        vector<long long> ostart(nor + 1, 0);
        for (int o = 0; o < nor; o++) ostart[o + 1] = ostart[o] + osz[o];
        vector<int> mem(NP); { vector<long long> fill_(ostart.begin(), ostart.end() - 1); for (long long p = 0; p < NP; p++) mem[fill_[orb[p]]++] = (int)p; }
        vector<int> admId(nor, -1); vector<int> adm;
        for (int o = 0; o < nor; o++) {
            u64 r = pk(rep[o]); bool ok = true;
            for (long long k = ostart[o] + 1; k < ostart[o + 1]; k++) if (dist(r, pk(mem[k])) < D) { ok = false; break; }
            if (ok) { admId[o] = (int)adm.size(); adm.push_back(o); }
        }
        long long na = adm.size();
        long long admPts = 0; for (int o : adm) admPts += osz[o];
        double avgsz = na ? (double)admPts / na : 1;
        double estEdges = (double)na * min((double)na, ballSize / avgsz + 1);
        char buf[512];
        if (na < omin || na > omax || estEdges > cap) {
            snprintf(buf, sizeof buf, "group %d %s: orbits %d admissible %lld (pts %lld) estEdges %.3g -> skip", groupNo, fdesc.c_str(), nor, na, admPts, estEdges);
            fprintf(stderr, "%s\n", buf);
            continue;
        }
        // ----- conflict graph -----
        double ballCost = (double)na * ballSize, pairCost = (double)na * admPts / 2.0;
        vector<vector<int>> nb(na);
        if (ballCost <= pairCost) {
            vector<int> stamp(na, -1);
            for (long long a = 0; a < na; a++) {
                int o = adm[a]; long long r = rep[o]; u32 b = (u32)(r & BMASK); long long t = r >> M; u32 tk = tpk[t];
                for (int j = 0; j <= R; j++) for (auto& pat : tpat[j]) {
                    long long t2 = t;
                    for (auto& pd : pat) { int y = (tk >> (2 * pd.first)) & 3; int z = (y + pd.second) % 3; t2 += (z - y) * P3[pd.first]; }
                    for (int i = 0; i + j <= R; i++) for (u32 mk : bmask[i]) {
                        if (i + j == 0) continue;
                        long long q = (t2 << M) | (b ^ mk);
                        int ob = admId[orb[q]];
                        if (ob >= 0 && ob != a && stamp[ob] != a) { stamp[ob] = (int)a; nb[a].push_back(ob); }
                    }
                }
            }
        } else {
            for (long long a = 0; a < na; a++) {
                u64 r = pk(rep[adm[a]]);
                for (long long c = a + 1; c < na; c++) {
                    int o = adm[c]; bool conf = false;
                    for (long long k = ostart[o]; k < ostart[o + 1]; k++) if (dist(r, pk(mem[k])) < D) { conf = true; break; }
                    if (conf) { nb[a].push_back((int)c); nb[c].push_back((int)a); }
                }
            }
        }
        vector<long long> off(na + 1, 0);
        for (long long a = 0; a < na; a++) { sort(nb[a].begin(), nb[a].end()); off[a + 1] = off[a] + nb[a].size(); }
        vector<int> adjv(off[na]);
        for (long long a = 0; a < na; a++) copy(nb[a].begin(), nb[a].end(), adjv.begin() + off[a]);
        vector<vector<int>>().swap(nb);
        vector<int> wt(na); for (long long a = 0; a < na; a++) wt[a] = osz[adm[a]];
        // ----- search -----
        MWIS solver((int)na, off, adjv, wt);
        double tg_eff = min(tg, total - (now() - tstart)); if (tg_eff < 0.5) tg_eff = 0.5;
        long long best = solver.run(tg_eff, target, stall);
        snprintf(buf, sizeof buf, "group %d %s: orbits %d admissible %lld (pts %lld) edges %lld -> best %lld", groupNo, fdesc.c_str(), nor, na, admPts, off[na], best);
        fprintf(stderr, "%s\n", buf);
        {
            ofstream lg(outp + ".log", ios::app);
            lg << M << "," << T << "," << D << "," << seed << "," << groupNo << "," << fdesc << "," << nor << "," << na << "," << off[na] << "," << best << ",\"";
            for (size_t gi = 0; gi < gens.size(); gi++) lg << (gi ? " ; " : "") << genDesc(gens[gi]);
            lg << "\"\n";
        }
        if (best > globalBest) {
            // write code
            vector<long long> code;
            for (long long a = 0; a < na; a++) if (solver.bestS[a]) { int o = adm[a]; for (long long k = ostart[o]; k < ostart[o + 1]; k++) code.push_back(mem[k]); }
            // self-check
            int mind = 99;
            for (size_t i = 0; i < code.size(); i++) { u64 x = pk(code[i]); for (size_t j = i + 1; j < code.size(); j++) { int dd = dist(x, pk(code[j])); if (dd < mind) mind = dd; } }
            if (mind < D || (long long)code.size() != best) { fprintf(stderr, "SELF-CHECK FAILED: size %zu mind %d\n", code.size(), mind); return 3; }
            string tmp = outp + ".best.tmp";
            { ofstream o(tmp);
              for (long long p : code) { string s; u32 b = (u32)(p & BMASK); long long t = p >> M;
                  for (int i = 0; i < M; i++) s += char('0' + (b >> i & 1));
                  for (int j = 0; j < T; j++) { s += char('0' + t % 3); t /= 3; }
                  o << s << "\n"; } }
            remove((outp + ".best").c_str()); rename(tmp.c_str(), (outp + ".best").c_str());
            { ofstream g(outp + ".group", ios::trunc); g << "size " << best << " seed " << seed << " group " << groupNo << " " << fdesc << "\n";
              for (auto& gg : gens) g << genDesc(gg) << "\n"; }
            globalBest = best;
            fprintf(stderr, "NEW BEST %lld (min distance %d)\n", best, mind);
        }
    }
    printf("RESULT N(%d,%d,%d) best %lld groups %d time %.1f\n", M, T, D, globalBest, groupNo, now() - tstart);
    return 0;
}
