// MiraAlign: progressive profile-profile multiple sequence alignment
// for protein sequences. Original implementation.
// Scoring uses a hand-built physicochemical substitution table and
// affine gaps. Guide tree by UPGMA over pairwise alignment scores.
// Iterative refinement by tree bipartitions and single sequences,
// accepting only sum-of-pairs improvements.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

// ---------- alphabet ----------
const char kAA[20] = {'A','R','N','D','C','Q','E','G','H','I',
                      'L','K','M','F','P','S','T','W','Y','V'};
int aaIndex(char c) {
    if (c >= 'a' && c <= 'z') c = char(c - 'a' + 'A');
    for (int i = 0; i < 20; ++i) if (kAA[i] == c) return i;
    return 20; // X / unknown
}
bool isGap(char c) { return c == '-'; }

// Physicochemical properties, in kAA order.
// Hydrophobicity (Kyte-Doolittle scale), volume (A^3), charge at pH 7.
struct Props { double hydro; double vol; double charge; bool polar; bool aromatic; bool special; };
Props propsFor(int idx) {
    // A R N D C Q E G H I L K M F P S T W Y V
    static const double hydro[20] = {1.8,-4.5,-3.5,-3.5,2.5,-3.5,-3.5,-0.4,-3.2,4.5,
                                     3.8,-3.9,1.9,2.8,-1.6,-0.8,-0.7,-0.9,-1.3,4.2};
    static const double vol[20]   = {88.6,173.4,114.1,111.1,108.5,143.8,138.4,60.1,153.2,166.7,
                                     166.7,168.6,162.9,189.9,112.7,89.0,116.1,227.8,193.6,140.0};
    static const double charge[20]= {0,1,0,-1,0,0,-1,0,0.5,0,0,1,0,0,0,0,0,0,0,0};
    static const bool polar[20]   = {false,true,true,true,true,true,true,false,true,false,
                                     false,true,false,false,false,true,true,false,true,false};
    static const bool arom[20]    = {false,false,false,false,false,false,false,false,true,false,
                                     false,false,false,true,false,false,false,true,true,false};
    static const bool spec[20]    = {false,false,false,false,false,false,false,true,false,false,
                                     false,false,false,false,true,false,false,false,false,false};
    Props p; p.hydro = hydro[idx]; p.vol = vol[idx]; p.charge = charge[idx];
    p.polar = polar[idx]; p.aromatic = arom[idx]; p.special = spec[idx];
    return p;
}
int groupOf(int idx) {
    // 0 hydrophobic, 1 polar, 2 positive, 3 negative, 4 special
    switch (kAA[idx]) {
        case 'A': case 'V': case 'I': case 'L': case 'M': case 'F': case 'W': case 'Y': case 'C': return 0;
        case 'S': case 'T': case 'N': case 'Q': return 1;
        case 'K': case 'R': case 'H': return 2;
        case 'D': case 'E': return 3;
        default: return 4; // G, P
    }
}

// Substitution scores scaled by 100. Match = 500.
int kSub[21][21];
double kHydroCoeff = 0.55, kVolCoeff = 0.012, kChargeCoeff = 1.2, kGroupBonus = 1.2;
void buildSub() {
    for (int a = 0; a < 21; ++a) for (int b = 0; b < 21; ++b) {
        if (a == 20 || b == 20) { kSub[a][b] = (a == b) ? 0 : 0; continue; }
        if (a == b) { kSub[a][b] = 500; continue; }
        Props pa = propsFor(a), pb = propsFor(b);
        double s = 1.0;
        s -= kHydroCoeff * std::fabs(pa.hydro - pb.hydro);
        s -= kVolCoeff * std::fabs(pa.vol - pb.vol);
        s -= kChargeCoeff * std::fabs(pa.charge - pb.charge);
        if (pa.polar != pb.polar) s -= 0.8;
        if (pa.aromatic != pb.aromatic) s -= 0.4;
        if ((pa.special || pb.special) && !(pa.special && pb.special)) s -= 0.6;
        if (groupOf(a) == groupOf(b)) s += kGroupBonus;
        if (s > 4.9) s = 4.9;
        if (s < -5.0) s = -5.0;
        kSub[a][b] = int(std::lround(s * 100.0));
    }
}

// Gap penalties (scaled by 100 in DP).
double kGapOpen = -13.0;
double kGapExt = -1.7;
struct GapParams { double open = -13.0; double ext = -1.7; double gapFactorBase = 0.25; bool freeEnds = false; };
double kGapFactorBase = 0.25; // gapFactor = base + (1-base)*res/total
bool kFreeEnds = false;
double kConsWeight = 0.0; // 0 = off; else factor = 1 + w*((consA+consB)/2 - 0.5)
struct Seq {
    std::string name;
    std::string seq; // original, ungapped
};

struct Alignment {
    std::vector<std::string> rows; // aligned, '-' gaps
    std::vector<int> seqIdx;       // original index per row
};

struct ColInfo {
    std::vector<std::pair<uint8_t,int>> distinct; // code, count
    int res = 0;
    int total = 0;
    double gapFactor = 1.0;
    double cons = 0.0; // max frequency among residues
};

std::vector<ColInfo> computeCols(const std::vector<std::string>& rows, double gapFactorBase = 0.25) {
    if (rows.empty()) return {};
    int L = (int)rows[0].size();
    int n = (int)rows.size();
    std::vector<ColInfo> cols(L);
    for (int c = 0; c < L; ++c) {
        int cnt[21] = {0};
        int res = 0;
        for (auto& r : rows) {
            char ch = r[c];
            if (ch == '-') continue;
            cnt[aaIndex(ch)]++; res++;
        }
        ColInfo ci; ci.res = res; ci.total = n;
        ci.gapFactor = gapFactorBase + (1.0 - gapFactorBase) * (n ? double(res) / double(n) : 0.0);
        int mx = 0; for (int k = 0; k < 21; ++k) mx = std::max(mx, cnt[k]);
        ci.cons = res ? double(mx) / double(res) : 0.0;
        for (int k = 0; k < 21; ++k) if (cnt[k]) ci.distinct.push_back({(uint8_t)k, cnt[k]});
        cols[c] = std::move(ci);
    }
    return cols;
}

// Align two profiles (sets of aligned rows). Returns merged rows
// (A rows first, then B rows) and, if scoreOut != nullptr, the DP score.
std::vector<std::string> alignProfiles(const std::vector<std::string>& A,
                                       const std::vector<std::string>& B,
                                       int* scoreOut = nullptr,
                                       const GapParams* params = nullptr) {
    GapParams gp;
    if (params) gp = *params;
    else { gp.open = kGapOpen; gp.ext = kGapExt; gp.gapFactorBase = kGapFactorBase; gp.freeEnds = kFreeEnds; }
    int L1 = A.empty() ? 0 : (int)A[0].size();
    int L2 = B.empty() ? 0 : (int)B[0].size();
    int nA = (int)A.size(), nB = (int)B.size();
    if (nA == 0) return B;
    if (nB == 0) return A;
    if (L1 == 0) {
        std::vector<std::string> out;
        for (auto& r : A) out.push_back(std::string(L2, '-'));
        for (auto& r : B) out.push_back(r);
        if (scoreOut) *scoreOut = 0;
        return out;
    }
    if (L2 == 0) {
        std::vector<std::string> out;
        for (auto& r : A) out.push_back(r);
        for (auto& r : B) out.push_back(std::string(L1, '-'));
        if (scoreOut) *scoreOut = 0;
        return out;
    }
    auto colsA = computeCols(A, gp.gapFactorBase);
    auto colsB = computeCols(B, gp.gapFactorBase);
    // column scores scaled by 100
    std::vector<int> colScore((size_t)L1 * L2, 0);
    for (int i = 0; i < L1; ++i) {
        for (int j = 0; j < L2; ++j) {
            double s = 0.0;
            if (colsA[i].res > 0 && colsB[j].res > 0) {
                for (auto& da : colsA[i].distinct) {
                    for (auto& db : colsB[j].distinct) {
                        double pa = double(da.second) / double(colsA[i].res);
                        double pb = double(db.second) / double(colsB[j].res);
                        s += pa * pb * (kSub[da.first][db.first] / 100.0);
                    }
                }
            }
            if (kConsWeight != 0.0) s *= (1.0 + kConsWeight * ((colsA[i].cons + colsB[j].cons) / 2.0 - 0.5));
            colScore[(size_t)i * L2 + j] = int(std::lround(s * 100.0));
        }
    }
    std::vector<int> openA(L1), extA(L1), openB(L2), extB(L2);
    for (int i = 0; i < L1; ++i) {
        openA[i] = int(std::lround(gp.open * colsA[i].gapFactor * 100.0));
        extA[i]  = int(std::lround(gp.ext * colsA[i].gapFactor * 100.0));
    }
    for (int j = 0; j < L2; ++j) {
        openB[j] = int(std::lround(gp.open * colsB[j].gapFactor * 100.0));
        extB[j]  = int(std::lround(gp.ext * colsB[j].gapFactor * 100.0));
    }
    const int NEG = -1000000000;
    size_t W = (size_t)L2 + 1;
    std::vector<int> M((size_t)(L1 + 1) * W, NEG), Ix((size_t)(L1 + 1) * W, NEG), Iy((size_t)(L1 + 1) * W, NEG);
    std::vector<uint8_t> tbM((size_t)(L1 + 1) * W, 255), tbIx((size_t)(L1 + 1) * W, 255), tbIy((size_t)(L1 + 1) * W, 255);
    auto IDX = [&](int i, int j) -> size_t { return (size_t)i * W + j; };
    M[IDX(0,0)] = 0;
    for (int i = 1; i <= L1; ++i) {
        if (gp.freeEnds) { Ix[IDX(i,0)] = 0; tbIx[IDX(i,0)] = (i == 1 ? 0 : 1); }
        else if (i == 1) { Ix[IDX(i,0)] = openA[0]; tbIx[IDX(i,0)] = 0; }
        else { Ix[IDX(i,0)] = Ix[IDX(i-1,0)] + extA[i-1]; tbIx[IDX(i,0)] = 1; }
    }
    for (int j = 1; j <= L2; ++j) {
        if (gp.freeEnds) { Iy[IDX(0,j)] = 0; tbIy[IDX(0,j)] = (j == 1 ? 0 : 2); }
        else if (j == 1) { Iy[IDX(0,j)] = openB[0]; tbIy[IDX(0,j)] = 0; }
        else { Iy[IDX(0,j)] = Iy[IDX(0,j-1)] + extB[j-1]; tbIy[IDX(0,j)] = 2; }
    }
    for (int i = 1; i <= L1; ++i) {
        for (int j = 1; j <= L2; ++j) {
            // M
            {
                int best = M[IDX(i-1,j-1)]; uint8_t bt = 0;
                if (Ix[IDX(i-1,j-1)] > best) { best = Ix[IDX(i-1,j-1)]; bt = 1; }
                if (Iy[IDX(i-1,j-1)] > best) { best = Iy[IDX(i-1,j-1)]; bt = 2; }
                M[IDX(i,j)] = best + colScore[(size_t)(i-1) * L2 + (j-1)];
                tbM[IDX(i,j)] = bt;
            }
            // Ix: consume A, gap in B (free when B exhausted: trailing)
            {
                int oA = (gp.freeEnds && j == L2) ? 0 : openA[i-1];
                int eA = (gp.freeEnds && j == L2) ? 0 : extA[i-1];
                int best = M[IDX(i-1,j)] + oA; uint8_t bt = 0;
                int v = Ix[IDX(i-1,j)] + eA;
                if (v > best) { best = v; bt = 1; }
                v = Iy[IDX(i-1,j)] + oA;
                if (v > best) { best = v; bt = 2; }
                Ix[IDX(i,j)] = best; tbIx[IDX(i,j)] = bt;
            }
            // Iy: consume B, gap in A (free when A exhausted: trailing)
            {
                int oB = (gp.freeEnds && i == L1) ? 0 : openB[j-1];
                int eB = (gp.freeEnds && i == L1) ? 0 : extB[j-1];
                int best = M[IDX(i,j-1)] + oB; uint8_t bt = 0;
                int v = Ix[IDX(i,j-1)] + oB;
                if (v > best) { best = v; bt = 1; }
                v = Iy[IDX(i,j-1)] + eB;
                if (v > best) { best = v; bt = 2; }
                Iy[IDX(i,j)] = best; tbIy[IDX(i,j)] = bt;
            }
        }
    }
    int bestEnd = M[IDX(L1,L2)]; int state = 0;
    if (Ix[IDX(L1,L2)] > bestEnd) { bestEnd = Ix[IDX(L1,L2)]; state = 1; }
    if (Iy[IDX(L1,L2)] > bestEnd) { bestEnd = Iy[IDX(L1,L2)]; state = 2; }
    if (scoreOut) *scoreOut = bestEnd;
    // traceback
    struct Op { int type; }; // 0 M, 1 Ix, 2 Iy
    std::vector<Op> ops;
    ops.reserve(L1 + L2);
    int i = L1, j = L2;
    while (i > 0 || j > 0) {
        if (state == 0) {
            ops.push_back({0});
            uint8_t prev = tbM[IDX(i,j)];
            --i; --j; state = prev;
        } else if (state == 1) {
            ops.push_back({1});
            uint8_t prev = tbIx[IDX(i,j)];
            --i; state = prev;
        } else {
            ops.push_back({2});
            uint8_t prev = tbIy[IDX(i,j)];
            --j; state = prev;
        }
    }
    std::reverse(ops.begin(), ops.end());
    std::vector<std::string> out;
    out.reserve(nA + nB);
    for (int k = 0; k < nA; ++k) out.push_back(std::string());
    for (int k = 0; k < nB; ++k) out.push_back(std::string());
    int pa = 0, pb = 0;
    for (auto& op : ops) {
        if (op.type == 0) {
            for (int k = 0; k < nA; ++k) out[k].push_back(A[k][pa]);
            for (int k = 0; k < nB; ++k) out[nA + k].push_back(B[k][pb]);
            ++pa; ++pb;
        } else if (op.type == 1) {
            for (int k = 0; k < nA; ++k) out[k].push_back(A[k][pa]);
            for (int k = 0; k < nB; ++k) out[nA + k].push_back('-');
            ++pa;
        } else {
            for (int k = 0; k < nA; ++k) out[k].push_back('-');
            for (int k = 0; k < nB; ++k) out[nA + k].push_back(B[k][pb]);
            ++pb;
        }
    }
    return out;
}

int spScore(const std::vector<std::string>& rows, double openD = -13.0, double extD = -1.7) {
    int open = int(std::lround(openD * 100.0));
    int ext = int(std::lround(extD * 100.0));
    long long total = 0;
    int n = (int)rows.size();
    if (n == 0) return 0;
    int L = (int)rows[0].size();
    for (int p = 0; p < n; ++p) {
        for (int q = p + 1; q < n; ++q) {
            bool gapP = false, gapQ = false;
            bool seenP = false, seenQ = false;
            int lastP = -1, lastQ = -1;
            for (int c = L - 1; c >= 0; --c) { if (rows[p][c] != '-' && lastP < 0) lastP = c; if (rows[q][c] != '-' && lastQ < 0) lastQ = c; }
            for (int c = 0; c < L; ++c) {
                char cp = rows[p][c], cq = rows[q][c];
                if (cp != '-' && cq != '-') {
                    total += kSub[aaIndex(cp)][aaIndex(cq)];
                    gapP = false; gapQ = false; seenP = true; seenQ = true;
                } else if (cp == '-' && cq != '-') {
                    bool freeGap = false && (!seenP || c > lastP);
                    if (!freeGap) total += gapP ? ext : open;
                    gapP = true; gapQ = false; seenQ = true;
                } else if (cp != '-' && cq == '-') {
                    bool freeGap = false && (!seenQ || c > lastQ);
                    if (!freeGap) total += gapQ ? ext : open;
                    gapQ = true; gapP = false; seenP = true;
                } else {
                    gapP = false; gapQ = false;
                }
            }
        }
    }
    return (int)total;
}

// Extract subalignment for a set of sequence indices, compressing
// columns that are all gaps within the subset.
std::vector<std::string> extractSub(const Alignment& al, const std::set<int>& members) {
    std::vector<std::string> rows;
    for (size_t k = 0; k < al.rows.size(); ++k)
        if (members.count(al.seqIdx[k])) rows.push_back(al.rows[k]);
    if (rows.empty()) return rows;
    int L = (int)rows[0].size();
    std::vector<std::string> out(rows.size());
    for (int c = 0; c < L; ++c) {
        bool any = false;
        for (auto& r : rows) if (r[c] != '-') { any = true; break; }
        if (!any) continue;
        for (size_t k = 0; k < rows.size(); ++k) out[k].push_back(rows[k][c]);
    }
    return out;
}

std::vector<std::string> kmerCounts(const std::string& s, std::vector<int>& cnt) {
    cnt.assign(8000, 0);
    for (size_t i = 0; i + 2 < s.size(); ++i) {
        int a = aaIndex(s[i]), b = aaIndex(s[i+1]), c = aaIndex(s[i+2]);
        if (a >= 20 || b >= 20 || c >= 20) continue;
        cnt[(a * 20 + b) * 20 + c]++;
    }
    return {};
}

double kmerDistance(const std::vector<int>& a, const std::vector<int>& b) {
    double dot = 0, na = 0, nb = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        dot += double(a[i]) * double(b[i]);
        na += double(a[i]) * double(a[i]);
        nb += double(b[i]) * double(b[i]);
    }
    if (na == 0 || nb == 0) return 1.0;
    double cos = dot / std::sqrt(na * nb);
    if (cos < 0) cos = 0;
    return 1.0 - cos;
}

struct TreeNode {
    int left = -1, right = -1;
    std::vector<int> members;
    bool leaf = false;
};

// linkage: 0 average (UPGMA), 1 single (min), 2 complete (max)
std::vector<TreeNode> buildLinkageTree(const std::vector<std::vector<double>>& dist, int linkage) {
    int n = (int)dist.size();
    std::vector<TreeNode> tree;
    for (int i = 0; i < n; ++i) { TreeNode tn; tn.leaf = true; tn.members = {i}; tree.push_back(tn); }
    struct Cluster { int nodeId; std::vector<int> members; };
    std::vector<Cluster> active;
    for (int i = 0; i < n; ++i) active.push_back({i, {i}});
    while (active.size() > 1) {
        double bestD = 1e100; int bestA = -1, bestB = -1, bestRepA = 0, bestRepB = 0;
        for (size_t a = 0; a < active.size(); ++a) for (size_t b = a + 1; b < active.size(); ++b) {
            double d;
            if (linkage == 0) {
                double sum = 0; int cnt = 0;
                for (int x : active[a].members) for (int y : active[b].members) { sum += dist[x][y]; cnt++; }
                d = cnt ? sum / cnt : 0;
            } else if (linkage == 1) {
                d = 1e100; for (int x : active[a].members) for (int y : active[b].members) d = std::min(d, dist[x][y]);
            } else {
                d = -1e100; for (int x : active[a].members) for (int y : active[b].members) d = std::max(d, dist[x][y]);
            }
            int repA = *std::min_element(active[a].members.begin(), active[a].members.end());
            int repB = *std::min_element(active[b].members.begin(), active[b].members.end());
            if (d < bestD - 1e-12 || (std::fabs(d - bestD) <= 1e-12 && (repA < bestRepA || (repA == bestRepA && repB < bestRepB)))) {
                bestD = d; bestA = (int)a; bestB = (int)b; bestRepA = repA; bestRepB = repB;
            }
        }
        int aIdx = bestA, bIdx = bestB;
        if (bestRepA > bestRepB) std::swap(aIdx, bIdx);
        TreeNode tn; tn.left = active[aIdx].nodeId; tn.right = active[bIdx].nodeId;
        tn.members = active[aIdx].members;
        tn.members.insert(tn.members.end(), active[bIdx].members.begin(), active[bIdx].members.end());
        std::sort(tn.members.begin(), tn.members.end());
        int newNode = (int)tree.size(); tree.push_back(tn);
        active.erase(active.begin() + std::max(aIdx, bIdx));
        active.erase(active.begin() + std::min(aIdx, bIdx));
        active.push_back({newNode, tn.members});
    }
    return tree;
}

std::vector<TreeNode> buildNJTree(const std::vector<std::vector<double>>& dist) {
    int n = (int)dist.size();
    std::vector<TreeNode> tree;
    for (int i = 0; i < n; ++i) { TreeNode tn; tn.leaf = true; tn.members = {i}; tree.push_back(tn); }
    if (n == 2) {
        TreeNode tn; tn.left = 0; tn.right = 1; tn.members = {0, 1}; tree.push_back(tn);
        return tree;
    }
    struct NodeInfo { int nodeId; std::vector<int> members; std::vector<double> d; }; // d indexed by active position
    std::vector<NodeInfo> active;
    for (int i = 0; i < n; ++i) { NodeInfo ni; ni.nodeId = i; ni.members = {i}; active.push_back(ni); }
    // distance matrix between active entries, maintained as vector<vector<double>>
    std::vector<std::vector<double>> D(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) D[i][j] = dist[i][j];
    while (active.size() > 2) {
        int m = (int)active.size();
        std::vector<double> rowSum(m, 0.0);
        for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) rowSum[i] += D[i][j];
        double bestQ = 1e100; int bestA = -1, bestB = -1, bestRepA = 0, bestRepB = 0;
        for (int a = 0; a < m; ++a) for (int b = a + 1; b < m; ++b) {
            double q = (m - 2) * D[a][b] - rowSum[a] - rowSum[b];
            int repA = *std::min_element(active[a].members.begin(), active[a].members.end());
            int repB = *std::min_element(active[b].members.begin(), active[b].members.end());
            if (q < bestQ - 1e-12 || (std::fabs(q - bestQ) <= 1e-12 && (repA < bestRepA || (repA == bestRepA && repB < bestRepB)))) {
                bestQ = q; bestA = a; bestB = b; bestRepA = repA; bestRepB = repB;
            }
        }
        int aIdx = bestA, bIdx = bestB;
        if (bestRepA > bestRepB) std::swap(aIdx, bIdx);
        TreeNode tn; tn.left = active[aIdx].nodeId; tn.right = active[bIdx].nodeId;
        tn.members = active[aIdx].members;
        tn.members.insert(tn.members.end(), active[bIdx].members.begin(), active[bIdx].members.end());
        std::sort(tn.members.begin(), tn.members.end());
        int newNode = (int)tree.size(); tree.push_back(tn);
        // new distances
        std::vector<double> newD(m, 0.0);
        for (int k = 0; k < m; ++k) {
            if (k == aIdx || k == bIdx) continue;
            newD[k] = 0.5 * (D[aIdx][k] + D[bIdx][k] - D[aIdx][bIdx]);
        }
        // build new active list and D
        std::vector<NodeInfo> next;
        std::vector<std::vector<double>> nextD;
        for (int k = 0; k < m; ++k) if (k != aIdx && k != bIdx) next.push_back(active[k]);
        int nm = (int)next.size();
        nextD.assign(nm, std::vector<double>(nm, 0.0));
        for (int i = 0; i < nm; ++i) for (int j = 0; j < nm; ++j) {
            int oi = (i < aIdx ? i : (i < bIdx ? i : i + 2));
            int oj = (j < aIdx ? j : (j < bIdx ? j : j + 2));
            // mapping above is wrong when aIdx/bIdx not contiguous; recompute via original indices list
            (void)oi; (void)oj;
        }
        // Recompute nextD from original D using kept original positions
        std::vector<int> kept;
        for (int k = 0; k < m; ++k) if (k != aIdx && k != bIdx) kept.push_back(k);
        for (int i = 0; i < nm; ++i) for (int j = 0; j < nm; ++j) nextD[i][j] = D[kept[i]][kept[j]];
        NodeInfo nn; nn.nodeId = newNode; nn.members = tn.members;
        next.push_back(nn);
        for (int i = 0; i < nm; ++i) nextD[i].push_back(newD[kept[i]]);
        std::vector<double> lastRow;
        for (int i = 0; i < nm; ++i) lastRow.push_back(newD[kept[i]]);
        lastRow.push_back(0.0);
        nextD.push_back(lastRow);
        active = std::move(next); D = std::move(nextD);
    }
    // final two
    TreeNode tn; tn.left = active[0].nodeId; tn.right = active[1].nodeId;
    tn.members = active[0].members;
    tn.members.insert(tn.members.end(), active[1].members.begin(), active[1].members.end());
    std::sort(tn.members.begin(), tn.members.end());
    tree.push_back(tn);
    return tree;
}

Alignment progressiveFromTree(const std::vector<TreeNode>& tree, const std::vector<Seq>& seqs, const GapParams& gp) {
    int n = (int)seqs.size();
    std::map<int, Alignment> alByNode;
    for (int i = 0; i < n; ++i) { Alignment a; a.rows = {seqs[i].seq}; a.seqIdx = {i}; alByNode[i] = a; }
    for (int nodeId = n; nodeId < (int)tree.size(); ++nodeId) {
        Alignment left = alByNode[tree[nodeId].left];
        Alignment right = alByNode[tree[nodeId].right];
        auto mergedRows = alignProfiles(left.rows, right.rows, nullptr, &gp);
        Alignment merged; merged.rows = mergedRows;
        merged.seqIdx = left.seqIdx;
        merged.seqIdx.insert(merged.seqIdx.end(), right.seqIdx.begin(), right.seqIdx.end());
        alByNode[nodeId] = merged;
        alByNode.erase(tree[nodeId].left);
        alByNode.erase(tree[nodeId].right);
    }
    return alByNode[tree.size() - 1];
}

Alignment starAlignment(const std::vector<Seq>& seqs, const std::vector<std::vector<double>>& dist, const GapParams& gp) {
    int n = (int)seqs.size();
    int centroid = 0; double bestSum = 1e100;
    for (int i = 0; i < n; ++i) {
        double s = 0; for (int j = 0; j < n; ++j) s += dist[i][j];
        if (s < bestSum - 1e-12) { bestSum = s; centroid = i; }
    }
    int Lc = (int)seqs[centroid].seq.size();
    // per-seq: aligned char at each centroid position, and insertion strings per slot
    std::vector<std::vector<char>> atPos(n, std::vector<char>(Lc, '-'));
    std::vector<std::vector<std::string>> inserts(n, std::vector<std::string>(Lc + 1));
    for (int s = 0; s < n; ++s) {
        if (s == centroid) { for (int p = 0; p < Lc; ++p) atPos[s][p] = seqs[centroid].seq[p]; continue; }
        auto rows = alignProfiles({seqs[centroid].seq}, {seqs[s].seq}, nullptr, &gp);
        int p = 0; // centroid position
        for (size_t c = 0; c < rows[0].size(); ++c) {
            if (rows[0][c] != '-') {
                if (p < Lc) atPos[s][p] = rows[1][c];
                ++p;
            } else {
                inserts[s][std::min(p, Lc)].push_back(rows[1][c]);
            }
        }
    }
    std::vector<std::string> outRows(n);
    for (int slot = 0; slot <= Lc; ++slot) {
        // insertion columns for this slot (insertions before centroid
        // position `slot`), one block per sequence in order
        for (int s = 0; s < n; ++s) {
            for (char ch : inserts[s][slot]) {
                for (int t = 0; t < n; ++t) outRows[t].push_back(t == s ? ch : '-');
            }
        }
        if (slot < Lc) {
            for (int s = 0; s < n; ++s) outRows[s].push_back(atPos[s][slot]);
        }
    }
    Alignment al; al.rows = outRows;
    for (int i = 0; i < n; ++i) al.seqIdx.push_back(i);
    return al;
}

// Build an MSA by aligning every sequence to a reference string
// (e.g. a consensus) with pairwise DP, then merging by reference position.
Alignment alignToReference(const std::string& refSeq, const std::vector<Seq>& seqs, const GapParams& gp) {
    int n = (int)seqs.size();
    int Lc = (int)refSeq.size();
    std::vector<std::vector<char>> atPos(n, std::vector<char>(Lc, '-'));
    std::vector<std::vector<std::string>> inserts(n, std::vector<std::string>(Lc + 1));
    for (int s = 0; s < n; ++s) {
        auto rows = alignProfiles({refSeq}, {seqs[s].seq}, nullptr, &gp);
        int p = 0;
        for (size_t c = 0; c < rows[0].size(); ++c) {
            if (rows[0][c] != '-') {
                if (p < Lc) atPos[s][p] = rows[1][c];
                ++p;
            } else {
                inserts[s][std::min(p, Lc)].push_back(rows[1][c]);
            }
        }
    }
    std::vector<std::string> outRows(n);
    for (int slot = 0; slot <= Lc; ++slot) {
        for (int s = 0; s < n; ++s) {
            for (char ch : inserts[s][slot]) {
                for (int t = 0; t < n; ++t) outRows[t].push_back(t == s ? ch : '-');
            }
        }
        if (slot < Lc) for (int s = 0; s < n; ++s) outRows[s].push_back(atPos[s][slot]);
    }
    Alignment al; al.rows = outRows;
    for (int i = 0; i < n; ++i) al.seqIdx.push_back(i);
    return al;
}

std::string consensusOf(const Alignment& al) {
    if (al.rows.empty()) return "";
    int L = (int)al.rows[0].size();
    std::string cons;
    for (int c = 0; c < L; ++c) {
        int cnt[21] = {0}; int gaps = 0;
        for (auto& r : al.rows) { if (r[c] == '-') gaps++; else cnt[aaIndex(r[c])]++; }
        int best = -1, bestCnt = 0;
        for (int k = 0; k < 20; ++k) if (cnt[k] > bestCnt) { bestCnt = cnt[k]; best = k; }
        if (best >= 0 && bestCnt > 0) cons.push_back(kAA[best]);
    }
    return cons;
}

Alignment refineAlignment(Alignment current, const std::vector<TreeNode>& tree, const std::vector<Seq>& seqs,
                          const GapParams& gp, double evalOpen, double evalExt,
                          std::chrono::steady_clock::time_point tStart, double timeBudget,
                          int treePassesOverride, int seqPassesOverride) {
    int n = (int)seqs.size();
    auto elapsedSec = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
    int bestScore = spScore(current.rows, evalOpen, evalExt);
    std::vector<int> internalNodes;
    for (int i = n; i + 1 < (int)tree.size(); ++i) internalNodes.push_back(i);
    int treePasses = (treePassesOverride >= 0) ? treePassesOverride : ((n <= 12) ? 4 : (n <= 25) ? 3 : 2);
    for (int pass = 0; pass < treePasses; ++pass) {
        bool improved = false;
        for (int ni = (int)internalNodes.size() - 1; ni >= 0; --ni) {
            if (elapsedSec() > timeBudget) break;
            int nodeId = internalNodes[ni];
            std::set<int> leftSet(tree[nodeId].members.begin(), tree[nodeId].members.end());
            std::set<int> rightSet;
            for (int x = 0; x < n; ++x) if (!leftSet.count(x)) rightSet.insert(x);
            auto leftRows = extractSub(current, leftSet);
            auto rightRows = extractSub(current, rightSet);
            if (leftRows.empty() || rightRows.empty()) continue;
            auto mergedRows = alignProfiles(leftRows, rightRows, nullptr, &gp);
            std::vector<int> newIdx;
            for (size_t k = 0; k < current.rows.size(); ++k) if (leftSet.count(current.seqIdx[k])) newIdx.push_back(current.seqIdx[k]);
            for (size_t k = 0; k < current.rows.size(); ++k) if (rightSet.count(current.seqIdx[k])) newIdx.push_back(current.seqIdx[k]);
            if (newIdx.size() != mergedRows.size()) continue;
            int sc = spScore(mergedRows, evalOpen, evalExt);
            if (sc > bestScore) { current.rows = mergedRows; current.seqIdx = newIdx; bestScore = sc; improved = true; }
        }
        if (!improved || elapsedSec() > timeBudget) break;
    }
    int seqPasses = (seqPassesOverride >= 0) ? seqPassesOverride : ((n <= 15) ? 2 : (n <= 30) ? 1 : 0);
    for (int pass = 0; pass < seqPasses; ++pass) {
        bool improved = false;
        std::vector<int> order = current.seqIdx;
        for (int idx : order) {
            if (elapsedSec() > timeBudget) break;
            std::set<int> restSet;
            for (int x : current.seqIdx) if (x != idx) restSet.insert(x);
            auto restRows = extractSub(current, restSet);
            if (restRows.empty()) continue;
            auto mergedRows = alignProfiles({seqs[idx].seq}, restRows, nullptr, &gp);
            std::vector<int> newIdx; newIdx.push_back(idx);
            for (size_t k = 0; k < current.rows.size(); ++k) if (current.seqIdx[k] != idx) newIdx.push_back(current.seqIdx[k]);
            if (newIdx.size() != mergedRows.size()) continue;
            int sc = spScore(mergedRows, evalOpen, evalExt);
            if (sc > bestScore) { current.rows = mergedRows; current.seqIdx = newIdx; bestScore = sc; improved = true; }
        }
        if (!improved) break;
    }
    return current;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "usage: " << argv[0] << " <in.fasta> <out.afa> [threads]\n";
        return 2;
    }
    std::string inPath = argv[1];
    std::string outPath = argv[2];
    int threads = 1;
    if (argc >= 4) { try { threads = std::stoi(argv[3]); } catch (...) { threads = 1; } }
    if (threads < 1) threads = 1;
    auto tStart = std::chrono::steady_clock::now();
    buildSub();

    // Parse FASTA
    std::vector<Seq> seqs;
    {
        std::ifstream in(inPath);
        if (!in) { std::cerr << "cannot open input\n"; return 1; }
        std::string line, name, buf;
        bool have = false;
        auto flush = [&]() {
            if (have) { seqs.push_back({name, buf}); }
        };
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (!line.empty() && line[0] == '>') {
                flush();
                std::string hdr = line.substr(1);
                size_t sp = hdr.find_first_of(" \t,");
                name = (sp == std::string::npos) ? hdr : hdr.substr(0, sp);
                buf.clear(); have = true;
            } else {
                std::string t;
                for (char c : line) if (c != ' ' && c != '\t' && c != '\r') t.push_back(c);
                buf += t;
            }
        }
        flush();
    }

    auto writeOut = [&](const Alignment& al) {
        std::ofstream out(outPath);
        if (!out) { std::cerr << "cannot open output\n"; return false; }
        for (size_t k = 0; k < al.rows.size(); ++k) {
            out << '>' << seqs[al.seqIdx[k]].name << '\n';
            const std::string& r = al.rows[k];
            for (size_t i = 0; i < r.size(); i += 80)
                out << r.substr(i, std::min<size_t>(80, r.size() - i)) << '\n';
            if (r.empty()) out << '\n';
        }
        return true;
    };

    if (seqs.empty()) {
        std::ofstream out(outPath); return out ? 0 : 1;
    }
    if (seqs.size() == 1) {
        Alignment al; al.rows = {seqs[0].seq}; al.seqIdx = {0};
        return writeOut(al) ? 0 : 1;
    }

    int n = (int)seqs.size();
    // Pairwise distances
    std::vector<std::vector<double>> dist(n, std::vector<double>(n, 0.0));
    long long maxLen = 0;
    for (auto& s : seqs) maxLen = std::max<long long>(maxLen, (long long)s.seq.size());
    long long pairs = (long long)n * (n - 1) / 2;
    bool useKmer = pairs * maxLen * maxLen > 2000000000LL;
    if (useKmer) {
        std::vector<std::vector<int>> counts(n);
        for (int i = 0; i < n; ++i) kmerCounts(seqs[i].seq, counts[i]);
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                dist[i][j] = dist[j][i] = kmerDistance(counts[i], counts[j]);
    } else {
        // Parallel pairwise DP over pair list
        struct PairJob { int i, j; };
        std::vector<PairJob> jobs;
        for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) jobs.push_back({i, j});
        int nthreads = std::min<int>(threads, std::max<int>(1, (int)jobs.size()));
        auto worker = [&](int tid) {
            for (size_t idx = (size_t)tid; idx < jobs.size(); idx += (size_t)nthreads) {
                int i = jobs[idx].i, j = jobs[idx].j;
                int score = 0;
                GapParams gpDist; gpDist.open = kGapOpen; gpDist.ext = kGapExt; gpDist.gapFactorBase = kGapFactorBase; gpDist.freeEnds = kFreeEnds;
                alignProfiles({seqs[i].seq}, {seqs[j].seq}, &score, &gpDist);
                double maxPossible = 5.0 * (double(seqs[i].seq.size() + seqs[j].seq.size()) / 2.0);
                double d = (maxPossible > 0) ? 1.0 - (score / 100.0) / maxPossible : 0.0;
                if (d < 0) d = 0; if (d > 2.0) d = 2.0;
                dist[i][j] = dist[j][i] = d;
            }
        };
        if (nthreads <= 1) worker(0);
        else {
            std::vector<std::thread> th;
            for (int t = 0; t < nthreads; ++t) th.emplace_back(worker, t);
            for (auto& t : th) t.join();
        }
    }


    // Multi-start candidates: several guide trees / gap settings / star.
    GapParams defGp; defGp.open = kGapOpen; defGp.ext = kGapExt; defGp.gapFactorBase = kGapFactorBase; defGp.freeEnds = false;
    GapParams alt1; alt1.open = -11.0; alt1.ext = -1.2; alt1.gapFactorBase = 0.25; alt1.freeEnds = false;
    GapParams alt2; alt2.open = -15.0; alt2.ext = -1.5; alt2.gapFactorBase = 0.25; alt2.freeEnds = false;
    auto elapsedSec = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
    const double kTimeBudget = 150.0;
    std::vector<TreeNode> treeAvg = buildLinkageTree(dist, 0);
    std::vector<TreeNode> treeSingle = buildLinkageTree(dist, 1);
    std::vector<TreeNode> treeComplete = buildLinkageTree(dist, 2);
    std::vector<TreeNode> treeNJ = buildNJTree(dist);
    struct Cand { Alignment al; const std::vector<TreeNode>* tree; };
    std::vector<Cand> cands;
    cands.push_back({progressiveFromTree(treeAvg, seqs, defGp), &treeAvg});
    cands.push_back({progressiveFromTree(treeNJ, seqs, defGp), &treeNJ});
    cands.push_back({progressiveFromTree(treeSingle, seqs, defGp), &treeSingle});
    cands.push_back({progressiveFromTree(treeComplete, seqs, defGp), &treeComplete});
    cands.push_back({starAlignment(seqs, dist, defGp), &treeAvg});
    cands.push_back({progressiveFromTree(treeAvg, seqs, alt1), &treeAvg});
    cands.push_back({progressiveFromTree(treeAvg, seqs, alt2), &treeAvg});
    {
        std::string cons = consensusOf(cands[0].al);
        if (!cons.empty()) cands.push_back({alignToReference(cons, seqs, defGp), &treeAvg});
    }
    // For large inputs, keep only the first few candidates.
    long long workEst = (long long)n * maxLen * maxLen;
    size_t maxCands = (workEst > 200000000LL) ? 3 : (workEst > 50000000LL) ? 5 : cands.size();
    if (cands.size() > maxCands) cands.resize(maxCands);
    Alignment bestAl; int bestScore = -1000000000; bool haveBest = false;
    GapParams refineGp = defGp;
    for (auto& cand : cands) {
        if (haveBest && elapsedSec() > kTimeBudget) break;
        Alignment refined = refineAlignment(cand.al, *cand.tree, seqs, refineGp, kGapOpen, kGapExt, tStart, kTimeBudget, -1, -1);
        int sc = spScore(refined.rows, kGapOpen, kGapExt);
        if (!haveBest || sc > bestScore) { bestAl = refined; bestScore = sc; haveBest = true; }
    }
    return writeOut(bestAl) ? 0 : 1;
}
