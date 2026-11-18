#include "MobileElement.h"
#include "MobileElementConsensus.h"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <map>

namespace svaba {

namespace {

inline int baseCode(char c) {
  switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return -1;
  }
}

// period <= 6 over the whole k-mer (homopolymers, di-/tri-nucleotide repeats,
// SVA's hexamer VNTR): never indexed, never looked up
bool lowComplexity(std::string_view s) {
  const int k = static_cast<int>(s.size());
  for (int p = 1; p <= 6 && p < k; ++p) {
    bool periodic = true;
    for (int j = 0; j + p < k; ++j)
      if (s[j] != s[j + p]) { periodic = false; break; }
    if (periodic) return true;
  }
  return false;
}

// encode s[i..i+K) (forward) and its reverse complement; false if non-ACGT
bool encode(std::string_view s, size_t i, uint32_t& fwd, uint32_t& rc) {
  constexpr int K = MobileElementIndex::K;
  fwd = rc = 0;
  for (int j = 0; j < K; ++j) {
    const int b = baseCode(s[i + j]);
    if (b < 0) return false;
    fwd = (fwd << 2) | static_cast<uint32_t>(b);
    rc |= static_cast<uint32_t>(3 - b) << (2 * j);
  }
  return true;
}

}  // namespace

void MobileElementIndex::loadBuiltin() {
  names_.clear(); seqs_.clear(); index_.clear();
  for (const auto& e : kBuiltinMobileElements) add(e.name, e.seq);
}

bool MobileElementIndex::loadFasta(const std::string& path, std::string& msg) {
  std::ifstream in(path);
  if (!in) { msg = "cannot open " + path; return false; }
  names_.clear(); seqs_.clear(); index_.clear();
  std::string line, name, seq;
  auto flush = [&]() { if (!name.empty() && !seq.empty()) add(name, seq); };
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    if (line[0] == '>') {
      flush();
      name = line.substr(1, line.find_first_of(" \t") - 1);
      seq.clear();
    } else {
      seq += line;
    }
  }
  flush();
  if (names_.empty()) { msg = "no sequences in " + path; return false; }
  return true;
}

void MobileElementIndex::add(const std::string& name, const std::string& seq_in) {
  std::string seq(seq_in);
  for (auto& c : seq) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  const uint32_t e = static_cast<uint32_t>(names_.size());
  names_.push_back(name);
  seqs_.push_back(seq);
  if (seq.size() < static_cast<size_t>(K)) return;
  for (size_t i = 0; i + K <= seq.size() && i < (1u << 20); ++i) {
    uint32_t f, r;
    if (!encode(seq, i, f, r)) continue;
    if (lowComplexity(std::string_view(seq).substr(i, K))) continue;
    index_[f].push_back((e << 20) | static_cast<uint32_t>(i));
  }
}

std::string MobileElementIndex::family(int i) const {
  std::string n = names_[i];
  for (auto& c : n) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  if (n.rfind("L1", 0) == 0 || n.rfind("LINE", 0) == 0) return "L1";
  if (n.rfind("ALU", 0) == 0) return "ALU";
  if (n.rfind("SVA", 0) == 0) return "SVA";
  if (n.rfind("HERV", 0) == 0 || n.rfind("LTR", 0) == 0) return "HERV";
  return names_[i];
}

MEHit MobileElementIndex::query(std::string_view seq, int min_kmers, int min_span) const {
  MEHit best;
  if (index_.empty() || seq.size() < static_cast<size_t>(K)) return best;

  // seed hits: (element, strand, diagonal) per query position. Forward
  // diagonal = cpos - qpos; reverse (query = rc of element) = cpos + qpos.
  struct Seed { uint32_t elem; bool rev; int diag; int q; int c; };
  std::vector<Seed> seeds;
  for (size_t i = 0; i + K <= seq.size(); ++i) {
    uint32_t f, r;
    if (!encode(seq, i, f, r)) continue;
    if (lowComplexity(seq.substr(i, K))) continue;
    if (auto it = index_.find(f); it != index_.end())
      for (uint32_t v : it->second) {
        const int c = static_cast<int>(v & 0xFFFFF);
        seeds.push_back({v >> 20, false, c - static_cast<int>(i), static_cast<int>(i), c});
      }
    if (r != f)
      if (auto it = index_.find(r); it != index_.end())
        for (uint32_t v : it->second) {
          const int c = static_cast<int>(v & 0xFFFFF);
          seeds.push_back({v >> 20, true, c + static_cast<int>(i), static_cast<int>(i), c});
        }
  }
  if (seeds.empty()) return best;

  // vote in 16-bp diagonal bins; a chain may drift over neighbouring bins
  // (small indels), so score each bin together with its two neighbours
  constexpr int BIN = 16;
  auto binOf = [](int d) { return d >= 0 ? d / BIN : -((-d + BIN - 1) / BIN); };
  std::map<std::tuple<uint32_t, bool, int>, int> votes;
  for (const auto& s : seeds) ++votes[{s.elem, s.rev, binOf(s.diag)}];
  std::tuple<uint32_t, bool, int> top{};
  int top_n = -1;
  for (const auto& [key, n] : votes) {
    auto [e, rv, b] = key;
    int tot = n;
    if (auto it = votes.find({e, rv, b - 1}); it != votes.end()) tot += it->second;
    if (auto it = votes.find({e, rv, b + 1}); it != votes.end()) tot += it->second;
    if (tot > top_n) { top_n = tot; top = key; }   // std::map order => deterministic ties
  }
  auto [te, trev, tbin] = top;

  std::vector<char> qhit(seq.size(), 0);
  int qs = static_cast<int>(seq.size()), qe = -1, cs = 1 << 30, ce = -1;
  for (const auto& s : seeds) {
    if (s.elem != te || s.rev != trev) continue;
    const int b = binOf(s.diag);
    if (b < tbin - 1 || b > tbin + 1) continue;
    qhit[s.q] = 1;
    qs = std::min(qs, s.q); qe = std::max(qe, s.q + K);
    cs = std::min(cs, s.c); ce = std::max(ce, s.c + K);
  }
  const int nk = static_cast<int>(std::count(qhit.begin(), qhit.end(), 1));
  if (nk < min_kmers || qe - qs < min_span) return best;
  best.elem = static_cast<int>(te);
  best.rev = trev;
  best.q_start = qs; best.q_end = qe;
  best.c_start = cs; best.c_end = ce;
  best.nkmer = nk;
  return best;
}

int MobileElementIndex::polyARunAtEnd(std::string_view s, bool at_end, char* base) {
  if (s.empty()) return 0;
  const int n = static_cast<int>(s.size());
  auto at = [&](int k) { return static_cast<char>(std::toupper(static_cast<unsigned char>(s[at_end ? n - 1 - k : k]))); };
  int best = 0; char bb = 'A';
  for (char b : {'A', 'T'}) {
    int len = 0, mism = 0, last_good = 0;
    for (int k = 0; k < n; ++k) {
      if (at(k) == b) { last_good = k + 1; }
      else if (++mism > 1 + len / 10) break;
      len = k + 1;
    }
    if (last_good > best) { best = last_good; bb = b; }
  }
  if (base) *base = bb;
  return best;
}

}  // namespace svaba
