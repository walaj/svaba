#pragma once

// Mobile-element (L1 / Alu / SVA) recognition for svaba's MEI handling.
//
// A small k-mer index over a handful of consensus sequences (built in, see
// MobileElementConsensus.h, or --me-fasta). query() finds the best colinear
// chain of shared k-mers between a contig segment and one element, on either
// strand, tolerant of the few-percent divergence of real insertions from the
// consensus (k = 13: ~77% of 13-mers survive 2% substitutions). Low-complexity
// k-mers (period <= 6, e.g. poly-A or SVA's CCCTCT hexamer VNTR) are never
// indexed or looked up, so a poly-A tail or a microsatellite can't make a
// hit on its own. Built once at startup; read-only and thread-safe after.

#include <cstdint>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace svaba {

struct MEHit {
  int elem = -1;       // element index, -1 = no hit
  bool rev = false;    // the segment matches the element's reverse complement
  int q_start = 0;     // [q_start, q_end) on the query segment
  int q_end = 0;
  int c_start = 0;     // [c_start, c_end) on the element consensus (0-based)
  int c_end = 0;
  int nkmer = 0;       // distinct query positions in the chain
  bool ok() const { return elem >= 0; }
};

class MobileElementIndex {
 public:
  static constexpr int K = 13;

  // load the compiled-in consensus set (L1HS, AluY, SVA_F)
  void loadBuiltin();
  // load a FASTA (replaces anything loaded); false + msg on error
  bool loadFasta(const std::string& path, std::string& msg);
  // add one element (sense strand)
  void add(const std::string& name, const std::string& seq);

  size_t size() const { return names_.size(); }
  const std::string& name(int i) const { return names_[i]; }
  int length(int i) const { return static_cast<int>(seqs_[i].size()); }
  // coarse family from the name: L1 / ALU / SVA / HERV, else the name itself
  std::string family(int i) const;

  // Best colinear k-mer chain between `seq` and any element. Returns an empty
  // hit unless it has >= min_kmers k-mers spanning >= min_span query bases.
  MEHit query(std::string_view seq, int min_kmers = 6, int min_span = 30) const;

  // length of the A (or T) run at the start / end of `s`, allowing one
  // non-A/T base per 10 (sequencing error / imperfect tail)
  static int polyARunAtEnd(std::string_view s, bool at_end, char* base = nullptr);

 private:
  std::vector<std::string> names_;
  std::vector<std::string> seqs_;
  // k-mer code -> packed (element << 20 | position) on the sense strand
  std::unordered_map<uint32_t, std::vector<uint32_t>> index_;
};

}  // namespace svaba
