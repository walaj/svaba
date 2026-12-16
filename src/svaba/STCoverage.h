#pragma once

#include <array>
#include <memory>
#include <unordered_map>
#include <vector>
#include <cstdint>
#include <vector>
#include <cassert> 
#include <iostream>
#include <memory>

#include "htslib/hts.h"
#include "htslib/sam.h"
#include "htslib/bgzf.h"
#include "htslib/kstring.h"

#include "SeqLib/GenomicRegion.h"
#include "SeqLib/GenomicRegionCollection.h"

namespace SeqLib {
  class BamRecord;
}

/** Hold base-pair coverage across the regions a walker has read.
 *
 * Stored as dense 4096-bp blocks keyed by (chr, pos >> 12): adding a read is
 * one hash lookup per block it touches (1-2) and then plain array increments.
 * (Until 2.8.0 this was a hash map with one entry per covered base, i.e. two
 * hash lookups per base of every read.) Counts are identical.
 */
class STCoverage {
  
private:

  static constexpr int kBlockShift = 12;
  static constexpr int32_t kBlockSize = 1 << kBlockShift;
  typedef std::array<uint32_t, kBlockSize> Block;

  static uint64_t blockKey(int32_t chr, int32_t pos) {
    return (static_cast<uint64_t>(static_cast<uint32_t>(chr)) << 32) |
      static_cast<uint32_t>(pos >> kBlockShift);
  }

  std::unordered_map<uint64_t, Block> m_map; // [(chr, block)] -> per-base counts

 public:

  STCoverage() = default;
  
  /** Clear the coverage map */
  void clear();
      
  /** Add a read to this coverage track 
   * @param reserve_size Upper bound estimate for size of map. Not a hard
   *   cutoff but improves performance if total number of positions is less than this, 
   *   as it will not rehash. */
  void addRead(const SeqLib::BamRecord &r, int buff); //, bool full_length);

  /** Print the entire data */
  friend std::ostream& operator<<(std::ostream &out, const STCoverage &c);

  /** Return the coverage count at a position */
  uint32_t getCoverageAtPosition(int chr, int pos) const;
  
};

