#include "STCoverage.h"
#include "SeqLib/SeqLibCommon.h"
#include "SeqLib/BamRecord.h"
#include <stdexcept>
#include <algorithm>

using SeqLib::BamRecord;
using SeqLib::GenomicRegion;
using SeqLib::Cigar;

  void STCoverage::clear() {
    m_map.clear();
  }
  
void STCoverage::addRead(const BamRecord &r, int buff) { //, bool full_length) {
    
    int p = -1; 
    int e = -1;

    // old code to also cover soft clips, not needed
    /*    if (full_length) {
	  Cigar c = r.GetCigar();
	  // get beginning
	  if (c.size() && c[0].RawType() == BAM_CSOFT_CLIP)
	  p = std::max((int32_t)0, r.Position() - (int32_t)c[0].Length()); // get prefixing S
	  else
	  p = r.Position();
	  // get end
	  if (c.size() && c.back().RawType() == BAM_CSOFT_CLIP)
	  e = r.PositionEnd() + c.back().Length();
	  else
	  e = r.PositionEnd();
	  }
	  else { */
    p = r.Position() + buff;
    e = r.PositionEnd() - buff;
    //    }
    
    if (p < 0 || e < 0)
      return;
    
    assert(e - p < 1e6); // limit on read length
    assert(r.ChrID() >= 0);
    
    const int32_t chr = r.ChrID();
    while (p <= e) {
      // operator[] zero-fills a new block
      Block& blk = m_map[blockKey(chr, p)];
      const int32_t block_end = (p | (kBlockSize - 1)); // last position in this block
      const int32_t stop = std::min<int32_t>(e, block_end);
      uint32_t* c = blk.data() + (p & (kBlockSize - 1));
      for (int32_t n = stop - p + 1; n > 0; --n)
	++*c++;
      p = stop + 1;
    }
    
  }

uint32_t STCoverage::getCoverageAtPosition(int chr, int pos) const {

  if (pos < 0) // never stored
    return 0;

  auto it = m_map.find(blockKey(chr, pos));
  if (it == m_map.end())
    return 0;

  return it->second[pos & (kBlockSize - 1)];
  
}
