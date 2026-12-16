#include "STCoverage.h"

#include <algorithm>

void STCoverage::clear() {
  m_map.clear();
}

void STCoverage::addRead(const SeqLib::BamRecord &r, int buff, bool full_length) {

  if (r.ChrID() < 0)
    return;

  int32_t p = -1;
  int32_t e = -1;

  if (full_length) {
    SeqLib::Cigar c = r.GetCigar();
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
  else {
    p = r.Position() + buff;
    e = r.PositionEnd() - buff;
  }

  if (p < 0 || e < p)
    return;

  // the read covers [p, e], with e inclusive
  const int chr = r.ChrID();
  while (p <= e) {
    Block& blk = m_map[key(chr, p)]; // zero-filled when first created
    const int32_t block_end = (p | (BLOCK_SIZE - 1)); // last position in this block
    const int32_t stop = std::min(e, block_end);
    for (int32_t i = (p & (BLOCK_SIZE - 1)), n = (stop & (BLOCK_SIZE - 1)); i <= n; ++i)
      ++blk[i];
    if (stop == e)
      break;
    p = stop + 1;
  }

}

int STCoverage::getCoverageAtPosition(int chr, int pos) const {

  if (chr < 0 || pos < 0)
    return 0;

  std::unordered_map<uint64_t, Block>::const_iterator ff = m_map.find(key(chr, pos));
  if (ff == m_map.end())
    return 0;

  return ff->second[pos & (BLOCK_SIZE - 1)];

}
