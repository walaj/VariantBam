#ifndef VBAM_ST_COVERAGE_H__
#define VBAM_ST_COVERAGE_H__

#include <array>
#include <cstdint>
#include <unordered_map>

#include "SeqLib/BamRecord.h"

/** Base-pair coverage over the stretch of genome that is currently being processed.
 *
 * Coverage is stored in fixed-size blocks of consecutive positions that are
 * allocated on first use, so adding a read and querying a position are
 * (nearly) plain array accesses, while regions without reads cost nothing.
 * The object is meant to be cleared regularly (see VariantBamWalker), so
 * that it only ever holds a window of the genome.
 */
class STCoverage {

 public:

  /** Make an empty coverage */
  STCoverage() {}

  /** Clear the coverage */
  void clear();

  /** Add a read to this coverage track
   * @param r Read to add. Unmapped reads without a position are ignored.
   * @param buff Number of bases to trim off both ends of the alignment before adding
   * @param full_length Extend the alignment by its soft-clips
   */
  void addRead(const SeqLib::BamRecord &r, int buff, bool full_length);

  /** Return the coverage count at a position (0 if never covered) */
  int getCoverageAtPosition(int chr, int pos) const;

 private:

  static const int BLOCK_BITS = 12;
  static const int32_t BLOCK_SIZE = 1 << BLOCK_BITS;

  typedef std::array<int32_t, BLOCK_SIZE> Block;

  static uint64_t key(int chr, int32_t pos) {
    return ((uint64_t)(uint32_t)chr << 32) | (uint32_t)(pos >> BLOCK_BITS);
  }

  std::unordered_map<uint64_t, Block> m_map; // (chromosome id, block number) -> counts

};

#endif
