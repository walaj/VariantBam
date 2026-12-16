#ifndef VBAM_BAMSTATS_H__
#define VBAM_BAMSTATS_H__

#include <unordered_map>
#include <cstdint>
#include <iostream>
#include <string>

#include "Histogram.h"
#include "SeqLib/BamRecord.h"

/** Counter of reads seen / kept, to report progress */
struct VBReadCount {

  uint64_t keep = 0;
  uint64_t total = 0;

  /** Return the percent of total reads kept */
  int percent() const {
    return total ? static_cast<int>(100.0 * keep / total) : 0;
  }

  /** Return the total reads visited as a comma-formatted string */
  std::string totalString() const {
    return SeqLib::AddCommas<uint64_t>(total);
  }

  /** Return the kept reads as a comma-formatted string */
  std::string keepString() const {
    return SeqLib::AddCommas<uint64_t>(keep);
  }

};

/** Store information pertaining to a given read group
 *
 * Collects number of: reads, supplementary reads, unmapped reads, qcfail reads, duplicate reads.
 * Also keeps Histogram objects of: mapq, nm, isize, clip, mean phred score, length
 */
class BamReadGroup {

  friend class BamStats;

 public:

  /** Construct an empty BamReadGroup */
  BamReadGroup() {}

  /** Construct an empty BamReadGroup for the specified read group
   * @param name Name of the read group
   */
  BamReadGroup(const std::string& name);

  /** Display basic information about this read group */
  friend std::ostream& operator<<(std::ostream& out, const BamReadGroup& rg);

  /** Add a BamRecord to this read group */
  void addRead(const SeqLib::BamRecord &r);

 private:

  uint64_t reads = 0;
  uint64_t supp = 0;
  uint64_t unmap = 0;
  uint64_t qcfail = 0;
  uint64_t duplicate = 0;
  uint64_t mate_unmap = 0;

  Histogram mapq;
  Histogram nm;
  Histogram isize;
  Histogram clip;
  Histogram phred;
  Histogram len;

  std::string m_name;

};

/** Class to store statistics on a BAM file.
 *
 * BamStats stores a map of BamReadGroup objects. Bam statistics
 * are collected on a read-group basis. See BamReadGroup for
 * description of relevant BAM statistics.
 */
class BamStats
{

 public:

  /** Loop through the BamReadGroup objects and print them */
  friend std::ostream& operator<<(std::ostream& out, const BamStats& qc);

  /** Add a read by finding which read group it belongs to and calling the
   * addRead function for that BamReadGroup.
   */
  void addRead(const SeqLib::BamRecord &r);

  std::unordered_map<std::string, BamReadGroup> m_group_map;

};

#endif
