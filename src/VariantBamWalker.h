#ifndef VARIANT_VARIANT_BAM_WALKER_H__
#define VARIANT_VARIANT_BAM_WALKER_H__

#include <string>
#include <vector>

#include "SeqLib/BamReader.h"
#include "SeqLib/BamWriter.h"
#include "SeqLib/ReadFilter.h"
#include "SeqLib/GenomicRegionCollection.h"
#include "BamStats.h"
#include "STCoverage.h"

/** Reads a BAM/SAM/CRAM (all of it, or a set of regions), applies the
 * read filters and optional coverage-based subsampling, and writes the
 * surviving reads.
 */
class VariantBamWalker
{
 public:

  VariantBamWalker() {}

  /** Open the input file. Returns false if it cannot be opened */
  bool Open(const std::string& path) { return m_reader.Open(path); }

  /** Header of the input file */
  const SeqLib::BamHeader& Header() const { return m_reader.Header(); }

  /** Use additional threads for decompressing the input */
  void SetThreads(int n) { m_reader.SetThreads(n); }

  /** Provide the reference genome for decoding CRAM input */
  void SetCramReference(const std::string& ref) { m_reader.SetCramReference(ref); }

  /** Limit the run to these regions (needs an indexed input).
   * Overlapping regions are merged, so that each read is seen once.
   */
  void SetRegions(const SeqLib::GRC& regions);

  /** Print the regions that will be processed */
  std::string PrintRegions() const;

  /** Run through the reads, filter and write. Returns false on error */
  bool writeVariantBam();

  /** Print a progress message */
  void printMessage(int32_t chr, int32_t pos) const;

  BamStats m_stats;

  bool m_collect_stats = false; // collect the per read-group QC stats?
  bool m_write_trimmed = false; // output the phred trimmed instead of orig sequence
  bool m_mark_qc_fail = false; // set as QC failed instead of deleting

  int m_seed = 0;

  int max_cov = 0; // > 0 subsample to this max coverage. < 0 drop reads below this min coverage

  int phred = -1; // minimum base quality for quality trimming (off if <= 0)

  VBReadCount rc_main;

  bool m_verbose = false;

  SeqLib::Filter::ReadFilterCollection m_mr;

  SeqLib::BamWriter m_writer;

  bool m_strip_all_tags = false;

  std::vector<std::string> m_tags_to_strip;

 private:

  // a read waiting for the coverage around it to be known
  struct Buffered {
    SeqLib::BamRecord r;
    bool pass; // did the read pass the read filters?
    std::string trimmed; // quality trimmed sequence (only if has_trimmed)
    bool has_trimmed;
  };

  SeqLib::BamReader m_reader;

  std::vector<SeqLib::GenomicRegion> m_regions; // sorted, non-overlapping. Empty is whole file

  STCoverage cov_a;
  STCoverage cov_b;

  int32_t m_last_chr = -1; // where the last read was
  int32_t m_last_pos = -1;

  void processRead(SeqLib::BamRecord& r, std::vector<Buffered>& buffer, bool& use_cov_a, int32_t& buffer_size);

  void subSampleWrite(std::vector<Buffered>& buff, const STCoverage& cov);

  void write_record(SeqLib::BamRecord& r, const std::string* trimmed);

  void write_failed(SeqLib::BamRecord& r, const std::string* trimmed);

};
#endif
