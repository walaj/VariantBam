#include "VariantBamWalker.h"

#include <algorithm>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "htslib/khash.h"

// regions narrower than this are widened by this much on each side
static const int MIN_REGION_WIDTH = 1000;

void VariantBamWalker::SetRegions(const SeqLib::GRC& regions) {

  m_regions.clear();

  for (size_t i = 0; i < regions.size(); ++i) {
    SeqLib::GenomicRegion g = regions[i];
    if (g.chr >= 0) { // chr < 0 is the unmapped reads, which have no coordinates
      // check that regions are sufficient size
      if (g.Width() < MIN_REGION_WIDTH)
	g.Pad(MIN_REGION_WIDTH);
      if (g.pos1 < 0)
	g.pos1 = 0;
    }
    m_regions.push_back(g);
  }

  // sort, with the unmapped reads last (as in a sorted BAM)
  std::sort(m_regions.begin(), m_regions.end(),
	    [](const SeqLib::GenomicRegion& a, const SeqLib::GenomicRegion& b) {
	      if ((a.chr < 0) != (b.chr < 0))
		return b.chr < 0;
	      if (a.chr != b.chr)
		return a.chr < b.chr;
	      if (a.pos1 != b.pos1)
		return a.pos1 < b.pos1;
	      return a.pos2 < b.pos2;
	    });

  // merge overlapping regions, so that reads are not retrieved twice
  std::vector<SeqLib::GenomicRegion> merged;
  for (const auto& g : m_regions) {
    if (!merged.empty() && merged.back().chr == g.chr &&
	(g.chr < 0 || g.pos1 <= merged.back().pos2))
      merged.back().pos2 = std::max(merged.back().pos2, g.pos2);
    else
      merged.push_back(g);
  }
  m_regions.swap(merged);

}

std::string VariantBamWalker::PrintRegions() const {
  std::ostringstream ss;
  if (m_regions.empty())
    ss << " - Walking whole file -";
  else if (m_regions.size() < 20) {
    for (const auto& g : m_regions)
      ss << " " << g << "\n";
  } else {
    int64_t width = 0;
    for (const auto& g : m_regions)
      width += g.Width();
    ss << " " << m_regions.size() << " regions covering " << SeqLib::AddCommas(width) << " bp";
  }
  return ss.str();
}

bool VariantBamWalker::writeVariantBam() {

  bool use_cov_a = true;
  int32_t buffer_size = 10000;
  std::vector<Buffered> buffer;

  // coverage-based rules need a sorted BAM. Check the header.
  if (max_cov != 0) {
    const std::string hh = Header().AsString();
    if (hh.find("SO:coord") == std::string::npos) {
      std::cerr << "ERROR: BAM file does not appear to be sorted (no SO:coordinate found in header)." << std::endl;
      std::cerr << "       Sorted BAMs are required for coverage-based rules (max/min coverage)." << std::endl;
      return false;
    }
  }

  if (m_regions.empty()) {

    while (std::optional<SeqLib::BamRecord> rec = m_reader.Next()) {
      processRead(*rec, buffer, use_cov_a, buffer_size);
    }

  } else {

    for (size_t i = 0; i < m_regions.size(); ++i) {

      const SeqLib::GenomicRegion& g = m_regions[i];
      if (!m_reader.SetRegion(g)) {
	std::cerr << "ERROR: could not jump to region " << g
		  << ". Region queries need a coordinate-sorted and indexed BAM/CRAM." << std::endl;
	return false;
      }

      // A read that reaches back into the previous region on this
      // chromosome was already retrieved with that region.
      const bool check_prev = i > 0 && g.chr >= 0 && m_regions[i-1].chr == g.chr;
      const int32_t prev_end = check_prev ? m_regions[i-1].pos2 : 0;

      while (std::optional<SeqLib::BamRecord> rec = m_reader.Next()) {
	if (check_prev && rec->Position() < prev_end)
	  continue;
	processRead(*rec, buffer, use_cov_a, buffer_size);
      }
    }

  }

  // clear last buffer
  if (buffer.size()) {
    subSampleWrite(buffer, use_cov_a ? cov_a : cov_b);
    buffer.clear();
  }
  cov_a.clear();
  cov_b.clear();

  if (!rc_main.total) {
    std::cerr << "NO READS RETRIEVED FROM THESE REGIONS" << std::endl;
    return true;
  }

  if (m_verbose)
    printMessage(m_last_chr, m_last_pos);

  return true;
}

void VariantBamWalker::processRead(SeqLib::BamRecord& r, std::vector<Buffered>& buffer, bool& use_cov_a, int32_t& buffer_size) {

  // trim low-quality bases off both ends of the read. The trimmed sequence
  // is used by the length / clip / motif rules and stored in the GV tag
  std::string trimmed;
  bool has_trimmed = false;
  if (phred > 0) {
    int32_t s = 0, e = -1;
    r.QualityTrimmedSequence(phred, s, e);
    const int32_t len = r.Length();
    if (e == -1 && len > 0 && s >= len) {
      has_trimmed = true; // not a single base passes, so trimmed to nothing
    } else if (e > s && (e - s) < len) {
      trimmed = r.Sequence().substr(s, e - s);
      has_trimmed = true;
      r.AddZTag("GV", trimmed);
    }
  }

  const bool rule = m_mr.isValid(r, has_trimmed ? &trimmed : nullptr);

  const int32_t chr = r.ChrID();
  const int32_t pos = r.Position();
  m_last_chr = chr;
  m_last_pos = pos;

  // Prepare for case of long reads: the buffer has to span several read
  // lengths, so that the coverage tallies hold every read that reaches into it.
  // Go by the span on the reference too, since a read can be stored without
  // its sequence (secondary alignments) or skip a stretch of reference (spliced reads).
  const int64_t span = std::max((int64_t)r.Length(), (int64_t)r.PositionEnd() - pos);
  buffer_size = std::max((int32_t)std::min(span * 5, (int64_t)INT32_MAX), buffer_size);


  if (m_collect_stats)
    m_stats.addRead(r);

  ++rc_main.total;

  if (!m_writer.IsOpen()) { // we are not outputting anything

    if (rule)
      ++rc_main.keep;

  } else if (max_cov == 0) { // no coverage rules, so can write right away

    if (rule)
      write_record(r, has_trimmed ? &trimmed : nullptr);
    else if (m_mark_qc_fail) // fails, but we should mark it and write
      write_failed(r, has_trimmed ? &trimmed : nullptr);

  } else {

    // coverage is tallied from all of the reads, also those that fail the filters
    cov_a.addRead(r, 0, false);
    cov_b.addRead(r, 0, false);

    if (rule || m_mark_qc_fail) {

      // error if BAM not sorted
      if (buffer.size() && buffer.back().r.ChrID() == chr && pos < buffer.back().r.Position()) {
	std::ostringstream ss;
	ss << "BAM file is not sorted.\n"
	   << " ------ Found read:  " << buffer.back().r << "\n"
	   << " ------ before read: " << r << "\n"
	   << " ------ BAM must be sorted if using the -m flag for max coverage.";
	throw std::runtime_error(ss.str());
      }

      buffer.push_back(Buffered{std::move(r), rule, std::move(trimmed), has_trimmed});

      // The coverage around the buffered reads is known once the reads are well past them.
      // Pass back and forth between cov_a and cov_b, so that one of the two
      // always holds the coverage from before the start of the buffer.
      const SeqLib::BamRecord& first = buffer.front().r;
      if ((int64_t)pos - first.Position() > buffer_size || chr != first.ChrID()) {
	subSampleWrite(buffer, use_cov_a ? cov_a : cov_b);
	(use_cov_a ? cov_a : cov_b).clear();
	use_cov_a = !use_cov_a;
	buffer.clear();
      }
    }
  }

  if (rc_main.total % 1000000 == 0 && m_verbose)
    printMessage(chr, pos);

}

void VariantBamWalker::subSampleWrite(std::vector<Buffered>& buff, const STCoverage& cov) {

  for (auto& b : buff)
    {
      SeqLib::BamRecord& r = b.r;
      const std::string * trimmed = b.has_trimmed ? &b.trimmed : nullptr;

      // failed the read filters, and is only here to be marked
      if (!b.pass) {
	write_failed(r, trimmed);
	continue;
      }

      const double this_cov = std::max(cov.getCoverageAtPosition(r.ChrID(), r.Position()),
				       cov.getCoverageAtPosition(r.ChrID(), r.PositionEnd()));

      // this read should be randomly sampled, cov is too high
      if (max_cov > 0 && this_cov > max_cov)
	{
	  // if cov->inf, sample_rate -> 0. if cov -> max_cov, sample_rate -> 1
	  const double sample_rate = 1 - (this_cov - max_cov) / this_cov;

	  // Decide on a hash of the read name, so that mates get the same fate
	  uint32_t k = __ac_Wang_hash(__ac_X31_hash_string(r.Qname().c_str()) ^ m_seed);
	  if ((double)(k&0xffffff) / 0x1000000 <= sample_rate) // passed the random filter
	    write_record(r, trimmed);
	  else if (m_mark_qc_fail)
	    write_failed(r, trimmed);
	}
      // only take if reaches minimum coverage (e.g. max_cov = -10 for a minimum of 10)
      else if (max_cov < 0 && this_cov < -max_cov) {
	if (m_mark_qc_fail)
	  write_failed(r, trimmed);
      } else {
        write_record(r, trimmed);
      }

    }

}

void VariantBamWalker::printMessage(int32_t chr, int32_t pos) const
{

  std::string chrname;
  if (chr < 0)
    chrname = "Unmapped";
  else {
    try {
      chrname = Header().IDtoName(chr);
    } catch(...) {
      chrname = "CHR_NAME_FAIL";
    }
  }

  const std::string posstring = SeqLib::AddCommas<int32_t>(std::max(pos, 0));

  std::ostringstream ss;
  ss << "Read " << std::setw(11) << rc_main.totalString()
     << " at " << std::setw(2) << chrname << ":" << std::left << std::setw(11) << posstring << std::right
     << ". Kept " << std::setw(10) << rc_main.keepString()
     << " (" << std::setw(2) << rc_main.percent() << "%) -- ";
  std::cerr << ss.str() << std::endl;
}

void VariantBamWalker::write_failed(SeqLib::BamRecord& r, const std::string* trimmed) {
  r.SetQCFail(true);
  write_record(r, trimmed);
  --rc_main.keep; // written, but not kept
}

void VariantBamWalker::write_record(SeqLib::BamRecord& r, const std::string* trimmed) {

  // replace the sequence with the quality trimmed sequence, and drop the base qualities
  if (m_write_trimmed) {
    r.SetSequence((trimmed && !trimmed->empty()) ? *trimmed : r.Sequence());
    r.SetQualities(std::string(), 0);
  }

  // strip tags
  if (m_strip_all_tags)
    r.RemoveAllTags();
  else if (m_tags_to_strip.size()) {
    for (const auto& i : m_tags_to_strip)
      r.RemoveTag(i.c_str());
  }

  // write it
  if (!m_writer.WriteRecord(r))
    throw std::runtime_error("Failed to write a read to the output (disk full or closed pipe?)");

  ++rc_main.keep;
}
