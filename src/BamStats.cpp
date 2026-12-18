#include "BamStats.h"

#include <cmath>
#include <cstdlib>
#include <map>

BamReadGroup::BamReadGroup(const std::string& name) : m_name(name)
{

  mapq = Histogram(0,100,1);
  nm = Histogram(0,100,1);
  isize = Histogram(-2,2000,10);
  clip = Histogram(0,100,5);
  phred = Histogram(0,100,1);
  len = Histogram(0,250,1);

}

std::ostream& operator<<(std::ostream& out, const BamStats& qc) {
  out << "ReadGroup\tReadCount\tSupplementary\tUnmapped\tMateUnmapped\tQCFailed\tDuplicate\tMappingQuality\tNM\tInsertSize\tClippedBases\tMeanPhredScore\tReadLength" << std::endl;

  // print in sorted order, so that the output is reproducible
  std::map<std::string, const BamReadGroup*> sorted;
  for (const auto& i : qc.m_group_map)
    sorted[i.first] = &i.second;
  for (const auto& i : sorted)
    out << *i.second << std::endl;
  return out;
}

std::ostream& operator<<(std::ostream& out, const BamReadGroup& qc) {
  std::string sep = "\t";
  out << qc.m_name << sep << qc.reads << sep <<
    qc.supp << sep <<
    qc.unmap << sep <<
    qc.mate_unmap << sep <<
    qc.qcfail << sep <<
    qc.duplicate << sep <<
    qc.mapq.toFileString() << sep <<
    qc.nm.toFileString() << sep <<
    qc.isize.toFileString() << sep <<
    qc.clip.toFileString() <<  sep <<
    qc.phred.toFileString() << sep <<
    qc.len.toFileString();
  return out;
}

void BamReadGroup::addRead(const SeqLib::BamRecord &r)
{

  ++reads;
  if (r.SupplementaryFlag())
    ++supp;
  if (r.QCFailFlag())
    ++qcfail;
  if (r.DuplicateFlag())
    ++duplicate;
  if (!r.MappedFlag())
    ++unmap;
  if (!r.MateMappedFlag())
    ++mate_unmap;

  // 255 means that the mapping quality is not available
  if (r.MapQuality() != 255)
    mapq.addElem(r.MapQuality());

  int32_t this_nm = 0;
  r.GetIntTag("NM", this_nm);
  nm.addElem(this_nm);

  // -2: not a mapped pair, -1: mates on different chromosomes
  int64_t isizer = -1;
  if (!r.PairMappedFlag())
    isizer = -2;
  else if (!r.Interchromosomal())
    isizer = std::llabs((int64_t)r.InsertSize());
  isize.addElem((int32_t)isizer);

  clip.addElem(r.NumClip());

  len.addElem(r.Length());

  // mean base quality. Reads stored without a sequence or without
  // base qualities (0xff in BAM) do not contribute.
  const bam1_t * b = r.raw();
  if (b && b->core.l_qseq > 0) {
    const uint8_t * q = bam_get_qual(b);
    if (q[0] != 0xff) {
      uint64_t s = 0;
      for (int32_t i = 0; i < b->core.l_qseq; ++i)
	s += q[i];
      phred.addElem((int32_t)(s / b->core.l_qseq));
    }
  }

}

void BamStats::addRead(const SeqLib::BamRecord &r)
{

  // get the read group
  std::string rg;
  if (!r.GetZTag("RG", rg) || rg.empty()) // try grabbing from QNAME
    rg = "QNAMED_" + r.ParseReadGroup();

  std::unordered_map<std::string, BamReadGroup>::iterator ff = m_group_map.find(rg);

  if (ff == m_group_map.end())
    ff = m_group_map.emplace(rg, BamReadGroup(rg)).first;

  ff->second.addRead(r);
}
