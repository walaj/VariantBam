#ifndef VBAM_COMMAND_LINE_REGION_H__
#define VBAM_COMMAND_LINE_REGION_H__

#include <climits>
#include <cstdint>
#include <stdexcept>
#include <string>

#include "SeqLib/ReadFilter.h"

/** A region (-g, -G, -l, -L) given on the command line, along
 * with the rule shortcuts (--min-mapq etc) that were given after it.
 */
struct CommandLineRegion {

  /** @param mf Region string / BED / VCF, or "WG" for whole genome
   * @param t One of the MINIRULES_* types, or < 0 for the implicit whole-genome region
   */
  CommandLineRegion(const std::string& mf, int t) : f(mf), type(t) {}

  std::string f; // file or region string
  int type; // mate linked, excluder, etc
  int pad = 0;
  uint32_t i_flag = 0; // inclusive flags (read must have all of these bits)
  uint32_t e_flag = 0; // exclusive flags (read must have none of these bits)

  int len = 0;
  int mapq = 0;
  int nbases = INT_MAX;
  int clip = 0;
  int ins = 0;
  int del = 0;
  std::string rg;
  std::string motif;

  /** True if no rule was attached to this region, so it accepts all reads */
  bool all() const {
    return !len && !mapq && nbases == INT_MAX && !clip && !ins && !del &&
      rg.empty() && motif.empty() && !i_flag && !e_flag;
  }

  /** True if this is the whole-genome region made implicitly when rules are given before any region */
  bool implicit() const { return type < 0; }

};

inline SeqLib::Filter::ReadFilter BuildReadFilterFromCommandLineRegion(const CommandLineRegion& c, const SeqLib::BamHeader& hdr) {

  SeqLib::Filter::ReadFilter r;

  // an empty region is whole genome
  if (!c.implicit() && c.f != "WG") {
    // set the genomic region this rule applies to
    SeqLib::GRC regr(c.f, hdr);
    if (!regr.size())
      throw std::invalid_argument("No regions could be read from: " + c.f);
    regr.Pad(c.pad);
    r.setRegions(regr);
  }

  // add the abstract rule
  SeqLib::Filter::AbstractRule ar;

  // -f: all of these bits must be set. -F: none of these bits may be set
  // (same meaning as samtools view -f / -F)
  if (c.i_flag)
    ar.fr.setAllOnFlag(c.i_flag);
  if (c.e_flag)
    ar.fr.setAnyOffFlag(c.e_flag);

  // set the other fields
  if (c.len)
    ar.len = SeqLib::Filter::Range(c.len, INT_MAX, false);
  if (c.nbases != INT_MAX)
    ar.nbases = SeqLib::Filter::Range(0, c.nbases, false);
  if (c.mapq)
    ar.mapq = SeqLib::Filter::Range(c.mapq, INT_MAX, false);
  if (c.clip)
    ar.clip = SeqLib::Filter::Range(c.clip, INT_MAX, false);
  if (c.del)
    ar.del = SeqLib::Filter::Range(c.del, INT_MAX, false);
  if (c.ins)
    ar.ins = SeqLib::Filter::Range(c.ins, INT_MAX, false);

  // add a motif rule
  if (!c.motif.empty())
    ar.addMotifRule(c.motif, false);

  // add read group rule
  ar.SetReadGroup(c.rg);

  r.AddRule(ar);

  // set the properties of the region
  switch(c.type) {
  case MINIRULES_MATE_LINKED:
    r.SetMateLinked(true);
    r.SetExcluder(false);
    break;
  case MINIRULES_MATE_LINKED_EXCLUDE:
    r.SetMateLinked(true);
    r.SetExcluder(true);
    break;
  case MINIRULES_REGION:
    r.SetMateLinked(false);
    r.SetExcluder(false);
    break;
  case MINIRULES_REGION_EXCLUDE:
    r.SetMateLinked(false);
    r.SetExcluder(true);
    break;
  default: // implicit whole-genome includer
    break;
  }

  return r;
}

#endif
