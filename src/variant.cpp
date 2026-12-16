/**
Copyright 2016 Jeremiah A. Wala (jwala@broadinstitute.org)

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
*/

#include <string>
#include <getopt.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include "SeqLib/SeqLibUtils.h"
#include "SeqLib/GenomicRegionCollection.h"
#include "SeqLib/GenomicRegion.h"
#include "SeqLib/SeqLibCommon.h"

#include "VariantBamWalker.h"
#include "CommandLineRegion.h"

#ifndef VARIANTBAM_VERSION
#define VARIANTBAM_VERSION "unknown"
#endif

using SeqLib::GenomicRegion;
using SeqLib::GRC;

static const char *VARIANT_BAM_USAGE_MESSAGE =
"Usage: variant <input.bam> [OPTIONS] \n\n"
"  Description: Filter a BAM/SAM/CRAM/STDIN according to hierarchical rules\n"
"\n"
" General options\n"
"  -h, --help                           Display this help and exit\n"
"      --version                        Display the version and exit\n"
"  -v, --verbose                        Verbose output\n"
"  -t, --num-threads                    Add additional threads from pool for reading/writing. Per htslib, -t 1 adds one additional thread to main. [0]\n"
"  -x, --no-output                      Don't output reads (used for profiling with -q)\n"
"  -i, --input                          Input file (alternative to giving it as the first argument). - for stdin\n"
"  -r, --rules                          JSON script for the rules (a file, or the JSON itself).\n"
"  -k, --proc-regions-file              Samtools-style region string (e.g. 1:1,000-2,000) or BED/VCF of regions to process. Needs an indexed BAM/CRAM. -k UN iterates over unmapped-unmapped reads\n"
"  -Q, --mark-as-qc-fail                Flag reads that don't pass VariantBam with the failed QC flag, rather than deleting the read.\n"
" Output options\n"
"  -o, --output                         Output file to write to (BAM/SAM/CRAM) file instead of stdout\n"
"  -C, --cram                           Output file should be in CRAM format (needs -T)\n"
"  -b, --bam                            Output should be in binary BAM format\n"
"  -T, --reference                      Path to reference. Required for reading/writing CRAM\n"
"  -s, --strip-tags                     Remove the specified tags, separated by commas. eg. -s RG,MD\n"
"  -S, --strip-all-tags                 Remove all alignment tags\n"
"  -Z, --write-trimmed                  Output the base-quality trimmed sequence rather than the original sequence. Also removes quality scores\n"
" Filtering options\n"
"  -q, --qc-file                        Output a qc file that contains information about BAM\n"
"  -m, --max-coverage                   Subsample reads so that the output has roughly this coverage at most. BAM must be sorted. Negative values enforce a minimum coverage\n"
"  -p, --min-phred                      Set the minimum base quality score considered to be high-quality\n"
" Region specifiers\n"
"  -g, --region                         Regions (e.g. myvcf.vcf or WG for whole genome) or newline seperated subsequence file.\n"
"  -G, --exclude-region                 Same as -g, but for region where satisfying a rule EXCLUDES this read.\n"
"  -l, --linked-region                  Same as -g, but turns on mate-linking\n"
"  -L, --linked-exclude-region          Same as -l, but for mate-linked region where satisfying this rule EXCLUDES this read.\n"
"  -P, --region-pad                     Apply a padding to each region supplied with the region flags (specify after region flag)\n"
" Command line rules shortcuts (to be used without supplying a -r script)\n"
"      --min-clip                       Minimum number of quality clipped bases\n"
"      --max-nbases                     Maximum number of N bases\n"
"      --min-mapq                       Minimum mapping quality\n"
"      --min-del                        Minimum number of deleted bases\n"
"      --min-ins                        Minimum number of inserted bases\n"
"      --min-length                     Minimum read length (after base-quality trimming)\n"
"      --motif                          Motif file\n"
"  -R, --read-group                     Limit to just a single read group\n"
"  -f, --include-aln-flag               Flags to include (like samtools -f)\n"
"  -F, --exclude-aln-flag               Flags to exclude (like samtools -F)\n"
"\n"
" Rule shortcuts apply to the region flag (-g, -G, -l, -L) that precedes them, or to the whole genome if none does.\n"
"\n";

static std::vector<CommandLineRegion> command_line_regions;

// rule shortcuts given before any region flag apply to the whole genome
static CommandLineRegion& current_region() {
  if (command_line_regions.empty())
    command_line_regions.push_back(CommandLineRegion("WG", -1));
  return command_line_regions.back();
}

namespace opt {

  static int phred = -1;
  static std::string bam;
  static std::string out;
  static int max_cov = 0;
  static bool verbose = false;
  static std::string rules;
  static std::string proc_regions;
  static bool cram = false;
  static std::string reference;
  static bool strip_all_tags = false;
  static std::string tag_list;
  static bool noop = false;
  static std::string bam_qcfile;
  static bool bam_output = false;
  static bool write_trimmed = false; // write the quality trimmed read?
  static int nthreads = 0;
  static bool mark_as_qcfail = false; // mark failed reads with QC fail flag, instead of deleting
}

enum {
  OPT_HELP = 1000,
  OPT_VERSION,
  OPT_LENGTH,
  OPT_MAPQ,
  OPT_NBASES,
  OPT_CLIP,
  OPT_MOTIF,
  OPT_INS,
  OPT_DEL
};

static const char* shortopts = "hvbxi:o:r:k:g:Cf:s:ST:l:q:m:L:G:P:F:R:p:QZt:";
static const struct option longopts[] = {
  { "help",                       no_argument, NULL, 'h' },
  { "version",                    no_argument, NULL, OPT_VERSION },
  { "bam",                        no_argument, NULL, 'b' },
  { "linked-region",              required_argument, NULL, 'l' },
  { "num-threads",                required_argument, NULL, 't' },
  { "write-trimmed",              no_argument, NULL, 'Z'} ,
  { "mark-as-qc-fail",            no_argument, NULL, 'Q'} ,
  { "min-length",                 required_argument, NULL, OPT_LENGTH },
  { "motif",                      required_argument, NULL, OPT_MOTIF },
  { "min-ins",                    required_argument, NULL, OPT_INS},
  { "min-del",                    required_argument, NULL, OPT_DEL },
  { "min-phred",                  required_argument, NULL, 'p' },
  { "min-mapq",                   required_argument, NULL, OPT_MAPQ },
  { "min-clip",                   required_argument, NULL, OPT_CLIP },
  { "max-nbases",                 required_argument, NULL, OPT_NBASES },
  { "read-group",                 required_argument, NULL, 'R' },
  { "include-aln-flag",           required_argument, NULL, 'f' },
  { "exclude-aln-flag",           required_argument, NULL, 'F' },
  { "exclude-region",             required_argument, NULL, 'G' },
  { "linked-exclude-region",      required_argument, NULL, 'L' },
  { "max-coverage",               required_argument, NULL, 'm' },
  { "no-output",                  no_argument, NULL, 'x' },
  { "cram",                       no_argument, NULL, 'C' },
  { "strip-all-tags",             no_argument, NULL, 'S' },
  { "strip-tags",                 required_argument, NULL, 's' },
  { "reference",                  required_argument, NULL, 'T' },
  { "verbose",                    no_argument, NULL, 'v' },
  { "input",                      required_argument, NULL, 'i' },
  { "output",                     required_argument, NULL, 'o' },
  { "qc-file",                    required_argument, NULL, 'q' },
  { "rules",                      required_argument, NULL, 'r' },
  { "region",                     required_argument, NULL, 'g' },
  { "region-pad",                 required_argument, NULL, 'P' },
  { "proc-regions-file",          required_argument, NULL, 'k' },
  { NULL, 0, NULL, 0 }
};

static void die(const std::string& msg) {
  std::cerr << "ERROR: " << msg << std::endl;
  exit(EXIT_FAILURE);
}

// read a number from an option argument, and fail if it is not a number
template <typename T>
static void parse_number(const char* name, const char* arg, T& out) {
  std::istringstream iss(arg ? arg : "");
  long long v = 0;
  if (!(iss >> v) || !iss.eof())
    die(std::string("Expected a number for option ") + name + ", but got: " + (arg ? arg : ""));
  out = static_cast<T>(v);
}

static void parseVarOptions(int argc, char** argv);

static int run() {

  // setup the walker
  VariantBamWalker walker;

  if (!walker.Open(opt::bam))
    die("could not open file " + opt::bam);

  // reference for decoding a CRAM
  if (!opt::reference.empty())
    walker.SetCramReference(opt::reference);

  // additional threads for decompressing the input
  if (opt::nthreads > 0)
    walker.SetThreads(opt::nthreads);

  // set whether to mark failed as QC fail, or just delete (default)
  walker.m_mark_qc_fail = opt::mark_as_qcfail;

  // set the phred trim limit
  walker.phred = opt::phred;

  // the regions of the BAM to run on
  GRC grv_proc_regions;
  if (opt::proc_regions.length()) {
    if (opt::proc_regions == "-1" || opt::proc_regions == "UN") {
      grv_proc_regions.add(GenomicRegion(-2, 0, 0)); // the reads without coordinates
    } else if (SeqLib::read_access_test(opt::proc_regions)) {
      grv_proc_regions = GRC(opt::proc_regions, walker.Header());
      if (!grv_proc_regions.size())
	die("no regions could be read from " + opt::proc_regions);
    } else {
      // a samtools-style region, or a whole chromosome
      grv_proc_regions.add(GenomicRegion(opt::proc_regions, walker.Header()));
    }
    walker.SetRegions(grv_proc_regions);
  }

  // open for writing
  if (!opt::noop) {

    const int format = opt::cram ? SeqLib::CRAM : (opt::bam_output ? SeqLib::BAM : SeqLib::SAM);
    const std::string format_name = opt::cram ? "CRAM" : (opt::bam_output ? "BAM" : "SAM");
    const std::string out = opt::out.empty() ? "-" : opt::out;

    walker.m_writer = SeqLib::BamWriter(format);
    walker.m_writer.SetHeader(walker.Header());

    if (!walker.m_writer.Open(out))
      die("could not open output " + format_name + " " + out);

    if (opt::cram && !walker.m_writer.SetCramReference(opt::reference))
      die("failed to set CRAM reference file (need an indexed fasta with -T): " + opt::reference);

    // additional threads for compressing the output
    if (opt::nthreads > 0)
      walker.m_writer.SetThreads(opt::nthreads);

    if (!walker.m_writer.WriteHeader())
      die("could not write the header to " + out);
  }

  // should we clear tags?
  if (opt::strip_all_tags)
    walker.m_strip_all_tags = true;
  else if (opt::tag_list.length()) {
    std::istringstream iss(opt::tag_list);
    std::string val;
    while(std::getline(iss, val, ',')) {
      if (val.length() != 2)
	die("tags to strip must be two characters, separated by commas (e.g. -s RG,MD). Got: " + val);
      walker.m_tags_to_strip.push_back(val);
    }
  }

  if (opt::verbose && !opt::rules.empty()) {
    std::string str = opt::rules;
    str.erase(std::remove_if(str.begin(), str.end(), [](unsigned char x){return std::isspace(x);}),str.end());
    std::cerr << "Rules script: " << str << std::endl;
  }

  // make the rules collection from the rules script
  SeqLib::Filter::ReadFilterCollection rfc;

  if (!opt::rules.empty())
    rfc = SeqLib::Filter::ReadFilterCollection(opt::rules, walker.Header());

  // Rule shortcuts apply to the region flag before them. If rules came
  // first, they went to an implicit whole-genome region and any region
  // given after would accept all of its reads, which is not what was meant.
  if (command_line_regions.size() > 1 && command_line_regions[0].implicit()) {
    std::cerr << "***************************************************" << std::endl
              << "  Region (-l, -L, -g, -G) supplied after rule flags" << std::endl
              << "  Did you mean to set region flag before rule flags?" << std::endl
              << "***************************************************" << std::endl;
    exit(EXIT_FAILURE);
  }

  if (opt::verbose && command_line_regions.size())
    std::cerr << "...building rules from command line" << std::endl;

  // add the rules from the command line
  for (const auto& i : command_line_regions)
    rfc.AddReadFilter(BuildReadFilterFromCommandLineRegion(i, walker.Header()));

  rfc.CheckHasIncluder();

  walker.m_mr = rfc;

  if (opt::verbose)
    std::cerr << rfc << std::endl;

  // set max coverage
  walker.max_cov = opt::max_cov;
  if (opt::max_cov > 0 && opt::verbose)
    std::cerr << "--- Setting MAX coverage to: " << opt::max_cov << std::endl;
  else if (opt::max_cov < 0 && opt::verbose)
    std::cerr << "--- Setting MIN coverage to: " << (-opt::max_cov) << std::endl;

  // print out some info
  if (opt::verbose)
    std::cerr << "Input: " << opt::bam << std::endl
	      << walker.PrintRegions() << std::endl;

  walker.m_verbose = opt::verbose;
  walker.m_write_trimmed = opt::write_trimmed;
  walker.m_collect_stats = !opt::bam_qcfile.empty();

  // do the filtering
  if (opt::verbose)
    std::cerr << "...starting filtering" << std::endl;

  if (!walker.writeVariantBam())
    return EXIT_FAILURE;

  // finish the output. This is where the last of the data gets written.
  if (walker.m_writer.IsOpen() && !walker.m_writer.Close())
    die("could not finish writing the output (disk full?)");

  // dump the stats file
  if (!opt::bam_qcfile.empty()) {
    std::ofstream ofs(opt::bam_qcfile);
    ofs << walker.m_stats;
    ofs.close();
    if (!ofs)
      die("could not write QC file " + opt::bam_qcfile);
  }

  return EXIT_SUCCESS;
}

int main(int argc, char** argv) {

  // parse the command line
  parseVarOptions(argc, argv);

  try {
    return run();
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}

static void parseVarOptions(int argc, char** argv) {

  bool help = false;

  if (argc < 2) {
    std::cerr << "\n" << VARIANT_BAM_USAGE_MESSAGE;
    exit(EXIT_FAILURE);
  }

  // NB: this must be an int. getopt_long returns -1 when done, which never
  // compares equal to a char on platforms where char is unsigned (e.g. ARM).
  int c;
  while ((c = getopt_long(argc, argv, shortopts, longopts, NULL)) != -1) {

    const std::string arg(optarg != NULL ? optarg : "");

    switch (c) {
    case 'h': help = true; break;
    case OPT_VERSION:
      std::cout << "VariantBam " << VARIANTBAM_VERSION << std::endl;
      exit(EXIT_SUCCESS);
    case 'v': opt::verbose = true; break;
    case 's': opt::tag_list = arg; break;
    case 't': parse_number("-t", optarg, opt::nthreads); break;
    case 'S': opt::strip_all_tags = true; break;
    case 'T': opt::reference = arg; break;
    case 'Z': opt::write_trimmed = true; break;
    case 'Q': opt::mark_as_qcfail = true; break;
    case 'C': opt::cram = true; break;
    case 'i': opt::bam = arg; break;
    case 'o': opt::out = arg; break;
    case 'm': parse_number("-m", optarg, opt::max_cov); break;
    case 'b': opt::bam_output = true; break;
    case 'l':
      command_line_regions.push_back(CommandLineRegion(arg, MINIRULES_MATE_LINKED));
      break;
    case 'L':
      command_line_regions.push_back(CommandLineRegion(arg, MINIRULES_MATE_LINKED_EXCLUDE));
      break;
    case 'g':
      command_line_regions.push_back(CommandLineRegion(arg, MINIRULES_REGION));
      break;
    case 'G':
      command_line_regions.push_back(CommandLineRegion(arg, MINIRULES_REGION_EXCLUDE));
      break;
    case 'R': current_region().rg = arg; break;
    case OPT_MAPQ: parse_number("--min-mapq", optarg, current_region().mapq); break;
    case OPT_MOTIF: current_region().motif = arg; break;
    case OPT_CLIP: parse_number("--min-clip", optarg, current_region().clip); break;
    case OPT_LENGTH: parse_number("--min-length", optarg, current_region().len); break;
    case 'p': parse_number("-p", optarg, opt::phred); break;
    case OPT_NBASES: parse_number("--max-nbases", optarg, current_region().nbases); break;
    case OPT_INS: parse_number("--min-ins", optarg, current_region().ins); break;
    case OPT_DEL: parse_number("--min-del", optarg, current_region().del); break;
    case 'x': opt::noop = true; break;
    case 'q': opt::bam_qcfile = arg; break;
    case 'P':
      if (!command_line_regions.size() || command_line_regions.back().implicit())
	die("Must input padding *after* specifying a region via -l, -L, -g, -G");
      parse_number("-P", optarg, command_line_regions.back().pad);
      break;
    case 'f': parse_number("-f", optarg, current_region().i_flag); break;
    case 'F': parse_number("-F", optarg, current_region().e_flag); break;
    case 'r':
      // check if it's a file
      if (SeqLib::read_access_test(arg))
	{
	  std::ifstream iss(arg);
	  std::string val;
	  opt::rules.clear();
	  while(std::getline(iss, val))
	    opt::rules += val;
	}
      else {
	opt::rules = arg;
      }
      break;
    case 'k': opt::proc_regions = arg; break;
    default: // unknown option. getopt already printed a message
      std::cerr << "\n" << VARIANT_BAM_USAGE_MESSAGE;
      exit(EXIT_FAILURE);
    }
  }

  if (help) {
    std::cout << "\n" << VARIANT_BAM_USAGE_MESSAGE;
    exit(EXIT_SUCCESS);
  }

  // the input is the first argument that is not an option (unless given with -i)
  if (opt::bam.empty() && optind < argc)
    opt::bam = argv[optind++];

  if (optind < argc)
    die(std::string("unexpected argument: ") + argv[optind]);

  if (opt::bam.empty()) {
    std::cerr << "\n" << VARIANT_BAM_USAGE_MESSAGE;
    exit(EXIT_FAILURE);
  }

  if (opt::nthreads < 0)
    die("number of threads (-t) cannot be negative");

  if (opt::cram && opt::reference.empty())
    die("writing CRAM (-C) needs a reference genome (-T)");

}
