#!/usr/bin/env bash
#
# Regression tests for VariantBam.
#
#   test/run_tests.sh <path/to/variant> [work-dir]
#
# Needs samtools and python3. The test BAM is synthetic and is generated here
# (see make_test_data.py). Where possible, the expected answer comes from
# samtools rather than from a stored result.

set -u

if [ $# -lt 1 ]; then
  echo "usage: $0 <path/to/variant> [work-dir]" >&2
  exit 2
fi

V=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
HERE=$(cd "$(dirname "$0")" && pwd)
W=${2:-$(mktemp -d)}
mkdir -p "$W" && cd "$W" || exit 2

for tool in samtools python3; do
  command -v $tool > /dev/null || { echo "$tool not found" >&2; exit 2; }
done

npass=0
nfail=0
ok()   { npass=$((npass + 1)); echo "  ok    $1"; }
fail() { nfail=$((nfail + 1)); echo "  FAIL  $1"; }

# eq <name> <got> <expected>
# (leading blanks are dropped first: BSD wc pads its counts)
trim() { printf '%s' "$1" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//'; }
eq() {
  got=$(trim "$2"); want=$(trim "$3")
  if [ "$got" = "$want" ]; then ok "$1"; else fail "$1 (got '$got', expected '$want')"; fi
}
# between <name> <got> <low> <high>
between() { if [ "$2" -ge "$3" ] && [ "$2" -le "$4" ]; then ok "$1"; else fail "$1 (got $2, expected $3..$4)"; fi; }
# samtools view on a file: arguments that look like regions go after the
# file name, everything else is passed as an option
sv() {
  f=$1; shift
  opts=""; regs=""
  for a in "$@"; do
    case "$a" in
      chr*) regs="$regs $a" ;;
      *)    opts="$opts $a" ;;
    esac
  done
  case "$f" in *.bam) [ -n "$regs" ] && [ ! -e "$f.bai" -o "$f" -nt "$f.bai" ] && samtools index "$f" ;; esac
  # shellcheck disable=SC2086
  samtools view $opts "$f" $regs
}
# count the reads in a SAM/BAM, with optional samtools view arguments
cnt() { sv "$@" | wc -l | tr -d ' '; }
# name+flag+position of every read, for comparing the content of two files
sig() { sv "$@" | cut -f1-9 | cksum | tr -d ' '; }

# ---------------------------------------------------------------------------
echo "making test data in $W"
python3 "$HERE/make_test_data.py" in.sam || exit 2
samtools view -b -o in.bam in.sam && samtools index in.bam || exit 2
B=in.bam
TOTAL=$(cnt $B)

# ---------------------------------------------------------------------------
echo "basics"
$V --version > version.txt 2>&1;            eq "--version exits 0" $? 0
$V --help > help.txt 2>&1;                  eq "--help exits 0" $? 0
grep -q "Usage: variant" help.txt;          eq "--help prints usage" $? 0
$V > /dev/null 2>&1;                        eq "no arguments exits 1" $? 1
$V $B --no-such-option > /dev/null 2>&1;    eq "unknown option exits 1" $? 1
$V nosuchfile.bam > /dev/null 2>&1;         eq "missing input exits 1" $? 1
$V $B --min-mapq abc > /dev/null 2>&1;      eq "non-numeric argument exits 1" $? 1

$V $B > pass.sam 2> pass.err;               eq "pass-through exits 0" $? 0
eq "pass-through keeps all reads (SAM)" "$(cnt pass.sam)" $TOTAL
eq "pass-through content is unchanged" "$(sig pass.sam)" "$(sig $B)"
$V $B -b -o pass.bam 2> /dev/null
samtools quickcheck pass.bam;               eq "BAM output is a complete BAM" $? 0
eq "pass-through keeps all reads (BAM)" "$(sig pass.bam)" "$(sig $B)"
$V -b -o pass2.bam $B 2> /dev/null
eq "input can come after the options" "$(sig pass2.bam)" "$(sig $B)"
$V -i $B -b -o pass3.bam 2> /dev/null
eq "input with -i" "$(sig pass3.bam)" "$(sig $B)"
samtools view -h $B | $V - -b -o stdin.bam 2> /dev/null
eq "input from stdin" "$(sig stdin.bam)" "$(sig $B)"
$V $B -b -t 2 -o threads.bam 2> /dev/null
eq "-t 2 gives the same output" "$(sig threads.bam)" "$(sig $B)"

# ---------------------------------------------------------------------------
echo "command line rules"
$V $B --min-mapq 30 -b -o t.bam 2> /dev/null
eq "--min-mapq 30" "$(sig t.bam)" "$(sig $B -q 30)"
$V $B -f 2 -F 1024 -b -o t.bam 2> /dev/null
eq "-f 2 -F 1024" "$(sig t.bam)" "$(sig $B -f 2 -F 1024)"
$V $B -F 3844 -b -o t.bam 2> /dev/null
eq "-F with several bits excludes reads with any of them" "$(sig t.bam)" "$(sig $B -F 3844)"
$V $B -R rg2 -b -o t.bam 2> /dev/null
eq "-R rg2" "$(cnt t.bam)" "$(samtools view $B | grep -c 'RG:Z:rg2')"

expected=$(samtools view $B | awk '{n=0; c=$6; while (match(c, /[0-9]+[SH]/)) {n+=substr(c,RSTART,RLENGTH-1); c=substr(c,RSTART+RLENGTH)} if (n>=10) k++} END{print k+0}')
$V $B --min-clip 10 -b -o t.bam 2> /dev/null
eq "--min-clip 10" "$(cnt t.bam)" $expected
expected=$(samtools view $B | awk '$6 ~ /5I/' | wc -l)
$V $B --min-ins 5 -b -o t.bam 2> /dev/null
eq "--min-ins 5" "$(cnt t.bam)" $expected
expected=$(samtools view $B | awk '$6 ~ /10D/' | wc -l)
$V $B --min-del 10 -b -o t.bam 2> /dev/null
eq "--min-del 10" "$(cnt t.bam)" $expected
expected=$(samtools view $B | awk '$10 !~ /N/ && $6 !~ /N/' | wc -l)
$V $B --max-nbases 0 -b -o t.bam 2> /dev/null
eq "--max-nbases 0 drops N bases and spliced reads" "$(cnt t.bam)" $expected
expected=$(samtools view $B | awk 'length($10) >= 1000' | wc -l)
$V $B --min-length 1000 -b -o t.bam 2> /dev/null
eq "--min-length 1000" "$(cnt t.bam)" $expected

printf 'TTAGGGTTAGGG\n' > motif.txt
expected=$(samtools view $B | awk '$10 ~ /TTAGGGTTAGGG/' | wc -l)
$V $B --motif motif.txt -b -o t.bam 2> /dev/null
eq "--motif" "$(cnt t.bam)" $expected
$V $B -r "{\"\":{\"rules\":[{\"!motif\":\"motif.txt\"}]}}" -b -o t.bam 2> /dev/null
eq "!motif keeps the reads without the motif" "$(cnt t.bam)" $((TOTAL - expected))

# quality trimming: reads with a 30 base low-quality tail are 70 long after trimming
expected=$(samtools view $B | awk '{q=$11; if (q=="*") {if (length($10)>=80) print; next} sub(/^[!-4]+/,"",q); sub(/[!-4]+$/,"",q); if (length(q)>=80) print}' | wc -l)
$V $B -p 20 --min-length 80 -b -o t.bam 2> /dev/null
eq "-p 20 --min-length 80 uses the trimmed length" "$(cnt t.bam)" $expected

# ---------------------------------------------------------------------------
echo "JSON rules"
$V $B -r '{"":{"rules":[{"fwd_strand":true}]}}' -b -o t.bam 2> /dev/null
eq "fwd_strand" "$(cnt t.bam)" "$(cnt $B -F 16)"
$V $B -r '{"":{"rules":[{"rev_strand":true}]}}' -b -o t.bam 2> /dev/null
eq "rev_strand" "$(cnt t.bam)" "$(cnt $B -f 16)"
$V $B -r '{"":{"rules":[{"supp":false}]}}' -b -o t.bam 2> /dev/null
eq "supp:false keeps primary alignments" "$(cnt t.bam)" "$(cnt $B -F 2304)"
$V $B -r '{"":{"rules":[{"duplicate":false,"qcfail":false,"mapped":true}]}}' -b -o t.bam 2> /dev/null
eq "duplicate/qcfail/mapped" "$(cnt t.bam)" "$(cnt $B -F 1540)"
$V $B -r '{"":{"rules":[{"mapped":true,"mate_mapped":false}]}}' -b -o t.bam 2> /dev/null
eq "mapped with unmapped mate" "$(cnt t.bam)" "$(cnt $B -f 9 -F 4)"
$V $B -r '{"":{"rules":[{"ic":true}]}}' -b -o t.bam 2> /dev/null
eq "ic (inter-chromosomal)" "$(cnt t.bam)" 2
# (pairs on two chromosomes have no orientation, and need "ic" to be excluded)
$V $B -r '{"":{"rules":[{"ff":true,"ic":false},{"rr":true,"ic":false},{"rf":true,"ic":false}]}}' > t.sam 2> /dev/null
eq "ff / rr / rf" "$(grep -v '^@' t.sam | cut -f1 | sort -u | tr '\n' ' ')" "ff rf rr "
$V $B -r '{"":{"rules":[{"xp":[1,10]}]}}' -b -o t.bam 2> /dev/null
eq "xp counts the SA tag" "$(cnt t.bam)" 1
$V $B -r '{"":{"rules":[{"subsample":0.3}]}}' -b -o t.bam 2> /dev/null
between "subsample 0.3 keeps about 30%" "$(cnt t.bam)" $((TOTAL * 25 / 100)) $((TOTAL * 35 / 100))
echo '{"global":{"duplicate":false},"a":{"region":"chrA:10,000-12,000","rules":[{"mapq":[30,100]}]},"x":{"region":"chrA:11,000-12,000","exclude":true}}' > rules.json
$V $B -r rules.json -b -o t.bam 2> /dev/null;  eq "rules from a file exits 0" $? 0
between "rules from a file selects reads" "$(cnt t.bam)" 100 2000
eq "exclude region removes its reads" "$(cnt t.bam chrA:11200-11800)" 0
$V $B -r '{"":{"rules":[{"mapqq":30}]}}' -b -o t.bam 2> t.err
grep -q 'unknown rule "mapqq"' t.err;       eq "unknown JSON rule gives a warning" $? 0
$V $B -r '{"":{"rules":[{' > /dev/null 2>&1; eq "malformed JSON exits 1" $? 1

# ---------------------------------------------------------------------------
echo "regions"
$V $B -g chrA:20,001-30,000 -b -o t.bam 2> /dev/null
eq "-g region" "$(sig t.bam)" "$(sig $B chrA:20001-30000)"
$V $B -G chrA:20,001-30,000 -b -o t.bam 2> /dev/null
eq "-G region" "$(cnt t.bam)" $((TOTAL - $(cnt $B chrA:20001-30000)))
$V $B -g chrA:20,001-30,000 --min-mapq 30 -b -o t.bam 2> /dev/null
eq "-g region with a rule" "$(sig t.bam)" "$(sig $B -q 30 chrA:20001-30000)"
$V $B -l chrB:150,000-150,100 > t.sam 2> /dev/null
eq "-l also takes the mates of reads in the region" "$(grep -vc '^@' t.sam)" 2
$V $B --min-mapq 30 -g chrA:20,001-30,000 > /dev/null 2>&1
eq "region flag after a rule flag is an error" $? 1

# A pair from a fragment shorter than the reads: both mates are soft clipped
# and neither aligns over position 1,127 (issue #17)
A=$(printf 'A%.0s' $(seq 150)); Q=$(printf 'J%.0s' $(seq 150))
{ printf '@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n'
  printf 'r1\t83\tchr1\t1001\t60\t29S121M\t=\t1003\t-119\t%s\t%s\n' $A $Q
  printf 'r1\t163\tchr1\t1003\t60\t119M31S\t=\t1001\t119\t%s\t%s\n' $A $Q; } > clipped.sam
$V clipped.sam -l chr1:1,127-1,127 > t.sam 2> /dev/null
eq "-l does not take a pair that only reaches the region with soft clips" "$(grep -vc '^@' t.sam)" 0
$V clipped.sam -l chr1:1,110-1,110 > t.sam 2> /dev/null
eq "-l takes a pair that aligns over the region" "$(grep -vc '^@' t.sam)" 2
$V $B -g nosuchfile.bed > /dev/null 2>&1;   eq "-g with unreadable file exits 1" $? 1
$V $B -g chrZ:1-100 > /dev/null 2>&1;       eq "-g with unknown contig exits 1" $? 1

printf 'chrA\t20000\t22000\nchrA\t21000\t24000\nchrA\t24100\t26000\nchrC\t9000\t11000\n' > overlap.bed
$V $B -g overlap.bed -b -o t.bam 2> /dev/null
eq "-g BED file" "$(cnt t.bam)" "$(cnt $B -L overlap.bed)"
printf 'chrA\t20000\t22000\nchrC\t9000\t11000' > nonewline.bed
$V $B -g nonewline.bed -b -o t.bam 2> /dev/null
eq "BED without a final newline keeps its last line" "$(cnt t.bam)" "$(cnt $B -L nonewline.bed)"

$V $B -k chrA:20,001-30,000 -b -o t.bam 2> /dev/null
eq "-k region" "$(sig t.bam)" "$(sig $B chrA:20001-30000)"
$V $B -k chrC -b -o t.bam 2> /dev/null
eq "-k whole chromosome" "$(sig t.bam)" "$(sig $B chrC)"
$V $B -k overlap.bed -b -o t.bam 2> /dev/null
eq "-k with overlapping regions gives each read once" "$(samtools view t.bam | cut -f1,2 | sort | uniq -d | wc -l)" 0
eq "-k with overlapping regions gives all reads" "$(cnt t.bam)" "$(cnt $B -L overlap.bed)"
$V $B -k UN -b -o t.bam 2> /dev/null
eq "-k UN gives the unmapped pairs" "$(cnt t.bam)" 40
$V in.sam -k chrA:20,001-30,000 > /dev/null 2>&1
eq "-k on a file without index exits 1" $? 1

# ---------------------------------------------------------------------------
echo "coverage"
maxdepth()  { samtools index "$1"; samtools depth -a -r "$2" "$1" | awk '$3>m{m=$3} END{print m+0}'; }
meandepth() { samtools index "$1"; samtools depth -a -r "$2" "$1" | awk '{s+=$3} END{printf "%d", (NR ? s/NR : 0)}'; }

$V $B -m 20 -b -o m20.bam 2> m20.err;       eq "-m 20 exits 0" $? 0
samtools quickcheck m20.bam;                eq "-m 20 output is a complete BAM" $? 0
eq "-m output is still sorted" "$(samtools view m20.bam | awk '$3==c && $4<p {n++} {c=$3; p=$4} END{print n+0}')" 0
between "-m 20 on 60x paired reads" "$(meandepth m20.bam chrA:11000-19000)" 15 25
between "-m 20 leaves 5x alone" "$(meandepth m20.bam chrA:21000-29000)" "$(( $(meandepth $B chrA:21000-29000) - 1 ))" "$(meandepth $B chrA:21000-29000)"
between "-m 20 on 30x long reads" "$(meandepth m20.bam chrB:20000-90000)" 14 26
between "-m 20 on a 1,500x pileup" "$(maxdepth m20.bam chrC:9000-11000)" 5 60
# Mates share a read name and so the same random draw: most pairs stay
# together (not all, as the coverage differs a little between the two mates)
pairs=$(sv m20.bam -f 2 chrA:10500-19500 | cut -f1 | sort | uniq -c | awk '$1==2' | wc -l)
orphans=$(sv m20.bam -f 2 chrA:10500-19500 | cut -f1 | sort | uniq -c | awk '$1==1' | wc -l)
between "-m keeps mates together (orphans as % of pairs)" $((100 * orphans / (pairs + 1))) 0 20
$V $B -m -20 -b -o t.bam 2> /dev/null
eq "-m -20 drops the 5x stretch" "$(cnt t.bam chrA:21000-29000)" 0
between "-m -20 keeps the 60x stretch" "$(meandepth t.bam chrA:11000-19000)" 50 70
samtools view -h $B | sed 's/SO:coordinate/SO:unsorted/' | $V - -m 20 > /dev/null 2>&1
eq "-m on an unsorted file exits 1" $? 1

# ---------------------------------------------------------------------------
echo "output options"
$V $B -Q --min-mapq 30 -b -o t.bam 2> /dev/null
eq "-Q keeps all reads" "$(cnt t.bam)" $TOTAL
eq "-Q marks the failing reads" "$(cnt t.bam -f 512)" "$(samtools view $B | awk '$5<30 || int($2/512)%2' | wc -l)"
$V $B -Q -m 20 --min-mapq 30 -b -o t.bam 2> /dev/null
eq "-Q with -m keeps all reads" "$(cnt t.bam)" $TOTAL
eq "-Q with -m stays sorted" "$(samtools view t.bam | awk '$3==c && $4<p {n++} {c=$3; p=$4} END{print n+0}')" 0
$V $B -s RG,NM > t.sam 2> /dev/null
eq "-s strips the named tags" "$(grep -v '^@' t.sam | grep -c 'RG:Z:\|NM:i:')" 0
eq "-s keeps the other tags" "$(grep -v '^@' t.sam | grep -c 'SA:Z:')" 1
$V $B -S > t.sam 2> /dev/null
eq "-S strips all tags" "$(grep -v '^@' t.sam | awk 'NF>11' | wc -l)" 0
$V $B -p 20 -Z -g chrA:10,000-12,000 > t.sam 2> /dev/null; eq "-Z exits 0" $? 0
eq "-Z removes the base qualities" "$(grep -v '^@' t.sam | awk '$11!="*"' | wc -l)" 0
eq "-Z writes the trimmed sequence" "$(grep -v '^@' t.sam | awk 'length($10)==70' | wc -l)" "$(sv $B chrA:10000-12000 | awk '$11 ~ /I#+$/ && $11 !~ /^#/' | wc -l)"

# the QC report must survive reads without sequence and huge insert sizes
$V $B -q qc.txt -x > /dev/null 2> qc.err;   eq "-q exits 0" $? 0
eq "QC report has one line per read group" "$(wc -l < qc.txt)" 4
eq "QC report counts all reads" "$(awk -F'\t' 'NR>1{s+=$2} END{print s}' qc.txt)" $TOTAL
eq "QC report counts supplementary reads" "$(awk -F'\t' 'NR>1{s+=$3} END{print s}' qc.txt)" "$(cnt $B -f 2048)"
eq "QC report counts duplicates" "$(awk -F'\t' 'NR>1{s+=$7} END{print s}' qc.txt)" "$(cnt $B -f 1024)"
$V $B --qc-file qc2.txt --no-output > /dev/null 2>&1
eq "long forms --qc-file and --no-output" "$(cksum < qc2.txt)" "$(cksum < qc.txt)"

# ---------------------------------------------------------------------------
echo
echo "$npass passed, $nfail failed"
[ $nfail -eq 0 ]
