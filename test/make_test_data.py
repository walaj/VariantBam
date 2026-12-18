#!/usr/bin/env python3
"""Write a small, deterministic, coordinate-sorted SAM file for the VariantBam tests.

    make_test_data.py out.sam

The file is synthetic. It is built to contain the kinds of records that have
tripped VariantBam up in the past, next to ordinary paired-end data:

  chrA  paired-end 100 bp reads: a 60x stretch (10,000-20,000) and a 5x
        stretch (20,000-30,000), with duplicates, QC-fails, soft clips,
        indels, N bases, low-quality tails, a telomere motif, plus:
          - a pair with an insert size above 250 Mb          (issue #25)
          - a secondary alignment without SEQ / QUAL        (issue #19)
          - a supplementary alignment with hard clips and an SA tag
          - a spliced read with a 2 kb N in the CIGAR       (issue #23)
          - FF / RR / RF and inter-chromosomal pairs
          - a mapped read with an unmapped mate
          - single-end reads without a read group
  chrB  long single-end reads of 500 bp - 20 kb at about 30x, half of them
        without base qualities                              (issue #22)
  chrC  a 1,500x pileup of reads that all start at one position
  and unmapped pairs at the end.
"""

import random
import sys

rng = random.Random(20261216)

CONTIGS = [("chrA", 400000000), ("chrB", 200000), ("chrC", 50000)]
TID = {name: i for i, (name, _) in enumerate(CONTIGS)}
MOTIF = "TTAGGGTTAGGG"

records = []  # (tid, pos, order, line)


def randseq(n):
    return "".join(rng.choices("ACGT", k=n))


def add(qname, flag, chrom, pos, mapq, cigar, rnext, pnext, tlen, seq, qual, tags=()):
    tid = TID[chrom] if chrom != "*" else len(CONTIGS)
    fields = [qname, str(flag), chrom, str(pos), str(mapq), cigar, rnext, str(pnext), str(tlen), seq, qual]
    fields.extend(tags)
    records.append((tid, pos, len(records), "\t".join(fields)))


def paired(qname, chrom, pos1, pos2, n=100, rg="rg1", **kw):
    """Add a proper FR pair. kw can override pieces of either mate."""
    mapq = kw.get("mapq", 60)
    extra = kw.get("flag", 0)
    cigar1 = kw.get("cigar1", "%dM" % n)
    seq1 = kw.get("seq1") or randseq(n)
    seq2 = randseq(n)
    qual1 = kw.get("qual1", "I" * len(seq1))
    tlen = pos2 + n - pos1
    tags = ["RG:Z:" + rg, "NM:i:%d" % kw.get("nm", rng.randint(0, 5))]
    add(qname, 99 | extra, chrom, pos1, mapq, cigar1, "=", pos2, tlen, seq1, qual1, tags)
    add(qname, 147 | extra, chrom, pos2, mapq, "%dM" % n, "=", pos1, -tlen, seq2, "I" * n, tags)


# --------------------------------------------------------------------------
# chrA: paired-end data
# --------------------------------------------------------------------------
def pe_block(prefix, start, end, npairs):
    for i in range(npairs):
        isize = rng.randint(250, 350)
        pos1 = rng.randint(start, end - isize)
        pos2 = pos1 + isize - 100
        kw = {"mapq": rng.choice([60] * 16 + [20, 20, 0, 0])}
        rg = "rg1" if i % 3 else "rg2"
        u = rng.random()
        if u < 0.05:
            kw["flag"] = 1024  # duplicate
        elif u < 0.06:
            kw["flag"] = 512  # QC fail
        u = rng.random()
        if u < 0.05:
            kw["cigar1"] = "20S80M"
        elif u < 0.07:
            kw["cigar1"] = "50M5I45M"
        elif u < 0.09:
            kw["cigar1"] = "50M10D50M"
        elif u < 0.11:
            s = list(randseq(100))
            for j in rng.sample(range(100), 3):
                s[j] = "N"
            kw["seq1"] = "".join(s)
        elif u < 0.14:
            s = randseq(100)
            kw["seq1"] = s[:40] + MOTIF + s[40 + len(MOTIF):]
        elif u < 0.24:
            kw["qual1"] = "I" * 70 + "#" * 30  # low quality tail
        elif u < 0.25:
            kw["qual1"] = "#" * 100  # nothing but low quality
        paired("%s%05d" % (prefix, i), "chrA", pos1, pos2, rg=rg, **kw)


pe_block("hi", 10000, 20000, 3000)  # ~60x
pe_block("lo", 20000, 30000, 250)   # ~5x

# insert size above 250 Mb (issue #25)
far = 327563260
add("farpair", 97, "chrA", 15000, 60, "100M", "=", far, far + 100 - 15000, randseq(100), "I" * 100, ["RG:Z:rg1"])
add("farpair", 145, "chrA", far, 60, "100M", "=", 15000, -(far + 100 - 15000), randseq(100), "I" * 100, ["RG:Z:rg1"])

# secondary alignment stored without sequence and qualities (issue #19)
add("noseq", 256, "chrA", 15100, 0, "100M", "*", 0, 0, "*", "*", ["RG:Z:rg1"])

# supplementary alignment with hard clips
add("supp", 2048, "chrA", 15200, 60, "60H40M", "*", 0, 0, randseq(40), "I" * 40,
    ["RG:Z:rg1", "SA:Z:chrB,5000,+,60M40S,60,0;"])

# spliced read (issue #23)
add("spliced", 0, "chrA", 15300, 60, "50M2000N50M", "*", 0, 0, randseq(100), "I" * 100, ["RG:Z:rg1"])

# unusual pair orientations: FF, RR, RF
add("ff", 65, "chrA", 16000, 60, "100M", "=", 16300, 400, randseq(100), "I" * 100, ["RG:Z:rg1"])
add("ff", 129, "chrA", 16300, 60, "100M", "=", 16000, -400, randseq(100), "I" * 100, ["RG:Z:rg1"])
add("rr", 113, "chrA", 16050, 60, "100M", "=", 16350, 400, randseq(100), "I" * 100, ["RG:Z:rg1"])
add("rr", 177, "chrA", 16350, 60, "100M", "=", 16050, -400, randseq(100), "I" * 100, ["RG:Z:rg1"])
add("rf", 81, "chrA", 16100, 60, "100M", "=", 16400, 400, randseq(100), "I" * 100, ["RG:Z:rg1"])
add("rf", 161, "chrA", 16400, 60, "100M", "=", 16100, -400, randseq(100), "I" * 100, ["RG:Z:rg1"])

# inter-chromosomal pair
add("interchr", 97, "chrA", 16500, 60, "100M", "chrB", 150000, 0, randseq(100), "I" * 100, ["RG:Z:rg1"])
add("interchr", 145, "chrB", 150000, 60, "100M", "chrA", 16500, 0, randseq(100), "I" * 100, ["RG:Z:rg1"])

# mapped read with an unmapped mate (which is stored at the same position)
add("halfmapped", 73, "chrA", 16600, 60, "100M", "=", 16600, 0, randseq(100), "I" * 100, ["RG:Z:rg1"])
add("halfmapped", 133, "chrA", 16600, 0, "*", "=", 16600, 0, randseq(100), "I" * 100, ["RG:Z:rg1"])

# single-end reads without a read group
for i in range(20):
    add("norg:%d" % i, 16 if i % 2 else 0, "chrA", 25000 + 10 * i, 60, "100M", "*", 0, 0, randseq(100), "I" * 100)

# --------------------------------------------------------------------------
# chrB: long reads, 500 bp to 20 kb, about 30x over 1,000-101,000
# --------------------------------------------------------------------------
total = 0
i = 0
while total < 30 * 100000:
    n = int(min(20000, max(500, rng.lognormvariate(8.3, 0.9))))
    pos = rng.randint(1000, 101000)
    qual = "*" if i % 2 else "5" * n
    add("long%04d" % i, 16 if i % 3 == 0 else 0, "chrB", pos, 60, "%dM" % n, "*", 0, 0, randseq(n), qual, ["RG:Z:rg2"])
    total += n
    i += 1

# --------------------------------------------------------------------------
# chrC: pileup
# --------------------------------------------------------------------------
for i in range(1500):
    add("pile%04d" % i, 0, "chrC", 10000, 60, "100M", "*", 0, 0, randseq(100), "I" * 100, ["RG:Z:rg1"])
for i in range(100):
    add("sparse%03d" % i, 0, "chrC", 20000 + 100 * i, 60, "100M", "*", 0, 0, randseq(100), "I" * 100, ["RG:Z:rg1"])

# --------------------------------------------------------------------------
# unmapped pairs
# --------------------------------------------------------------------------
for i in range(20):
    add("unmapped%02d" % i, 77, "*", 0, 0, "*", "*", 0, 0, randseq(100), "I" * 100, ["RG:Z:rg1"])
    add("unmapped%02d" % i, 141, "*", 0, 0, "*", "*", 0, 0, randseq(100), "I" * 100, ["RG:Z:rg1"])

records.sort(key=lambda r: (r[0], r[1], r[2]))

with open(sys.argv[1], "w") as out:
    out.write("@HD\tVN:1.6\tSO:coordinate\n")
    for name, length in CONTIGS:
        out.write("@SQ\tSN:%s\tLN:%d\n" % (name, length))
    out.write("@RG\tID:rg1\tSM:sample\tPL:ILLUMINA\n")
    out.write("@RG\tID:rg2\tSM:sample\tPL:ILLUMINA\n")
    for r in records:
        out.write(r[3] + "\n")
