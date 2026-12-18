# VariantBam — notes for Claude

`variant` filters BAM/SAM/CRAM reads with region-specific rules (command-line
shortcuts or a JSON script), can subsample to a max coverage (`-m`), and writes
a QC report (`-q`). User-facing docs are in `README.md`.

## Build and test

```
git submodule update --init SeqLib      # not --recursive: bwa / fermi-lite are not needed
cmake -S . -B build && cmake --build build -j
ctest --test-dir build                  # = test/run_tests.sh build/variant
```

- Needs a system htslib (pkg-config, or `-DHTSLIB_DIR=`), samtools and python3 for the tests.
- Sanitizer build: `-DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer -O1"`,
  run the tests with `UBSAN_OPTIONS=halt_on_error=1`.
- `test/run_tests.sh` generates its own synthetic BAM (`test/make_test_data.py`) and checks
  most answers against samtools. Add a case there with every fix.

## Layout

- `src/variant.cpp` — option parsing, sets up reader / writer / rules.
- `src/VariantBamWalker.*` — the read loop: quality trimming, rule check, coverage buffer, writing.
- `src/STCoverage.*` — per-base coverage in sparse 4 kb blocks (used by `-m`).
- `src/BamStats.*`, `src/Histogram.*` — the `-q` report (only collected when `-q` is given).
- `src/CommandLineRegion.h` — turns `-g/-G/-l/-L` + rule shortcuts into SeqLib filters.
- `SeqLib/` — submodule (github.com/walaj/SeqLib, also used by svaba). `CMakeLists.txt` compiles
  only the 7 SeqLib sources VariantBam needs.

## Things that are easy to get wrong

- **The rule logic lives in SeqLib** (`SeqLib/src/ReadFilter.cpp`), not here. A filtering bug is
  usually a SeqLib bug, and a fix there has to be pushed to walaj/SeqLib before this repo's
  submodule pointer can reference it. SeqLib is shared with svaba: keep changes there
  backward compatible (svaba's default rules use duplicate, qcfail, rr, ff, rf, ic, clip,
  length, ins, del, mapped, mate_mapped).
- `-m` is probabilistic (keep with p = max / coverage at the read ends, hashed on the read name
  so mates agree). It is a target, not a cap. Its output on short reads is byte-identical to
  v1.4; keep it that way unless the change is deliberate.
- `char c = getopt_long(...)` hangs on ARM (unsigned char). Keep it an `int`.
- `-Z` writes a trimmed sequence without adjusting the CIGAR, so mapped records come out with
  SEQ and CIGAR lengths that disagree (samtools rejects them as SAM). Known, not yet fixed.
- Regions narrower than 1 kb given to `-k` are widened by 1 kb on each side (old behavior, kept).
