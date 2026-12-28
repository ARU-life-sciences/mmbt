# mmbt design

mmbt is a minimal, fast interval toolkit, a library with a command, in the mm* family (mmft,
mmst, mmkt). The brief is `~/hub/handovers/interval-library.md`; that file calls the project
`mmit`, and everything in it applies here unless this document says otherwise.

## Decisions (2026-12-06)

- Name **mmbt**. GitHub remote under **ARU-life-sciences** (not created yet).
- **Performance comes first.** Aggressively optimised, measured at every step (see "Performance
  plan").
- **A cleaner command line than bedtools, with byte-identical output.** Every mmbt command
  corresponds to one bedtools 2.31.1 invocation, and its output must match that invocation's byte
  for byte.
- **Hit order:** mmbt always prints bedtools' default (unsorted, bin-ordered) order, whichever
  internal path runs, so `mmbt intersect A B` equals `bedtools intersect -a A -b B`.
  `--sort-hits` gives `-sortout` order. `--sorted` is the exception, because bedtools' `-sorted`
  answers differently: it prints what `-sorted` prints (B's file order, and its missed hits; see
  "--sorted" below).
- **`intersect` is split** into `intersect`, `join`, `filter` and `count` (table below).
- **Command names approved (2026-12-07):** `intersect --whole`; `join --part/--bp/--keep-unmatched`;
  `filter --invert`; `count`; `--sort-hits`; `--frac-a/--frac-b/--reciprocal/--either` (short
  `-f/-F/-r/-e`); `--same-strand/--opposite-strand` (`-s/-S`); `--sorted` and `-g/--genome`.
- **In-house code.** No third-party interval or format crates (no coitrees, noodles or
  rust-htslib), and no Python or Lua: no pyo3 and no build-time Python. The user's own mmft is
  used for decompression and output. General-purpose crates stay: memchr, memmap2, rayon, itoa,
  anyhow, and clap for the command.
- Parquet output in **v0.2**. Tabix/CSI random access: the user is handling it separately (it is
  not in mmst, whose `index.rs` covers CRAI only).

## Reference implementation

bedtools **2.31.1**, from `module load bedtools2-2.31.1/python-3.10.10`, a native spack build
that sees every path. Prefer it over the container module (`bedtools/2.31.1--hf5e1c6e_1`).
**Call it as `command bedtools`** (or by its full path): the shell profile aliases `bedtools` to
the 2.29.1 build in `/software/team301/bedtools2`, and the alias wins over the module's PATH.
The source in `/software/team301/bedtools2/src` is 2.29.1, and the semantics below were read from
it. Each behaviour taken from that source has to be confirmed against 2.31.1 by a test before
mmbt relies on it.

## Crate

- `mmbt`, a library first, with the binary behind the `cli` feature (clap 4 derive). Edition
  2024, rust-version 1.88, MIT.
- Release profile: `lto = "fat"`, `codegen-units = 1`, `panic = "abort"`,
  `debug = "line-tables-only"`. A `fuzz` profile inherits release, with `panic = "unwind"`,
  `overflow-checks` and `debug-assertions`. cargo-dist is configured as in mmft.
- Dependencies:
  - `mmft = { version = "0.7.0", default-features = false }` (zstd through mmbt's `zstd`
    feature) for `mmft::io::input::open`, which sniffs plain, gzip, BGZF, zstd or stdin and
    inflates BGZF and gzip on several threads, and for `mmft::Out`, the buffered writer that
    writes BGZF for `--output x.gz`. Since 0.7 both take a path, with `-` for stdin or stdout;
    so do mmbt's public functions (`sort`, `merge`, `intersect`, `read_bed`, `Text::load`, any
    path-like argument); inside, `None` stands for stdin (`text::file_or_stdin`).
  - memchr, memmap2, itoa, anyhow; clap only with the `cli` feature. Threads are std scoped
    threads (`par.rs`); rayon is not used.
  - Written here rather than taken from crates: a fast hasher for chromosome names, integer
    parsing, radix sort, `%g` float formatting, and a copy of libstdc++'s `std::sort` (see the
    section on matching bedtools).

Layout:

```
src/lib.rs          public API: Chroms, Genome, Rec, Strand, readers, Index, Sweep, ops
src/chrom.rs        chromosome name interning (name -> u32 id), order tables
src/genome.rs       .fai / chrom<TAB>len / FASTA with .fai
src/text.rs         input text: mmap for plain files, chunked buffers for streams (via mmft)
src/parse/          bed.rs (BED3-12, bedGraph), gff.rs (GFF3/GTF), vcf.rs, paf.rs, region.rs, cols.rs
src/num.rs          integer parsing (SWAR), str2chrPos forms
src/fmt.rs          %g formatting (printf / iostream setprecision)
src/scan.rs         tab/newline bitmasks, 64 bytes at a time (SSE2; SWAR elsewhere)
src/rec.rs          Rec (32 bytes) and Recs (records in per-thread segments)
src/sort.rs         LSD radix sort on starts; libstdc++ introsort and priority_queue copies
src/index.rs        per-chromosome implicit interval tree (cgranges layout, in-house)
src/par.rs          batch pipeline: parallel workers, output written back in input order
src/ops/            sort, merge (+ colops: -c/-o operations), intersect (intersect, join, filter,
                    count; with bedtools' bin order), sweep (bedtools' -sorted sweep, its order
                    checks and mmbt's refusals); to come: subtract, complement, coverage,
                    closest, window, windows, slop, flank, cluster, jaccard
src/main.rs         clap definitions (one file while there are few commands)
tests/bedtools.rs   differential tests: each mmbt command against its bedtools command
tests/difftest/     their case generator and runner (also used by examples/fuzz_bedtools.rs)
benches/            bq benchmark scripts and result TSVs (no criterion; hyperfine on real data)
```

## Core types

- `ChromId(u32)`. `Chroms` interns names once and holds two orders: the genome-file order (when
  `-g` is given) and the byte-wise lexicographic order, which is the order of bedtools'
  `std::map<string>`. Without `-g`, bedtools' `-sorted` learns each file's order as it reads
  and falls back on byte-wise order only to guess (see "--sorted" below).
- Coordinates are `u64` in the API, 0-based and half-open. bedtools uses `int64_t`. Inside the
  index and the sorts, a chromosome whose largest end fits in u32 is stored as u32, which halves
  the memory traffic. This is a benchmark experiment: keep it only if it measurably helps.
- `Rec { chrom: ChromId, start: u64, end: u64, strand: Strand, zero_len: bool, line: Span }`.
  `Span` is an offset and length into the input text, so the original line is never copied.
  Other columns (name, score, the columns `-c` names) are parsed from the line only when an
  operation asks for them.
- The input text is a memory map for a plain regular file (every record borrows from it), and
  4 MiB chunks cut at a newline for compressed input or stdin. The side that is indexed (B) is
  decompressed into a single buffer and kept, because its lines are printed.
- Parsers turn the text into `Rec`s: BED and bedGraph (memchr on tabs), GFF3 and GTF (1-based to
  0-based, with type and attribute filters), VCF (`POS-1` to `POS-1+len(REF)`), PAF (query or
  target side), `chr:s-e` regions, and `--cols C,S,E[,STRAND]` with `--one-based`. Header, track,
  browser and `#` lines are skipped and kept for `--header`. Every error gives the file name and
  line number.

## Performance plan

The target is the fastest correct tool on the farm's real inputs: faster than bedtools and
bedder in wall time, at lower or equal peak memory, on 1 thread and on 8. Every claim comes from
a `bq` benchmark job.

**No per-record overhead.** No allocation, `Arc`, `Mutex`, `String` or `Box<dyn ...>` per
record anywhere in a hot loop. Records are plain `Copy` structs in flat vectors. Formats are
dispatched once per batch, as generic code, never once per record. With nothing allocated per
record, the allocator should not matter; mimalloc is considered only if a profile shows
allocator time.

**Parsing (the floor for every command).**
- Plain files are memory-mapped and parsed in place. Lines are found with memchr (SIMD), and
  fields with memchr on tabs within the line.
- Integers are parsed with SWAR (eight digits at a time), with overflow and sign checks kept off
  the fast path.
- Chromosome lookup is cached by run: compare the name with the previous line's name first (one
  memcmp on sorted input, the common case), and hash only when it changes. The hash map uses an
  in-house FxHash-style hasher over the name bytes.
- Checks for whether a line is canonical (single tabs, no CR, no leading zeros or `+`) are made
  in the same pass, so most lines can be printed by copying their bytes.

**Parallel loading of B (index path) and of single-input commands.** The map is split into one
chunk per thread, at newlines. Each worker parses its chunk into its own vectors, using local
chromosome ids. The local ids are then mapped to global ones, and records are scattered into
per-chromosome arrays laid out as separate start, end and id columns. Streams (gzip, zstd, stdin)
are decompressed by mmft on its own threads, and the chunks it produces go to the same workers.

**The A side needs no interning.** A's chromosome names are only looked up in B's table, which
is read-only by then. That makes the whole A pipeline embarrassingly parallel: one worker takes a
batch of about 64k lines and parses, queries, filters and formats it into its own output buffer.
The calling thread only writes finished buffers in batch order (`src/par.rs`, like mmft's
`par::ordered`), so the output is byte-identical whatever the thread count.

**Index.**
- Per chromosome, B is sorted by start into one array of 32-byte nodes (start, end, max end of
  the subtree, and a payload), read as an implicit augmented interval tree (cgranges/IITree
  layout, no pointers). Two nodes to a cache line: a step down the tree reads one line. With three
  separate columns instead, a 1M × 10M join took 9.5 s rather than 7.3 s (single runs on the
  shared agentic1, so rough).
- Challenger: AIList (Feng et al. 2019), which splits off long intervals and is usually faster
  when nesting is heavy. Both are written in-house, and the benchmark decides.
- Chromosomes with fewer than about 32 intervals are scanned linearly.
- When A turns out to be sorted (checked as it is read), each worker keeps a cursor and gallops
  forward from the previous query instead of descending the tree from the root. That gives
  sweep-like O(1) amortised queries without giving up parallelism.

**Sweep path.** The plan was a sweep chosen automatically when memory matters, with output that
does not depend on the path. That cannot work for `-sorted`: bedtools' sweep prints hits in B's
order and misses some that its unsorted path finds, so `--sorted` has to run bedtools' own sweep,
step for step, and the user asks for it, as with `-sorted`. That is what exists (2026-12-07,
section "--sorted" below). Both files are read as streams, so memory holds a window of each, as
in bedtools. Still planned: sweeping memory-mapped files in parallel by chromosome, split by
binary search over the lines (bedtools' answer depends on the order it reads the chromosomes in,
so each chromosome would need the state bedtools has when it reaches it).

**Hit order.** Each B record's bedtools bin key (level, bin) and record number are packed in the
node's payload, so a hit is one `u64` and an A record's hits are put in bedtools' order by
sorting those (`sort_unstable`; hits are few).

**Sorting.** Each chromosome gets an LSD radix sort on start (u32 or u64 keys), in parallel
across chromosomes. A linear scan then finds groups of tied starts. If every tie group is empty or
holds identical lines, the result is final, because any sort would print the same bytes. Otherwise
that chromosome is sorted again with the libstdc++ `std::sort` copy, from input order, to
reproduce bedtools' tie order exactly. Only chromosomes with real ties pay for it.

**Output.**
- Canonical lines are copied as bytes, and numbers are written with itoa or our `%g`.
- Per-batch buffers go to `mmft::Out`, which writes BGZF on several threads when the output name
  ends in `.gz`.
- A broken pipe ends the program quietly.

**SIMD and portability.** Release binaries must run on any x86_64 and aarch64 machine, so there
is no `target-cpu=native`. SIMD kernels use runtime feature detection (as memchr and zlib-rs
do), and the benchmarks run on the farm's real nodes.

**How we measure.**
- `hyperfine -w 1 -r 5`, in one `bq` job on one node, with binaries frozen. It reports medians
  and peak RSS (`/usr/bin/time -v`) for mmbt, bedtools 2.31.1 and bedder.
- bedder is benchmarked only through its prebuilt `bedder-static-linux-x86_64` release binary,
  never built.
- Inputs are on Lustre: irx tables, mmft dust BEDs, RepeatMasker `.out` files, an Ensembl GFF3,
  and a large random set covering the extremes (1M scaffolds, chromosome-long intervals, heavy
  nesting).
- Profiles come from `perf` (or another sampling profiler) where it is available.
- An optimisation is kept only if the golden harness still passes and the benchmark improves,
  and the results TSV is committed alongside it.

## BED input rules (bedtools 2.31.1, probed 2026-12-06)

Probed with `merge`, `intersect -wa` and `sort` on small files, and read in the 2.31.1 source.
bedtools has two readers. `merge`, `intersect` and most commands use the newer one
(`FileRecordMgr`); `sort` uses the older one (`BedFile`). mmbt's parser takes a `HeaderRule`
(`New` or `Old`) and follows whichever reader the command's bedtools counterpart uses.
- Columns are split on single tabs only. Spaces inside a column are kept (`a b` as a name).
- Header lines, newer reader: the x86_64 build's `isHeaderLine`, not the generic one in the
  source. A first byte of `#`, `>` or `!` makes a header. Otherwise the line must be longer than 4
  bytes, and then: `chrom` followed by whitespace; `chr`, a space and a digit (so `chr 1 ...` is a
  header, while `chr\t1` never is); or a prefix of `browser`, `track` or `visibility` in any case.
  Header lines are skipped anywhere in the file.
- Header lines, older reader (`sort`): lines starting with `#`, `browser` or `track`, case
  sensitive. `chr 1` and `chrom\t1\t2` are records there.
- `--header` prints the leading header: empty lines at the very start are skipped, then the run of
  header lines up to the first other line. It is printed even when the file has no records. The
  older reader keeps a `\r` in it.
- Blank lines: an empty or whitespace-only line makes the newer reader return "no record", which
  `merge` treats as the end of the input for the interval it is building. So a blank line splits a
  merged interval (the record after it carries an `after_blank` flag). bedtools' type checker
  errors on such lines among the first data lines and skips them further on; mmbt skips them
  everywhere. `sort` refuses any whitespace-only line ("less than 3 columns"); mmbt sorts the
  file and skips them.
- All trailing `\r` are dropped before a line is read. A missing final newline is fine.
- Coordinates: digits, with leading zeros (`01` prints as `1`). The newer reader goes through
  `str2chrPos`, so `-0` and forms with an exponent (`1e3`, `2.5E3`, read with `strtod` and
  truncated) are coordinates too; mmbt accepts the same. Errors: `+1`, `-1`, ` 1`, a bare `-`;
  end before start; fewer than 3 columns; a line with a different number of columns from the
  first record; an empty column (`\t\t`, or a trailing tab).
- Coordinates above 2^32 are fine. A zero-length interval `chr1 5 5` does not overlap `10-20`.

Deliberate divergences: inputs bedtools refuses, or reads in a way that depends on where in the
file a line is, which mmbt reads one way. Every input bedtools accepts gives the same output.
- `sort`: a trailing tab or empty last column (bedtools sort drops it; mmbt errors, as the newer
  reader does); exponent coordinates (bedtools sort's `stoll` reads `1e3` as 1; mmbt errors);
  whitespace-only lines (bedtools errors; mmbt skips them); a 12-column file whose first record
  has non-numeric columns 7 and 8 (bedtools sort crashes in `stoll`; mmbt sorts it).
- Blank or whitespace-only lines among the first data lines (bedtools errors; mmbt skips them).
- `intersect` and the commands like it: a zero-length B record at 0 (bedtools stops, "illegal bin
  number -1"; mmbt treats it as `[-1, 1)`). mmbt refuses `-r` and `-e` without `-f`, which
  bedtools ignores, and B records ending past 34.3 Gb, where bedtools' bins break down.
- When bedtools fails, mmbt fails too, but writes nothing: it checks the whole input before
  writing. bedtools may have flushed a header and part of its 16 KB output buffer by then.

## Matching bedtools: what the source shows (2.29.1; confirmed on 2.31.1 where marked)

- **Hit order without `-sorted` follows bedtools' bins, not position.** `BinTree::getHits` walks
  8 bin levels from finest to coarsest (first shift 14, next shift 3, offsets
  `_binOffsetsExtended`; the 32678 written there, not 32768, is copied as is). At each level it
  walks bins in ascending order, and within a bin it keeps B's file order. `-sortout` sorts the
  hits instead. Confirmed on 2.31.1 (fixed cases and the intersect differential tests).
- **`sort` ties are unspecified.** `bedtools sort` puts each chromosome's records in a vector in
  input order and calls `std::sort` with `sortByStart`. That compares the start only, plus one for
  zero-length intervals (`bedFile.cpp`), with no tie-break and no stable sort. Records with the
  same start therefore come out in the order libstdc++'s introsort leaves them: threshold 16,
  median of three, unguarded partition, heapsort at depth 2·log2(n), then the final insertion
  sort. mmbt reproduces that algorithm for chromosomes with real ties (see "Sorting" above).
  Chromosomes come out in `std::map` order, which is byte-wise, or in `.fai` order with `-faidx`.
- **Zero-length intervals** (`start == end`) are widened to `[start-1, end+1)` when parsed
  (`Record::adjustZeroLength`) and narrowed back for output (`undoZeroLength`). This widening
  affects overlap tests, overlap base counts and fractions. mmbt keeps the original coordinates
  plus a `zero_len` flag and widens only inside the overlap test, matching bedtools where it
  reports. A start of 0 gives -1, so it has to be handled.
- **Touching intervals** (`minEnd == maxStart`) do not overlap unless one of them has zero length
  (`Record::sameChromIntersects`). After widening, that is simply `bs < ae && as < be`.
- **`-f`/`-F`/`-r` fractions use `float` (f32)**, not exact arithmetic:
  `(float)overlap / (float)len >= f`, with `f` itself parsed into a float. The brief's "integer
  arithmetic" would differ from bedtools near the boundary, so mmbt does the same f32 arithmetic
  to match.
- **Strand:** an unknown strand (`.` or missing) is never the same as, or opposite to, another
  strand under `-s`/`-S`.
- **Number formatting:** summaries such as `merge -o mean` print with C++
  `setprecision(10)` (`-prec` changes it), which is `%.10g`; `distinct_sort_num` uses the stream
  default, 6. Rust has no `%g`, so `fmt.rs` implements it: exact conversion through
  `{:.*e}` (ties to even, as glibc), plus two fast paths that give the same bytes. Whole numbers
  go through itoa. For precisions up to 15 and normal numbers, the shortest round-trip digits are
  rounded instead, except when the digit after the cut is a lone 5. A test checks the fast paths
  against the exact one on 200,000 values at 12 precisions; this made `merge -o sum` 3.5x faster.
- **Records are printed field by field, not copied:** bedtools parses the fields and prints them
  again joined by tabs, so `0100` comes back as `100`. mmbt copies the original line when the
  parser has found it canonical; otherwise it prints the line the way bedtools does. Tests cover
  CRLF, trailing tabs, spaces as separators, leading zeros and `+` signs.
- To do as each command is built: `closest` ties and `-D` reference frames, `coverage` output
  precision, and `jaccard`'s header and precision.

## sort and merge: how they match bedtools 2.31.1

- **sort** (`ops/sort.rs`): records are grouped by chromosome (counting scatter), and each
  chromosome is ordered by start in parallel, largest first. A chromosome already in order is
  left as it is; otherwise a radix sort on `start << 32 | index` runs, and if a tie group holds
  lines that differ, `sort::std_sort` (the libstdc++ introsort copy) reruns from input order on
  starts only, so ties land where bedtools puts them. Zero-length records sort by their written
  start. Chromosomes come out in byte order, or in `-g` order (a missing chromosome is an
  error). Output is formatted in 64K-record pieces on all threads and written in order
  (`par::ordered`).
- **merge** (`ops/merge.rs`): one sequential pass checks the sort order (a chromosome may not
  come back; starts may not go down, compared as written) and notes cut points at group starts
  about 64K records apart. The pieces are then merged and printed in parallel. Zero-length
  records count as `[s-1, e+1)` when joining; a record joins if its start is at most the group's
  end plus `-d`. A group of one prints its record's coordinates, a larger group the first
  record's widened start and the largest widened end. `-S +/-` merges one strand; records of
  the other strand still close a group when they are past it.
- **merge -s** runs bedtools' own procedure (`FileRecordMergeMgr::getNextRecord`): three priority
  queues (forward, reverse, unknown) ordered by chromosome name, widened start and widened end,
  a "no record" for each blank line, and unknown-strand records dropped. That fixes the order
  of the output, which is not sorted. It runs on one thread.
- **Strands exist** only if the first record says so: 6 or more columns with `+`, `-`, `.` or
  `*` in column 6. With 4 or 5 columns and a numeric last column, a stranded merge is an error
  (bedtools reads the file as bedGraph-like).
- **Column operations** (`ops/colops.rs`, bedtools' `KeyListOps`): values are the column's text.
  Numeric operations accept what `isNumeric` accepts (digits, `+-.eE`, at least one digit) and
  read it with `atof`; anything else is NaN, prints as `.`, and gives a warning naming the first
  such value. `mean`, `stdev` and `sstdev` divide by the count as a `float`. In `stdev` and
  `sstdev`, `sum += diff * diff` is one fused multiply-add (`mul_add`): the reference binary (the
  farm's spack build for x86_64_v3) has GCC's default `-ffp-contract=fast` fuse it. A bedtools
  built for plain x86-64 (the 2.29.1 here has no FMA instructions) rounds twice, and can differ
  in the last digit at `--prec` 15; at the default 10 that needs a value within about 1e-16 of a
  rounding boundary. The LSF fuzz runs found this (7 of 400,000 cases, all at `-prec 15`). `median` sorts with `std::sort`. `mode` and
  `antimode` walk a `std::map` in key order with strict comparisons. `distinct_only` puts the
  delimiter before every key but the map's first, printed or not. `freqasc`/`freqdesc` sort by
  count stably and print `value:count`. Columns and operations pair as bedtools pairs them (one
  of either applies to all of the other; otherwise the counts must match). An empty result
  adds no tab.

## intersect, join, filter and count: how they match bedtools 2.31.1

These are the output modes of `bedtools intersect -a A -b B` without `-sorted` (`ops/intersect.rs`),
read in the 2.31.1 source (`intersectFile`, `BinTree`, `Record`, `RecordOutputMgr`,
`FileRecordTypeChecker`) and probed on 2026-12-06.
- **B is held in memory**, one tree per chromosome (see Index above), over widened coordinates
  (zero-length records as `[s-1, e+1)`). Each A record's query is then exactly bedtools' overlap
  test. A is read whole and cut into 64K-record pieces, answered and printed in parallel and
  written in order. In a piece whose records are not in order, the queries run in chromosome and
  start order (neighbouring queries share tree nodes in the cache), the hits are kept per record,
  and printing follows A's order.
- **Hit order:** bedtools' bin level, bin number, then B's file order (above). The bin key is
  computed once per B record. A zero-length B record at 0 (`[-1, 1)`) has no bin and makes
  bedtools stop ("illegal bin number -1"); mmbt puts it in the coarsest bin. B records ending past
  32678 << 20 (34.3 Gb), where bedtools' bins of different levels collide, are refused.
- **What is printed** (`reportOverlapDetail`): the overlapping part is `max(a.start, b.wstart)`
  to `min(a.end, b.wend)`: A's written coordinates against B's widened ones. So a zero-length A
  prints itself, and a zero-length B inside A prints `[s-1, s+1)`. `-wo` counts `min - max` bases,
  less 2 when B has zero length (so 0, -1 or -2 for touching cases); a zero-length A gets no
  correction, because bedtools has already narrowed it back by then. Records print field by field,
  as everywhere (`01` becomes `1`).
- **The empty B record** of `-loj`/`-wao` depends on B's type, set by its first record: BED3
  `. -1 -1`; BED4 and bedGraph add `.`; BED5 `. -1`; BED6 `. -1 .`; BED12 the BED6 fields then six
  `.`; BED6-plus and other files a `.` for every column after the third. An empty B file counts
  as BED3.
- **Types** (`FileRecordTypeChecker`): 4 columns with a numeric fourth is bedGraph; 5 with a
  numeric fifth BED5; 6 with `+ - . *` in column 6 BED6; 12 with that strand and numeric columns
  7, 8 and 10 BED12; 6 or more with a strand BED6-plus; anything else BED-plus. Only BED6, BED12
  and BED6-plus records carry a strand; elsewhere it is unknown, and an unknown strand never
  matches under `-s`/`-S`.
- **`-s`/`-S` refusals:** bedtools checks that every file "has strands" with
  `recordTypeHasStrand`, which asks whether the type is a key of a table, not what the table says.
  BED3 and BED4 are keys (with `false`), so they pass and then match nothing; BED5 and bedGraph
  are missing, so they are refused. mmbt does the same, as `merge -s` already did.
- **BED12 numbers:** in a file typed BED12, bedtools reads columns 7, 8 and 10 of every record
  with `str2chrPos` and stops at one that is not a number (`[-]digits`, or digits with an exponent
  `strtod` reads to the end). `check_bed12` makes the same check, for merge too.
- **Fractions:** `-f`/`-F` are parsed as doubles and kept as floats; the test is
  `(float)overlap / (float)len >= f` on widened lengths, `-r` copies `-f` to `-F`, `-e` takes
  either. bedtools refuses `-F` with `-r`, and `-e` with `-F` but no `-f`.
- **Touching records with `-e` and `-f` alone:** `-F` keeps its default of 0, so a B record that
  only touches A (overlap 0) passes as `0 >= 0`. bedtools finds one only in the bins it scans for
  A, those of A's own span (`s` to `e-1` at each level), so a touching record on the other side
  of a bin boundary is not reported. mmbt queries one base wider and keeps a touching record only
  if its bin is one bedtools scans (`bin_scanned`). Found by reading the source on 2026-12-07,
  after the 34953f7 commit (its tests gave `-e` only with `-F`); now fixed cases, including one at
  the 16 kb boundary, and part of the generator.
- **Headers:** `--header` prints A's header, also when nothing else is printed.
- bedtools warns on stderr when chromosome names mix `chr1` and `1` styles; mmbt does not (stdout
  is the same).
- Not yet: `-split`, several B files (`-names`, `-filenames`, `-C`), GFF, VCF and BAM inputs.

## --sorted: how it matches bedtools -sorted

`--sorted [-g G]` runs bedtools' sweep (`NewChromSweep`) in place of the tree, in all four
commands, and prints what `bedtools intersect -sorted [-g G]` prints (`ops/sweep.rs`, read in the
2.31.1 source and probed on 2026-12-07). The sweep reads B once, in step with A. A B record waits
as the current record until A reaches it, and the records A may still reach sit in a cache in file
order. For each A record the cache is scanned first: records A has passed are dropped, and the
scan stops at the first record that starts after A and does not overlap it. Then B is read on
while its records start before A's end.
- **Hit order** is B's file order. `--sort-hits` sorts by start and end with the same `std::sort`
  as `-sortout`.
- **Missed hits.** "Passed" and "starts after" compare widened coordinates, but the files are
  sorted only by the written start. Next to records with the same start, a zero-length record on
  either side can be dropped early or never reached, so bedtools misses hits that its unsorted path
  reports. With `-e` and `-f` alone, a record that only touches A's end is never reached, and one
  that touches A's start is found only when it is read for that A record. mmbt reproduces all of
  this.
- **Early stop:** unless every A record needs an answer (`-v`, `-c`, `-wo`, `-wao`, `-loj`),
  bedtools stops reading A when B is used up.
- **Chromosome order.** With `-g` the genome file gives it, and a chromosome missing from the file
  is an error. Without `-g`, bedtools learns each file's order as it reads. When A moves to a
  chromosome B has not reached, it decides whether B is ahead or behind from A's order so far, or
  by comparing names when it has to guess. It stops when the two files order two chromosomes
  differently, or when names go down after it had assumed name order. At the very end, after its
  output, it fails if B has a chromosome A lacks. mmbt makes the same checks at the same points,
  so it fails where bedtools fails, and like bedtools it may have printed part of the output by
  then.
- **Sort checks:** each file must be sorted by chromosome, then written start (zero-length
  records included), and a chromosome may not come back. mmbt checks every record of both files
  as it reads them, also the parts bedtools never reads (B after A is used up, with `-g`).
- **Blank lines:** bedtools' reader returns "no record" at an empty line, and the sweep takes that
  as the end of the file. In A it cuts the output there (exit 0); in B the later records are never
  compared; before the first record it leaves the file empty. mmbt gives the same output where this
  changes nothing and refuses where it does. A line of spaces makes bedtools fail on the type
  check, and mmbt fails too.
- **Refusals,** where bedtools exits 0 with a wrong answer. mmbt stops with a message that names
  the line and says what to change (sort both files the same way, give `--genome`, remove the
  blank line, or leave out `--sorted`):
  - the chromosome order makes bedtools skip a chromosome both files have (for example A on
    chr2 then chr1, B on chr1: chr1 is never compared);
  - a blank line hides A records that would print, or B records that would be hits;
  - with `-e` and `-f` alone, a B record that only touches A's start is a hit that `masterScan`
    frees at once while it is still in the hit list; the next B record read takes its memory and
    is printed in its place (found by the generator). Counts stay right, so this is refused only
    where the output shows B;
  - with `-g`, bedtools stops reading when A is used up, so it never sees disorder or unknown
    chromosomes in the rest of B; mmbt checks them anyway.

  Reading as a stream, mmbt cannot always tell whether bedtools' answer is wrong for the first
  two (that takes a chromosome's records in both files), so it refuses where the answer may be
  wrong, at the first A record where it can tell:
  - A starts a chromosome while B's cursor is on it but past its first record, or elsewhere
    while B has records on it (bedtools passed them, or never reaches them), or B shows a
    chromosome A has already gone through;
  - an A record after a blank line would print: mmbt sweeps on past the blank line to see (and
    refuses where that sweep itself cannot be sure);
  - after a blank line in B, an A record reaches B's record after the blank line, or is on a
    chromosome B has records on after it.

  Files both sorted by name, or both in the order of a genome file given with `-g`, without
  blank lines between records, are never refused for these. Another order shared by both files
  is not enough without `-g`: where A reaches a chromosome B has not shown, bedtools guesses by
  name and may pass B's records on it. (Until 2026-12-07 mmbt read both files whole, swept each
  doubtful chromosome again on its own and refused only where the output differed; the streaming
  sweep refuses some of those inputs whose output was right.)
- **`-g` without `-sorted`:** bedtools only checks that the genome file has every chromosome
  (not the order, nor ends past a chromosome's length), and so does mmbt.
- **Other divergences:** mmbt's genome file reader refuses duplicate names and one-field lines and
  accepts spaces as separators; both refuse a chromosome of length 0.
- **Memory and threads:** both files are read as streams (`stream.rs`): a reader thread per file
  cuts 1 MiB chunks of whole lines, the pool threads parse them, and the sweep runs on a thread of
  its own over the parsed chunks, in order. Each chunk of A goes back to the pool with its hits
  to be printed, and the main thread writes the printed chunks in order. Memory holds a few chunks
  of each file per thread, the chunks of B whose records are still in the sweep's cache (when a
  long B record would hold more than a few chunks back, the lines of cached records are copied
  out and the chunks freed), and the output in flight. With `-j 1` it all runs on one thread.

## index and query: how they match tabix (htslib 1.19)

`src/tabix/` ports htslib 1.19 function by function, from its sources (tbx.c, hts.c, bgzf.c,
khash.h), and every behaviour below was checked against the tabix 1.19 binary.

- **Which lines are records** (`parse.rs`, `tbx_parse1`): columns split on tabs, and a NUL also
  ends a column. Numbers are read with C's `strtoll(s, NULL, 0)`, so leading spaces (even across
  a tab), signs, octal (`010` is 8) and hex (`0x10`) count, and reading stops at the first other
  byte. A line that does not parse is passed over when indexing. Header lines are the first
  `skip` lines and those starting with the comment character; with the BED preset mmbt also takes
  `track` and `browser` lines before the first record as header lines (below). A trailing `\r` is
  dropped, as `bgzf_getline` does.
- **VCF records** (`parse.rs`, the `TBX_VCF` branch of `tbx_parse1`; `tbx_conf_vcf` is columns 1
  and 2, 1-based, comment character `#`): POS of 0 or less is read as 1, as GFF's start is. The
  end is POS plus the length of REF (column 4); an empty REF leaves it at 1, before the begin, an
  error in both tools. INFO (column 8) can move the end: htslib looks for `END=` at the start of
  INFO, else for the first `;END=`, so `SVEND=5` alone is no END but `SVEND=5;END=900` is. A
  value of `.` is no END, anything else is read with `strtoll` (`END=x` is 0, `END=0x200` is 512),
  and an END at or before POS is ignored with a warning, tabix's once and mmbt's with the count
  and the first line. A line needs only its first two columns to be a record. `mmbt index` picks
  this preset for names ending `.vcf` (also `.gz`, `.bgz`) and, as tabix does by content, for
  files whose first line starts `##fileformat=VCF`.
- **A VCF's CSI index** (`build.rs`, `adjust_max_ref_len_vcf` and `adjust_n_lvls` in tbx.c and
  hts.c): tabix sizes it from the header, not for 100 Gb sequences as for BED and GFF. The longest
  `##contig` length (htslib reads the first `length` after `##contig`, skips spaces and `=`, then
  a base-10 number, so `ID=length7` reads as 7), plus 256, sets the number of levels; a header
  with no lengths gets 100 Gb. At min_shift 14, contigs under 2^32 bases give 6 levels where BED
  gets 8. A record past what the header allows is refused by both, and mmbt's message names the
  header. htslib counts bins as `((1 << (3 * n_lvls + 3)) - 1) / 7` in a C `int`, which overflows
  at 10 levels: tabix then writes a broken index (at 10 levels its pseudo-bin is numbered 1, a real
  bin, and no bin gets its offset or is merged), so mmbt refuses such a header and suggests a
  larger `--min-shift`.
- **Offsets** (`bgzf.rs`): `bgzf_tell` after a line that ends with the last byte of a block is the
  next block's start (offset 0), which may be an empty block; reading passes over empty blocks;
  after a seek the offset in the block is kept until the block is read. The builder computes the
  tells from the block table rather than reading through a cursor, so its workers can inflate
  blocks in parallel.
- **Bins** (`build.rs`, `hts_idx_push` / `hts_idx_finish`): range checks (2^29 for a `.tbi`), the
  error cases (a sequence coming back, records out of order, an end before its begin), the linear
  index, the pseudo-bin, `update_loff`, and `compress_binning`, which merges bins spanning under 64
  kb of compressed data into their parents. Bins are written in the order of htslib's hash table,
  so `khash.rs` is a port of khash for u32 keys (same sizes, probing, resizing and deletion), and
  `compress_binning` visits the buckets in htslib's order, which decides which chunks end sorted.
  A CSI index of a BED or GFF file gets enough levels for 100 Gb sequences, as tabix's does.
- **Reading an index** (`index.rs`, `idx_read_core`): a `.tbi`'s linear index is filled as htslib
  fills it (zeros after the first entry that is not zero, then unset entries from the right), and
  each bin's `loff` is set from it. FILE.csi is looked for before FILE.tbi.
- **Queries** (`query.rs`, `hts_itr_query` / `hts_itr_next`; `region.rs`, `hts_parse_region`):
  the smallest offset from the bins left of the region and the linear index, the largest from the
  first bin to its right, the bins overlapping the region (both of htslib's ways to list them),
  then the chunks sorted, nested ones dropped, overlaps trimmed and chunks meeting in a block
  joined. Reading stops at the first record past the region or on another sequence. Region strings
  take `{name}` quoting, a whole name containing a colon (an error if ambiguous), commas, k/M/G,
  decimals and exponents, `chr:-100` (1-100), `chr:100-` (to the end), `chr:0-10` (from 1), a
  trailing comma. Lines are printed as tabix's `puts` prints them: up to a NUL, then a newline.
  `--header` prints the leading lines starting with the comment character (and, for BED, `track`
  and `browser` lines). A VCF query finds a structural variant by its END, since the index holds
  each record's whole span.

Where mmbt differs from tabix, on purpose:

- `track` and `browser` lines at the top of a BED file are header lines. tabix takes them for
  records it cannot parse, so its first chunk starts before them, and every query reaching them
  fails ("Failed to parse TBX_GENERIC, was wrong -p [type] used?", exit 1). The index of such a
  file differs from tabix's (the first record's offset), and tabix reads it and queries it fine.
- A query passes over lines in the chunks it reads that are not records, and warns with their
  count; tabix stops with an error at the first.
- The region `.` always starts at the first record. tabix seeks there only when that offset is
  not 0, so after another region it carries on from where that region stopped.
- A region tabix cannot use (an unknown sequence, an empty or malformed range) is passed over
  with a warning; stdout is the same as tabix's.
- Without `--preset`, files named `.gff`, `.gff3` or `.gtf` (also `.gz`, `.bgz`) are read as GFF,
  `.vcf` and files starting `##fileformat=VCF` as VCF, and everything else as BED; tabix reads
  unknown names as GFF (tabix knows only `.gff.gz`, `.bed.gz` and `.vcf.gz` among them), and also
  tells BAM, CRAM and BCF by content, which mmbt does not index.
- `--regions FILE` takes a BED file, each line a region in file order; it is not `tabix -R`.
- `mmbt index` refuses a file that is plain gzip, not BGZF, and says how to make one.

Speed and memory.

- Indexing: blocks are inflated and lines parsed (`parse1`) on worker threads, 32 blocks a job
  (`par::ordered`; a worker inflates into its job's buffer, sized exactly, and appends a table of
  parsed lines); the main thread does what depends on order (line numbers, header rules, bins).
  The index is streamed into a BGZF writer on all threads (its compressed bytes need not match
  tabix's). Columns of plain digits are read eight at a time (`num::parse_coord_in`, which reads
  the words before a field or, near the start of a line, those after it); anything else goes
  through the `strtoll` port.
- One sequence at a time: htslib keeps every sequence's hash table of bins until the end, then
  fills the linear index, sets each bin's `loff` and merges small bins. A sorted file never
  returns to a sequence, so mmbt does those steps for a sequence as soon as the records move on
  to the next one, and frees its table; `loff` is set then, so the table's values are only the
  chunk lists. On 4M dust intervals (CSI) peak memory went from 41 to 32 MB on one thread (tabix
  26 MB); on 1M BED lines from 35 to 25 MB (tabix 25 MB).
- Merging small bins: htslib looks each parent up in its hash table, whose deleted slots make
  lookups walk far once most bins have been merged (dense short intervals, deep CSI). mmbt takes
  the bins out in the table's order once (merging inserts nothing, so that order is fixed) and
  merges over that list with a map for parents: the same result, in the same order. On 4M dust
  intervals (CSI) this took the build from 3.57 s to 1.03 s on one thread (tabix 2.73 s).
- Queries: the cursor keeps inflated blocks (10 MB, used longest ago dropped first, as much as
  tabix keeps). A sequence's bins are built from the index only when a query first needs them
  (`Ref` is lazy; reading checks the whole index): a query of one region went from 185M to 82M
  instructions and 4,860 to 1,790 page faults. With `-j`, the first block of each chunk of the
  next regions that reading will most likely reach (up to 64 blocks) is inflated on all threads
  before they are read. With a `.tbi`, those are the first chunk and the chunks starting before
  the linear index's entries for the two windows after the region, where the first records past
  it lie: reading stops at the first of those. In a VCF, half of a region's chunks hold
  structural variants in larger bins and lie beyond that point; on 5M VCF records, 1,000
  regions of 10 kb inflated 1,777 blocks ahead of reading, of which 971 were read, and now 965,
  all read (6 threads: median 116 to 80 ms, CPU 275 to 170 ms, on farm22-agentic1). A CSI index
  has no linear index, and reading starts at a bin's start and passes most chunks, so all are
  inflated ahead, as before. Where reading
  goes on past the blocks held, the cursor inflates the next ones together, one block at first,
  then twice as many each time, up to the chunk's end. A chunk can end far beyond where its
  region's records stop (with 10M lines, a 10 kb region's chunks lie in 8 Mb bins, about 18
  blocks long), so inflating whole chunks ahead did seven times the work and was slower on six
  threads than on one. Reading stays on one thread and in order, so the output is the same at any
  thread count (the differential test queries on 1 and 3).
- Memory: inputs are mapped, and the pages read are given back as reading goes (MADV_DONTNEED on
  the shared, read-only map, which re-reads the file if touched again): after each indexing job
  and every 16 MB of the block scan; in a query, the span of the blocks inflated (by the cursor
  or ahead of it) each time they add up to 4 MB, as inflated blocks need their pages no more.
  Without it, indexing a 130 MB file peaked at 164 MB on one thread, the whole file counted as
  resident (as LSF counts it); a first version that gave pages back only for blocks the cursor
  inflated itself held 155 MB when reading all of that file on six threads.

## Command line

Positional inputs, one command per output mode, and the same flags everywhere.

| mmbt | bedtools 2.31.1 |
|---|---|
| `mmbt sort F [-g G]` | `sort -i F [-g G / -faidx G]` |
| `mmbt merge F [-d N] [-s] [-c 5 -o mean]` | `merge -i F ...` |
| `mmbt intersect A B [--whole]` (the overlapping part of A, or all of it) | `intersect -a A -b B` / `-wa` |
| `mmbt join A B [--bp] [--keep-unmatched] [--part]` | `intersect -wa -wb` / `-wo` / `-loj` / `-wao` / `-wb` |
| `mmbt filter A B [--invert]` | `intersect -u` / `-v` |
| `mmbt count A B` | `intersect -c` |
| any of the four `--sorted [-g G]` | `intersect -sorted [-g G]` |
| any of the four `-g G` | `intersect -g G` (chromosomes checked only) |
| `mmbt subtract A B [--whole]` | `subtract` / `-A` |
| `mmbt complement F -g G` | `complement -i F -g G` |
| `mmbt coverage A B` | `coverage -a A -b B` |
| `mmbt closest A B [-d] [-t first]` | `closest` |
| `mmbt window A B -w 1k` | `window` |
| `mmbt windows -g G -W 10k [-s 5k]` (as in `mmft windows`) | `makewindows` |
| `mmbt slop`, `flank`, `cluster`, `jaccard` | same names |

Shared flags: `-g/--genome` (a `.fai`, a `chrom<TAB>len` file, or a FASTA with a `.fai`),
`-s`/`-S` strand, `-f`/`-F`/`-r`/`-e` fractions, `-j` threads (default `$LSB_DJOB_NUMPROC`,
else 8), `--output FILE` (`.gz` writes BGZF), `--header`, `--sort-hits`, and sizes such as `10k`,
as in mmft. Unlike bedder, a genome file is optional; it is needed only for chromosome order and
lengths. The output file has no short flag because `merge` (and later `groupby`-like commands)
keep bedtools' `-c COLS -o OPS`; `--delim` and `--prec` are long only. `-d` takes sizes
(`-d 1k`) and negative values.

Run log (2026-12-14, mm-io 0.2's `mmio::log`, as every mm* tool): stdout is only the data; stderr
has a start line, progress for work over 2 s, details with `--verbose`, and a summary with wall
time, CPU and peak memory, then any error as `mmbt: error: ...`. `main` starts it after parsing
(a bedtools command line and clap's errors exit 2 before it starts) and ends every run through
`Run::fail`/`Run::exit`, a closed stdout with status 0. The library emits only details and
progress, as mmio asks of libraries: `read FILE: N records (SIZE)` per whole file read, `indexed
N records of B`, the records each stream read; progress over A's records (whole-file overlap,
added once per 64K-record piece) or over the bytes of both files (`--sorted`, a counting reader
inside each stream's chunk reader, against the two sizes when both are plain files; for gzip,
zstd or stdin a count and rate only, as mmft decodes gzip from a map and the compressed bytes
cannot be counted), and over the bytes of a compressed file or stdin read into memory. mmio's
shared `LogArgs` is not used: its `-v` would clash with `filter -v` (`--invert`, bedtools'
`-v`), so mmbt has `--verbose` long only, `-q/--quiet` and `--log FILE`. The `--log` argument
has its own clap id (`log_file`): with the field's default id `file` it shared `Io::file`'s, and
the input became the log file, emptied before it was read (found in testing; `tests/cli.rs` and
a parse test in `main.rs` now check it, and a `--log` file that is an input or the output is
refused; mm-io 0.2.1's `init` refuses an input as the log file too). mmio 0.2.1's
`LongLogArgs` (long-only flags, made for mmbt) is not used either: it has no `-q`, which every mm*
tool has and which clashes with nothing in mmbt. The run log costs nothing measurable: see "Run
logging against main" in the performance log.

The differential tests (`tests/difftest/mod.rs`) write each case's mmbt and bedtools command
lines side by side, so the mapping in this table is tested. A hidden `--bedtools` flag that
prints the matching bedtools command is still an option for later.

## From bedder-rs (quinlan-lab, v0.2.1, read 2026-12-06, not built)

bedder is a general sweep over any number of sorted streams, with user-defined columns written
in Python.
- **Taken:**
  - Compacting the sweep queue when a long interval traps expired entries
    (`COMPACTION_THRESHOLD`).
  - The idea of seeking ahead in indexed B files when A is sparse, for later, with tabix.
  - Its edge-case tests as a checklist: bookended intervals, an interval beyond the chromosome
    end, out-of-order input, zero-length intervals, and `closest` at a chromosome boundary, with
    too few intervals, or with all intervals before.
- **Avoided:**
  - Python built in (pyo3 is a required dependency, configured at build time).
  - rust-htslib built statically with curl, and noodles.
  - An `Arc<Mutex<Position>>` per interval, `Box<dyn PositionedIterator>` streams, and a
    `BinaryHeap` of positions.
  - Chromosome names as strings on every record.
  - A required genome file.

## Performance log

Single machine timings are rough (farm22-agentic1 is shared; load 8-15). Quotable numbers come
from `bq` jobs. Input: a synthetic BED6 of 10M lines (503 MB), parsed with `mmbt parse`.

| change | 1 thread | 8 threads | kept |
|---|---|---|---|
| baseline: memchr2 per separator, copied number fields | 1.22 s | 0.36 s | replaced |
| 64-byte tab/newline bitmasks (SSE2; SWAR elsewhere) | 1.01 s | 0.35 s | yes |
| numbers read as words in place; word compare of names | 0.96 s | 0.32 s | yes |
| `MADV_HUGEPAGE` on record buffers | 22 s (sys 21 s) | 3.4 s | **no**: THP `defrag=madvise` here compacts memory on every fault |
| `MAP_POPULATE` on the input map | 1.1 s | 0.40 s | no gain |
| records kept in per-thread segments (no concatenation copy) | 1.0 s | 0.31 s (sys 470 → 270 ms) | yes |

`wc -l` on the same file takes 0.22 s. The remaining cost is about 64 ns of user time per line in
the parser loop, plus page faults on the mapped input and the record vectors. Next candidates,
measured only in a job: processing a line from its masks in one step, rather than one separator
at a time, and AVX2 masks.

### sort and merge against bedtools 2.31.1 (2026-12-06)

`benches/sort_merge.sh` in bq job 103612 (node-13-25, 6 cores; the node's load average was
about 220, so single runs vary). Mean of 3 runs after a warm-up; peak memory in MB. Every mmbt
output was byte-identical to bedtools'. synth: 10M random BED6 lines (388 MB). dust: 14,254,628
`mmft dust` intervals of the Adonis annua assembly (438 MB, 7,367 sequences). Results:
`benches/results/sort_merge.2026-12-06.tsv`.

| task | bedtools | mmbt 1 thread | mmbt 6 threads | memory: bedtools / mmbt |
|---|---|---|---|---|
| sort synth (GNU sort -k1,1 -k2,2n, 6 threads: 15.5 s) | 26.1 s | 5.0 s | 1.6 s | 3,972 / 1,084 |
| sort dust, shuffled (GNU sort: 15.3 s) | 50.1 s | 5.5 s | 2.1 s | 4,554 / 1,437 |
| merge synth | 7.3 s | 2.0 s | 0.62 s | 5 / 690 |
| merge synth `-c 5,4 -o mean,collapse` | 21.1 s | 3.6 s | 1.1 s | 5 / 698 |
| merge synth `-s -c 6 -o count` | 10.8 s | 3.4 s | 2.2 s | 5 / 987 |
| merge dust | 12.0 s | 2.5 s | 0.92 s | 6 / 882 |
| merge dust `-d 100 -c 1 -o count` | 18.4 s | 3.3 s | 1.1 s | 6 / 878 |

mmbt is 3-9x faster on one thread and 5-23x on six. `merge -s` gains least from threads: only
its parsing runs in parallel, the three-queue simulation does not. Memory is the cost: bedtools
merge streams in a few MB, while mmbt holds the input text (mapped) and 32 bytes per record,
about 70 bytes per input line here. A streaming merge (parse a chunk, merge, print, repeat) would
bring that down to a constant and is the obvious next step if inputs of hundreds of millions of
lines matter; sort needs the whole input in any case, and uses a quarter of bedtools' memory.

### intersect, join, filter and count against bedtools 2.31.1 (2026-12-06)

`benches/intersect.sh` in bq job 112436 (node-13-11, 6 cores, load average about 195), binary
`target/bench/mmbt-ix2`. Mean of 3 runs after a warm-up; peak memory in MB. Every mmbt output was
byte-identical to bedtools'. Neither tool was given sorted input or `-sorted`. synth: A is 1M
random BED6 lines (lengths 1 + exponential(2000)), B is 10M (lengths 1 + exponential(300)), on the
same 24 chromosomes, unsorted. dust and win: the 14,254,628 `mmft dust` intervals of the Adonis
annua assembly and its 1,412,982 10 kb windows. Results: `benches/results/intersect.2026-12-06.tsv`.

| task (bedtools flags) | output lines | bedtools | mmbt 1 thread | mmbt 6 threads | memory: bedtools / mmbt 1 / mmbt 6 |
|---|---|---|---|---|---|
| synth `intersect` () | 7,950,107 | 47.8 s | 5.2 s | 2.6 s | 3,287 / 1,079 / 1,288 |
| synth `intersect --whole` (`-wa`) | 7,950,107 | 43.4 s | 4.6 s | 2.3 s | 3,287 / 1,079 / 1,317 |
| synth `join` (`-wa -wb`) | 7,950,107 | 51.3 s | 5.5 s | 2.7 s | 3,287 / 1,098 / 1,454 |
| synth `join --bp` (`-wo`) | 7,950,107 | 50.3 s | 5.4 s | 2.6 s | 3,287 / 1,100 / 1,506 |
| synth `join --keep-unmatched` (`-loj`) | 8,017,263 | 52.2 s | 5.2 s | 2.4 s | 3,287 / 1,098 / 1,448 |
| synth `join -f 0.5 -r` | 256,804 | 45.1 s | 3.4 s | 1.8 s | 3,287 / 1,053 / 1,078 |
| synth `join -s` | 3,974,927 | 49.4 s | 4.6 s | 2.4 s | 3,287 / 1,073 / 1,274 |
| synth `filter` (`-u`) | 932,844 | 45.3 s | 3.7 s | 2.0 s | 3,287 / 1,062 / 1,113 |
| synth `filter --invert` (`-v`) | 67,156 | 42.8 s | 3.7 s | 2.2 s | 3,287 / 1,060 / 1,095 |
| synth `count` (`-c`) | 1,000,000 | 39.1 s | 3.2 s | 1.7 s | 3,287 / 1,062 / 1,110 |
| `count` A win, B dust (`-c`) | 1,412,982 | 12.1 s | 2.9 s | 2.0 s | 4,728 / 1,385 / 1,408 |
| `join` A dust, B win (`-wa -wb`) | 14,298,946 | 30.0 s | 3.5 s | 1.1 s | 529 / 989 / 1,032 |

mmbt is 4-13x faster on one thread and 6-27x on six. Six threads only about halve the one-thread
time on synth; where the rest goes has not been measured yet (the node was heavily loaded, and
hyperfine flagged outliers in four tasks). mmbt holds both files in memory and bedtools only B, so
in the last row, where A is ten times the size of B, mmbt uses about twice bedtools' memory. In
every other row it uses a third or less. Streaming A in pieces would make mmbt's memory depend on
B alone; that belongs with the sweep path.

### --sorted against bedtools -sorted (2026-12-07)

`benches/intersect.sh` with `SETS=sorted`, in bq job 169296 (node-13-25, 6 cores, load average
about 240), on the `sweep` branch build. Mean of 3 runs after a warm-up; peak memory in MB. Every
mmbt `--sorted` output was byte-identical to bedtools `-sorted`. synth: the same files as above,
sorted with `LC_ALL=C sort -k1,1 -k2,2n`. dust and win: as above, in the assembly's order, with
`-g` from `mmft len`. "tree" is mmbt without `--sorted` on the same sorted files (hits in bin
order, so a different output). Results: `benches/results/intersect_sorted.2026-12-07.tsv`.

| task (bedtools flags, all with `-sorted`) | output lines | bedtools | mmbt 1 thread | mmbt 6 threads | tree 1 / 6 threads | memory: bedtools / mmbt 1 / mmbt 6 |
|---|---|---|---|---|---|---|
| synth `intersect` () | 7,950,107 | 10.8 s | 2.5 s | 1.5 s | 3.0 / 1.5 s | 13 / 1,048 / 1,049 |
| synth `join` (`-wa -wb`) | 7,950,107 | 16.6 s | 2.5 s | 1.6 s | 3.3 / 1.8 s | 13 / 1,048 / 1,231 |
| synth `join --bp` (`-wo`) | 7,950,107 | 16.5 s | 2.6 s | 1.5 s | 2.8 / 1.6 s | 13 / 1,048 / 1,210 |
| synth `join --keep-unmatched` (`-loj`) | 8,017,263 | 16.8 s | 2.6 s | 1.5 s | 2.9 / 1.7 s | 13 / 1,048 / 1,202 |
| synth `join -f 0.5 -r` | 256,804 | 6.9 s | 2.0 s | 1.3 s | 3.0 / 1.6 s | 13 / 1,048 / 1,049 |
| synth `filter` (`-u`) | 932,844 | 6.7 s | 1.9 s | 1.2 s | 2.6 / 1.4 s | 13 / 1,048 / 1,049 |
| synth `filter --invert` (`-v`) | 67,156 | 6.6 s | 2.1 s | 1.1 s | 2.7 / 1.3 s | 13 / 1,048 / 1,049 |
| synth `count` (`-c`) | 1,000,000 | 7.2 s | 2.3 s | 1.1 s | 2.8 / 1.5 s | 13 / 1,048 / 1,049 |
| `count` A win, B dust (`-c -g`) | 1,412,982 | 7.6 s | 2.9 s | 1.7 s | 3.6 / 1.9 s | 22 / 1,375 / 1,375 |
| `join` A dust, B win (`-wa -wb -g`) | 14,298,946 | 25.4 s | 3.6 s | 1.8 s | 4.6 / 1.2 s | 134 / 1,054 / 1,100 |

mmbt `--sorted` is 2.6-7x faster than bedtools `-sorted` on one thread and 4.5-14x on six. (bedtools
`-sorted` is also much faster than its unsorted path, but that ran on another node, so no ratio.) mmbt's two paths are about as fast as each other
on sorted files, so for mmbt `--sorted` is about matching bedtools' answer, not about speed. In
the last row the tree is faster on six threads (1.2 against 1.8 s) because the sweep itself runs on
one thread over 14M A records. Memory is where bedtools wins: it streams both files and needs
13-134 MB, while mmbt reads both into memory (1.0-1.4 GB). A streaming sweep would close that gap.

### Streaming --sorted (2026-12-07)

The same benchmark (`SETS=sorted TREE=0 OLD=target/bench/mmbt-ecf393d ALT=MMBT_CHUNK_BYTES=1048576`)
in bq job 238548 (node-14-25, 6 cores, load average about 150), on the `stream` branch build
(`target/bench/mmbt-stream2`, 256 KiB chunks), with the same build at 1 MiB chunks and the
whole-file sweep of ecf393d in the same job. Mean of 3 runs after a warm-up; peak memory in MB.
Every mmbt output, of all three builds, was byte-identical to bedtools `-sorted`. Results:
`benches/results/intersect_sorted_stream.2026-12-07.tsv`.

| task (bedtools flags, all with `-sorted`) | bedtools | mmbt 1 / 6 threads | 1 MiB chunks 1 / 6 | ecf393d 1 / 6 | memory: bedtools / mmbt 1 / 6 / ecf393d 1 |
|---|---|---|---|---|---|
| synth `intersect` () | 6.00 s | 1.09 / 0.43 s | 1.15 / 0.44 s | 1.66 / 0.99 s | 13 / 13 / 66 / 1,049 |
| synth `join` (`-wa -wb`) | 9.31 s | 1.28 / 0.44 s | 1.38 / 0.61 s | 1.58 / 1.04 s | 13 / 24 / 95 / 1,049 |
| synth `join --bp` (`-wo`) | 8.49 s | 1.35 / 0.46 s | 1.51 / 0.63 s | 1.62 / 1.23 s | 13 / 24 / 108 / 1,049 |
| synth `join --keep-unmatched` (`-loj`) | 8.58 s | 1.28 / 0.44 s | 1.41 / 0.57 s | 1.57 / 1.06 s | 13 / 24 / 96 / 1,049 |
| synth `join -f 0.5 -r` | 3.57 s | 0.80 / 0.29 s | 0.83 / 0.28 s | 1.40 / 0.82 s | 13 / 7 / 15 / 1,049 |
| synth `filter` (`-u`) | 3.59 s | 0.75 / 0.30 s | 0.79 / 0.31 s | 1.42 / 0.84 s | 13 / 5 / 14 / 1,049 |
| synth `filter --invert` (`-v`) | 3.46 s | 0.73 / 0.29 s | 0.75 / 0.28 s | 1.28 / 0.81 s | 13 / 5 / 12 / 1,049 |
| synth `count` (`-c`) | 3.76 s | 0.73 / 0.27 s | 0.73 / 0.27 s | 1.32 / 0.96 s | 13 / 5 / 14 / 1,049 |
| `count` A win, B dust (`-c -g`) | 3.63 s | 0.94 / 0.42 s | 1.03 / 0.36 s | 1.74 / 1.22 s | 22 / 8 / 16 / 1,376 |
| `join` A dust, B win (`-wa -wb -g`) | 12.6 s | 1.47 / 0.80 s | 1.76 / 0.92 s | 1.99 / 1.24 s | 134 / 9 / 24 / 1,054 |

Streaming made `--sorted` faster as well as small: 1.2-1.9x faster than the whole-file sweep on
one thread and 1.5-3.5x on six, where printing chunks of A on the pool while the sweep runs keeps
all threads busy. Against bedtools `-sorted` mmbt is now 3.9-8.5x faster on one thread and 8.7-21x
on six. On one thread it needs 5-24 MB against bedtools' 13-134 MB: less in six rows, the same in
one, and 24 against 13 MB in the three synth `join` rows, which print every pair (about 8x the
input). On six threads it needs 12-108 MB, mostly output waiting to be written. 1 MiB chunks were
no faster than 256 KiB in any row on one thread (slower in nine of ten) and used 1.5-3.5x the
memory.

### Run logging against main (2026-12-14)

The `log` branch (mmio run logging, mmft 0.7.1) against main (6368a99), both built here and
frozen; the log build at the default level, stderr to a file (so progress would come every
30 s). bq job 199641 (node-13-23, 6 cores, load average about 106), 5 runs after a warm-up, the
benches/intersect.sh synth inputs (1M x 10M, sorted copies, gzip copies): every output identical;
13 rows within noise both ways (log/main 0.90-1.05) except `intersect -j 1` at 1.18 with main's
runs spread widely (sd 1.3 s). Measured again (job 203172, one core, node load average about
1,100, 10 runs per build in each order): medians 6.84/6.89 s main, 6.96/7.20 s log. Counted
instructions instead (valgrind cachegrind, 50k x 500k records, -j 1), which load does not move:
intersect 648.8 M main, 648.7 M log (649.5 M with -q); sort 511.2 M / 511.3 M; count --sorted
377.1 M / 377.3 M. The logging adds no measurable work: one atomic add per 64K-record piece or
per read, one ticker thread waking twice a second, a start line and a summary. Peak memory the
same (count --sorted on gzip, -j 6, 5 runs each: 51-58 MB main, 48-55 MB log). Results:
`benches/results/log_vs_main*.2026-12-14.tsv`.

### index and query against tabix 1.19 (2026-12-16)

benches/tabix.sh in bq job 729021 (node-14-12, 6 cores, load average about 150), 5 runs after a
warm-up: synth (10M BED6 lines, 130 MB BGZF from `mmbt sort`), the dust intervals of dmAdoAnnu1
(94 MB BGZF from bgzip; CSI only) and 1,000 random 10 kb regions. Every output identical to
tabix's (indexes compared decompressed). Indexing: synth TBI 2.11 s tabix, 1.57 s mmbt on one
thread, 0.55 s on six (CSI 2.19 / 1.59 / 0.58 s); dust CSI 7.58 / 2.32 / 1.04 s. Peak memory on
one thread 24 MB (tabix 28) for synth and 74 MB (78) for dust; on six, 66 and 112 MB. Queries:
1,000 regions 0.161 / 0.150 / 0.070 s; chr1 0.111 / 0.077 / 0.053 s; everything 2.16 / 1.40 /
0.88 s; one dust sequence 0.377 / 0.226 / 0.200 s. Queries peak at 19-31 MB on one thread
(tabix 16 MB; dust 48 MB, tabix 69). An earlier run that day (job 720793) found what this one
fixed: 1,000 regions slower on six threads than on one (0.199 against 0.149 s) when whole chunks
were inflated ahead; 155 MB for reading all of synth on six threads, when pages went back only
for blocks the cursor inflated itself; indexing peaks of 45 MB (synth) and 115 MB (dust) on one
thread before sequences were finished one at a time. Results:
`benches/results/tabix.2026-12-16.tsv`.

## Testing

What exists (`cargo test`, 51 unit tests plus doctests; `examples/fuzz_parse.rs`):
- `parse::bed` against a deliberately naive parser (split on `\n` and `\t`) on 3,000 random and
  corrupted texts, each parsed in 1, 2, 3 and 7 parts. It was checked to fail on a planted bug in
  the leading-zero test.
- Thread agreement: the same records, chromosome ids and first error (line and kind) at 1-8
  threads on 4-5 MB texts.
- `num::parse_coord` and `parse_coord_in` against `str::parse`, at every length up to 20 digits
  and every offset; the SSE2 and SWAR masks against a byte loop.
- `cargo build --profile fuzz --example fuzz_parse; target/fuzz/examples/fuzz_parse SEED ITERS`:
  mutated BED texts must not panic or hang, and must parse the same in 1, 2, 3 and 7 parts. On
  2026-12-06, 4 seeds × 50,000 cases: 0 failures (about 46% of cases parse, 54% are errors).

Differential tests against bedtools 2.31.1 (`tests/bedtools.rs`; the generator is in
`tests/difftest/mod.rs`, shared with `examples/fuzz_bedtools.rs` for long LSF runs). Each case
writes a random BED file and runs the same invocation in both. Both must succeed with identical
stdout, or both fail. They skip when bedtools 2.31.1 is not found (`MMBT_BEDTOOLS` names it);
`MMBT_DIFF_CASES` sets the number of cases (default 300 per command).
- `merge`: sorted files of 1-4,000 records on 1-5 chromosomes with heavy ties, zero-length
  records, 3-12 columns, CRLF, headers, comments and blank lines among the records, leading
  zeros and exponent coordinates, numeric and odd score values, sometimes two records swapped
  (the sort check). Options: `-d` (-10 to 29), `-s`, `-S +/-`, `--header`, 1-3 columns with all
  23 operations, `--delim`, `--prec`.
- `sort`: unsorted files of the same kinds, with `-g` (names, or `.fai`-like, given to bedtools as
  `-g` or `-faidx`) and `--header`.
- `intersect`, `join`, `filter`, `count`: an A and a B file of those kinds, on mostly the same
  chromosomes and scale, sorted or not; now and then B records of 1-20 Mb, which land in every bin
  level. Half the 12-column files are BED12 to bedtools. Each case takes one of the ten output
  modes, sometimes `-f`, `-F`, `-f -r` or `-f -F [-e]`, `-s` or `-S`, `--sort-hits` and
  `--header`. B never has a zero-length record at 0 (bedtools cannot bin it).
  Since 2026-12-07 also `-f -e` without `-F` (touching records), and now and then a genome file
  (`-g`, which without `--sorted` only checks the chromosomes).
- `sweep` (`--sorted`): A and B sorted by chromosome, then start, with B on A's chromosomes most of
  the time. The chromosome order is by name (60% of cases), another order both files share (10%),
  two different orders (5%), or a genome file's (25%; the file sometimes has an extra chromosome
  or lacks one). Now and then a blank line, or two records swapped. Then the same modes and options
  as `intersect`, `-f -e` included.
- Fixed cases for each rule found by probing (for intersect: zero-length records on either side in
  all ten modes, the empty B record for twelve kinds of B file, bin order, float fractions, the
  strand refusals, BED12 numbers, touching records with `-f -e` on both sides of a bin boundary;
  for `--sorted`: B-order hits, the sweep's missed hits, the order errors, `-g`), and tests for
  inputs mmbt accepts where bedtools refuses.
- **Refusals** (`refused_where_bedtools_is_wrong`): eleven cases where bedtools exits 0 with a wrong
  answer and mmbt must refuse with a given message, and two where bedtools happens to be right but
  the streaming sweep cannot tell, so it refuses too. In the random cases, a case lists the refusals
  its input allows (for example "a blank line before this record" only when a file has one); mmbt
  failing with one of those messages where bedtools succeeds counts as refused, anything else as a
  difference. `MMBT_STRICT=1` counts every refusal as a difference.
- On 2026-12-06: 2,000 cases per command, 0 differences (merge: 1,512 with output, 254 empty on
  both sides, 234 failed on both; sort: 2,000 with output). Intersect, after its two fixes below:
  2,000 cases, 0 differences (1,452 with output, 434 empty on both sides, 114 failed on both).
- Long runs: `examples/fuzz_bedtools.rs` as LSF arrays (submit from Lustre: /software is
  read-only on compute nodes, so jobs there lose their logs). Merge: the first 400,000 cases
  found the `stdev` FMA difference above, now a fixed case in `tests/bedtools.rs`. After the
  fix, on 2026-12-06: merge 8 × 50,000 new cases, 0 differences (308,899 with output, 46,316
  empty on both sides, 44,785 failed on both); sort 6 × 50,000 cases, 0 differences.
- Intersect: the first local runs found a missed hit (the tree's rightmost-node step in
  `cr_index_core` was ported wrongly; the tree test now tries every size up to 700, and failed on
  the old code) and bedtools' BED12 and `-s` refusals (now `check_bed12` and
  `BedType::strand_allowed`). Then, on 2026-12-06, 16 × 25,000 intersect cases, 0 differences
  (283,192 with output, 94,776 empty on both sides, 22,032 failed on both), and 4 × 25,000 merge
  cases with the BED12 generator, 0 differences (77,591 with output). That build packed the tree
  in three columns and queried in A's order. The final build (32-byte nodes, reordered queries,
  the benchmarked `mmbt-ix2`) passed 1,000 local cases per command, then 8 × 25,000 new intersect
  cases, 0 differences (141,557 with output, 47,308 empty on both sides, 11,135 failed on both).
- `--sorted`: the first 2,000 local cases found the freed record of `-e -f` (5 cases; refused
  since). Then, on 2026-12-07 (bq jobs 168996 and 168998), 16 × 25,000 sweep cases: 0
  differences (232,028 with output, 84,867 empty on both sides, 62,521 failed on both, 20,584
  refused as allowed); and 8 × 25,000 intersect cases with `-f -e` added: 0 differences (142,093
  with output, 47,032 empty on both sides, 10,875 failed on both). The final build (`-g` without
  `--sorted` accepted, and in the generator; jobs 170687 and 170689): 8 × 25,000 new sweep cases,
  0 differences (116,128 with output, 42,394 empty on both sides, 31,256 failed on both, 10,222
  refused as allowed), and 8 × 25,000 new intersect cases, 0 differences (140,812 with output,
  46,612 empty on both sides, 12,576 failed on both).
- The streaming `--sorted` (branch `stream`): each `--sorted` fixed and refusal case also runs with
  `MMBT_CHUNK_BYTES=1` (a chunk per line) on 1 and 3 threads, and each random sweep case runs on
  1, 2 or 4 threads (`-j`), three in four of them in chunks of 1-2,000 bytes. First round
  (2026-12-07, jobs 238214-238216): 400,000 sweep cases on the release build and 160,000 on the
  fuzz profile (overflow checks), 7 differences, all refusals of files where a swap of two records
  on different chromosomes had made the two files' orders differ (bedtools passed B's records
  unseen and was right only because they overlapped nothing); the generator now allows that
  refusal there. 400,000 intersect cases: 0 differences (281,763 with output, 92,991 empty on
  both sides, 25,246 failed on both). Second round on the final build (256 KiB chunks; jobs 239197
  and 239198): 400,000 sweep cases, 0 differences (228,202 with output, 81,286 empty on both sides,
  62,543 failed on both, 27,969 refused as allowed), and 120,000 on the fuzz profile, 0
  differences (68,425 with output, 8,275 refused). The refusal rate went from 5.1% of sweep cases
  (whole-file build) to 7.0%: the conservative order and blank-line refusals.

Still to come, as the brief says, with the `testing` skill:
- Differential tests for the commands still to be built, and on real inputs.
- Property tests with seeded random intervals: the index and sweep paths agree, 1 and N threads
  agree, radix plus fallback sort equals the libstdc++ copy, merge is idempotent,
  complement(complement(A)) = merge(A), subtract(A, A) is empty.
- The golden harness before every optimisation commit.
- Parser fuzzing as LSF arrays.

## Order of work

1. **Done 2026-12-06:** crate skeleton, `Chroms`, genome file, text layer, the BED parser (bitmask
   scan, SWAR numbers, run-cached chromosome lookup, renumber flag), its fuzz target, and a
   rough parse-only timing (performance log above).
2. **Done 2026-12-06 (branch `sort-merge`):** `sort` (radix plus the libstdc++ copy) and
   `merge` (all of `-d`, `-s`, `-S`, `-c/-o` with 23 operations, `--delim`, `--prec`,
   `--header`), with differential tests. The benchmark against bedtools is
   `benches/sort_merge.sh`; its first results go in `benches/results/` and the log above.
3. **Index path done 2026-12-06 (branch `intersect`):** the implicit interval tree, bedtools' bin
   order, and `intersect`, `join`, `filter` and `count` with every output mode, `-f/-F/-r/-e`,
   `-s/-S`, `--sort-hits` and `--header`; differential tests, fixed cases, LSF fuzz arrays and
   `benches/intersect.sh`. **Sweep path done 2026-12-07 (branch `sweep`):** `--sorted` and
   `-g/--genome` as bedtools' `-sorted`, with its order checks, the refusals, and the `-e -f`
   touching fix for both paths. Still to come: several B files, `-split`, and a streaming sweep
   that saves memory.
4. A benchmark job against bedtools and bedder; settle the tree vs AIList and the u32
   experiment.
5. The other v0.1 commands, one by one, each with its differential tests.
6. v0.2: the irx × dust overlap summary, provenance, and Parquet. **Done 2026-12-16 (branch
   `tabix`):** `index` and `query`, tabix and CSI as htslib 1.19 (section above).
