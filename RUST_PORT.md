# Changes from the Rust version (branch `rust-port`)

What was taken over from https://github.com/COMBINE-lab/rshash-rs (branch `multishapes`, 198faca) into the C++ code,
based on `multishapes` e0d319a. Hit and position counts are those of e0d319a, except for the fixed bugs.

## Bugs fixed

| bug | effect before |
|---|---|
| last level positions had 32 bits (`positions.patch`) | shapes: hits beyond text position 2^32 missed by locate and lookup; k-mers: wrong positions |
| `windowshift` wrapped for shape windows of <= 32 bases | streaming lookup extended hits with a wrong base: false positives |
| `--t1/--t2/--t3` cut to 8 bits | `--t1 256` became 0 |
| levels without (frequent) minimisers, sequences shorter than k | crash of the build |

The index format is that of e0d319a. Indexes with unique runs (`--shift`, below) have them appended at the end.

## Speedups

- **Sequence bounds only for matching windows**, first with a bitmap of the 64-base blocks with a sequence boundary
  (built when loading), then with Elias-Fano.
- **Text prefetched** for all occurrences of a minimiser before the windows are read.
- **Blocks of 128 windows** (locate): the first level minimisers are worked out ahead and prefetched in two steps, if
  `r1` has more than 2^29 bits (human).
- **Table probes in stages** (locate and lookup): all keys of a window are prefetched, then all buckets, then the lists.
- **Position lists** (`iterate_entries`): the loop is unrolled four times, still one position at a time (0.40 instead of
  0.60 ns per position). In a loop this short the order of the instructions decides.
- **Core lists**: unmasked vector loads; the positions of eight entries are unpacked together (to be mentioned in the
  paper, as Rob notes for the Rust version).
- **Shapes**: the bases common to all shapes are compared first; a matching window is checked for a sequence boundary once,
  the single shapes only if there is one.
- **Filter of the last level** (locate; `last_minimizers` in Rust): a window whose minimiser on the deepest level is not one
  of a last level kernel skips the tables. The set (10 KB - 3.4 MB) is worked out when an index is loaded, not stored: 7 s
  more for human 31-mers, below 1 s in the other cases measured. For 31-mers with hash tables and shapes with core lists.
- One select and a scan for the next bit instead of two selects; buffers are reused by the queries of a thread; long
  Elias-Fano buckets are bisected with prefetching.
- `streaming_locate1/2/3` are now one template (`streaming_locate_levels`).

`-DRSHASH_VECTOR_LISTS=ON` unpacks position lists eight at a time as well. It is off by default: the reference hash
table (`test/hashtable.cpp`) and the Rust version read them one by one, so its times for long lists are not comparable.

New option: `locate --max-hits N` reports no positions for windows with more than N hits; their lists in the tables are
not read.

## Shift (`locate --shift`)

A text window is unique if locating it and its reverse complement finds nothing but the window itself. A query window
that continues the match of the previous window in a run of unique windows is compared with the text and not searched:
it has this one hit. The comparison covers the care bases of all placements of both orientations. Hits and positions are
those of locate without `--shift`.

    rshash build ... --loc --shift [--shift-threads n]      # or for an existing index: rshash unique -d index --shift-threads n
    rshash locate --shift -d index -q reads.fq

Not with `-t`, `--ht-shape`, `--no-last-level`, `--ll-always`. While nothing matches, the minimisers are worked out ahead in
blocks of 8, 32 and then 128 windows (large first levels only).

ns per window, datasets and parameters of `message.md` (see Measurements), median of 3. The two C++ columns are from the same
runs, the Rust columns from an earlier run on the same reads:

| genome | query | hits | C++ | C++ `--shift` | Rust | Rust `--shift` |
|---|---|---|---:|---:|---:|---:|
| human | 31-mers | many | 241 | 192 | 265 | 220 |
| human | 31-mers | few | 77 | 96 | 31 | 46 |
| human | four shapes | many | 946 | 661 | 895 | 625 |
| human | four shapes | few | 239 | 251 | 233 | 245 |
| kestrel | 31-mers | many | 93 | 52 | 92 | 57 |
| kestrel | 31-mers | few | 38 | 45 | 27 | 43 |
| kestrel | four shapes | many | 345 | 174 | 358 | 194 |
| kestrel | four shapes | few | 165 | 174 | 175 | 190 |
| cod | 31-mers | many | 3351 | 3329 | 4460 | 4442 |
| cod | 31-mers | few | 95 | 108 | 76 | 97 |
| cod | four shapes | many | 7289 | 7226 | 8513 | 8460 |
| cod | four shapes | few | 290 | 302 | 297 | 313 |

Worth it for reads that mostly match, slower for reads that mostly do not. On cod with many hits the time goes into the
long lists of repeats. The runs add 0.1-0.6% to the index; finding them took 20 s to 10 min with 12 threads (longest:
human, four shapes).

## Last level filter and single bounds check (02596e1)

Before (b48d20d), after, and Rust; datasets and parameters of `message.md` (see Measurements), median of 3, ns per window.
The tables above and below are from before this change. The bacterial collection was not measured again.

| dataset | query | hits | before | after | Rust |
|---|---|---|---:|---:|---:|
| human | 31-mers | many | 238 | 242 | 260 |
| human | 31-mers | few | 77 | 37 | 30 |
| human | four shapes | many | 951 | 934 | 895 |
| human | four shapes | few | 239 | 220 | 235 |
| kestrel | 31-mers | many | 92 | 90 | 93 |
| kestrel | 31-mers | few | 38 | 31 | 27 |
| kestrel | four shapes | many | 343 | 324 | 352 |
| kestrel | four shapes | few | 166 | 157 | 174 |
| cod | 31-mers | many | 3353 | 3351 | 4457 |
| cod | 31-mers | few | 96 | 74 | 76 |
| cod | four shapes | many | 7294 | 7261 | 8513 |
| cod | four shapes | few | 291 | 278 | 299 |
| transcripts | 31-mers | many | 92 | 78 | 81 |
| transcripts | 31-mers | few | 48 | 31 | 32 |
| transcripts | four shapes | many | 377 | 352 | 362 |
| transcripts | four shapes | few | 157 | 134 | 141 |
| 200 *E. coli* | 31-mers | many | 504 | 510 | 510 |
| 200 *E. coli* | 31-mers | few | 54 | 32 | 31 |
| 200 *E. coli* | four shapes | many | 1294 | 1033 | 1073 |
| 200 *E. coli* | four shapes | few | 161 | 121 | 128 |

## Scrambled bitvectors, batches and the stored filter (a9987c3 to c3e6598)

Not from the Rust version.

- **Scrambled keys** (`source/scramble.hpp`): all Elias-Fano bitvectors of keys (minimisers of the levels, last level, filter) store
  a bijection of the keys. The keys of repeats share their high bits and minimisers are the smallest hash values of their windows, so
  sorted keys crowd into long buckets. Same size, exact. Not for `endpoints` and the unique runs, which need the order.
  `build --sorted-keys` turns it off (for comparisons).
- **Batches**: the last level is looked up for 32 windows at a time, prefetching in stages.
- **The filter** of the minimisers on the last level is built and stored with the index, for every kind of last level.
  `build --no-filter` turns it off (for comparisons).
- **Position lists** of a last level without hash tables use the unrolled loop as well (c3e6598). This fixed a regression of a9987c3
  (cod, 31-mers, many hits: 6117 to 3913 ns; 5410 before a9987c3).
- Index format version 3; older indexes are still read.

ns per window with many hits, final version (hash tables / bitvectors / bitvectors with sorted keys), and memory (hash tables / bitvectors):

| dataset | 31-mers | GB | four shapes, core lists | GB |
|---|---:|---:|---:|---:|
| human | 218 / 250 / 290 | 7.19 / 4.96 | 736 / 814 / 923 | 26.3 / 18.5 |
| cod | 3339 / 3912 / 3937 | 1.19 / 0.92 | 7102 / 7191 / 7250 | 3.52 / 2.87 |
| 200 *E. coli* | 436 / 502 / 504 | 3.27 / 2.88 | 949 / 999 / 1014 | 10.3 / 10.3 |
| transcripts | 71 / 74 / 84 | 0.67 / 0.62 | 327 / 342 / 354 | 1.51 / 1.44 |
| kestrel | 85 / 86 / 96 | 1.36 / 1.29 | 321 / 324 / 334 | 2.17 / 2.13 |

Recommended: 31-mers in hash tables (default); four shapes with `--core-limit 3000 --core-hash-index --core-bitvectors`.

## Measurements

Median of 3 runs, one thread, AMD EPYC 9454, `g++ 12.2`, up to 100,000 reads (cod with many hits: 6,000), ns per window.
31-mers: `--m1 17 --m2 21 --m3 25 --t1 64 --t2 64 --t3 64 --level 3` (kestrel: 17, 21, t 64, 128, level 2). Shapes: m 15, 17,
t 64, 128, level 2, `--core-limit 10000 --core-bitvectors`; 549754826455 and 536149491687 509952393215 549754925919
463856438135. Counts are equal in all rows.

Locate (`--loc`):

| genome | query | hits | e0d319a | this branch | Rust |
|---|---|---|---:|---:|---:|
| cod | 31-mers | many | 6511 | 4234 | 5632 |
| cod | 31-mers | few | 193 | 145 | 145 |
| cod | one shape | many | 4828 | 3200 | 3666 |
| cod | one shape | few | 368 | 253 | 239 |
| cod | four shapes | many | 14265 | 9416 | 10989 |
| cod | four shapes | few | 486 | 330 | 328 |
| kestrel | 31-mers | many | 139 | 103 | 102 |
| kestrel | 31-mers | few | 84 | 66 | 55 |
| kestrel | one shape | many | 548 | 344 | 312 |
| kestrel | one shape | few | 341 | 228 | 203 |
| kestrel | four shapes | many | 604 | 382 | 352 |
| kestrel | four shapes | few | 366 | 237 | 224 |
| human | 31-mers | many | 387 | 268 | 284 |
| human | 31-mers | few | 174 | 150 | 107 |
| human | one shape | many | 1198 | 848 | 756 |
| human | one shape | few | 373 | 254 | 225 |
| human | four shapes | many | 1548 | 1098 | 999 |
| human | four shapes | few | 391 | 257 | 236 |

Streaming lookup (index without `--loc`):

| genome | query | hits | e0d319a | this branch |
|---|---|---|---:|---:|
| cod | 31-mers | many | 51 | 46 |
| cod | 31-mers | few | 116 | 115 |
| cod | four shapes | many | 85 | 77 |
| cod | four shapes | few | 278 | 252 |
| kestrel | 31-mers | many | 46 | 40 |
| kestrel | 31-mers | few | 76 | 74 |
| kestrel | four shapes | many | 130 | 109 |
| kestrel | four shapes | few | 257 | 226 |

With the datasets and index sizes of `message.md` (locate; 31-mers: `--m1 19 --t1 128 --level 1`; the four shapes: m 15, 17,
t 64, 128, level 2, `--core-limit 3000 --core-bitvectors`). The parameters were found by comparing index sizes with those
in the message, the reads were chosen here (100,000 per set), and the CPU, gencode release (v48, 599 Mbp) and *E. coli*
selection differ, so the absolute numbers are not those of the message. Both C++ versions read the same index:

| dataset | query | hits | e0d319a | this branch | Rust |
|---|---|---|---:|---:|---:|
| human | 31-mers | many | 342 | 237 | 258 |
| human | 31-mers | few | 101 | 74 | 30 |
| human | four shapes | many | 1447 | 999 | 893 |
| human | four shapes | few | 394 | 258 | 236 |
| kestrel | 31-mers | many | 126 | 90 | 92 |
| kestrel | 31-mers | few | 48 | 36 | 27 |
| kestrel | four shapes | many | 601 | 378 | 351 |
| kestrel | four shapes | few | 290 | 185 | 174 |
| cod | 31-mers | many | 5159 | 3351 | 4457 |
| cod | 31-mers | few | 134 | 94 | 76 |
| cod | four shapes | many | 11059 | 7314 | 8512 |
| cod | four shapes | few | 449 | 303 | 297 |
| transcripts | 31-mers | many | 118 | 96 | 81 |
| transcripts | 31-mers | few | 51 | 48 | 32 |
| transcripts | four shapes | many | 500 | 390 | 361 |
| transcripts | four shapes | few | 195 | 160 | 142 |
| 200 *E. coli* | 31-mers | many | 579 | 532 | 509 |
| 200 *E. coli* | 31-mers | few | 57 | 56 | 32 |
| 200 *E. coli* | four shapes | many | 1387 | 1341 | 1073 |
| 200 *E. coli* | four shapes | few | 195 | 161 | 128 |
| bacterial | 31-mers | many | 873 | 544 | 543 |
| bacterial | 31-mers | few | 137 | 91 | 41 |
| bacterial | four shapes | many | 2594 | 1637 | 1322 |
| bacterial | four shapes | few | 1536 | 595 | 535 |

e0d319a itself cannot build a correct index with shapes for texts beyond 2^32 bases (see Bugs fixed); its bacterial times
are with the index of this branch. Bacterial index sizes and build times, this branch / Rust: 31-mers 27.3 / 24.7 GB, 32 / 29
min; four shapes 79.3 / 75.4 GB, 75 / 75 min.

Prefetching alone saves 8-10% of the locate time on human, 8-14% on kestrel, 6-9% (few hits) or nothing (many) on cod
(measured with the filter that was removed later).

## Not taken over

- **Unitig/de Bruijn graph index**: a second index type; the program that loads the graph is not public.
- **Locations of the hits** (`--output`, `--locations`): locate still only counts.
- **Bit filter in front of the last level tables**, **loading vectors at their final size** (huge pages).
- Even k, windows and shape counts beyond the C++ limits, `-t` only for shapes whose longest run is the kernel (D15).

## Tests

    CPUS=0-47 JOBS=48 test/run_tests.sh     # all configurations of test_threshold, about 20 s
    test/test_edge_cases.sh                 # empty levels, short sequences, thresholds > 255
