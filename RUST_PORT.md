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

The index format is that of e0d319a.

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
- **Shapes**: the bases common to all shapes are compared first.
- One select and a scan for the next bit instead of two selects; buffers are reused by the queries of a thread; long
  Elias-Fano buckets are bisected with prefetching.
- `streaming_locate1/2/3` are now one template (`streaming_locate_levels`).

`-DRSHASH_VECTOR_LISTS=ON` unpacks position lists eight at a time as well. It is off by default: the reference hash
table (`test/hashtable.cpp`) and the Rust version read them one by one, so its times for long lists are not comparable.

New option: `locate --max-hits N` reports no positions for windows with more than N hits; their lists in the tables are
not read.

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

Prefetching alone saves 8-10% of the locate time on human, 8-14% on kestrel, 6-9% (few hits) or nothing (many) on cod
(measured with the filter that was removed later).

## Not taken over

- **Unitig/de Bruijn graph index**: a second index type; the program that loads the graph is not public.
- **Shift closure** (`locate --shift`): windows that continue a match in a unique part of the text are not searched.
  According to the notes 749 -> 520 ns for four shapes on human, but it does not help everywhere.
- **Locations of the hits** (`--output`, `--locations`): locate still only counts.
- **Set of the minimisers of the last level kernels** (`last_minimizers`): was implemented and removed again to keep the
  index simple. Kernels that are not in the text did not reach the last level: for reads with few hits it saved 5-10%
  (four shapes, which have the core index) and 8-32% (31-mers) of the locate time, nothing for reads with many hits.
- **Bit filter in front of the last level tables**, **loading vectors at their final size** (huge pages).
- Even k, windows and shape counts beyond the C++ limits, `-t` only for shapes whose longest run is the kernel (D15).

## Tests

    CPUS=0-47 JOBS=48 test/run_tests.sh     # all configurations of test_threshold, about 20 s
    test/test_edge_cases.sh                 # empty levels, short sequences, thresholds > 255
