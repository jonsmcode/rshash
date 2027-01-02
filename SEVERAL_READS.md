# Sketch: several reads at once

Idea for later, nothing of it is implemented. Starting point: `multishapes` at 93a85b8.

## Why

Locate and lookup are fast where their cache misses overlap. Now they only overlap within one read:

- level 1 (and for a large one level 2): the minimisers of a block of up to 128 windows are worked out and prefetched step by
  step (`prepare` in `streaming_locate_levels` / `streaming_lookup_levels`)
- last level: up to 32 windows wait in `pending` and are looked up together (`search_pending`)

Short reads do not fill these blocks. A read of 76 bases (human, SRR5833294) has 46 31-mers, and only a few different
minimisers. So each step prefetches a few addresses and then waits for them, and `pending` is emptied at the end of every
read, however few windows are in it. The text of the occurrences is not prefetched at all: within one read this brought
nothing, as it is needed almost immediately.

With G reads at once every step has about G times as many addresses. Expected gain: most for short reads on large indexes
(human), little for long reads, for small indexes (E. coli), and where the time goes into reading long position lists (cod,
matching reads). There is no measurement yet, see step 0.

## Proposal: prepare in groups, search one by one

Only the preparation and the last level are shared by the reads of a group. The search itself stays as it is, read by read.

    for each group of G reads:
        1. work out windows, kernels and minimisers of the first block of every read; r1.prefetch
        2. r1.prefetch_bucket                for the new minimisers of all reads
        3. r1.bucket, r1.prefetch_from       "
        4. contains_from, minimiser_range, offsets1.prefetch       "
           (the same for level 2 if it is large: prepare_second_level)
        5. new: first offset(s) of each minimiser, prefetch the text there
        6. search the reads one after the other with their prepared blocks, as now.
           windows for the last level go into one `pending` for the whole group
        7. empty `pending` at the end of the group

Further blocks of a long read are prepared as now, within the read.

### Changes

| where | what |
|---|---|
| `rshash.hpp` | `streaming_locate(std::span<const query>, ...)`, the same for lookup; the function for one read stays |
| `Prepared`, `prepare` | out of the function into a `ReadState`: rolling window, `next_base`, block, minimiser state. One per read of the group, reused |
| `Pending` | also the number of the read: a read counts as found if one of its windows is, and this is only known after step 7 |
| `LocateLevel` | one for the whole group. `current_pos`/`current_neg` only depend on the index and stay valid, `rolling = false` at the start of every read |
| `main.cpp` | passes groups of reads |

### Alternative: switch between reads at every miss

Each read is a coroutine or state machine that prefetches, yields, and continues after the others. This also covers what
depends on earlier results (text, extension, `--shift`), but every function of the search has to be split, and each
switch costs time. Only worth a try if the proposal shows a clear gain and the text remains the largest item.

## Open questions

- **Group size.** A `Prepared` has 88 bytes, a read of 125 bases up to about 10 KB. 8 reads fit into L2 but not into L1. Try
  4, 8, 16.
- **Wasted work.** In lookup and `locate --shift` a match is extended without a search, what was prepared behind it is then
  useless. Both therefore start with small blocks; the group should prepare only these.
- **Positions.** The hits of the last level come after the others, and those of different reads are mixed. As long as positions
  are only counted this does not matter. To report them, they need the number of the read.
- **Comparison.** The reference hash table and the Rust version answer one read at a time. Results with groups need a column of their
  own (G = 1 next to G = 8), and the paper has to say so. A single query does not become faster.
- **Inlining.** The times of 31-mers changed by up to 20% depending on what the compiler inlines. Compare all data sets after every
  step, and keep the version for one read unchanged.

## Steps

0. Estimate the gain before changing anything: share of the time spent waiting for memory (`perf stat`, stalled cycles on L3
   misses) for human and kestrel, short and long reads. Stop if it is small.
1. Shared `pending` only. Small change, shows what the last level gains (non-matching human reads, shapes).
2. Group preparation for locate without `--shift`, then the prefetch of the text.
3. Lookup, then `--shift`.

Tests: `test_threshold` compares G = 1, 3, 8 with the results read by read: counts, and found per read. Include empty
reads, reads shorter than a window, and a last group that is not full.
