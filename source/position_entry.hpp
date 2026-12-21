#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <stdexcept>
#include <vector>


// the entries of the last level and of the reference hash tables (test/hashtable.cpp), as in the u2o table of
// piscem-style rshash: (sequence id << (position_bits + 1)) | (position in the sequence << 1) | forward
struct PositionEntry {
    uint64_t sequence, position;
    bool forward;
};

inline PositionEntry decode_entry(const uint64_t entry, const unsigned position_bits)
{
    return {entry >> (position_bits + 1), (entry >> 1) & ((uint64_t{1} << position_bits) - 1), bool(entry & 1)};
}

// encodes positions in the concatenated text
struct EntryEncoder {
    std::vector<uint64_t> starts;   // of the sequences, and the end of the last one
    std::vector<uint32_t> blocks;   // the sequence at every 4096th text position
    unsigned position_bits = 0, width = 0;

    EntryEncoder() = default;
    EntryEncoder(std::vector<uint64_t> sequence_starts) : starts(std::move(sequence_starts))
    {
        const size_t no_sequences = starts.size() - 1;
        uint64_t max_length = 0;
        for(size_t i = 0; i < no_sequences; i++)
            max_length = std::max(max_length, starts[i+1] - starts[i]);
        position_bits = std::bit_width(max_length);
        width = std::bit_width(no_sequences) + position_bits + 1;
        if(width > 57) // compact_vector::access() reads at most 57 bits
            throw std::runtime_error("the entries (sequence, position, orientation) need more than 57 bits");

        blocks.reserve((starts.back() >> 12) + 1);
        for(size_t i = 0, b = 0; b <= starts.back() >> 12; b++) {
            while(i + 1 < no_sequences && starts[i+1] <= b << 12)
                i++;
            blocks.push_back(i);
        }
    }

    uint64_t operator()(const uint64_t text_position, const bool forward) const
    {
        uint64_t i = blocks[text_position >> 12];
        while(starts[i+1] <= text_position)
            i++;
        return i << (position_bits + 1) | (text_position - starts[i]) << 1 | uint64_t(forward);
    }
};
