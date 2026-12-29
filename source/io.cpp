#include <numeric>
#include <bitset>
#include <cereal/cereal.hpp>
#include <cereal/types/vector.hpp>
#include "rshash.hpp"

namespace cereal {

template <class Archive>
void save(Archive& ar, const gtl::flat_hash_set<uint64_t>& set) {
    ar(static_cast<std::size_t>(set.size()));
    for (const auto& elem : set) {
        ar(elem);
    }
}

template <class Archive>
void load(Archive& ar, gtl::flat_hash_set<uint64_t>& set) {
    std::size_t size;
    ar(size);
    set.clear();
    set.reserve(size);
    for (std::size_t i = 0; i < size; ++i) {
        uint64_t elem;
        ar(elem);
        set.insert(std::move(elem));
    }
}


template <class Archive>
void save(Archive& ar, const gtl::flat_hash_map<uint64_t, uint64_t>& map) {
    ar(static_cast<std::size_t>(map.size()));
    for (const auto& [key, val] : map) {
        ar(key, val);
    }
}

template <class Archive>
void load(Archive& ar, gtl::flat_hash_map<uint64_t, uint64_t>& map) {
    std::size_t size;
    ar(size);
    map.clear();
    map.reserve(size);
    for (std::size_t i = 0; i < size; ++i) {
        uint64_t key;
        uint64_t val;
        ar(key, val);
        map.emplace(key, val);
    }
}

template <class Archive>
void save(Archive& ar, const gtl::flat_hash_map<uint64_t, std::vector<uint32_t>>& map) {
    ar(static_cast<std::size_t>(map.size()));
    for (const auto& [key, val] : map) {
        ar(key, val);
    }
}

template <class Archive>
void load(Archive& ar, gtl::flat_hash_map<uint64_t, std::vector<uint32_t>>& map) {
    std::size_t size;
    ar(size);
    map.clear();
    map.reserve(size);
    for (std::size_t i = 0; i < size; ++i) {
        uint64_t key;
        std::vector<uint32_t> val;
        ar(key, val);
        map.emplace(key, val);
    }
}


} // namespace cereal


template <class Archive>
void save(Archive& ar, const FlatMap& map) {
    ar(static_cast<std::size_t>(map.index.size()));

    for (const auto& [key, entry] : map.index)
        ar(key, entry.offset, entry.size);

    ar(map.values);
}

template <class Archive>
void load(Archive& ar, FlatMap& map) {
    std::size_t size;
    ar(size);

    map.index.clear();
    map.index.reserve(size);

    for (std::size_t i = 0; i < size; ++i) {
        uint64_t key;
        uint32_t offset;
        uint32_t value_count;

        ar(key, offset, value_count);

        map.index.emplace(key, FlatMap::Entry{.offset = offset, .size = value_count});
    }

    ar(map.values);
}


template <class Archive>
void save(Archive& ar, const CoreMap& map) {
    // bitvector index: marked by an index size of ~0 (older indexes have a hash table)
    if (map.bitvector_index) {
        ar(~std::size_t{0}, map.list_cores, map.list_starts);
        ar(std::vector<uint64_t>(map.table_cores.begin(), map.table_cores.end()));
        ar(map.left, map.right, map.positions);
        return;
    }
    ar(static_cast<std::size_t>(map.index.size()));
    for (const auto& [core, entry] : map.index)
        ar(core, entry.offset, entry.size);
    ar(map.left, map.right, map.positions);
}

template <class Archive>
void load(Archive& ar, CoreMap& map) {
    std::size_t size;
    ar(size);
    map.index.clear();
    map.bitvector_index = size == ~std::size_t{0};
    if (map.bitvector_index) {
        std::vector<uint64_t> table_cores;
        ar(map.list_cores, map.list_starts, table_cores);
        map.initialise_select();
        map.table_cores = gtl::flat_hash_set<uint64_t>(table_cores.begin(), table_cores.end());
        ar(map.left, map.right, map.positions);
        return;
    }
    map.index.reserve(size);
    for (std::size_t i = 0; i < size; ++i) {
        uint64_t core;
        CoreMap::Entry entry;
        ar(core, entry.offset, entry.size);
        map.index.emplace(core, entry);
    }
    ar(map.left, map.right, map.positions);
}


int RSHash::save(const std::filesystem::path &filepath) {
    std::ofstream out(filepath, std::ios::binary);
    cereal::BinaryOutputArchive archive(out);

    archive(k, number_shapes, shapes, windowmask.lo, windowmask.hi, windowshift, window_size, overlap,
        mmermask1, mmermask2, mmermask3,
        level, m1, m2, m3, m_thres1, m_thres2, m_thres3, threshold, span1, span2, span3,
        s1, s2, s3, si, endpoints, r1, r2, r3, offsets1, offsets2, offsets3, offsetsi, text,
        loc, use_ht,  hashsets, hashmaps);

    // EliasFano is not default constructible, so cereal cannot load a vector of it directly
    archive(ri.size());
    for(const auto &ef : ri)
        archive(ef);
    archive(store_last_level);
    archive(number_symmetric, shape_order, canonical_sets, canonical_maps);
    archive(custom_ll_shapes, ht_shape_order, ll_shapes);
    archive(core_lists);
    if(core_lists)
        archive(core_map, canonical_bitvectors, bitvectors);
    archive(position_bits);
    // older indexes end here or have the unique runs next, whose number is never the marker
    archive(format_marker(format_version), scrambled_levels, scrambled, filter_last_level, last_minimisers, has_runs);
    if(has_runs)
        archive(no_unique_ends, unique_runs);

    out.close();
    return 0;
}

void RSHash::initialise_scramble() {
    r1.f = level_scramble(1);
    r2.f = level_scramble(2);
    r3.f = level_scramble(3);
    core_map.list_cores.f = core_scramble();
    for(size_t j = 0; j < canonical_bitvectors.size(); j++)
        canonical_bitvectors[j].f = shape_scramble(j);
    for(size_t j = 0; j < bitvectors.size(); j++)
        bitvectors[j].f = shape_scramble(number_symmetric + j / 2);
    // without hash tables: a forward and a reverse structure per shape, or the k-mers
    for(size_t j = 0; j < ri.size(); j++)
        ri[j].f = shape_scramble(j / 2);
}

int RSHash::load(const std::filesystem::path &filepath) {
    std::ifstream in(filepath, std::ios::binary);
    cereal::BinaryInputArchive archive(in);

    archive(k, number_shapes, shapes, windowmask.lo, windowmask.hi, windowshift, window_size, overlap,
        mmermask1, mmermask2, mmermask3,
        level, m1, m2, m3, m_thres1, m_thres2, m_thres3, threshold, span1, span2, span3,
        s1, s2, s3, si, endpoints, r1, r2, r3, offsets1, offsets2, offsets3, offsetsi, text,
        loc, use_ht, hashsets, hashmaps);

    // indexes of shapes with windows of at most 32 bases built before the fix of last_base_shift store another value
    windowshift = last_base_shift(window_size);

    size_t no_ri;
    archive(no_ri);
    ri.clear();
    ri.reserve(no_ri);
    for(size_t i = 0; i < no_ri; i++) {
        ri.emplace_back(std::vector<uint64_t>{}, 1);
        archive(ri.back());
    }
    // not stored by older indexes
    store_last_level = true;
    if(in.peek() != std::ifstream::traits_type::eof())
        archive(store_last_level);
    canonical_sets.clear();
    canonical_maps.clear();
    if(in.peek() != std::ifstream::traits_type::eof())
        archive(number_symmetric, shape_order, canonical_sets, canonical_maps);
    else {
        // older indexes: a forward and a reverse table per shape (shapes in the given order), the k-mer table first
        number_symmetric = 0;
        shape_order.resize(number_shapes);
        std::iota(shape_order.begin(), shape_order.end(), 0);
        if(use_ht && number_shapes == 0) {
            std::swap(canonical_sets, hashsets);
            std::swap(canonical_maps, hashmaps);
        }
    }
    // the hash table shapes (not stored by older indexes: the last level has the shapes)
    custom_ll_shapes = false;
    ht_shape_order.clear();
    ll_shapes = shapes.shapes;
    if(in.peek() != std::ifstream::traits_type::eof())
        archive(custom_ll_shapes, ht_shape_order, ll_shapes);
    if(number_shapes == 0 && !custom_ll_shapes)
        ll_shapes.clear();
    // older indexes have all shapes in the hash tables
    core_lists = bitvector_tables = false;
    canonical_bitvectors.clear();
    bitvectors.clear();
    if(in.peek() != std::ifstream::traits_type::eof())
        archive(core_lists);
    if(core_lists) {
        archive(core_map);
        core_map.initialise(shapes);
        // older indexes have the shapes of the cores without lists in hash tables
        // the shapes of the other cores in hash tables (canonical_maps, hashmaps): no bitvectors
        if(in.peek() != std::ifstream::traits_type::eof())
            archive(canonical_bitvectors, bitvectors);
        bitvector_tables = !canonical_bitvectors.empty() || !bitvectors.empty();
    }
    // older indexes store positions in the concatenated text on the last level
    position_bits = 0;
    if(in.peek() != std::ifstream::traits_type::eof())
        archive(position_bits);
    scrambled = scrambled_levels = false;
    has_runs = in.peek() != std::ifstream::traits_type::eof();
    bool has_filter = false;
    if(has_runs) {
        archive(no_unique_ends);
        const uint64_t version = ~uint64_t{0} - no_unique_ends;
        if(version >= 1 && version <= format_version) {
            has_filter = true;
            if(version >= 2)
                archive(scrambled_levels);
            archive(scrambled, filter_last_level, last_minimisers, has_runs);
            if(version >= 3)
                last_minimisers.f = level_scramble(level);
            no_unique_ends = 0;
            if(has_runs)
                archive(no_unique_ends);
        }
        if(has_runs)
            archive(unique_runs);
    }
    initialise_scramble();
    in.close();

    this->s1_select = sux::bits::SimpleSelect(reinterpret_cast<uint64_t*>(s1.data()), s1.size(), 3);
    this->s2_select = sux::bits::SimpleSelect(reinterpret_cast<uint64_t*>(s2.data()), s2.size(), 3);
    this->s3_select = sux::bits::SimpleSelect(reinterpret_cast<uint64_t*>(s3.data()), s3.size(), 3);
    si_select.clear();
    si_select.resize(si.size());
    for(size_t i = 0; i < si.size(); i++)
        si_select[i] = sux::bits::SimpleSelect(reinterpret_cast<uint64_t*>(si[i].data()), si[i].size(), 3);

    initialise_lookupfn();
    if(loc) {
        initialise_locatefn();
        initialise_shift();
        // not stored by older indexes
        if(!has_filter)
            initialise_last_level_filter();
    }
    
    std::cout << "loaded index...\n";

    return 0;
}