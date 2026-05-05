#include "kebab/kebab_index.hpp"

namespace kebab {

template<typename Filter>
KebabIndex<Filter>::KebabIndex(size_t k, size_t expected_kmers, double fp_rate, size_t num_hashes, KmerMode kmer_mode, FilterSizeMode filter_size_mode)
    : k(k)
    , kmer_mode(kmer_mode)
    , build_rev_comp(use_build_rev_comp(kmer_mode))
    , scan_rev_comp(use_scan_rev_comp(kmer_mode))
    , bf(expected_kmers, fp_rate, num_hashes, filter_size_mode)
{
}

template<typename Filter>
KebabIndex<Filter>::KebabIndex(std::istream& in) 
    : k(0)
    , kmer_mode(DEFAULT_KMER_MODE)
    , build_rev_comp(use_build_rev_comp(kmer_mode))
    , scan_rev_comp(use_scan_rev_comp(kmer_mode))
    , bf()
{
    load(in);
}

template<typename Filter>
void KebabIndex<Filter>::add_sequence(const char* seq, size_t len) {
    thread_local static NtHash<> build_hasher(k, build_rev_comp);

    build_hasher.set_sequence(seq, len);
    for (size_t i = 0; i < len - k + 1; ++i) {
        switch (kmer_mode) {
            case KmerMode::FORWARD_ONLY:
                bf.add(build_hasher.hash());
                break;
            case KmerMode::BOTH_STRANDS:
                bf.add(build_hasher.hash());
                bf.add(build_hasher.hash_rc());
                break;
            case KmerMode::CANONICAL_ONLY:
                bf.add(build_hasher.hash_canonical());
                break;
        }
        build_hasher.unsafe_roll();
    }
    // do {
    //     bf.add(hasher.hash());
    // } while (hasher.roll());
}

template<typename Filter>
std::vector<Fragment> KebabIndex<Filter>::scan_read(const char* seq, size_t len, uint64_t min_mem_length, bool remove_overlaps, bool prefetch, bool skip) {
    thread_local static NtHash<> scan_hasher(k, scan_rev_comp);

    if (prefetch && !skip) {
        return scan_read_prefetch(seq, len, scan_hasher, min_mem_length, remove_overlaps);
    }
    else if (!prefetch && !skip) {
        return scan_read_linear(seq, len, scan_hasher, min_mem_length, remove_overlaps);
    }
    // not prefetch ans skip not yet implemented
    // TODO: implement skip scanning
    else {
        return scan_read_linear(seq, len, scan_hasher, min_mem_length, remove_overlaps);
    }
}

template<typename Filter>
std::vector<Fragment> KebabIndex<Filter>::scan_read_linear(const char* seq, size_t len, NtHash<>& scan_hasher, uint64_t min_mem_length, bool remove_overlaps) {
    if (min_mem_length <= k) {
        throw std::invalid_argument("min_mem_length (" + std::to_string(min_mem_length) + ") must be greater than k (" + std::to_string(k) + ")");
    }

    scan_hasher.set_sequence(seq, len);
    std::vector<Fragment> fragments;
    // fragments.reserve(remove_overlaps ? std::ceil(static_cast<double>(len) / min_mem_length) : len - k + 1);

    size_t start = 0;
    size_t last_frag_end = 0;

    // end is exclusive
    auto update_fragments = [&](size_t frag_end) {
        if (frag_end - start >= min_mem_length) {
            // Check if overlaps the last fragment
            if (remove_overlaps && start < last_frag_end) {
                fragments.back().length += frag_end - last_frag_end;
            } else {
                fragments.push_back({start, frag_end - start});
            }
            last_frag_end = frag_end;
        }
    };

    auto check_kmer = [&](size_t pos) {
        if (!bf.contains(scan_hash(scan_hasher))) {
            update_fragments(pos);
            start = pos - k + 2; // pos - (k - 1) + 1 -> move to start of k-mer, plus one to move past the offending k-mer
        }
    };

    // k-mer identified by position of last character
    check_kmer(k - 1); // first doesn't need to be rolled
    for (size_t i = k; i < len; ++i) {
        scan_hasher.unsafe_roll();
        check_kmer(i);
    }
    update_fragments(len);

    return fragments;
}

template<typename Filter>
std::vector<Fragment> KebabIndex<Filter>::scan_read_skip(const char* seq, size_t len, NtHash<>& scan_hasher, uint64_t min_mem_length, bool remove_overlaps) {
    if (min_mem_length <= k) {
        throw std::invalid_argument("min_mem_length (" + std::to_string(min_mem_length) + ") must be greater than k (" + std::to_string(k) + ")");
    }

    scan_hasher.set_sequence(seq, len);
    std::vector<Fragment> fragments;
    // fragments.reserve(remove_overlaps ? std::ceil(static_cast<double>(len) / min_mem_length) : len - k + 1);

    size_t start = 0; // current fragment start
    size_t last_frag_end = 0; // end of last fragment

    // end is exclusive
    auto update_fragments = [&](size_t frag_end) {
        if (frag_end - start >= min_mem_length) {
            // Check if overlaps the last fragment
            if (remove_overlaps && start < last_frag_end) {
                fragments.back().length += frag_end - last_frag_end;
            } else {
                fragments.push_back({start, frag_end - start});
            }
            last_frag_end = frag_end;
        }
    };

    size_t kmers_in_L_mer = min_mem_length - k + 1;
    std::vector<uint64_t> buffer(kmers_in_L_mer); // stores k-mer values rolled but not checked

    // fill buffer with first k-mer, first k-mer doesn't need to be rolled
    buffer[0] = scan_hash(scan_hasher);
    size_t buffer_end = 1;

    // number of kmers to fill buffer with, this is the number of kmers that need to be checked for an L-mer match
    size_t kmers_to_check = kmers_in_L_mer;
    bool found = false; // whether the buffer told us we have an L-mer match


    for (size_t i = k; i < len; ++i) {
        scan_hasher.unsafe_roll();
        // fill buffer with new k-mer
        if (buffer_end < kmers_to_check) {
            buffer[buffer_end] = scan_hash(scan_hasher);
            ++buffer_end;
        }
        // if buffer full and no L-mer match, check buffer for an L-mer match
        else if (buffer_end == kmers_to_check && !found) {
            found = true;
            for (size_t offset = 0; offset < kmers_to_check; ++offset) {
                size_t bi = kmers_to_check - offset - 1;
                if (!bf.contains(buffer[bi])) {
                    // move to one past the start of the offending k-mer
                    start = i - offset - k + 2;
                    kmers_to_check = kmers_in_L_mer - offset;
                    buffer_end = 0;
                    found = false;
                    break;
                }
            }
        }

        // forward extend if we have an L-mer match
        if (found) {
            if (!bf.contains(scan_hash(scan_hasher))) {
                update_fragments(i);
                start = i - k + 2; // i - (k - 1) + 1 -> move to start of k-mer, plus one to move past the offending k-mer
                kmers_to_check = kmers_in_L_mer;
                buffer_end = 0;
                found = false;
            }
        }
    }
    update_fragments(len);

    //     size_t i = 0; // starting position of k-mer
    // while (i < len - k + 1) {
    //     size_t good_kmers = i - start;
    //     // need to check rest of k-mers to make an L-mer
    //     size_t check_kmers = k_mers_in_L_mer - good_kmers;
    //     for (size_t bi = 0; bi < check_kmers && i < len - k + 1; ++bi, ++i) {
    //         buffer[bi] = scan_hash(scan_hasher);
    //         scan_hasher.unsafe_roll();
    //     }
    //     // check k-mers right to left in buffer
    //     bool found = true;
    //     for (size_t offset = 0; offset < k_mers_in_L_mer; ++offset) {
    //         size_t bi = k_mers_in_L_mer - offset - 1;
    //         if (!bf.contains(buffer[bi])) {
    //             start = i - offset;
    //             found = false;
    //             break;
    //         }
    //     }
    //     // have at least an L-mer match, forward extend to see full fragment size
    //     if (found) {
    //         for (/*i*/; i < len - k + 1; ++i) {
    //             if (!bf.contains(scan_hash(scan_hasher))) {
    //                 break;
    //             }
    //             scan_hasher.unsafe_roll();
    //         }
    //         update_fragments(i + k);
    //         start = i;
    //     }
    // }
    // auto fill_buffer = [&]() {
    //   for (size_t bi = 0; bi < buffer_capacity && i < numb_of_kmers; bi++, i++ ){
    //     buffer[bi] = scan_hash(scan_hasher);
    //     scan_hasher.unsafe_roll();
    //   }
    // };

    // back scanning of the buffer, decides on the start position
    // auto buffer_scan = [&]() {
    //   for (size_t bi = buffer_capacity-1; bi<buffer_capacity; bi--) {
    //     if (!bf.contains(buffer[bi])) {
    //       // (buffer_capacity-bi-1) gives the number of kmers that passed the back check
    //       start = i - (buffer_capacity-bi-1);
    //       break;
    //     }
    //   }
    // };
 
    // decides on the end position and reports fragment once end is reached
    // auto forward_scan = [&]() {
    //   for (; i < numb_of_kmers; i++) {
    //     if (!bf.contains(scan_hash(scan_hasher))) break;
    //     scan_hasher.unsafe_roll();
    //   }
    //   scan_hasher.unsafe_roll();
    //   update_fragments(i + (k-1));
    //   i++; // move past the offending kmer
    // };

    // while (i < numb_of_kmers) {
    //     size_t good_kmers = i - start;

    //     // fill buffer with new k-mers to check for L-mer
    //     buffer_end = good_kmers - min_mem_length + 1;
    //     for (size_t bi = 0; bi < buffer_capacity && i < num_kmers; bi++, i++ ){
    // }

    return fragments;
}

template<typename Filter>
std::vector<Fragment> KebabIndex<Filter>::scan_read_prefetch(const char* seq, size_t len, NtHash<>& scan_hasher, uint64_t min_mem_length, bool remove_overlaps) {
    if (min_mem_length <= k) {
        throw std::invalid_argument("min_mem_length (" + std::to_string(min_mem_length) + ") must be greater than k (" + std::to_string(k) + ")");
    }

    // Based on number of hashes to adequately spread out work done when prefetching
    const size_t NUM_PREFETCH_KMERS = PREFETCH_DISTANCE/bf.get_num_hashes();
    std::vector<PendingKmer> pending_kmers(NUM_PREFETCH_KMERS, PendingKmer(bf.get_num_hashes()));
    size_t pending_head = 0;
    size_t pending_tail = 0;
    size_t pending_count = 0;

    scan_hasher.set_sequence(seq, len);
    std::vector<Fragment> fragments;

    size_t start = 0;
    size_t last_frag_end = 0;

    // end is exclusive
    auto update_fragments = [&](size_t frag_end) {
        if (frag_end - start >= min_mem_length) {
            // Check if overlaps the last fragment
            if (remove_overlaps && start < last_frag_end) {
                fragments.back().length += frag_end - last_frag_end;
            } else {
                fragments.push_back({start, frag_end - start});
            }
            last_frag_end = frag_end;
        }
    };

    auto remove_pending_kmer = [&]() {
        if (!bf.check_prefetch(pending_kmers[pending_head].prefetch_info)) {
            update_fragments(pending_kmers[pending_head].pos);
            start = pending_kmers[pending_head].pos - k + 2;
        }
        pending_head = (pending_head + 1) % NUM_PREFETCH_KMERS;
        --pending_count;
    };

    auto add_pending_kmer = [&](size_t pos) {
        bf.prefetch_words(scan_hash(scan_hasher), pending_kmers[pending_tail].prefetch_info);
        pending_kmers[pending_tail].pos = pos;
        pending_tail = (pending_tail + 1) % NUM_PREFETCH_KMERS;
        ++pending_count;
    };

    // Prefetch initial k-mers
    add_pending_kmer(k - 1); // first doesn't need to be rolled
    for (size_t i = k; i < k - 1 + NUM_PREFETCH_KMERS && i < len; ++i) {
        scan_hasher.unsafe_roll();
        add_pending_kmer(i);
    }

    // Check fetched k-mer, prefetch next k-mer
    for (size_t i = k - 1 + NUM_PREFETCH_KMERS; i < len; ++i) {
        scan_hasher.unsafe_roll();
        remove_pending_kmer();
        add_pending_kmer(i);
    }

    // Check remaining pending k-mers
    while (pending_count > 0) {
        remove_pending_kmer();
    }
    update_fragments(len);

    return fragments;
}

template<typename Filter>
std::string KebabIndex<Filter>::get_stats() const {
    return  "\tk: " + std::to_string(k) + "\n" 
            + bf.get_stats();
}

template<typename Filter>
void KebabIndex<Filter>::save(std::ostream& out) const {
    out.write(reinterpret_cast<const char*>(&k), sizeof(k));
    out.write(reinterpret_cast<const char*>(&kmer_mode), sizeof(kmer_mode));
    bf.save(out);
}

template<typename Filter>
void KebabIndex<Filter>::load(std::istream& in) {
    in.read(reinterpret_cast<char*>(&k), sizeof(k));
    in.read(reinterpret_cast<char*>(&kmer_mode), sizeof(kmer_mode));
    build_rev_comp = use_build_rev_comp(kmer_mode);
    scan_rev_comp = use_scan_rev_comp(kmer_mode);
    bf.load(in);
}

// Explicit instantiation
template class KebabIndex<ShiftFilter>;
template class KebabIndex<ModFilter>;

} // namespace kebab
