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
std::vector<Fragment> KebabIndex<Filter>::scan_read(const char* seq, size_t len, uint64_t min_mem_length, bool remove_overlaps, ScanMode scan_mode) {
    thread_local static NtHash<> scan_hasher(k, scan_rev_comp);

    switch (scan_mode) {
        case ScanMode::PREFETCH:
            return scan_read_prefetch(seq, len, scan_hasher, min_mem_length, remove_overlaps);
        case ScanMode::SKIP:
            return scan_read_skip(seq, len, scan_hasher, min_mem_length, remove_overlaps);
        case ScanMode::LINEAR:
            return scan_read_linear(seq, len, scan_hasher, min_mem_length, remove_overlaps);
    }
    throw std::invalid_argument("invalid scan mode");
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
    // Rehash the rightmost k-mer once rolling there would take at least k steps.
    if (min_mem_length / k < 2)
        return scan_read_skip_cached(seq, len, scan_hasher, min_mem_length, remove_overlaps);

    scan_hasher.set_sequence(seq, len);
    std::vector<Fragment> fragments;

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

    if (len < min_mem_length) return fragments;
    const size_t window = min_mem_length - k + 1;
    const size_t n_kmers = len - k + 1;
    size_t left = 0;

    while (left + window <= n_kmers) {
        const size_t right = left + window - 1;
        scan_hasher.set_position(right); // rehash the rightmost k-mer
        size_t probe = right;
        bool present;
        while ((present = bf.contains(scan_hash(scan_hasher)))) {
            if (probe == left) break;
            scan_hasher.unsafe_roll_back();
            --probe;
        }
        if (!present) {
            left = probe + 1;
            start = left;
            continue;
        }

        // The L-mer passed; extend from its right edge.
        size_t next = right + 1;
        if (next < n_kmers) scan_hasher.set_position(next);
        while (next < n_kmers && bf.contains(scan_hash(scan_hasher))) {
            ++next;
            if (next < n_kmers) scan_hasher.unsafe_roll();
        }
        update_fragments(next + k - 1);
        left = next + 1;
        start = left;
    }

    return fragments;
}

template<typename Filter>
std::vector<Fragment> KebabIndex<Filter>::scan_read_skip_cached(const char* seq, size_t len, NtHash<>& scan_hasher, uint64_t min_mem_length, bool remove_overlaps) {
    scan_hasher.set_sequence(seq, len);
    std::vector<Fragment> fragments;
    if (len < min_mem_length) return fragments;

    size_t start = 0;
    size_t last_frag_end = 0;
    auto update_fragments = [&](size_t frag_end) {
        if (frag_end - start >= min_mem_length) {
            if (remove_overlaps && start < last_frag_end) {
                fragments.back().length += frag_end - last_frag_end;
            } else {
                fragments.push_back({start, frag_end - start});
            }
            last_frag_end = frag_end;
        }
    };

    const size_t window = min_mem_length - k + 1;
    std::vector<uint64_t> buffer(window);
    buffer[0] = scan_hash(scan_hasher);
    size_t buffer_end = 1;
    size_t needed = window;
    bool found = false;

    for (size_t i = k; i < len; ++i) {
        scan_hasher.unsafe_roll();
        if (found) {
            while (i < len && bf.contains(scan_hash(scan_hasher))) {
                if (++i < len) scan_hasher.unsafe_roll();
            }
            if (i == len) break;
            update_fragments(i);
            start = i - k + 2;
            needed = window;
            buffer_end = 0;
            found = false;
            continue;
        }

        if (buffer_end < needed)
            buffer[buffer_end++] = scan_hash(scan_hasher);
        if (buffer_end == needed) {
            found = true;
            for (size_t offset = 0; offset < needed; ++offset) {
                const size_t bi = needed - offset - 1;
                if (!bf.contains(buffer[bi])) {
                    start = i - offset - k + 2;
                    needed = window - offset;
                    buffer_end = 0;
                    found = false;
                    break;
                }
            }
        }
    }
    update_fragments(len);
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
