
use memmap2::Mmap;
use std::fs::File;
use std::time::Instant;
mod bloom;
use bloom::BloomFilter;

#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

// TODO: add fuzzy search, add indels

#[inline]
fn encode_nucleotide(n: u8) -> u64 {
    match n {
        b'A' => 0b00,
        b'C' => 0b01,
        b'G' => 0b10,
        b'T' => 0b11,
        _ => 0b00,
    }
}

fn pack_sequence(seq: &[u8]) -> (Vec<u64>, Vec<u64>) {
    let mut data_vec = Vec::new();
    let mut n_mask_vec = Vec::new();

    seq.chunks(32)
        .map(|chunk| {
            let mut packed = 0u64;
            let mut n_mask = 0u64;
            for (i, &nucleotide) in chunk.iter().enumerate() {
                let code = encode_nucleotide(nucleotide);
                packed |= code << (i * 2);
                if nucleotide != b'N' {
                    n_mask |= 0b11u64 << (i * 2);
                }
            }
            (packed, n_mask)
        })
        .for_each(|(packed, n_mask)| {
            data_vec.push(packed);
            n_mask_vec.push(n_mask);
        });
    (data_vec, n_mask_vec)
}

fn parse_and_pack_mmap(mmap: &Mmap) -> Vec<Vec<u64>> {
    let mut packed_sequences = Vec::new();
    let mut last_pos = 0;
    let mut line_num = 0;

    for i in 0..mmap.len() {
        if mmap[i] == b'\n' {
            if line_num % 4 == 1 {
                let line_slice = &mmap[last_pos..i];
                packed_sequences.push(pack_sequence(line_slice).0);
            }
            line_num += 1;
            last_pos = i + 1;
        }
    }
    packed_sequences
}

fn parse_fastq_bio(filename: &str) -> std::io::Result<Vec<Vec<u8>>> {
    let reader = bio::io::fastq::Reader::from_file(filename)
        .map_err(|e| std::io::Error::new(std::io::ErrorKind::Other, e))?;
    let mut sequences = Vec::new();
    for result in reader.records() {
        let record = result.map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
        sequences.push(record.seq().to_vec());
    }
    Ok(sequences)
}

fn search_bio_windows(sequences: &[Vec<u8>], pattern: &[u8]) -> usize {
    let mut count = 0;
    for seq in sequences {
        if seq.windows(pattern.len()).any(|window| window == pattern) {
            count += 1;
        }
    }
    count
}

fn search_packed(
    packed_sequences: &[Vec<u64>],
    packed_pattern_chunk: u64,
) -> usize {
    let mut count = 0;
    for seq in packed_sequences {
        for &chunk in seq {
            if chunk == packed_pattern_chunk {
                count += 1;
            }
        }
    }
    count
}

fn n_aware_starts_with(slice: &[u64], prefix_data: &[u64], prefix_n_mask: &[u64]) -> bool {
    if slice.len() < prefix_data.len() {
        return false;
    }
    for i in 0..prefix_data.len() {
        if (slice[i] ^ prefix_data[i]) & prefix_n_mask[i] != 0 {
            return false;
        }
    }
    true
}

#[target_feature(enable = "avx2")]
unsafe fn search_packed_simd(
    packed_sequences: &[Vec<u64>],
    pattern: &str,
) -> usize {
    if pattern.is_empty() {
        return 0;
    }

    let pattern_bytes = pattern.as_bytes();
    let (packed_pattern_full, packed_n_mask_full) = pack_sequence(pattern_bytes);
    let pattern_len_bits = pattern.len() * 2;

    if packed_pattern_full.len() > 1 {
        let mut count = 0;

        let first_chunk = packed_pattern_full[0];
        let first_n_mask = packed_n_mask_full[0];
        let pattern_simd = _mm256_set1_epi64x(first_chunk as i64);
        let n_mask_simd = _mm256_set1_epi64x(first_n_mask as i64);

        for seq in packed_sequences {
            for (i, window) in seq.windows(4).enumerate() {
                let data = _mm256_loadu_si256(window.as_ptr() as *const __m256i);
                let xor_res = _mm256_xor_si256(data, pattern_simd);
                let and_res = _mm256_and_si256(xor_res, n_mask_simd);
                let cmp = _mm256_cmpeq_epi64(and_res, _mm256_setzero_si256());
                let mask = _mm256_movemask_epi8(cmp);

                if mask != 0 {
                    for j in 0..4 {
                        if (mask >> (j * 8)) & 0xFF == 0xFF {
                            if n_aware_starts_with(&seq[i + j + 1..], &packed_pattern_full[1..], &packed_n_mask_full[1..]) {
                                count += 1;
                            }
                        }
                    }
                }
            }
        }
        return count;
    }

    let pattern_chunk = packed_pattern_full[0];
    let n_mask_chunk = packed_n_mask_full[0];
    let len_mask = if pattern_len_bits == 64 {
        u64::MAX
    } else {
        (1u64 << pattern_len_bits) - 1
    };
    let final_mask = len_mask & n_mask_chunk;

    let mut total_occurrences = 0;

    for seq in packed_sequences {
        if seq.is_empty() {
            continue;
        }

        let pattern_vec = _mm256_set1_epi64x(pattern_chunk as i64);
        let mask_vec = _mm256_set1_epi64x(final_mask as i64);

        for chunks in seq.windows(4 + 1).step_by(4) {
            let data = _mm256_loadu_si256(chunks.as_ptr() as *const __m256i);

            let mut combined_mask = 0;

            // TODO: use loop somehow
            let xor_res = _mm256_xor_si256(data, pattern_vec);
            let and_res = _mm256_and_si256(xor_res, mask_vec);
            let cmp = _mm256_cmpeq_epi64(and_res, _mm256_setzero_si256());
            combined_mask |= _mm256_movemask_epi8(cmp);

            if pattern_len_bits <= 62 {
                let shifted_data = _mm256_slli_epi64(data, 2);
                let xor_res = _mm256_xor_si256(shifted_data, pattern_vec);
                let and_res = _mm256_and_si256(xor_res, mask_vec);
                let cmp = _mm256_cmpeq_epi64(and_res, _mm256_setzero_si256());
                combined_mask |= _mm256_movemask_epi8(cmp);
            }

            let data_next = _mm256_loadu_si256(chunks[1..].as_ptr() as *const __m256i);
            macro_rules! check_align {
                ($imm:expr) => {
                    let aligned_data = _mm256_alignr_epi8(data_next, data, $imm);
                    let xor_res = _mm256_xor_si256(aligned_data, pattern_vec);
                    let and_res = _mm256_and_si256(xor_res, mask_vec);
                    let cmp = _mm256_cmpeq_epi64(and_res, _mm256_setzero_si256());
                    combined_mask |= _mm256_movemask_epi8(cmp);
                };
            }
            check_align!(1); check_align!(2); check_align!(3); check_align!(4);
            check_align!(5); check_align!(6); check_align!(7);

            total_occurrences += (combined_mask as u32).count_ones() as usize;
        }
    }
    total_occurrences
}

fn main() {
    let fastq_path = "data/1_control_18S_2019_minq7.fastq";

    let pattern_for_bio_search = "GATTACA";
    let pattern_for_packed_search = "GATTACA";

    println!("--- `bio` crate");
    let start_time = Instant::now();
    let sequences_bio = parse_fastq_bio(fastq_path).expect("Failed to parse FASTQ file with bio");
    let parsing_duration_bio = start_time.elapsed();
    println!("parsed {} sequences with bio in {:?}", sequences_bio.len(), parsing_duration_bio);

    let search_start_time = Instant::now();
    let match_count_bio = search_bio_windows(&sequences_bio, pattern_for_bio_search.as_bytes());
    let search_duration_bio = search_start_time.elapsed();
    println!("found {} occurrences of '{}' with bio in {:?}", match_count_bio, pattern_for_bio_search, search_duration_bio);

    println!("--- zerocopy mmap");
    let start_time_mmap = Instant::now();
    let file_mmap = File::open(fastq_path).expect("Could not open file for mmap");
    let mmap = unsafe { Mmap::map(&file_mmap).expect("Could not map file") };
    let packed_sequences_mmap = parse_and_pack_mmap(&mmap);
    let processing_duration_mmap = start_time_mmap.elapsed();
    println!("packed {} sequences in {:?}", packed_sequences_mmap.len(), processing_duration_mmap);
    
    println!("--- simd search");
    if is_x86_feature_detected!("avx2") {
        let search_start_time_simd = Instant::now();
        let match_count_simd = unsafe { search_packed_simd(&packed_sequences_mmap, pattern_for_packed_search) };
        let search_duration_simd = search_start_time_simd.elapsed();
        println!("Found {} occurrences of '{}' with SIMD in {:?}", match_count_simd, pattern_for_packed_search, search_duration_simd);
    } else {
        println!("AVX2 not supported on this CPU, skipping SIMD search");
    }

    println!("--- bloom filter");
    let pattern_for_bloom_search = "GATTACA";
    let kmer_size = pattern_for_bloom_search.len();

    let build_start = Instant::now();
    let mut bloom_filter = BloomFilter::new(1_000_000, 0.01);
    for seq in sequences_bio.iter() {
        if seq.len() >= kmer_size {
            for kmer in seq.windows(kmer_size) {
                bloom_filter.insert(kmer);
            }
        }
    }
    let build_duration = build_start.elapsed();
    println!("built BF in {:?}", build_duration);

    let query_start = Instant::now();
    let might_exist = bloom_filter.contains(pattern_for_bloom_search.as_bytes());
    let query_duration = query_start.elapsed();
    println!("BF query took {:?}", query_duration);
    println!("pattern '{}' might exist: {}", pattern_for_bloom_search, might_exist);
}