use ahash::RandomState;

pub struct BloomFilter {
    bits: Vec<u64>,
    num_hashes: usize,
    hash_builders: [RandomState; 2],
}

impl BloomFilter {
    pub fn new(num_items: usize, fp_rate: f64) -> Self {
        let (num_bits, num_hashes) = Self::optimal_params(num_items, fp_rate);
        
        let hash_builders = [RandomState::new(), RandomState::new()];

        BloomFilter {
            bits: vec![0; (num_bits + 63) / 64],
            num_hashes,
            hash_builders,
        }
    }

    fn optimal_params(num_items: usize, fp_rate: f64) -> (usize, usize) {
        let num_items = num_items as f64;
        let ln2 = std::f64::consts::LN_2;

        let num_bits = -((num_items * fp_rate.ln()) / (ln2 * ln2)).ceil() as usize;
        let num_hashes = ((num_bits as f64 / num_items) * ln2).ceil() as usize;

        (num_bits, num_hashes)
    }

    #[inline]
    fn get_hashes(&self, item: &[u8]) -> impl Iterator<Item = u64> {
        let h1 = self.hash_builders[0].hash_one(item);
        let h2 = self.hash_builders[1].hash_one(item);
        (0..self.num_hashes as u64).map(move |i| h1.wrapping_add(i.wrapping_mul(h2)))
    }

    pub fn insert(&mut self, item: &[u8]) {
        let hashes: Vec<u64> = self.get_hashes(item).collect();

        let total_bits = self.bits.len() * 64;
        if total_bits == 0 { return; }

        for hash in hashes {
            let bit_index = (hash as usize) % total_bits;
            let chunk_index = bit_index / 64;
            let bit_in_chunk_pos = bit_index % 64;
            self.bits[chunk_index] |= 1 << bit_in_chunk_pos;
        }
    }

    pub fn contains(&self, item: &[u8]) -> bool {
        let total_bits = self.bits.len() * 64;
        if total_bits == 0 { return false; }

        for hash in self.get_hashes(item) {
            let bit_index = (hash as usize) % total_bits;
            let chunk_index = bit_index / 64;
            let bit_in_chunk_pos = bit_index % 64;
            if (self.bits[chunk_index] & (1 << bit_in_chunk_pos)) == 0 {
                return false;
            }
        }
        true
    }
}