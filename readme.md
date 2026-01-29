### rust dna simd search test

goal is to find all occurrences of a short dna pattern within a fastq file  

benchmark:  

--- `bio` crate  
parsed 18357 sequences with bio in 18.9128ms  
found 106 occurrences of 'GATTACA' with bio in 3.6511ms  

--- zerocopy mmap  
packed 18357 sequences in 40.619ms  
--- simd search  
Found 208 occurrences of 'GATTACA' with SIMD in 341.2µs  

--- bloom filter  
built BF in 461.262ms  
BF query took 400ns  
pattern 'GATTACA' might exist: true  