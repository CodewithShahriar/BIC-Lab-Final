# BIC Lab Final: Motif Finding & Genome Assembly Algorithms

A collection of Python implementations of core bioinformatics algorithms, covering **motif finding** and **genome assembly** (k-mer composition, overlap graphs, De Bruijn graphs, Eulerian paths/cycles). Everything is written in pure Python using only the standard library.

## Contents

| # | Algorithm | Main function(s) |
|---|-----------|------------------|
| 1 | Randomized Motif Search | `randomized_motif_search`, `repeated_randomized_motif_search` |
| 2 | Gibbs Sampler | `gibbs_sampler`, `repeated_gibbs_sampler` |
| 3 | Distance Between Pattern and Strings | `distance_between_pattern_and_strings` |
| 4 | k-mer Composition of a String | `kmer_composition` |
| 5 | String from a Genome Path | `genome_path_to_string` |
| 6 | Overlap Graph of k-mers | `overlap_graph` |
| 7 | De Bruijn Graph of a String | `de_bruijn_from_string` |
| 8 | De Bruijn Graph of a k-mer Collection | `de_bruijn_from_kmers` |
| 9 | Eulerian Cycle | `eulerian_cycle` |
| 10 | Eulerian Path | `eulerian_path` |
| 11 | String Reconstruction from k-mer Composition | `string_reconstruction` |
| 12 | k-Universal Circular String | `k_universal_circular_string` |

## Requirements

- Python 3.8+
- Jupyter Notebook / JupyterLab / Google Colab
- No external libraries needed (uses `random` and `collections` only)

## How to Run

```bash
git clone <your-repo-url>
cd <your-repo-folder>
jupyter notebook BIC_Lab_Final.ipynb
```

Or upload `BIC_Lab_Final.ipynb` to [Google Colab](https://colab.research.google.com/) and run all cells.

## Helper Functions

- `read_lines(text)` – splits a multi-line input string into a list of non-empty, stripped lines.
- `format_adjacency(graph)` – prints a graph as `node -> neighbor1,neighbor2`.

Each problem stores its sample data in an `input = """..."""` string and parses it with `read_lines`, so you can replace the sample with your own dataset.

## Algorithm Details

### 1. Randomized Motif Search
Starts with random k-mers from each DNA string, then repeatedly builds a profile matrix (with **Laplace pseudocounts**) and picks the most probable k-mer from each string until the score stops improving. The search is repeated (default 1000 runs) and the best-scoring motif set is returned.

- **Input:** `k t` followed by `t` DNA strings
- **Output:** best motifs and their score

### 2. Gibbs Sampler
Starts from random motifs. In each of `N` iterations, one string is removed at random, a profile is built from the rest, and a new k-mer is sampled from that string in proportion to its probability under the profile. Repeated for 20 random starts.

- **Input:** `k t N` followed by `t` DNA strings
- **Output:** best motifs and their score

### 3. Distance Between Pattern and Strings
For a given pattern, finds the minimum Hamming distance to any k-mer in each DNA string and sums these distances.

### 4. k-mer Composition
Returns all overlapping k-mers of a string.

### 5. String from Genome Path
Reconstructs a string from an ordered list of overlapping k-mers.

### 6. Overlap Graph
Connects k-mer `A` to k-mer `B` if the suffix of `A` equals the prefix of `B`.

### 7 & 8. De Bruijn Graph
Nodes are (k-1)-mers and each k-mer is an edge from its prefix to its suffix. Built either directly from a string or from a collection of k-mers.

### 9. Eulerian Cycle
Finds a cycle that visits every edge exactly once, using an iterative stack-based (Hierholzer's) approach.

### 10. Eulerian Path
Finds the start node (out-degree minus in-degree equals 1) and runs the Eulerian cycle routine from it.

### 11. String Reconstruction
Builds a De Bruijn graph from k-mers, finds an Eulerian path, and converts the path back to a string. Also verifies that the reconstructed string's composition matches the input.

### 12. k-Universal Circular String
Builds the binary De Bruijn graph of all `2^k` binary k-mers, finds an Eulerian cycle, and returns a circular string that contains every binary k-mer exactly once. Includes a validator `is_k_universal_circular`.

## Example

```python
input = """
5
CAATCCAAC
"""
lines = read_lines(input)
k = int(lines[0])
text = lines[1]
print("\n".join(kmer_composition(text, k)))
```

**Output**
```
CAATC
AATCC
ATCCA
TCCAA
CCAAC
```

## Notes

- Randomized Motif Search and Gibbs Sampler are stochastic. Seeds are fixed (`random.seed(0)` and `random.seed(1)`) so results are reproducible; change the seed or increase the number of runs/starts for different or better results.
- Eulerian cycle and path outputs may differ from other valid answers, since multiple correct paths can exist.

## License

This project is for educational / lab purposes.
