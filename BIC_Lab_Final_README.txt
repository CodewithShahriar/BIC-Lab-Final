
[1] Helper Functions
======================================================================

-------------------- CODE START --------------------------------------

import random
from collections import defaultdict, Counter


def read_lines(text):
    return [line.strip() for line in text.strip().splitlines() if line.strip()]


def format_adjacency(graph):
    lines = []
    for node in sorted(graph):
        if graph[node]:
            lines.append(f"{node} -> {','.join(graph[node])}")
    return "\n".join(lines)

-------------------- CODE END ----------------------------------------


======================================================================
[2] Implement RandomizedMotifSearch
======================================================================

-------------------- CODE START --------------------------------------

def score(motifs):
    total = 0
    for column in zip(*motifs):
        most_common_count = Counter(column).most_common(1)[0][1]
        total += len(motifs) - most_common_count
    return total


def profile_with_pseudocounts(motifs):
    k = len(motifs[0])
    profile = []
    for j in range(k):
        counts = {base: 1 for base in "ACGT"}
        for motif in motifs:
            counts[motif[j]] += 1
        total = len(motifs) + 4
        profile.append({base: counts[base] / total for base in "ACGT"})
    return profile


def kmer_probability(kmer, profile):
    p = 1.0
    for j, base in enumerate(kmer):
        p *= profile[j][base]
    return p


def profile_most_probable_kmer(text, k, profile):
    best_kmer, best_p = text[:k], -1.0
    for i in range(len(text) - k + 1):
        kmer = text[i:i + k]
        p = kmer_probability(kmer, profile)
        if p > best_p:
            best_kmer, best_p = kmer, p
    return best_kmer


def randomized_motif_search(dna, k, t):
    motifs = []
    for seq in dna:
        start = random.randint(0, len(seq) - k)
        motifs.append(seq[start:start + k])
    best_motifs = motifs
    while True:
        profile = profile_with_pseudocounts(motifs)
        motifs = [profile_most_probable_kmer(seq, k, profile) for seq in dna]
        if score(motifs) < score(best_motifs):
            best_motifs = motifs
        else:
            return best_motifs


def repeated_randomized_motif_search(dna, k, t, runs=1000):
    best = None
    for _ in range(runs):
        motifs = randomized_motif_search(dna, k, t)
        if best is None or score(motifs) < score(best):
            best = motifs
    return best


input = """
8 5
CGCCCCTCTCGGGGGTGTTCAGTAAACGGCCA
GGGCGAGGTATGTGTAAGTGCCAAGGTGCCAG
TAGTACCGAGACCGAAAGAAGTATACAGGCGT
TAGATCAAGTTTCAGGTGCACGTCGGTGAACC
AATCCACCAGCTCCACGTGCAATGTTGGCCTA
"""
lines = read_lines(input)
k, t = map(int, lines[0].split())
dna = lines[1:1 + t]

random.seed(0)
result = repeated_randomized_motif_search(dna, k, t)
print("\n".join(result))
print("score =", score(result))

-------------------- CODE END ----------------------------------------


======================================================================
[3] Implement GibbsSampler
======================================================================

-------------------- CODE START --------------------------------------

def profile_random_kmer(text, k, profile):
    kmers = [text[i:i + k] for i in range(len(text) - k + 1)]
    weights = [kmer_probability(kmer, profile) for kmer in kmers]
    return random.choices(kmers, weights=weights, k=1)[0]


def gibbs_sampler(dna, k, t, n):
    motifs = []
    for seq in dna:
        start = random.randint(0, len(seq) - k)
        motifs.append(seq[start:start + k])
    best_motifs = motifs[:]
    best_score = score(best_motifs)

    for _ in range(n):
        i = random.randrange(t)
        others = motifs[:i] + motifs[i + 1:]
        profile = profile_with_pseudocounts(others)
        motifs[i] = profile_random_kmer(dna[i], k, profile)
        s = score(motifs)
        if s < best_score:
            best_motifs, best_score = motifs[:], s
    return best_motifs


def repeated_gibbs_sampler(dna, k, t, n, starts=20):
    best = None
    for _ in range(starts):
        motifs = gibbs_sampler(dna, k, t, n)
        if best is None or score(motifs) < score(best):
            best = motifs
    return best


input = """
8 5 100
CGCCCCTCTCGGGGGTGTTCAGTAAACGGCCA
GGGCGAGGTATGTGTAAGTGCCAAGGTGCCAG
TAGTACCGAGACCGAAAGAAGTATACAGGCGT
TAGATCAAGTTTCAGGTGCACGTCGGTGAACC
AATCCACCAGCTCCACGTGCAATGTTGGCCTA
"""
lines = read_lines(input)
k, t, n = map(int, lines[0].split())
dna = lines[1:1 + t]

random.seed(1)
result = repeated_gibbs_sampler(dna, k, t, n)
print("\n".join(result))
print("score =", score(result))

-------------------- CODE END ----------------------------------------


======================================================================
[4] Implement DistanceBetweenPatternAndStrings
======================================================================

-------------------- CODE START --------------------------------------

def hamming_distance(a, b):
    return sum(1 for x, y in zip(a, b) if x != y)


def distance_between_pattern_and_strings(pattern, dna):
    k = len(pattern)
    total = 0
    for text in dna:
        best = min(hamming_distance(pattern, text[i:i + k])
                   for i in range(len(text) - k + 1))
        total += best
    return total


input = """
AAA
TTACCTTAAC GATATCTGTC ACGGCGTTCG CCCTAAAGAG CGTCAGAGGT
"""
lines = read_lines(input)
pattern = lines[0]
dna = " ".join(lines[1:]).split()
print(distance_between_pattern_and_strings(pattern, dna))

-------------------- CODE END ----------------------------------------


======================================================================
[5] Generate the k-mer Composition of a String
======================================================================

-------------------- CODE START --------------------------------------

def kmer_composition(text, k):
    return [text[i:i + k] for i in range(len(text) - k + 1)]


input = """
5
CAATCCAAC
"""
lines = read_lines(input)
k = int(lines[0])
text = lines[1]
print("\n".join(kmer_composition(text, k)))

-------------------- CODE END ----------------------------------------


======================================================================
[6] Reconstruct a String from its Genome Path
======================================================================

-------------------- CODE START --------------------------------------

def genome_path_to_string(path):
    text = path[0]
    for kmer in path[1:]:
        text += kmer[-1]
    return text


input = """
ACCGA
CCGAA
CGAAG
GAAGC
AAGCT
"""
path = read_lines(input)
print(genome_path_to_string(path))

-------------------- CODE END ----------------------------------------


======================================================================
[7] Construct the Overlap Graph of a Collection of k-mers
======================================================================

-------------------- CODE START --------------------------------------

def overlap_graph(patterns):
    by_prefix = defaultdict(list)
    for p in patterns:
        by_prefix[p[:-1]].append(p)

    graph = {}
    for p in patterns:
        suffix = p[1:]
        neighbours = sorted(set(by_prefix.get(suffix, [])))
        if neighbours:
            graph.setdefault(p, [])
            for q in neighbours:
                if q not in graph[p]:
                    graph[p].append(q)
    return graph


input = """
ATGCG
GCATG
CATGC
AGGCA
GGCAT
"""
patterns = read_lines(input)
graph = overlap_graph(patterns)
for node in sorted(graph):
    for nb in graph[node]:
        print(f"{node} -> {nb}")

-------------------- CODE END ----------------------------------------


======================================================================
[8] Construct the De Bruijn Graph of a String
======================================================================

-------------------- CODE START --------------------------------------

def de_bruijn_from_string(text, k):
    graph = defaultdict(list)
    for i in range(len(text) - k + 1):
        kmer = text[i:i + k]
        graph[kmer[:-1]].append(kmer[1:])
    return {node: sorted(nbs) for node, nbs in graph.items()}


input = """
4
AAGATTCTCTAAGA
"""
lines = read_lines(input)
k = int(lines[0])
text = lines[1]
print(format_adjacency(de_bruijn_from_string(text, k)))

-------------------- CODE END ----------------------------------------


======================================================================
[9] Construct the De Bruijn Graph of a Collection of k-mers
======================================================================

-------------------- CODE START --------------------------------------

def de_bruijn_from_kmers(patterns):
    graph = defaultdict(list)
    for kmer in patterns:
        graph[kmer[:-1]].append(kmer[1:])
    return {node: sorted(nbs) for node, nbs in graph.items()}


input = """
GAGG
CAGG
GGGG
GGGA
CAGG
AGGG
GGAG
"""
patterns = read_lines(input)
print(format_adjacency(de_bruijn_from_kmers(patterns)))

-------------------- CODE END ----------------------------------------


======================================================================
[10] Find an Eulerian Cycle in a Graph
======================================================================

-------------------- CODE START --------------------------------------

def parse_adjacency_list(text):
    graph = defaultdict(list)
    for line in read_lines(text):
        left, right = line.split("->")
        graph[left.strip()].extend(x.strip() for x in right.split(","))
    return graph


def eulerian_cycle(graph, start=None):
    remaining = {u: list(vs) for u, vs in graph.items()}
    if start is None:
        start = next(iter(remaining))
    stack = [start]
    cycle = []
    while stack:
        u = stack[-1]
        if remaining.get(u):
            v = remaining[u].pop()
            stack.append(v)
        else:
            cycle.append(stack.pop())
    return cycle[::-1]


input = """
0 -> 3
1 -> 0
2 -> 1,6
3 -> 2
4 -> 2
5 -> 4
6 -> 5,8
7 -> 9
8 -> 7
9 -> 6
"""
graph = parse_adjacency_list(input)
cycle = eulerian_cycle(graph, start="6")
print("->".join(cycle))
print("edges used:", len(cycle) - 1, "| edges in graph:", sum(len(v) for v in graph.values()))

-------------------- CODE END ----------------------------------------


======================================================================
[11] Find an Eulerian Path in a Graph
======================================================================

-------------------- CODE START --------------------------------------

def find_path_endpoints(graph):
    out_deg = Counter()
    in_deg = Counter()
    for u, vs in graph.items():
        out_deg[u] += len(vs)
        for v in vs:
            in_deg[v] += 1
    nodes = set(out_deg) | set(in_deg)
    start = end = None
    for node in nodes:
        if out_deg[node] - in_deg[node] == 1:
            start = node
        elif in_deg[node] - out_deg[node] == 1:
            end = node
    if start is None:
        start = next(iter(graph))
    return start, end


def eulerian_path(graph):
    start, _ = find_path_endpoints(graph)
    return eulerian_cycle(graph, start=start)


input = """
0 -> 2
1 -> 3
2 -> 1
3 -> 0,4
6 -> 3,7
7 -> 8
8 -> 9
9 -> 6
"""
graph = parse_adjacency_list(input)
print("->".join(eulerian_path(graph)))

-------------------- CODE END ----------------------------------------


======================================================================
[12] Reconstruct a String from its k-mer Composition
======================================================================

-------------------- CODE START --------------------------------------

def string_reconstruction(patterns):
    graph = defaultdict(list)
    for kmer in patterns:
        graph[kmer[:-1]].append(kmer[1:])
    path = eulerian_path(graph)
    return genome_path_to_string(path)


input = """
4
CTTA
ACCA
TACC
GGCT
GCTT
TTAC
"""
lines = read_lines(input)
k = int(lines[0])
patterns = lines[1:]
text = string_reconstruction(patterns)
print(text)
print("composition matches:", sorted(kmer_composition(text, k)) == sorted(patterns))

-------------------- CODE END ----------------------------------------


======================================================================
[13] Find a k-Universal Circular String
======================================================================

-------------------- CODE START --------------------------------------

def k_universal_circular_string(k):
    kmers = [format(i, f"0{k}b") for i in range(2 ** k)]
    graph = defaultdict(list)
    for kmer in kmers:
        graph[kmer[:-1]].append(kmer[1:])
    cycle = eulerian_cycle(graph)
    linear = genome_path_to_string(cycle)
    return linear[:2 ** k]


def is_k_universal_circular(s, k):
    wrapped = s + s[:k - 1]
    found = [wrapped[i:i + k] for i in range(len(s))]
    return len(found) == 2 ** k and len(set(found)) == 2 ** k


input = """
4
"""
k = int(read_lines(input)[0])
s = k_universal_circular_string(k)
print(s)
print("valid:", is_k_universal_circular(s, k))

-------------------- CODE END ----------------------------------------

