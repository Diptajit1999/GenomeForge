
from Bio import SeqIO
import networkx as nx
from collections import Counter

# -----------------------------------
# 1. Read FASTQ file
# -----------------------------------

reads = []

for record in SeqIO.parse("sample.fastq", "fastq"):
    reads.append(str(record.seq).upper())

print("Total reads:", len(reads))


# -----------------------------------
# 2. Generate k-mers and count frequency
# -----------------------------------

k = 31

kmer_counts = Counter()

for sequence in reads:
    for i in range(len(sequence) - k + 1):

        kmer = sequence[i:i+k]

        # Keep only valid DNA k-mers
        if set(kmer) <= set("ATGC"):
            kmer_counts[kmer] += 1


print("\nTotal k-mer occurrences:", sum(kmer_counts.values()))
print("Unique k-mers:", len(kmer_counts))


# -----------------------------------
# 3. Build De Bruijn Graph
# -----------------------------------

G = nx.MultiDiGraph()

for kmer, frequency in kmer_counts.items():

    prefix = kmer[:-1]
    suffix = kmer[1:]

    # Add one edge for every occurrence.
    # Repeated k-mers become parallel edges.
    for _ in range(frequency):
        G.add_edge(
            prefix,
            suffix,
            kmer=kmer,
            frequency=frequency
        )


print("\nDe Bruijn Graph Statistics")
print("--------------------------")
print("Nodes:", G.number_of_nodes())
print("Edges:", G.number_of_edges())


# -----------------------------------
# 4. Display k-mer frequency
# -----------------------------------

print("\nTop 20 frequent k-mers")
print("----------------------")

for kmer, frequency in kmer_counts.most_common(20):
    print(f"K-mer: {kmer} | Frequency: {frequency}")


# -----------------------------------
# 5. Find weakly connected components
# -----------------------------------

components = list(nx.weakly_connected_components(G))

print("\nConnected components:", len(components))


# -----------------------------------
# 6. Find Eulerian paths
# -----------------------------------

eulerian_paths = []

for component_number, component_nodes in enumerate(components, start=1):

    # Extract the subgraph for this component
    subgraph = G.subgraph(component_nodes).copy()

    print(f"\nComponent {component_number}")
    print("--------------------------")
    print("Nodes:", subgraph.number_of_nodes())
    print("Edges:", subgraph.number_of_edges())

    # Check whether an Eulerian path exists
    if nx.has_eulerian_path(subgraph):

        print("Eulerian path: EXISTS")

        # Find one Eulerian path
        path_edges = list(
            nx.eulerian_path(subgraph, keys=True)
        )

        # Reconstruct the DNA sequence from the path
        if path_edges:
            reconstructed_sequence = path_edges[0][0]

            for source, destination, key in path_edges:
                reconstructed_sequence += destination[-1]

            eulerian_paths.append(reconstructed_sequence)

            print("Eulerian path edges:", len(path_edges))
            print("Reconstructed sequence length:",
                  len(reconstructed_sequence))
            print("Reconstructed sequence:")
            print(reconstructed_sequence)

    else:
        print("Eulerian path: DOES NOT EXIST")


# -----------------------------------
# 7. Final results
# -----------------------------------

print("\nFinal Results")
print("-------------")
print("Total Eulerian paths found:", len(eulerian_paths))

for i, sequence in enumerate(eulerian_paths, start=1):
    print(f"\nPath {i}:")
    print(sequence)
