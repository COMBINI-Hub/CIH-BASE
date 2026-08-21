import rdflib
import csv
import time

owl_file = "foodon-2025-02-01/foodon.owl"
nodes_file = "foodon_nodes.csv"
edges_file = "foodon_edges.csv"

print(f"Loading {owl_file}...")
g = rdflib.Graph()
g.parse(owl_file, format="xml")
print(f"Loaded {len(g)} triples.")

# Dictionaries to store data
nodes = {} # IRI -> Label
edges = [] # (Subject IRI, Predicate Label, Object IRI)

# Predicate Label Cache to avoid lookups
pred_labels = {}

# Standard OWL/RDF namespaces to skip for edge creation if you only want 'meaningful' edges
# We usually KEEP subClassOf (Taxonomy) but might want to filter others if they are just metadata.
# For now, we keep everything that connects two classes.

print("Processing graph...")
start_time = time.time()

# 1. First Pass: Collect all Labels for Nodes
# We look for (S, rdfs:label, O)
RDFS_LABEL = rdflib.term.URIRef("http://www.w3.org/2000/01/rdf-schema#label")
OWL_CLASS = rdflib.term.URIRef("http://www.w3.org/2002/07/owl#Class")

for s, p, o in g:
    # Collect Node Labels
    if p == RDFS_LABEL:
        if isinstance(s, rdflib.term.URIRef):
            nodes[str(s)] = str(o)
            
    # Collect Predicate Labels (for edges)
    if p == RDFS_LABEL and isinstance(s, rdflib.term.URIRef):
         pred_labels[str(s)] = str(o)

# 2. Second Pass: Collect Edges connecting Named Entities (URIs)
# We strictly want Subject(URI) -> Predicate -> Object(URI)
for s, p, o in g:
    if isinstance(s, rdflib.term.URIRef) and isinstance(o, rdflib.term.URIRef):
        # Filter: meaningful relationships usually imply the subject is a Class
        # But we can just take all URI-URI connections for the "Full" graph.
        
        s_str = str(s)
        p_str = str(p)
        o_str = str(o)
        
        # Get readable label for predicate
        p_name = pred_labels.get(p_str, p_str.split('#')[-1].split('/')[-1])
        
        edges.append((s_str, p_name, o_str))

# Ensure all nodes in edges exist in our node list (some might not have labels)
for s, p, o in edges:
    if s not in nodes:
        nodes[s] = s # Default to URI if no label
    if o not in nodes:
        nodes[o] = o

print(f"Extraction complete. Found {len(nodes)} nodes and {len(edges)} edges.")

# Write to CSV
print(f"Writing {nodes_file}...")
with open(nodes_file, 'w', newline='', encoding='utf-8') as f:
    writer = csv.writer(f)
    writer.writerow(["id", "label"])
    for iri, label in nodes.items():
        writer.writerow([iri, label])

print(f"Writing {edges_file}...")
with open(edges_file, 'w', newline='', encoding='utf-8') as f:
    writer = csv.writer(f)
    writer.writerow(["source", "relationship", "target"])
    for s, p, o in edges:
        writer.writerow([s, p, o])

print("Done.")
