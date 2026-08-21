import csv
import xml.etree.ElementTree as ET

# File Paths
nodes_file = "foodon_nodes.csv"
edges_file = "foodon_edges.csv"
foodon_owl_file = "foodon-2025-02-01/foodon.owl"
out_nodes_file = "cam_nodes.csv"
out_edges_file = "cam_edges.csv"

# Configuration: Roots
ROOT_IDS = {
    "FOODON_00003042": "Herb Food Product",
    "FOODON_00001242": "Spice or Herb",
    "FOODON_03401298": "Dietary Supplement",
    "FOODON_03311585": "Herbal Tea",
    "FOODON_00001138": "Tea based beverage product",
    "FOODON_03316079": "Herbal Infusion",
}

print("--- CAM Subset Extractor (Structural) ---")
print("Loading data...")

# Namespaces
NS = {
    "rdf": "http://www.w3.org/1999/02/22-rdf-syntax-ns#",
}

# IRI prefixes
FOODON_PREFIX = "http://purl.obolibrary.org/obo/FOODON_"
CHEBI_PREFIX = "http://purl.obolibrary.org/obo/CHEBI_"
NCBI_PREFIX = "http://purl.obolibrary.org/obo/NCBITaxon_"

PROP_TO_REL = {
    # Food -> Chemical
    "http://purl.obolibrary.org/obo/FOODON_00002420": "has_ingredient",
    "http://purl.obolibrary.org/obo/FOODON_00001563": "has_defining_ingredient",
    # Food -> Organism
    "http://purl.obolibrary.org/obo/RO_0001000": "derives_from",
    "http://purl.obolibrary.org/obo/RO_0002162": "in_taxon",
}


def _is_foodon(iri: str) -> bool:
    return iri.startswith(FOODON_PREFIX)


def _is_chebi(iri: str) -> bool:
    return iri.startswith(CHEBI_PREFIX)


def _is_ncbi(iri: str) -> bool:
    return iri.startswith(NCBI_PREFIX)


def extract_semantic_edges():
    """
    Extract semantic edges encoded as OWL restrictions:
      FoodOn --has_ingredient--> ChEBI
      FoodOn --has_defining_ingredient--> ChEBI
      FoodOn --derives_from--> NCBI Taxon
      FoodOn --in_taxon--> NCBI Taxon
    """
    ingredient_edges = set()
    taxon_edges = set()

    context = ET.iterparse(foodon_owl_file, events=("start", "end"))
    context = iter(context)
    _, root = next(context)

    current_class = None
    for event, elem in context:
        if event == "start":
            if elem.tag.endswith("Class"):
                about = elem.get(f"{{{NS['rdf']}}}about")
                if about and _is_foodon(about):
                    current_class = about

        elif event == "end":
            if current_class and elem.tag.endswith("Restriction"):
                on_prop = None
                some = None
                for child in list(elem):
                    if child.tag.endswith("onProperty"):
                        on_prop = child.get(f"{{{NS['rdf']}}}resource")
                    elif child.tag.endswith("someValuesFrom"):
                        some = child.get(f"{{{NS['rdf']}}}resource")

                if on_prop and some and on_prop in PROP_TO_REL:
                    rel = PROP_TO_REL[on_prop]
                    if rel in ("has_ingredient", "has_defining_ingredient") and _is_chebi(some):
                        ingredient_edges.add((current_class, rel, some))
                    elif rel in ("derives_from", "in_taxon") and _is_ncbi(some):
                        taxon_edges.add((current_class, rel, some))

            if elem.tag.endswith("Class"):
                current_class = None
                root.clear()

    return ingredient_edges, taxon_edges


# 1. Load FoodOn Nodes & Taxonomy Edges
nodes = {} 
with open(nodes_file, 'r', encoding='utf-8') as f:
    reader = csv.reader(f)
    next(reader)
    for row in reader:
        iri, label = row[0], row[1]
        if _is_foodon(iri):
            nodes[iri] = label

children_map = {} 
with open(edges_file, 'r', encoding='utf-8') as f:
    reader = csv.reader(f)
    next(reader)
    for row in reader:
        s, p, o = row
        if p == "subClassOf" and _is_foodon(s) and _is_foodon(o):
            if o not in children_map:
                children_map[o] = []
            children_map[o].append(s)

print(f"Loaded {len(nodes)} FoodOn nodes.")
print("Extracting semantic edges from OWL restrictions...")
ingredient_edges, taxon_edges = extract_semantic_edges()
chem_linked_nodes = {s for (s, rel, o) in ingredient_edges}
print(f"Found {len(ingredient_edges)} Food→ChEBI ingredient edges (restrictions).")
print(f"Found {len(taxon_edges)} Food→NCBI taxon edges (restrictions).")

# 2. Identify Selected Nodes
selected_nodes = set()
selection_reason = {} 

# A. Traversal from Roots
print("Strategy 1: Hierarchy Traversal...")
full_root_uris = []
for rid, name in ROOT_IDS.items():
    uri = f"http://purl.obolibrary.org/obo/{rid}"
    if uri in nodes:
        full_root_uris.append(uri)
        selected_nodes.add(uri)
        selection_reason[uri] = "Root"
    else:
        print(f"Warning: Root not found in FoodOn nodes: {rid} ({name})")

queue = full_root_uris[:]
while queue:
    current = queue.pop(0)
    children = children_map.get(current, [])
    for child in children:
        if child not in selected_nodes:
            selected_nodes.add(child)
            selection_reason[child] = "Hierarchy"
            queue.append(child)

print(f"Selected {len(selected_nodes)} nodes via hierarchy.")

# B. Chemical Rescue
print("Strategy 2: Chemical Connectivity...")
for nid in chem_linked_nodes:
    if nid not in selected_nodes and nid in nodes:
        selected_nodes.add(nid)
        selection_reason[nid] = "Has Chemical Link"

print(f"Total selected nodes: {len(selected_nodes)}")

# 3. Quality Control
print("Applying Quality Control...")
obsolete_status_codes = ["IAO_0000231", "IAO_0000103"]
obsolete_nodes = set()

# Check Status Edges (stream over file; do not rely on in-memory edge list)
with open(edges_file, 'r', encoding='utf-8') as f:
    reader = csv.reader(f)
    next(reader)
    for s, p, o in reader:
        if s in selected_nodes and "curation status" in p.lower():
            if any(bad_code in o for bad_code in obsolete_status_codes):
                obsolete_nodes.add(s)

# Check Labels
for nid in selected_nodes:
    if nodes.get(nid, "").lower().startswith("obsolete"):
        obsolete_nodes.add(nid)

final_nodes = selected_nodes - obsolete_nodes
print(f"Removed {len(obsolete_nodes)} obsolete nodes. Final Count: {len(final_nodes)}")

# 4. Extract Edges
final_edges = set()

# 4A. Internal FoodOn taxonomy edges
for parent, children in children_map.items():
    if parent not in final_nodes:
        continue
    for child in children:
        if child in final_nodes:
            final_edges.add((child, "subClassOf", parent))

# 4B. Food -> ChEBI ingredient edges
for s, rel, o in ingredient_edges:
    if s in final_nodes:
        final_edges.add((s, rel, o))

# 4C. Food -> NCBI taxon edges
for s, rel, o in taxon_edges:
    if s in final_nodes:
        final_edges.add((s, rel, o))

# 5. Write Output
print("Writing output files...")
with open(out_nodes_file, 'w', newline='', encoding='utf-8') as f:
    writer = csv.writer(f)
    writer.writerow(["id", "label", "selection_method"])
    for nid in sorted(final_nodes):
        writer.writerow([nid, nodes.get(nid, nid), selection_reason.get(nid, "Context")])

with open(out_edges_file, 'w', newline='', encoding='utf-8') as f:
    writer = csv.writer(f)
    writer.writerow(["source", "relationship", "target"])
    for s, rel, o in sorted(final_edges):
        writer.writerow([s, rel, o])

print("Done.")
