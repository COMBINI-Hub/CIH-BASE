import xml.etree.ElementTree as ET
import csv

# File Paths
ncbi_file = "ncbitaxon/ncbitaxon.owl"
food_edges_file = "cam_edges.csv"
gmrepo_required_taxa_file = "gmrepo_required_taxa.csv"
disbiome_required_taxa_file = "disbiome_required_taxa.csv"
out_nodes = "ncbi_cam_nodes.csv"
out_edges = "ncbi_cam_edges.csv"
out_missing = "ncbi_missing_taxa.csv"
out_alt_map = "ncbi_alt_id_map.csv"

NS = {
    "rdf": "http://www.w3.org/1999/02/22-rdf-syntax-ns#",
    "rdfs": "http://www.w3.org/2000/01/rdf-schema#",
    "owl": "http://www.w3.org/2002/07/owl#"
}

print("--- NCBI Taxonomy CAM Subset Extractor ---")

NCBI_PREFIX = "http://purl.obolibrary.org/obo/NCBITaxon_"


def load_foodon_required_ids():
    required = set()
    with open(food_edges_file, "r", encoding="utf-8") as input_file:
        reader = csv.reader(input_file)
        next(reader)
        for _source, _predicate, target in reader:
            if target.startswith(NCBI_PREFIX):
                required.add(target)
    return required


def load_required_taxa_file(path):
    """Load a *_required_taxa.csv file. Accepts full NCBITaxon URIs or bare ids."""
    required = set()
    metadata = {}
    try:
        with open(path, "r", encoding="utf-8") as input_file:
            reader = csv.DictReader(input_file)
            for row in reader:
                taxon_id = row.get("id", "").strip()
                if not taxon_id:
                    continue
                if not taxon_id.startswith(NCBI_PREFIX):
                    taxon_id = f"{NCBI_PREFIX}{taxon_id}"
                required.add(taxon_id)
                metadata[taxon_id] = {
                    "label": row.get("label", "").strip(),
                    "rank": row.get("rank", "").strip(),
                    "superkingdom": row.get("superkingdom", "").strip(),
                }
    except FileNotFoundError:
        pass
    return required, metadata


# Step 0: Identify Required IDs from FoodOn + GMRepo
print("Pass 0: Reading FoodOn, GMRepo, and Disbiome requirements...")
foodon_required_ids = load_foodon_required_ids()
gmrepo_required_ids, gmrepo_taxa_metadata = load_required_taxa_file(gmrepo_required_taxa_file)
disbiome_required_ids, disbiome_taxa_metadata = load_required_taxa_file(disbiome_required_taxa_file)
taxa_metadata = {**gmrepo_taxa_metadata, **disbiome_taxa_metadata}
required_ids = foodon_required_ids | gmrepo_required_ids | disbiome_required_ids

print(f"FoodOn requires {len(foodon_required_ids)} specific organisms.")
print(f"GMRepo requires {len(gmrepo_required_ids)} specific organisms.")
print(f"Disbiome requires {len(disbiome_required_ids)} specific organisms.")
print(f"Combined required organisms: {len(required_ids)}")

# Step 1: Build Hierarchy Index (Streaming)
print("Pass 1: Indexing hierarchy (this is large)...")

parent_map = {} # Child -> Parent (NCBI is usually single-parent tree)
labels = {} # ID -> Label
ranks = {} # ID -> Rank (e.g., species/genus/family)
alt_to_primary = {} # merged/secondary taxon IRI -> current primary class IRI

context = ET.iterparse(ncbi_file, events=("start", "end"))
context = iter(context)
_, root = next(context)

current_class = None

count = 0
for event, elem in context:
    if event == "start":
        if elem.tag.endswith("Class"):
            about = elem.get(f"{{{NS['rdf']}}}about")
            if about:
                current_class = about
    
    elif event == "end":
        if current_class:
            if elem.tag.endswith("subClassOf"):
                resource = elem.get(f"{{{NS['rdf']}}}resource")
                if resource:
                    parent_map[current_class] = resource
            elif elem.tag.endswith("label"):
                labels[current_class] = elem.text
            elif elem.tag.endswith("has_rank"):
                resource = elem.get(f"{{{NS['rdf']}}}resource")
                if resource:
                    ranks[current_class] = resource
            elif elem.tag.endswith("hasAlternativeId"):
                alt = (elem.text or "").strip()
                if alt:
                    if ":" in alt and not alt.startswith("http"):
                        alt = alt.split(":", 1)[1]
                    alt_iri = alt if alt.startswith("http") else f"{NCBI_PREFIX}{alt}"
                    alt_to_primary[alt_iri] = current_class

        if elem.tag.endswith("Class"):
            current_class = None
            root.clear()
            count += 1
            if count % 200000 == 0:
                print(f"Scanned {count} classes...")

print(f"Indexed {len(parent_map)} relationships.")

# Step 2: Resolve merged/secondary taxon IDs, then compute ancestral closure
print("Pass 2: Resolving merged taxon IDs and calculating ancestors...")
print(f"Indexed {len(alt_to_primary)} alternative (merged) taxon IDs.")

selected_nodes = set()
selection_reason = {}
applied_remaps = {}  # old/merged required IRI -> current primary IRI


def resolve_required(rid):
    """Return the current primary IRI for a required taxon id.
    Records merged->primary remaps in applied_remaps. Returns rid unchanged
    if it is already a primary class or cannot be resolved."""
    if rid in labels:
        return rid
    primary = alt_to_primary.get(rid)
    if primary and primary in labels:
        applied_remaps[rid] = primary
        return primary
    return rid


def add_required(raw_ids, source_tag):
    for rid in sorted(raw_ids):
        resolved = resolve_required(rid)
        if resolved in labels:
            selected_nodes.add(resolved)
            if resolved not in selection_reason:
                selection_reason[resolved] = f"Required by {source_tag}"
            elif source_tag not in selection_reason[resolved]:
                selection_reason[resolved] += f"+{source_tag}"


add_required(foodon_required_ids, "FoodOn")
add_required(gmrepo_required_ids, "GMRepo")
add_required(disbiome_required_ids, "Disbiome")

queue = list(selected_nodes)


def truly_missing(raw_ids):
    return sorted(r for r in raw_ids if r not in labels and r not in applied_remaps)


missing_gmrepo_ids = truly_missing(gmrepo_required_ids)
missing_disbiome_ids = truly_missing(disbiome_required_ids)
print(f"Applied {len(applied_remaps)} merged->primary taxon remaps.")
print(f"Still-missing GMRepo taxa in ncbitaxon.owl: {len(missing_gmrepo_ids)}")
print(f"Still-missing Disbiome taxa in ncbitaxon.owl: {len(missing_disbiome_ids)}")

# Keep genuinely-absent taxa as placeholder organism nodes so every edge resolves.
for rid in missing_gmrepo_ids:
    selected_nodes.add(rid)
    selection_reason[rid] = "Required by GMRepo (Missing in ncbitaxon.owl)"
for rid in missing_disbiome_ids:
    if rid not in selected_nodes:
        selected_nodes.add(rid)
        selection_reason[rid] = "Required by Disbiome (Missing in ncbitaxon.owl)"

# Traverse Up
i = 0
while i < len(queue):
    curr = queue[i]
    i += 1
    
    parent = parent_map.get(curr)
    if parent and parent not in selected_nodes:
        # Check if parent exists in our label map (valid node)
        if parent in labels:
            selected_nodes.add(parent)
            selection_reason[parent] = "Ancestor"
            queue.append(parent)

print(f"Selected {len(selected_nodes)} organisms (Ancestral Closure).")

# Step 3: Write Output
print("Writing nodes...")
with open(out_nodes, 'w', newline='', encoding='utf-8') as f:
    writer = csv.writer(f)
    writer.writerow(["id", "label", "rank"])
    for nid in sorted(selected_nodes):
        rank = ""
        if nid in labels:
            raw_rank = ranks.get(nid, "")
            if raw_rank:
                if "NCBITaxon_" in raw_rank:
                    rank = raw_rank.split("NCBITaxon_")[-1]
                else:
                    rank = raw_rank.split("/")[-1].split("#")[-1]
            writer.writerow([nid, labels.get(nid, ""), rank])
        else:
            fallback = taxa_metadata.get(nid, {})
            writer.writerow([nid, fallback.get("label", ""), fallback.get("rank", "")])

print("Writing edges...")
with open(out_edges, 'w', newline='', encoding='utf-8') as f:
    writer = csv.writer(f)
    writer.writerow(["source", "relationship", "target"])
    for child in selected_nodes:
        parent = parent_map.get(child)
        if parent and parent in selected_nodes:
            writer.writerow([child, "subClassOf", parent])

print("Writing merged taxon-ID remap table...")
with open(out_alt_map, "w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(["old_id", "primary_id", "primary_label"])
    for old_iri in sorted(applied_remaps):
        primary = applied_remaps[old_iri]
        writer.writerow([old_iri, primary, labels.get(primary, "")])

print("Writing missing taxa report...")
with open(out_missing, "w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(["id", "source", "reason"])
    for rid in missing_gmrepo_ids:
        writer.writerow([rid, "GMRepo", "Not found in ncbitaxon.owl; exported as placeholder Organism node"])
    for rid in missing_disbiome_ids:
        writer.writerow([rid, "Disbiome", "Not found in ncbitaxon.owl; exported as placeholder Organism node"])

print("Done.")
