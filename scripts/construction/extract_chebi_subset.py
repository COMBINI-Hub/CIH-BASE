import xml.etree.ElementTree as ET
import csv

# File Paths
chebi_file = "chebi/chebi.owl"
food_edges_file = "cam_edges.csv" # Input from FoodOn
out_nodes = "chebi_cam_nodes.csv"
out_edges = "chebi_cam_edges.csv"

# Selection roots
CHEMICAL_TAXONOMY_ROOTS = {
    # Chemical entity classes (selected by subClassOf traversal)
    "http://purl.obolibrary.org/obo/CHEBI_47916", # Flavonoid
}

ROLE_ROOTS = {
    # Role classes (selected via RO_0000087 has_role restrictions)
    "http://purl.obolibrary.org/obo/CHEBI_76924", # Plant metabolite (role)
    "http://purl.obolibrary.org/obo/CHEBI_33229", # Vitamin (Role)
    "http://purl.obolibrary.org/obo/CHEBI_22586", # Antioxidant (Role)
    "http://purl.obolibrary.org/obo/CHEBI_23888", # Drug (Role)
}

HAS_ROLE_PROP = "http://purl.obolibrary.org/obo/RO_0000087"

NS = {
    "rdf": "http://www.w3.org/1999/02/22-rdf-syntax-ns#",
    "rdfs": "http://www.w3.org/2000/01/rdf-schema#",
    "owl": "http://www.w3.org/2002/07/owl#",
    "obo": "http://purl.obolibrary.org/obo/"
}

print("--- ChEBI CAM Subset Extractor (Connected) ---")

# Step 0: Identify Required IDs from FoodOn
print("Pass 0: Reading FoodOn requirements...")
required_ids = set()
with open(food_edges_file, 'r', encoding='utf-8') as f:
    reader = csv.reader(f)
    next(reader)
    for s, p, o in reader:
        if o.startswith("http://purl.obolibrary.org/obo/CHEBI_"):
            required_ids.add(o)

print(f"FoodOn requires {len(required_ids)} specific chemicals.")

# Step 1: Build Hierarchy + has_role restriction map (Streaming)
print("Pass 1: Indexing hierarchy and role restrictions...")

parent_map = {} # Child -> [Parents]
labels = {} # ID -> Label
role_map = {} # Child -> {Role fillers}

context = ET.iterparse(chebi_file, events=("start", "end"))
context = iter(context)
_, root = next(context)

current_class = None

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
                    if current_class not in parent_map: parent_map[current_class] = []
                    parent_map[current_class].append(resource)
            elif elem.tag.endswith("label"):
                labels[current_class] = elem.text
            elif elem.tag.endswith("Restriction"):
                on_prop = None
                some = None
                for child in list(elem):
                    if child.tag.endswith("onProperty"):
                        on_prop = child.get(f"{{{NS['rdf']}}}resource")
                    elif child.tag.endswith("someValuesFrom"):
                        some = child.get(f"{{{NS['rdf']}}}resource")
                if on_prop == HAS_ROLE_PROP and some:
                    if current_class not in role_map:
                        role_map[current_class] = set()
                    role_map[current_class].add(some)
        
        if elem.tag.endswith("Class"):
            current_class = None
            root.clear()

print(f"Indexed {len(parent_map)} relationships.")
print(f"Indexed has_role restrictions for {len(role_map)} classes.")

# Step 2: Select Nodes (taxonomy roots + has_role roots + FoodOn-required)
print("Pass 2: Selecting Nodes...")
selected_nodes = set()
selection_reason = {}

chem_desc_memo = {}
role_desc_memo = {}

def is_descendant_of_any(node_id, roots, memo):
    if node_id in memo:
        return memo[node_id]
    if node_id in roots:
        memo[node_id] = True
        return True
    for p in parent_map.get(node_id, []):
        if is_descendant_of_any(p, roots, memo):
            memo[node_id] = True
            return True
    memo[node_id] = False
    return False

# Selection Logic
# 1) FoodOn-required chemicals
for rid in required_ids:
    if rid in labels:
        selected_nodes.add(rid)
        selection_reason[rid] = "Required by FoodOn"

# 2) Descendants of chemical taxonomy roots (e.g., flavonoids)
for node_id in labels.keys():
    if node_id in selected_nodes:
        continue
    if is_descendant_of_any(node_id, CHEMICAL_TAXONOMY_ROOTS, chem_desc_memo):
        selected_nodes.add(node_id)
        selection_reason[node_id] = "Descendant of Chemical Root"

# 3) Chemicals with CAM roles (via has_role restrictions)
for chemical_id, role_fillers in role_map.items():
    if chemical_id in selected_nodes:
        continue
    if any(is_descendant_of_any(r, ROLE_ROOTS, role_desc_memo) for r in role_fillers):
        selected_nodes.add(chemical_id)
        selection_reason[chemical_id] = "Has CAM Role"

# 4) Add ancestors for connectivity (taxonomy only)
queue = list(selected_nodes)
seen = set(queue)
while queue:
    curr = queue.pop(0)
    for p in parent_map.get(curr, []):
        if p in labels and p not in selected_nodes:
            selected_nodes.add(p)
            selection_reason.setdefault(p, "Ancestor")
            if p not in seen:
                seen.add(p)
                queue.append(p)

print(f"Selected {len(selected_nodes)} relevant chemical entities.")

# Step 3: Write Output
print("Writing nodes...")
with open(out_nodes, 'w', newline='', encoding='utf-8') as f:
    writer = csv.writer(f)
    writer.writerow(["id", "label", "reason"])
    for nid in sorted(selected_nodes):
        writer.writerow([nid, labels.get(nid, ""), selection_reason.get(nid, "Context")])

print("Writing edges...")
with open(out_edges, 'w', newline='', encoding='utf-8') as f:
    writer = csv.writer(f)
    writer.writerow(["source", "relationship", "target"])
    for child, parents in parent_map.items():
        if child in selected_nodes:
            for p in parents:
                if p in selected_nodes:
                    writer.writerow([child, "subClassOf", p])

print("Done.")
