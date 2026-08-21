import json
import time
from datetime import datetime
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen


BASE_API = "https://wakanmoview.inm.u-toyama.ac.jp/kampo/api"
RAW_ROOT = Path("kampodb/raw")
LATEST_POINTER = RAW_ROOT / "LATEST"
REQUEST_DELAY_SECONDS = 0.15
TIMEOUT_SECONDS = 60


def fetch_json(path):
    url = f"{BASE_API}/{path.lstrip('/')}"
    request = Request(
        url,
        headers={
            "User-Agent": "CIM-KG-KampoDB-Integrator/1.0",
            "Accept": "application/json",
        },
    )
    with urlopen(request, timeout=TIMEOUT_SECONDS) as response:
        payload = response.read().decode("utf-8")
    return json.loads(payload)


def write_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as output_file:
        json.dump(payload, output_file, ensure_ascii=False, indent=2, sort_keys=True)
        output_file.write("\n")


def extract_value_list(payload):
    if isinstance(payload, dict):
        return payload.get("value", [])
    if isinstance(payload, list):
        if payload and isinstance(payload[0], dict) and "value" in payload[0]:
            return payload[0].get("value", [])
        return payload
    return []


def fetch_and_store(snapshot_dir, category, entity_id, endpoint):
    output_path = snapshot_dir / category / str(entity_id) / f"{endpoint}.json"
    if output_path.exists() and output_path.stat().st_size > 0:
        with open(output_path, "r", encoding="utf-8") as input_file:
            return json.load(input_file)

    payload = fetch_json(f"{category}/{entity_id}/{endpoint}")
    write_json(output_path, payload)
    time.sleep(REQUEST_DELAY_SECONDS)
    return payload


def main():
    RAW_ROOT.mkdir(parents=True, exist_ok=True)
    snapshot_name = datetime.now().strftime("%Y-%m-%d")
    snapshot_dir = RAW_ROOT / snapshot_name
    snapshot_dir.mkdir(parents=True, exist_ok=True)

    print("--- KampoDB Snapshot Fetcher ---")
    print(f"Writing snapshot to {snapshot_dir}")

    formula_index = fetch_json("formula/")
    write_json(snapshot_dir / "formula_index.json", formula_index)
    time.sleep(REQUEST_DELAY_SECONDS)

    crude_index = fetch_json("crude/")
    write_json(snapshot_dir / "crude_index.json", crude_index)
    time.sleep(REQUEST_DELAY_SECONDS)

    formula_entries = extract_value_list(formula_index)
    crude_entries = extract_value_list(crude_index)
    compound_ids = set()
    print(f"Formula entries: {len(formula_entries)}")
    print(f"Crude drug entries: {len(crude_entries)}")

    for index, entry in enumerate(formula_entries, start=1):
        formula_id = entry.get("id")
        if not formula_id:
            continue
        print(f"[formula {index}/{len(formula_entries)}] {formula_id}")
        for endpoint in ["info", "crude", "compound", "protein"]:
            payload = fetch_and_store(snapshot_dir, "formula", formula_id, endpoint)
            if endpoint == "compound":
                for compound_entry in extract_value_list(payload):
                    compound_id = compound_entry.get("id")
                    if compound_id is not None:
                        compound_ids.add(str(compound_id))

    for index, entry in enumerate(crude_entries, start=1):
        crude_id = entry.get("id")
        if crude_id is None:
            continue
        print(f"[crude {index}/{len(crude_entries)}] {crude_id}")
        for endpoint in ["info", "compound", "protein"]:
            payload = fetch_and_store(snapshot_dir, "crude", crude_id, endpoint)
            if endpoint == "compound":
                for compound_entry in extract_value_list(payload):
                    compound_id = compound_entry.get("id")
                    if compound_id is not None:
                        compound_ids.add(str(compound_id))

    sorted_compound_ids = sorted(compound_ids, key=lambda value: int(value))
    print(f"Unique compounds linked from formulas/crudes: {len(sorted_compound_ids)}")
    for index, compound_id in enumerate(sorted_compound_ids, start=1):
        print(f"[compound {index}/{len(sorted_compound_ids)}] {compound_id}")
        fetch_and_store(snapshot_dir, "compound", compound_id, "info")

    with open(LATEST_POINTER, "w", encoding="utf-8") as output_file:
        output_file.write(snapshot_name + "\n")

    manifest = {
        "snapshot_name": snapshot_name,
        "fetched_at": datetime.now().isoformat(),
        "formula_count": len(formula_entries),
        "crude_count": len(crude_entries),
        "compound_count": len(sorted_compound_ids),
        "base_api": BASE_API,
    }
    write_json(snapshot_dir / "manifest.json", manifest)
    print("Done.")


if __name__ == "__main__":
    try:
        main()
    except HTTPError as error:
        raise SystemExit(f"HTTP error while fetching KampoDB API: {error.code} {error.reason}")
    except URLError as error:
        raise SystemExit(f"Network error while fetching KampoDB API: {error.reason}")
