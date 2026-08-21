import csv
from collections import Counter


FDC_DIR = "US_FoodData_Central"
FOOD_FILE = f"{FDC_DIR}/food.csv"
BRANDED_FOOD_FILE = f"{FDC_DIR}/branded_food.csv"

OUT_FDC_FOOD_NODES = "fdc_food_nodes.csv"

FDC_FOOD_PREFIX = "http://example.org/usda_fdc/food/"
SOURCE_NAME = "USDA_FDC"
SELECTION_METHOD = "usda_fdc_cim_branded_food"

CIM_RELEVANT_BRANDED_CATEGORIES = {
    "Herbs & Spices",
    "Herbs And Spices",
    "Herbs/Spices (Shelf Stable)",
    "Herbs/Spices/Extracts",
    "Tea Bags",
    "Tea and Infusions/Tisanes",
    "Tea - Bags, Loose Leaf, Speciality",
    "Iced & Bottle Tea",
    "Coffee/Tea/Substitutes",
    "Vegetable & Cooking Oils",
    "Oils Edible",
    "Oils Edible - Vegetable or Plant (Shelf Stable)",
    "Condiments, Oils & Dressing",
    "Vinegars/Cooking Wines",
    "Pickles, Relishes and Vinegar",
    "Baking Additives & Extracts",
    "Seasonings/Preservatives/Extracts Variety Packs",
    "Fruit & Vegetable Juice, Nectars & Fruit Drinks",
    "Frozen Fruit & Fruit Juice Concentrates",
    "Fruit Juice - Not Ready to Drink (Frozen)",
    "Fruit Juice - Ready to Drink (Shelf Stable)",
}


def clean_text(value):
    if value is None:
        return ""
    return " ".join(str(value).replace("\u3000", " ").split()).strip()


def make_food_id(fdc_id):
    return f"{FDC_FOOD_PREFIX}{fdc_id}"


def main():
    print("--- USDA FoodData Central branded subset extractor ---")
    print("Selecting CIM-relevant branded foods with ingredient text ...")

    selected_foods = {}
    branded_category_counts = Counter()

    with open(BRANDED_FOOD_FILE, "r", encoding="utf-8-sig", newline="") as input_file:
        reader = csv.DictReader(input_file)
        for row in reader:
            fdc_id = clean_text(row.get("fdc_id", ""))
            category = clean_text(row.get("branded_food_category", ""))
            ingredient_text = clean_text(row.get("ingredients", ""))
            if (
                not fdc_id
                or category not in CIM_RELEVANT_BRANDED_CATEGORIES
                or not ingredient_text
            ):
                continue

            selected_foods[fdc_id] = {
                "fdc_id": fdc_id,
                "category": category,
                "ingredient_text": ingredient_text,
                "brand_owner": clean_text(row.get("brand_owner", "")),
                "brand_name": clean_text(row.get("brand_name", "")),
                "subbrand_name": clean_text(row.get("subbrand_name", "")),
                "gtin_upc": clean_text(row.get("gtin_upc", "")),
                "market_country": clean_text(row.get("market_country", "")),
                "modified_date": clean_text(row.get("modified_date", "")),
                "available_date": clean_text(row.get("available_date", "")),
                "data_source": clean_text(row.get("data_source", "")),
                "short_description": clean_text(row.get("short_description", "")),
            }
            branded_category_counts[category] += 1

    print(f"Selected branded foods: {len(selected_foods)}")

    with open(FOOD_FILE, "r", encoding="utf-8-sig", newline="") as input_file:
        reader = csv.DictReader(input_file)
        for row in reader:
            fdc_id = clean_text(row.get("fdc_id", ""))
            if fdc_id not in selected_foods:
                continue

            selected_food = selected_foods[fdc_id]
            selected_food["description"] = clean_text(row.get("description", ""))
            selected_food["data_type"] = clean_text(row.get("data_type", ""))
            selected_food["publication_date"] = clean_text(row.get("publication_date", ""))
            selected_food["food_category_id"] = clean_text(row.get("food_category_id", ""))
            if not selected_food.get("market_country"):
                selected_food["market_country"] = clean_text(row.get("market_country", ""))

    with open(OUT_FDC_FOOD_NODES, "w", encoding="utf-8", newline="") as output_file:
        writer = csv.writer(output_file)
        writer.writerow([
            "id",
            "label",
            "selection_method",
            "source",
            "data_type",
            "external_id",
            "food_category",
            "food_category_id",
            "brand_owner",
            "brand_name",
            "subbrand_name",
            "gtin_upc",
            "market_country",
            "publication_date",
            "ingredient_text",
        ])
        for fdc_id in sorted(selected_foods, key=lambda value: int(value)):
            row = selected_foods[fdc_id]
            label = row.get("description") or row.get("short_description") or f"FDC food {fdc_id}"
            writer.writerow([
                make_food_id(fdc_id),
                label,
                SELECTION_METHOD,
                SOURCE_NAME,
                row.get("data_type", "branded_food"),
                fdc_id,
                row.get("category", ""),
                row.get("food_category_id", ""),
                row.get("brand_owner", ""),
                row.get("brand_name", ""),
                row.get("subbrand_name", ""),
                row.get("gtin_upc", ""),
                row.get("market_country", ""),
                row.get("publication_date", ""),
                row.get("ingredient_text", ""),
            ])

    print(f"Wrote {OUT_FDC_FOOD_NODES}")
    print("Top selected branded categories:")
    for category, count in branded_category_counts.most_common(10):
        print(f"  - {category}: {count}")
    print("Done.")


if __name__ == "__main__":
    main()
