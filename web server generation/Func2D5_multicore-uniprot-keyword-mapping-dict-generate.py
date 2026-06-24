import ast
import glob
import json
import os
import re
from multiprocessing import Pool

from json_analysis_util import *


ARTICLE_UID_KEYWORDS_PATH = "/mnt/A8AE2883AE284BDE/LLM-extraction-tool/util/articleDoi_uid_keywords_dict.txt"
OUTPUT_PATH = "/home/chen/Documents/word-search-app/uniprot_keyword_mapping_dict.json"

DATABASE_PATH_LIST = [
    "/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_buffer_Step_2_v6_total/",
    "/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_buffer_Step_2_v6_full_Ref/",
]

SKIP_FUNCTION_TYPES = {
    "cell culture medium for target protein expression",
}


with open(ARTICLE_UID_KEYWORDS_PATH, "r", encoding="utf-8") as f:
    articleDoi_uid_keywords_dict = ast.literal_eval(f.read())
print("articleDoi_uid_keywords_dict size =", len(articleDoi_uid_keywords_dict))


def has_valid_buffer_function(entry, buffer_name):
    if buffer_name in ["uniprot_ID", "protein_name"]:
        return False
    if "components" not in entry[buffer_name]:
        return False

    function_text = entry[buffer_name].get("functions", "")
    function_types = re.findall(r"<(.*?)>", function_text)

    if (
        "X-ray protein crystallography: crystallization buffer" in function_types
        and len(function_types) == 1
    ):
        return False
    if any(function_type in SKIP_FUNCTION_TYPES for function_type in function_types):
        return False
    if "synthesis" in function_text and "purification" in function_text:
        return False

    for component in buffer_component_convertor(entry[buffer_name]["components"]):
        if type(component) != tuple or len(component) != 3:
            continue
        highest_mapping_score, input_name, mapping_word, mapping_key = chemical_name_mapping(component[2])
        if highest_mapping_score >= 0.85:
            return True

    return False


def process_file(path):
    doi = os.path.basename(path).replace("_buffer_extract.json", "")
    local_uid_set = set()

    try:
        with open(path, "r", encoding="utf-8") as f:
            json_file = json.load(f)
    except Exception as e:
        print(f"Failed to load {path}: {e}")
        return doi, []

    for entry in json_file:
        if "uniprot_ID" not in entry:
            continue
        if entry["uniprot_ID"].lower() == "unknown":
            continue

        uid = entry["uniprot_ID"].upper()
        for buffer_name in entry:
            try:
                if has_valid_buffer_function(entry, buffer_name):
                    local_uid_set.add(uid)
                    break
            except Exception:
                continue

    return doi, sorted(local_uid_set)


def flatten_keywords(uid_keyword_category_dict):
    keywords = []
    seen = set()

    for category in uid_keyword_category_dict:
        for keyword in uid_keyword_category_dict[category]:
            if keyword in seen:
                continue
            seen.add(keyword)
            keywords.append(keyword)

    return keywords


def merge_uid_keywords(results):
    uid_keyword_mapping = {}
    missing_keyword_count = 0

    for doi, uid_list in results:
        for uid in uid_list:
            try:
                keyword_category_dict = articleDoi_uid_keywords_dict[doi][uid]
            except KeyError:
                missing_keyword_count += 1
                continue

            uid_keyword_mapping.setdefault(uid, [])
            seen = set(uid_keyword_mapping[uid])
            for keyword in flatten_keywords(keyword_category_dict):
                if keyword not in seen:
                    seen.add(keyword)
                    uid_keyword_mapping[uid].append(keyword)

    return dict(sorted(uid_keyword_mapping.items())), missing_keyword_count


if __name__ == "__main__":
    all_json_paths = []
    for database_path in DATABASE_PATH_LIST:
        all_json_paths += glob.glob(os.path.join(database_path, "*json"))

    with Pool(processes=32) as pool:
        results = pool.map(process_file, all_json_paths)

    uid_keyword_mapping_dict, missing_keyword_count = merge_uid_keywords(results)

    print("Total UniProt IDs processed:", len(uid_keyword_mapping_dict))
    print("DOI/UniProt records missing keywords:", missing_keyword_count)

    os.makedirs(os.path.dirname(OUTPUT_PATH), exist_ok=True)
    with open(OUTPUT_PATH, "w", encoding="utf-8") as out_f:
        json.dump(uid_keyword_mapping_dict, out_f, indent=2)
