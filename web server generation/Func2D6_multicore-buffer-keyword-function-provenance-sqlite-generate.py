import glob
import json
import os
import re
import sqlite3
from multiprocessing import Pool

from json_analysis_util import *


ARTICLE_UID_KEYWORDS_PATH = "/mnt/A8AE2883AE284BDE/LLM-extraction-tool/util/articleDoi_uid_keywords_dict.txt"
OUTPUT_PATH = "/home/chen/Documents/word-search-app/data_Jun26/buffer_keyword_function_provenance_Jun26.sqlite3"

DATABASE_PATH_LIST = [
    "/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_buffer_Step_2_v6_total/",
    "/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_buffer_Step_2_v6_full_Ref/",
]


with open(ARTICLE_UID_KEYWORDS_PATH, "r", encoding="utf-8") as f:
    articleDoi_uid_keywords_dict = eval(f.read())
print("articleDoi_uid_keywords_dict size =", len(articleDoi_uid_keywords_dict))


def process_file(path):
    doi = os.path.basename(path).replace("_buffer_extract.json", "")
    local_uid_bufferFunction_sets = {}

    try:
        with open(path, "r", encoding="utf-8") as f:
            json_file = json.load(f)
    except Exception as e:
        print(f"Failed to load {path}: {e}")
        return []

    try:
        for entry_index, entry in enumerate(json_file):
            if "uniprot_ID" not in entry or entry["uniprot_ID"].lower() == "unknown":
                continue

            function_chemical_dict = {}
            for buffer_name in entry:
                if buffer_name in ["uniprot_ID", "protein_name"]:
                    continue
                try:
                    if "components" not in entry[buffer_name]:
                        continue
                    function_types = re.findall(r"<(.*?)>", entry[buffer_name]["functions"])
                    if "X-ray protein crystallography: crystallization buffer" in function_types and len(function_types) == 1:
                        continue
                    if "cell culture medium for target protein expression" in function_types:
                        continue
                    if "synthesis" in entry[buffer_name]["functions"] and "purification" in entry[buffer_name]["functions"]:
                        continue

                    for component in buffer_component_convertor(entry[buffer_name]["components"]):
                        if type(component) != tuple or len(component) != 3:
                            continue
                        highest_mapping_score, input_name, mapping_word, mapping_key = chemical_name_mapping(component[2])
                        if highest_mapping_score >= 0.85:
                            for function in function_types:
                                function = function.lower()
                                if function not in function_chemical_dict:
                                    function_chemical_dict[function] = set()
                                function_chemical_dict[function].add(mapping_key)
                except Exception as e:
                    print(e)
                    continue

            uid = entry["uniprot_ID"].upper()
            if uid not in local_uid_bufferFunction_sets:
                local_uid_bufferFunction_sets[uid] = {}
            for function, chemical_set in function_chemical_dict.items():
                function = function.lower()
                if function not in local_uid_bufferFunction_sets[uid]:
                    local_uid_bufferFunction_sets[uid][function] = {
                        "chemicals": set(),
                        "source_entry_indexes": set(),
                    }
                local_uid_bufferFunction_sets[uid][function]["chemicals"].update(chemical_set)
                local_uid_bufferFunction_sets[uid][function]["source_entry_indexes"].add(entry_index)

        rows = []
        for uid, function_dict in local_uid_bufferFunction_sets.items():
            try:
                uid_dict = articleDoi_uid_keywords_dict[doi][uid]
            except KeyError:
                continue

            keywords = []
            seen_keywords = set()
            for category in uid_dict:
                for keyword in uid_dict[category]:
                    keyword = keyword.lower()
                    if keyword in seen_keywords:
                        continue
                    seen_keywords.add(keyword)
                    keywords.append(keyword)

            for function, payload in function_dict.items():
                chemical_set = sorted(payload["chemicals"])
                chemical_set_json = json.dumps(chemical_set, ensure_ascii=False)
                chemical_set_key = "|".join(chemical_set)
                source_entry_indexes = json.dumps(sorted(payload["source_entry_indexes"]))
                for keyword in keywords:
                    rows.append((
                        doi,
                        uid,
                        keyword,
                        function,
                        chemical_set_json,
                        chemical_set_key,
                        os.path.basename(path),
                        source_entry_indexes,
                    ))
        return rows
    except Exception as e:
        print(f"Error in file {path}: {e}")
        return []


def init_database(conn):
    conn.execute("DROP TABLE IF EXISTS buffer_keyword_function_provenance")
    conn.execute("""
        CREATE TABLE buffer_keyword_function_provenance (
            id INTEGER PRIMARY KEY,
            doi TEXT NOT NULL,
            uniprot_id TEXT NOT NULL,
            keyword TEXT NOT NULL,
            function TEXT NOT NULL,
            chemical_set_json TEXT NOT NULL,
            chemical_set_key TEXT NOT NULL,
            source_file TEXT NOT NULL,
            source_entry_indexes TEXT NOT NULL
        )
    """)
    conn.execute("CREATE INDEX idx_keyword_function ON buffer_keyword_function_provenance(keyword, function)")
    conn.execute("CREATE INDEX idx_keyword_function_chemicals ON buffer_keyword_function_provenance(keyword, function, chemical_set_key)")
    conn.execute("CREATE INDEX idx_doi_uniprot ON buffer_keyword_function_provenance(doi, uniprot_id)")
    conn.execute("CREATE INDEX idx_uniprot ON buffer_keyword_function_provenance(uniprot_id)")


def insert_rows(conn, rows):
    conn.executemany("""
        INSERT INTO buffer_keyword_function_provenance (
            doi,
            uniprot_id,
            keyword,
            function,
            chemical_set_json,
            chemical_set_key,
            source_file,
            source_entry_indexes
        )
        VALUES (?, ?, ?, ?, ?, ?, ?, ?)
    """, rows)


if __name__ == "__main__":
    all_json_paths = []
    for database_path in DATABASE_PATH_LIST:
        all_json_paths += glob.glob(os.path.join(database_path, "*json"))

    os.makedirs(os.path.dirname(OUTPUT_PATH), exist_ok=True)

    with Pool(processes=16) as pool:
        results = pool.map(process_file, all_json_paths)

    conn = sqlite3.connect(OUTPUT_PATH)
    try:
        init_database(conn)
        total_rows = 0
        for rows in results:
            insert_rows(conn, rows)
            total_rows += len(rows)
        conn.commit()
    finally:
        conn.close()

    print("Total provenance rows:", total_rows)
    print("Output:", OUTPUT_PATH)
