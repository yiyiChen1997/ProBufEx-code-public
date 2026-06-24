import glob
import json
import re
import os
from multiprocessing import Pool, Manager, cpu_count
from json_analysis_util import *

# Load article DOI to UID-keyword dictionary
with open('/mnt/A8AE2883AE284BDE/LLM-extraction-tool/util/articleDoi_uid_keywords_dict.txt', 'r', encoding='utf-8') as f:
    articleDoi_uid_keywords_dict = eval(f.read())
print("articleDoi_uid_keywords_dict size =", len(articleDoi_uid_keywords_dict))

def process_file(path):
    local_bufferFunction_freq = {}

    doi = os.path.basename(path).replace('_buffer_extract.json', '')
    try:
        with open(path, "r", encoding="utf-8") as f:
            json_file = json.load(f)
    except Exception as e:
        print(f"Failed to load {path}: {e}")
        return {}

    try:
        for entry in json_file:
            if 'uniprot_ID' not in entry or entry['uniprot_ID'].lower() == 'unknown':
                continue
            
            function_chemical_dict = {}
            for buffer_name in entry:
                if buffer_name not in ['uniprot_ID', 'protein_name']:
                    try:
                        if 'components' not in entry[buffer_name]:
                            continue
                        function_types = re.findall(r'<(.*?)>', entry[buffer_name]['functions'])
                        if 'X-ray protein crystallography: crystallization buffer' in function_types and len(function_types) == 1:
                            continue
                        if 'cell culture medium for target protein expression' in function_types:
                            continue
                        if 'synthesis' in entry[buffer_name]['functions'] and 'purification' in entry[buffer_name]['functions']: continue
                        
                        is_valid = False
                        for c in buffer_component_convertor(entry[buffer_name]['components']):
                            if type(c) != tuple or len(c) != 3:
                                continue
                            highest_mapping_score, input_name, mapping_word, mapping_key = chemical_name_mapping(c[2])
                            if highest_mapping_score >= 0.85:
                                is_valid = True
                                for function in function_types:
                                    if function not in function_chemical_dict: function_chemical_dict[function] = set()
                                    function_chemical_dict[function].add(mapping_key)
                    except Exception as e:
                        print(e)
                        continue

            doi_uid_key = f"{doi}_{entry['uniprot_ID'].upper()}"
            if doi_uid_key not in local_bufferFunction_freq:
                local_bufferFunction_freq[doi_uid_key] = {}
            for function, chemical_set in function_chemical_dict.items():
                if function not in local_bufferFunction_freq[doi_uid_key]:
                    local_bufferFunction_freq[doi_uid_key][function] = set()
                local_bufferFunction_freq[doi_uid_key][function].update(chemical_set)

                    
    except Exception as e:
        print(f"Error in file {path}: {e}")
    return local_bufferFunction_freq


def merge_results(results):
    merged = {}
    function_total_num = {}
    for local_dict in results:
        for keyword, func_dict in local_dict.items():
            for func, chem_sets in func_dict.items():
                if func not in function_total_num: function_total_num[func] = 1
                else: function_total_num[func] += 1
                if func not in merged: merged[func] = {}
                for chem in chem_sets:
                    if chem not in merged[func]: merged[func][chem] = 1
                    else: merged[func][chem] += 1

    for func in merged:
        merged[func]["total"] = function_total_num[func]
    return merged


if __name__ == '__main__':
    database_path_list = [r"/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_buffer_Step_2_v6_total/",
                          '/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_buffer_Step_2_v6_full_Ref/'] # dir of the JSON 
    all_json_paths = []
    for database_path in database_path_list:
        all_json_paths += glob.glob(os.path.join(database_path, "*json"))

    # Use all available CPU cores
    with Pool(processes=16) as pool:
        results = pool.map(process_file, all_json_paths)

    # Merge all dictionaries returned from workers
    keyword_bufferFunction_sets_dict = merge_results(results)
    # Optional: Save or print final result
    print("Total keywords processed:", len(keyword_bufferFunction_sets_dict))
    # Example of saving:
    output_path = "/home/chen/Documents/word-search-app/data_Jun26/bufferFunction_chemical_freq_dict_Jun26.json"
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, "w", encoding='utf-8') as out_f:
         json.dump(keyword_bufferFunction_sets_dict, out_f, indent=2)
