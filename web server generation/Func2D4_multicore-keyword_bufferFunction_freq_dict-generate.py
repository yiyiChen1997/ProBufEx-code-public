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
    doi = path.split('/')[-1].replace('_buffer_extract.json', '')
    with open (path, "r", encoding= "utf-8") as f:
        try:    
            json_file = json.load(f)
        except:
            print(path)    
        map_dict = json_file[-1] # map the info of the uniprot and pdb id
        for entry in json_file:

            if 'uniprot_ID' not in entry: continue
            if entry['uniprot_ID'].lower() == 'unknown': continue
            for buffer_name in entry:
                if buffer_name not in ['uniprot_ID', 'protein_name']:
                    try:
                        if 'components' not in entry[buffer_name]: continue
                        # buffer section
                        function_types = re.findall(r'<(.*?)>', entry[buffer_name]['functions'])
                        if 'X-ray protein crystallography: crystallization buffer' in function_types and len(function_types) == 1:
                            continue
                        if 'cell culture medium for target protein expression' in function_types:
                            continue
                        if 'synthesis' in entry[buffer_name]['functions'] and 'purification' in entry[buffer_name]['functions']: continue
                        
                        #if 'protein purification: elution buffer' in function_types: (path)
                        is_valid = False
                        for c in buffer_component_convertor(entry[buffer_name]['components']):
                        # print(c)
                            if type(c) != tuple: continue
                            if len(c) != 3: 
                                continue        
                            highest_mapping_score, input_name, mapping_word, mapping_key = chemical_name_mapping(c[2])
                            if highest_mapping_score >= 0.85:
                                is_valid = True
                                break

                        if is_valid:
                            for function in function_types:
                                if entry['uniprot_ID'].upper() not in local_bufferFunction_freq: local_bufferFunction_freq[entry['uniprot_ID'].upper()] = set()
                                local_bufferFunction_freq[entry['uniprot_ID'].upper()].add(function)

                    except Exception as e:
                        continue

    return {doi: local_bufferFunction_freq}


def merge_results(results):
    merged = {}
    for local_dict in results:
        for doi, func_dict in local_dict.items():
            for uid, func_sets in func_dict.items():
                if doi in articleDoi_uid_keywords_dict:
                    if uid in articleDoi_uid_keywords_dict[doi]:
                        for catogory in articleDoi_uid_keywords_dict[doi][uid]:
                            for keyword in articleDoi_uid_keywords_dict[doi][uid][catogory]:
                                keyword = keyword.lower()
                                if keyword not in merged: merged[keyword] = {}
                                for func in func_sets:
                                    if func not in merged[keyword]: merged[keyword][func] = 1
                                    else: merged[keyword][func] += 1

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
    keyword_bufferFunction_freq_dict = merge_results(results)
    # Optional: Save or print final result
    print("Total keywords processed:", len(keyword_bufferFunction_freq_dict))
    # Example of saving:
    output_path = "/home/chen/Documents/word-search-app/data_Jun26/keyword_bufferFunction_freq_dict_Jun26.json"
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, "w", encoding='utf-8') as out_f:
         json.dump(keyword_bufferFunction_freq_dict, out_f, indent=2)
