import re
from FlagEmbedding import FlagReranker, FlagICLModel
from json_analysis_util import *
reranker = FlagReranker(r'/mnt/C45233015232F82E/FlagEmbedding/examples/finetune/reranker/find_all_buffer_1200html_v5B32/checkpoint-4000', use_fp16=True)

import time
import requests
import json
import os
from multiprocessing import Pool
from pathlib import Path
import ast
from collections import Counter

max_seq_len = 2 * 4096
model_mane = 'mistral24B_fp16'

def llm(prompt):
    url = "http://localhost:30000/v1/completions"
    
    headers = {
        "Content-Type": "application/json"
    }

    payload = {
        "model": "/mnt",
        "prompt": prompt,
        "max_tokens": max_seq_len,
        "temperature": 0.15,
        "top_k": 1,
        #'frequency_penalty': 1.05
    }

    response = requests.post(url, headers=headers, json=payload)

    if response.status_code == 200:
        return response.json()['choices'][0]['text']
    else:
        raise Exception(f"Error {response.status_code}: {response.text}")
    

    
import glob
import json
import csv
import os
# Get the current file's path
current_file = __file__
# Get the parent directory of the file

# loading the essential infomation of pdb entries of RCSB PDB. The table was generated from XML file format of PDB entries
with open(r'/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/reranker_scores/ref_md_Puri_Buffer_scores.json', 'r', encoding='utf-8') as f:
    buffer_score_dict = json.load(f)
    print(f"load {len(buffer_score_dict)} articles with reranker socres")
# load the ref mapping dict
with open(r'/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/ref_to_raw_article_dict.json', 'r', encoding='utf-8') as f:
    ref_to_raw_article_dict = json.load(f)
    print(f"load {len(ref_to_raw_article_dict)} mapping articles with Ref")

def extract_bracketed_text(text):
    """
    Extracts all words inside '[]' and '()' from the given text and returns them as separate lists.
    
    Args:
        text (str): The input string containing text with words in brackets.
    
    Returns:
        tuple: A tuple containing two lists:
            - List of words inside square brackets '[]'.
            - List of words inside parentheses '()'.
    """
    square_brackets = re.findall(r'\[(.*?)\]', text)  # Extract words inside []
    parentheses = re.findall(r'\((.*?)\)', text)      # Extract words inside ()
    
    return square_brackets + parentheses

def detect_duplicate_keys(dict_str):
    s = dict_str.find('{')
    e = dict_str.rfind('}')
    dict_str = dict_str[s:e+1]
    try:
        # Use ast.literal_eval to safely parse the string into an AST
        tree = ast.parse(dict_str, mode='eval')

        if not isinstance(tree.body, ast.Dict):
            raise ValueError("Input string is not a dictionary.")

        keys = []
        for key_node in tree.body.keys:
            # Use ast.unparse for Python 3.9+, otherwise use ast.dump or custom parser
            if isinstance(key_node, ast.Constant):  # Python 3.8+
                keys.append(key_node.value)
            elif isinstance(key_node, ast.Str):  # Python <3.8
                keys.append(key_node.s)
            else:
                # For more complex keys like variables or expressions
                keys.append(ast.unparse(key_node) if hasattr(ast, "unparse") else ast.dump(key_node))

        duplicates = [k for k, count in Counter(keys).items() if count > 1]
        return duplicates

    except Exception as e:
        print(f"Error: {e}")
        return []
    
def duplicated_key_fix (text):
    output_json = []
    json_obj_list = []
    non_duplicated_dict = {}

    start = text.find('{')
    cache_text = text[start:]
    end = cache_text.find(' },')
    first3json = eval(cache_text[:end] + "}}")
    last_key_first3json = list(first3json.keys())[-1]
    json_obj_list.append([last_key_first3json, first3json[last_key_first3json]])
    #print({last_key_first3json: first3json[last_key_first3json]})
    cache_text = cache_text[end+3:]

    non_duplicated_dict[list(first3json.keys())[0]] = first3json[list(first3json.keys())[0]]
    non_duplicated_dict[list(first3json.keys())[1]] = first3json[list(first3json.keys())[1]]

    while cache_text.find(' },') != -1:
        end = cache_text.find(' },')
        #print("{" + cache_text[:end] + "}}")
        #print(eval("{" + cache_text[:end] + "}}"))
        single_buffer = eval("{" + cache_text[:end] + "}}")
        buffer_name = list(single_buffer.keys())[0]
        json_obj_list.append([buffer_name, single_buffer[buffer_name]])
        cache_text = cache_text[end+3:]

    end_json = cache_text.rfind('}')
    single_buffer = eval("{" + cache_text[:end_json+1] )
    buffer_name = list(single_buffer.keys())[0]
    json_obj_list.append([buffer_name, single_buffer[buffer_name]])

    buffer_freq_dict = {}
    for buffer in json_obj_list:
        if buffer[0] not in buffer_freq_dict:
            buffer_freq_dict[buffer[0]] = 1
            non_duplicated_dict[buffer[0]] = buffer[1]
        else:
            buffer_freq_dict[buffer[0]] += 1
            non_duplicated_dict[f"{buffer[0]} ({buffer_freq_dict[buffer[0]]})"] = buffer[1]

    output_json.append(non_duplicated_dict)

    return output_json


def select_sections(scores_list, max_tokens_out = 10000, threadhold_score = 10, max_batch_len = 2000): # select the segments with protein purification buffer info
    selected_index = set()
    for factor in range(0, 110):
        threadhold_score_adjust = threadhold_score - 0.1 * factor
        extend_num_tokens = 512 # if the adjucent segment is low than that value, include in the return
        # socre list format [('text', score), ....]
        text_list = [t[0] for t in scores_list]
        selected_index = set()
        for i, segment in enumerate(scores_list):
            if segment[1] >= threadhold_score_adjust:
                selected_index.add(i)
                j = 1 # the text before the target
                while len(reranker.tokenizer.encode('\n'.join(text_list[i-j:i]), add_special_tokens=False))<= extend_num_tokens:
                    selected_index.add(i-j)
                    j+=1
                    if i-j < 0: break
                k = 1 # the text after the target
                while len(reranker.tokenizer.encode('\n'.join(text_list[i+1:i+k+1]), add_special_tokens=False))<= extend_num_tokens:
                    selected_index.add(i+k)
                    k+=1
                    if i + k >= len(text_list): break


        out_text = [text_list[i] for i in sorted(list(selected_index))]
        if len(reranker.tokenizer.encode('\n'.join(out_text))) >=  max_tokens_out:
            output_segments_batch, output_segments = [], []
            for i in sorted(list(selected_index)):
                if max_batch_len == 1:
                    output_segments.append(scores_list[i])
                else:
                    temp_text = [t[0] for t in output_segments] + [scores_list[i][0]]
                    if len(reranker.tokenizer.encode('\n'.join(temp_text), add_special_tokens=False)) >= max_batch_len:
                        output_segments_batch.append(output_segments)
                        output_segments = []
                    output_segments.append(scores_list[i])

            output_segments_batch.append(output_segments)
            return output_segments_batch
        
    else:
        output_segments_batch, output_segments = [], []
        for i in sorted(list(selected_index)):
            if max_batch_len == 1:
                output_segments.append(scores_list[i])
            else:
                temp_text = [t[0] for t in output_segments] + [scores_list[i][0]]
                if len(reranker.tokenizer.encode('\n'.join(temp_text), add_special_tokens=False)) >= max_batch_len:
                    output_segments_batch.append(output_segments)
                    output_segments = []
                output_segments.append(scores_list[i])

        output_segments_batch.append(output_segments)
        return output_segments_batch

chemical_mapping_all_names = []
for key in chemical_mapping:
    chemical_mapping_all_names += chemical_mapping[key]
def bold_matched_chemicals(text):
    word_list = text.split(' ')
    score_list = [0 for i in range(len(word_list))]
    special_symbols = [',', '.', '(', ')', ';']
    chem_serial = 1
    for frame_size in [4, 3, 2, 1]:    

        for i in range(len(word_list) - frame_size) :
            if sum(score_list[i:i+frame_size]) > 0: continue # skip the matched chemicals
            word = ' '.join(word_list[i:i+frame_size])
            if len(word) <2: continue
            if word[0] in special_symbols: word = word[1:]
            if word[-1] in special_symbols: word = word[:-1]
            if len(word) <2: continue
            if word[-1] in special_symbols: word = word[:-1]

            for chem in chemical_mapping_all_names:
                if word_similarity(word, chem) >= 0.85:
                    for j in range(i, i+frame_size):
                        score_list[j] = chem_serial
                    chem_serial += 1
                    break

        out_text_final = word_list[0] + ' '
        for i in range(1, len(word_list) - 1):
            if score_list[i] == 0: out_text_final += word_list[i] + " "
            else:
                if score_list[i] != score_list[i - 1] and score_list[i] != score_list[i + 1]: out_text_final += '**' + word_list[i] + "** "
                elif score_list[i] == score_list[i - 1] and score_list[i] != score_list[i + 1]: out_text_final += word_list[i] + "** "
                elif score_list[i] != score_list[i - 1] and score_list[i] == score_list[i + 1]: out_text_final += '**' + word_list[i] + " "
                else: out_text_final += word_list[i] + " "

    out_text_final += word_list[-1] if score_list[-1] == 0 else word_list[-1] + '**'
    return out_text_final

def targets_processed(target_list):
    post_targets_dict = {}
    for t in target_list:
        if t[0] not in post_targets_dict:
            post_targets_dict[t[0]] = {t[1]: {"name_dict": t[2]}}
        else:
            post_targets_dict[t[0]].update({t[1]: {"name_dict": t[2]}})
    return post_targets_dict



def template_generate(protein_dict): # generate the protein targets for LLM searching. 
    out_str = ""
    i = 1
    for id in protein_dict:
        name = protein_dict[id] if protein_dict[id] != 'unknown' else ""
        out_str += f"Protein {i}: {name}. Uniprot_ID: {id}\n"
        i += 1
    return out_str

def llm_process(task):
    pdf_path = task[0]
    output_path = task[1]
    print(pdf_path)
    doi = pdf_path.split('/')[-1].replace('.txt', '') 
    model_name = model_mane
    previous_result_path = r'/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_name_1stStep_2/'
    try:
        # skip the txt with too low score
        selected_text_list = []
        with open(pdf_path, 'r', encoding='utf-8') as f:
            segments = eval(f.read())
            print(f'length of text segments = {len(segments)}')

        scores = buffer_score_dict[pdf_path.split('/')[-1]]
            
        selected_text_list_scores_batches = select_sections(list(zip(segments, scores)), max_tokens_out = 3 * 4096, max_batch_len = 1.5 * 2048)

        final_out_json, final_info_dict, final_buffer_dict = [], {'reranker_score': [], 'LLM_think_2nd_step': []}, {}
        
        try:
            with open(f'/mnt/029854D19854C4B7/pdb_article_database/doi_match_sci_hub/references_ref/{doi}_abstract.txt', 'r') as a:
                abstract = a.read()
        except Exception as e_abs:
            print(e_abs)
            abstract = ""
        select_context = abstract + '\n\n'

        for s, selected_text_list_scores in enumerate(selected_text_list_scores_batches):
            selected_text_list = [t[0] for t in selected_text_list_scores]
            selected_scores_list = [t[1] for t in selected_text_list_scores]
            
            if len(selected_text_list) == 0:
                print("No text was selected because of low score of matching!, Skip!")
                return
            else:
                #print(selected_text_list)
                print(f'length of selected text = {len(reranker.tokenizer.encode('\n'.join(selected_text_list), add_special_tokens=False))} tokens')

            #load the previous json result
            name_dict = {} # farmat|  uni ID : name
            info_json = {}
            processed_uid = set()
            for map_path in ref_to_raw_article_dict[f'{doi}.txt']:
                raw_doi = map_path.replace('_buffer_extract.json', '')
                with open(f'{previous_result_path}{raw_doi}_target.json', 'r') as j:
                    prev_json = json.load(j)

                    for uid in prev_json[0]["name_uniprotID_dict"]:
                        if prev_json[0]["name_uniprotID_dict"][uid] != 'unknown' and uid not in processed_uid:
                            name_dict[uid] = prev_json[0]["name_uniprotID_dict"][uid]["Target protein name"]
                            processed_uid.add(uid)

                    info_json = prev_json[1]["id_mapping"]
                    info_json['original_article'] = info_json.get('original_article', []) + [raw_doi]
                    article_title = prev_json[0]["article title"]
                    

            if len(name_dict) >= 5:
                print("skip the articles with over five targets!")
                return

            #print('abstract:\n', abstract)

            abstract = "### Abstract \n\n" + abstract

            # ----------- the beginning of the second step of LLM processing. The design of the prompt structure significantly influences the extraction outcome and the following prompt is written in a 3-step-prompt style described in the paper. For the example of extracting the infomation of the buffers, compared to directly instructing the LLM to extract and classify buffers or chemicals, initiating the response with the copied sentences related to buffer details effectively reduces instances of model hallucination. This approach is particularly beneficial when mapping buffer relationships in articles that examine various protein types.
                        
            print(name_dict)  
            user_question_beginning = f'''Please analyze the whole context provided above and extract the information of buffers for the following target proteins:
            {template_generate(name_dict)}
            ''' 
            context = bold_matched_chemicals('\n\n'.join(selected_text_list)) # bold the chemical
            select_context += context + '\n\n' + 10 * '-'
            user_question1 = f'''{user_question_beginning}
            You need to extract and classify the buffer infomation for each target protein, separately. Identify any chemicals and buffers contributing to target protein expression, purification and characterization. To help you extract all the possible chemicals, I have marked some of the chemicals names in bold text using markdown syntax (**chemical name**) in the given context. Please notice those chemicals or enzymes and they serve as your potential answers. Format your response as a dictionary. For each buffer mentioned, create a key with a unique name of the buffer combine with its pH value in "(pH ?)". If multiple buffers are mentioned, include each as a separate key-value pair. To avoid duplicated keys, You can add the brief usage or the serial in the buffer name if necessary. The value is a dictionary containing three keys: "references", "components" and "functions". For the buffer with or without certain supplements, you need to consider it as an unique type of the buffer. For the two buffers with different concentration of the same chemical component, you also need to treat them as two unique types of the buffers. You only need to extract and reply the buffers with details of their chemical components. In case the context does not specify any buffer for the target proteins, please use the key 'Buffer' with the value 'unknown'. Do not infer or create information not explicitly mentioned in the context. 
            
            For the value of the "references":
            It should be the sentence from the provided text, including all the details about this buffer, such as chemical components, pH, and supplements, if applicable. You also need to convert the Latex syntax from the original sentence to plain text for your reply, if applicable. The name of each chemical or buffer component should be in bold text using markdown syntax (**chemical name**). 

            For the value of the "components":
            Analyze the provided extracted sentences to identify key information of the buffers, focusing on their components. The value should be a list of tuples, with each tuple representing a component of the buffer. Format each tuple as a string in the following format: '(concentration or percentage value, unit of concentration or % symbol, chemical or enzyme name)'. Note that 'the concentration or percentage value' can be a certain value or a range of numbers (e.g. 0~300). You need to cover all the chemical components in each buffer, especially for the buffer with supplements, don't forget the components in the base buffer. The commom enzymes in protein purification include proteases, DNase and Rnase. If a specific detail (like concentration or unit) is not mentioned in the text, use 'unknown' for that element in the tuple. If none of the chemical name is identified, you need to exclude this buffer.

            For the value of the "functions":
            The value is the functions of the buffer. Please include all the necessary details (including its usage and for which experiment/experiments), and the length between one to three sentences is suitable. In addition, you need to specify the experiment of the buffer used for as the tag at the end of each function description. The name of the experiments should be wrapped in "<...>'. If this buffer can be matched to multiple experiments or assays, seperate the them by multiple "<>" (e.g. <...>, <...>). The candidates include but not limited to:
            - <cell culture medium for target protein expression>
            - <cell resuspension>
            - <protein purification: ? buffer>
            - <NMR>
            - <X-ray protein crystallography: crystallization buffer>, <X-ray protein crystallography: cryoprotectant>
            - <cryogenic electron microscopy>
            - <SDS PAGE>
            - <bio-layer interferometry>
            - <surface plasmon resonance>
            - <isothermal titration calorimetry>
            - <circular dichroism spectroscopy>
            - <pull-down assay>
            - <mass spectrometry>
            - <protein activity assay>
            - <thermal shift assay>
            ... and so on. 
            Notes:
            <protein purification: ? buffer> includes the experiments of protein sample isolation, purification and preparation, which are only for resolving 3D structure of the target protein, and Not for other kinds of experiments. In addition, you need to specify the buffer name inside <protein purification: ? buffer> to indicate the usage of the buffer, the tags include but not limited to:
            - <protein purification: lysis buffer>
            - <protein purification: precipitation buffer>
            - <protein purification: refolding buffer>
            - <protein purification: wash buffer>
            - <protein purification: cleavage buffer>
            - <protein purification: column/resin equilibration buffer>
            - <protein purification: elution buffer>
            - <protein purification: dialysis buffer>
            - <protein purification: desalting buffer>
            - <protein purification: ion exchange buffer>
            - <protein purification: gel filtration buffer>
            - <protein purification: storage buffer>
            - <protein purification: ... buffer>
            ... and so on.
            
            Format your response as a JSON object wrapped in "[]". Use the following keys for each object: "protein_name", "uniprot_ID", "references", "components" and "functions". The key-value pairs of "references", "components" and "functions" were in the dictionary, as the value of the buffer name key.
            "protein_name" and "uniprot_ID" are in the following:
            {template_generate(name_dict)}
            
            The following JSON is an example for your reference:
            ```json
            [
                {{  
                    "protein_name": "Protein name X (alternative names X2, ...)",
                    "uniprot_ID": "XXXXXX",
                    "lysis buffer (pH 8)": {{
                    "references": "Cells were lysed by sonication in a buffer containing **100 mM Tris HCl** pH 8, **150 mM NaCl**, **0.05 % Triton X100** and **5% (v/v) glycerol**, 1 tablet **Protease inhibitor cocktail** and **100 ug DNAse-I** were added to the buffer.",
                    "components": ["(100, mM, Tris HCl)", "(150, mM, NaCl)", "(0.05, %, Triton X100)", "(5, % (v/v), glycerol)", "(1, tablet, protease inhibitor cocktail)", "(100, ug, DNAse-I)"],
                    "functions": "sentences of description of the buffer functions. <protein purification: lysis buffer>"
                    }},
                    "buffer name 2 (pH ?)": {{
                    "references": "...",
                    "components": [...],
                    "functions": "sentences of description of the buffer 2 functions. <...>"
                    }},
                    "buffer name 3 (pH ?)": {{
                    ...
                    }},
                    ...
                }},
                {{
                ...
                }}
            ]

            You need to respond a JSON object wrapped in "[]" for your reply.
            
            Here are some error patterns when I examized your previous answers. Please try to avoid them.
            1. You missed some buffer components, especially in the buffers with supplements or addictives. In this case, you need to trace back the previous context to get all the details of the components. For instance, for the "buffer X with chemical A", you need to include the all the components of buffer X together with chemecal A as the value of the key "components". Please notice the chemicals I highlighted for you in bold text.
            2. The concentration of the components is specified in the value of "references", but you reply it with "unknown".
            3. You omit some relavant buffers of the target protein.
            4. The chemical components should be assigned to two different buffers but you merged them into one buffer.
            5. Incorrect assignments of the buffer function tags.
            6. You don't need to reply any buffers with no detail of the components, try to exclude them in your answer.

            '''
            Instruction = f"""You are an experienced biology researcher. You are very familiar with the wet-lab experiements relating to proteins. Please use the following pieces of context to respond to the instruction at the end. The context comes from the methods section of an article related to protein 3D structure study. This article relating to Protein Data Bank entries. The pdf format of this article was converted to Markdown format. Please correctly process the context and extract the relevant data according to our instructions given below the context. If you don't know the answer to the questions below, don't try to make up an answer.

            Given context:
            '''

            ### Abstract

            {abstract}

            ### Methods
            {context}
            '''

            Instruction: 
            {user_question1}
            """
            prompt1 = f"""{Instruction}
            """


            out_llm = llm(prompt1)                          
            json_start_index = out_llm.find('```json')
            think_start_index = out_llm.find('</think>')
            think_text = out_llm[:json_start_index]
            if json_start_index != -1: 
                out_llm = out_llm[json_start_index:]
            elif think_start_index != -1: out_llm = out_llm[think_start_index + 8:]
            start_index = out_llm.find('[')
            stop_index = out_llm.rfind(']') + 1
            final_info_dict['LLM_think_2nd_step'].append(think_text + '\n' )

            try:
                duplicates = detect_duplicate_keys(out_llm[start_index:stop_index])
                if duplicates: # encounter duplicated keys 
                    output_json = duplicated_key_fix(out_llm[start_index:stop_index]) 
                    print("Duplicated keys detacted!")
                else:
                    output_json = eval(out_llm[start_index:stop_index])
                final_info_dict['reranker_score'].append(selected_scores_list)

                for entry in output_json:
                    if entry["uniprot_ID"] not in final_buffer_dict:
                        final_buffer_dict[entry["uniprot_ID"]] = {"protein_name": entry["protein_name"]}
                    for buffer_name in entry:
                        if buffer_name not in ["uniprot_ID", "protein_name"]:
                            i, updated_name = 1, buffer_name
                            while updated_name in final_buffer_dict[entry["uniprot_ID"]]:
                                updated_name = buffer_name + ' ' + str(i)
                                i += 1
                            final_buffer_dict[entry["uniprot_ID"]][updated_name] = entry[buffer_name]


            except Exception as e1:
                print(e1)
                if os.path.exists(output_path + 'error/') is False:
                    os.mkdir(output_path+ 'error/')
                with open(output_path +"error/" + pdf_path.split('/')[-1].replace(".txt","_buffer_extract.json") , "w", encoding = 'utf-8') as f:
                    f.write(out_llm.replace('```json', '') + "\n" + str(info_json).replace("\'", "\""))
                with open(output_path +"error/" +pdf_path.split('/')[-1].replace(".txt","_buffer_extract.txt"), 'w', encoding="utf_8") as file:
                    file.write(prompt1)

        for uid in final_buffer_dict:
            out_entry = {"uniprot_ID": uid}
            for key in final_buffer_dict[uid]:
                out_entry[key] = final_buffer_dict[uid][key]
            final_out_json.append(out_entry)

        final_info_dict['llm_model'] = model_name
        final_info_dict.update(info_json)
        final_out_json.append(final_info_dict)
        
        if os.path.exists(output_path) is False:
            os.mkdir(output_path)
        with open(output_path + pdf_path.split('/')[-1].replace(".txt","_buffer_extract.json"), 'w', encoding="utf_8") as file:
            json.dump(final_out_json, file, indent=4)
        with open(output_path  + pdf_path.split('/')[-1].replace(".txt","_buffer_extract.txt"), 'w', encoding="utf_8") as file:
            file.write(select_context)
        #with open(output_path  + pdf_path.split('/')[-1].replace(".txt","_raw_buffer_extract.txt"), 'w', encoding="utf_8") as file:
            #file.write(out_llm[start_index:stop_index])

        
    except Exception as e:
        print('error info:', e)
        try:
            if os.path.exists(output_path + 'error2/') is False:
                os.mkdir(output_path+ 'error2/')
            with open(output_path +"error2/" + pdf_path.split('/')[-1].replace(".txt","_target.json") , "w", encoding = 'utf-8') as f:
                f.write(str(e))
        except Exception as e2:
            print('error info:', e2)    

def main():

    for i in range(0, 1):
        output_path = rf'/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_buffer_Step_2_v6_full_Ref/' # the output folder of the tool's extraction results

        article_path_list = [r'/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/ref_md_split/']
        print('number of articles folders = ',len(article_path_list))
        
        # import the target dois
        #target_dois = [d.split('/')[-1].replace('.md', '') for d in glob.glob(r'/mnt/029854D19854C4B7/pdb_article_database/md_test/*.md')]
       #print('size of target papers:', len(target_dois))

        pdf_path_list = []
        for article_path in article_path_list:
            precessed_files = [json_file.split('/')[-1].replace("_buffer_extract.json", '.txt') for json_file in glob.glob(output_path + '/*.json')]
            precessed_files_test = [json_file.split('/')[-1].replace("_buffer_extract.json", '.txt') for json_file in glob.glob(output_path + '/test/*.json')]
            precessed_files_error = [json_file.split('/')[-1].replace("_buffer_extract.json", '.txt') for json_file in glob.glob(output_path + '/error/*.json')]
            precessed_files_error2 = [json_file.split('/')[-1].replace("_buffer_extract.json", '.txt') for json_file in glob.glob(output_path + '/error2/*.json')]
            print('files in present folder:', len(glob.glob(article_path + "*.txt")))
            for pdf_path in sorted(glob.glob(article_path + "*.txt")):
                doi = pdf_path.split('/')[-1].replace('.txt', '') 
                #if doi not in target_dois: continue #only process the target dois
                # the tool will skip the processed files in case of interruption of processing a large dataset
                if pdf_path.split('/')[-1] in precessed_files or pdf_path.split('/')[-1] in precessed_files_test : 
                    #print("processed")
                    continue
                if pdf_path.split('/')[-1] in precessed_files_error or pdf_path.split('/')[-1] in precessed_files_error2: 
                    print("error file processed")
                    continue

                #llm_process([pdf_path, output_path])
                pdf_path_list.append([pdf_path, output_path])

        print(f"length of file to be processed: {len(pdf_path_list)}")
        pdf_path_list.reverse()
        # Use multiprocessing to summarize documents
        with Pool(processes = 12) as pool:
            results = pool.map(llm_process, pdf_path_list)
            
  

if __name__ == "__main__":
    main()
