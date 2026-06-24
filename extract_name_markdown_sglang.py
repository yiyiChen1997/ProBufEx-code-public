import requests
import json
import os
from multiprocessing import Pool
from pathlib import Path

max_seq_len = 1.5 * 4096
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
#parent_dir = os.path.dirname(os.path.dirname(current_file))
parent_dir = r"/mnt/A8AE2883AE284BDE/LLM-extraction-tool"
# loading the essential infomation of pdb entries of RCSB PDB. The table was generated from XML file format of PDB entries
# loading the essential infomation of pdb entries of RCSB PDB. The table was generated from XML file format of PDB entries
xml_file = open('/home/chen/Downloads/pdb_xml_database_v2025May.csv', "r", encoding = "utf-8")
pdb_xml_database = list(csv.reader(xml_file, delimiter=",")) 
xml_file.close()
with open(os.path.join(parent_dir, "pdbID_name_dict_2025_Apr_All.json"), 'r', encoding="utf_8") as file:
    pdbID_name_dict = json.load(file)



def pdb_2_name(pdb_id): # input is pdb id, output if the matched uniprot ids and the names of proteins. Noted that one pdb id make have multiple matched uniprot ids (e.g. structure of protein complex)
    pdb_id = pdb_id.upper()
    out_dict = {}
    if pdb_id in pdbID_name_dict: out_dict.update(pdbID_name_dict[pdb_id])
    return out_dict
def doi_to_targets(pdf_path): # get the targets in the given pdf file 
    pdf_doi = pdf_path.split("/")[-1].replace(".pdf","").replace(".txt","")
    pdf_doi_supp = ".".join(pdf_doi.split(".")[:-1]) if len(pdf_doi.split("."))>1 else None
    target_dict = {}
    # screening the database to get the info of this article
    for xml in pdb_xml_database: 
        if pdf_doi.lower() == xml[3].replace("/","_").replace(':',"_").replace('<',"_").replace('>',"_").lower(): 
            article_title =  xml[1]
            pdb_id = xml[0]
            pdb2uid_name_dict = pdb_2_name(pdb_id)
            for u_id in pdb2uid_name_dict:
                if u_id not in target_dict:
                    target_dict[u_id] = {'pdb_dict': {}, 'name_dict': pdb2uid_name_dict[u_id]}
                target_dict[u_id]['pdb_dict'].update({pdb_id: xml[2]})

    if pdf_doi_supp: # in case of the pdf file is a supplement of the article
        for xml in pdb_xml_database:
            if pdf_doi_supp.lower() == xml[3].replace("/","_").replace(':',"_").replace('<',"_").replace('>',"_").lower():   
                article_title =  xml[1]
                pdb_id = xml[0]
                pdb2uid_name_dict = pdb_2_name(pdb_id)
                for u_id in pdb2uid_name_dict:
                    if u_id not in target_dict:
                        target_dict[u_id] = {'pdb_dict': {}, 'name_dict': pdb2uid_name_dict[u_id]}
                    target_dict[u_id]['pdb_dict'].update({pdb_id: xml[2]})
    return article_title, target_dict

def targets_processed(name_dict):
    i = 1
    text = ''
    for key in name_dict:
        text += f'candidate target name {i}: {key}\n'
        i += 1
        for name in name_dict[key]:
            text += f'candidate target name {i}: {name}\n'
            i += 1
    return text


with open(r'/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/reranker_scores/total_md_allBuffer_scores.json', 'r', encoding="utf_8") as file:
    buffer_score_dict = json.load(file)
def get_relavant_buffer(file_path, min_score = 12, max_text = 6):
    try:
        file_name = file_path.split('/')[-1]
        scores_list = buffer_score_dict[file_name]
        with open(file_path, 'r', encoding="utf_8") as file:
            text_list = eval(file.read())
        out_text = []
        out_text_index = set()
        for m in range(0, 70):
            min = min_score - m
            for i in range(len(scores_list)):
                if len(out_text_index) >= max_text: break
                if scores_list[i] >= min:
                    out_text_index.add(i)
        for i in sorted(list(out_text_index)):
            out_text.append(text_list[i])
        return out_text
    except:
        return None
    
def pdb_dict2title(pdb_dict):
    out_text = ""
    for pdb in pdb_dict:
        out_text += f"PDB ID: {pdb}. Title of this entry: {pdb_dict[pdb]}\n"
    return out_text  

def extract_json_from_context(context): # utility function: convert the output of the llm to a list with JSON objects
    try:
        context = str(context)
        # Find the start of the JSON object format in the context
        json_start = context.find('[')
        json_end = context.rfind(']') + 1

        # Extract the JSON part from the context
        json_part = context[json_start:json_end]

        # Correcting the boolean values in the JSON string
        corrected_json = json_part.replace("false", "False").replace("true", "True")

        # Evaluating the corrected JSON string to convert it into a list of dictionaries
        data = eval(corrected_json)
        return data
    except Exception as e:
        print( f"Error in extract_json_from_context: {e}")
        return f"Error: {e}"
    
def llm_process(pdf_path):
    output_path = r'/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_name_1stStep_v3/'
    doi = pdf_path.split('/')[-1].replace('.txt', '')
    try:
        article_title, targets_dict = doi_to_targets(pdf_path)

        print("\n______________\narticle_title:",article_title)
        print("\n______________\np_target_dict:",targets_dict)


        abstract_sections = ""
        try:
            with open(rf'/mnt/029854D19854C4B7/pdb_article_database/abstract_total/{doi}_abstract.txt', 'r', encoding='utf-8') as f_abstract:
                abstract_sections = f_abstract.read()
        except:
            abstract_sections = "No infomation"

        print('abstract:\n', abstract_sections)

        process_entry_record = []
        name_uniprotID_dict = {}
        info_dict = {}
        think_section = {} # store the thinking process of LLM

        for uniprot_id in targets_dict:
            # remove the duplicated entry
            is_processed = 0
            for processed_entry in process_entry_record:
                if uniprot_id == processed_entry[0]: is_processed = 1
            if is_processed: continue
            

            
            target, alt_name = "", ""
            info_dict[uniprot_id] = {'pdb_id': targets_dict[uniprot_id]['pdb_dict']}
            if len(targets_dict) > 5: 
                print(len(targets_dict), ' skip!')
                return
            
            # ----------- the beginning of the first step of LLM processing. In an article, target protein names may appear as full recommended names, alternative names, or abbreviations. To accurately identify targets, we constructed a mapped database using information from the PDB and UniProt databases. This mapping information was processed by the Large Language Model (LLM) to determine the correct target protein names presented in the article. 
            #   
            # User need to provided the xml file of the UniProt entries matching the pdb ids. They can be downloaded from UniProt server. 

            user_question_prompt= f'''You are a helpful AI assistant. I want to know which name, gene or abbreviation of the target protein was written in the given PDB entry title and the article. You know, for an unique protein, there maybe several names for it. The list of name, gene or abbreviation of this protein was obtained from UniProt database. I will provide you the title, abstract and method sections of this article. And you need to answer with the listed protein name, which matches the name written in the article. If multiple names in this given list can be matched in the articles, you need to extract and reply all of them. If you think that the given target protein was not studied in this article, reply with "unknown".

            ### The names of the target protein
            {targets_processed(targets_dict[uniprot_id]['name_dict'])}

            ### Title of the article:
            {article_title}
            ### Abstract of the article:
            {abstract_sections}
            ### Method sections
            {get_relavant_buffer(pdf_path)}
            ### PDB entries associated with this target protein and article
            {pdb_dict2title(targets_dict[uniprot_id]['pdb_dict'])}

            
            You need to reply with: 
            1. The reason why you think the name you extracted from the listed names matched the names of the target protein studied in the article. Your reply is the value of the key "reason".
            2. The matched names you extracted from the listed names of the target protein together with the corresponding names in the PDB entry title or in this article as the value of the key: "Target protein name". However, if you find that the names in the list from UniProt database cannot matched the names in the PDB entry title or this article, reply "unknown" as the value.

            Respond with your answer in a JSON Object wrapped in "[]", here is the template for you:
            ```json
            [
                {{  "reason": "Why you think the name you extracted from the listed names matched the target protein name in the article?",
                    "Target protein name": "protein name in the list (corresponding name 1, corresponding name 2, ...)"
                }}
            ]

            '''

            target = llm(user_question_prompt)
            
            json_start_index= target.find('```json')
            thnik_process = target[:json_start_index]
            if json_start_index != -1: target = target[json_start_index:]
            start_index = target.find('[')
            stop_index = target.rfind(']') + 1

            target_dict = eval(target[start_index:stop_index])[0]
            think_section[uniprot_id] = "PDB entry title:" + uniprot_id + '\n\n' + thnik_process + '\n'  # storing the thinking process for later observation
            #print('\nspeed:', speed)
            print('--------------------------------')


            target_dict['alt_names'] = targets_dict[uniprot_id]['name_dict']
            name_uniprotID_dict[uniprot_id] = target_dict

        # ----------- end of the first step of LLM processing

        # ----------- the beginning of the second step of LLM processing. The design of the prompt structure significantly influences the extraction outcome and the following prompt is written in a 3-step-prompt style described in the paper. For the example of extracting the infomation of the buffers, compared to directly instructing the LLM to extract and classify buffers or chemicals, initiating the response with the copied sentences related to buffer details effectively reduces instances of model hallucination. This approach is particularly beneficial when mapping buffer relationships in articles that examine various protein types.

        info_json = {} # this dictionary saves some essential info. of the extraction of each entries (proteins), which helps the data identifcation and classification later.
        info_json["id_mapping"] = info_dict
        #info_json["article_abstract"] = article_title + '\n' + abstract_sections

        try: 
            output_json = [{'article title': article_title, 'abstract': abstract_sections, 'name_uniprotID_dict': name_uniprotID_dict, 'Methods': get_relavant_buffer(pdf_path)}]
            output_json.append(info_json)

            if os.path.exists(output_path) is False:
                os.mkdir(output_path)
            with open(output_path + pdf_path.split('/')[-1].replace(".txt","_target.json"), 'w', encoding="utf_8") as file:
                json.dump(output_json, file, indent=4)
        except Exception as e:
            if os.path.exists(output_path + 'error/') is False:
                os.mkdir(output_path+ 'error/')
            with open(output_path +"error/" + pdf_path.split('/')[-1].replace(".txt","_target.json") , "w", encoding = 'utf-8') as f:
                f.write(str(e) + "\n" + str(output_json).replace("\'", "\""))


                
    except Exception as e:
        print('error info:', e)
        try:
            if os.path.exists(output_path + 'error2/') is False:
                os.mkdir(output_path+ 'error2/')
            with open(output_path +"error2/" + pdf_path.split('/')[-1].replace(".txt","_target.json") , "w", encoding = 'utf-8') as f:
                f.write(str(e) + '\n\n' + str(user_question_prompt))
                f.write('\n\n' + str(target))
        except Exception as e2:
            print('error info:', e2)

def main():
    article_folder = os.path.join(parent_dir, "work_dir/") # the folder containing processed article segments txt files and the corresponding embeddings files
    #article_path_list = glob.glob(r'/media/chen/sata_ssd/pdb_article_database/doi_match_sci_hub/*/*/validated_pdf/')
    article_path_list = ['/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/home_md_split',
                         '/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/nas_md_split',
                         '/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/office_md_split',
                         #'/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/mac_html_md_split',
                         ]
    print('number of articles folders = ',len(article_path_list))
    #output_path = os.path.join(article_folder, 'extraction_output/') # the output folder of the tool's extraction results
    output_path = r'/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_name_1stStep_v3/'
    # import the target dois

    pdf_path_list = []

    for article_path in article_path_list:
        precessed_files = [json_file.split('/')[-1].replace("_target.json", '.txt') for json_file in glob.glob(output_path + '/*.json')]
        precessed_files_test = [json_file.split('/')[-1].replace("_target.json", '.txt') for json_file in glob.glob(output_path + '/test/*.json')]
        precessed_files_error = [json_file.split('/')[-1].replace("_target.json", '.txt') for json_file in glob.glob(output_path + '/error/*.json')]
        precessed_files_error2 = [json_file.split('/')[-1].replace("_target.json", '.txt') for json_file in glob.glob(output_path + '/error2/*.json')]

        for i, pdf_path in enumerate(sorted(glob.glob(article_path + "/*.txt"))):
                
            doi = pdf_path.split('/')[-1].replace('.txt', '') 
            # if doi not in target_dois: continue #only process the target dois
            # the tool will skip the processed files in case of interruption of processing a large dataset
            if pdf_path.split('/')[-1] in precessed_files or pdf_path.split('/')[-1] in precessed_files_test : 
                print("processed")
                continue
            if pdf_path.split('/')[-1] in precessed_files_error or pdf_path.split('/')[-1] in precessed_files_error2: 
                print("error file processed")
                continue
            if doi == 'article_score_dict' : continue

            pdf_path_list.append(pdf_path)

    print(f"length of file to be processed: {len(pdf_path_list)}")
    pdf_path_list.reverse()
    # Use multiprocessing to summarize documents
    with Pool(processes = 16) as pool:
        results = pool.map(llm_process, pdf_path_list)

            
            

if __name__ == "__main__":
    main()
