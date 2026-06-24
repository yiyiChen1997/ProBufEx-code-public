import re
from FlagEmbedding import FlagReranker, FlagICLModel
#from json_analysis_util import *
reranker = FlagReranker('/mnt/C45233015232F82E/FlagEmbedding/examples/finetune/reranker/find_all_buffer_1200html_v5B32/checkpoint-4000', use_fp16=True)

import requests
import json
import os
from multiprocessing import Pool
from pathlib import Path

# vLLM API configuration
output_path = '/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_find_buffer_ref/' # the output folder of the tool's 
previous_result_path = '/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_name_1stStep_2/'

max_seq_len = 4096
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
parent_dir = r"/Users/chenzhuojian/Desktop/LLM-protein/pdb_database"
# loading the essential infomation of pdb entries of RCSB PDB. The table was generated from XML file format of PDB entries
with open(r'/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/reranker_scores/total_md_findRefListr_scores.json', 'r', encoding='utf-8') as f:
    Reflist_score_dict = json.load(f)
    print(f"load {len(Reflist_score_dict)} articles with reranker socres")
with open(r'/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/reranker_scores/total_md_all_buffer_Ref_scores.json', 'r', encoding='utf-8') as f:
    buffer_Ref_score_dict = json.load(f)
    print(f"load {len(buffer_Ref_score_dict)} articles with reranker socres")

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


def find_buffer(segements):
    prompt_list = [["Is it a section relating to methods of protein purification?", s] for s in segements]
    scores = reranker.compute_score(prompt_list, normalize=True)
    print(len(prompt_list),'scores:',len(scores), 'segements:', len(segements))
    return [[segements[i], float(scores[i])] for i in range(len(segements))]

def select_sections(scores_list, max_tokens_out = 10000, threadhold_score = 10, extend_num_tokens = 200): # select the segments with protein purification buffer info
    selected_index = set()
    output_segments = []
    for factor in range(0, 100):
        threadhold_score_adjust = threadhold_score - 0.1 * factor
         # extend_num_tokens = 200 if the adjucent segment is low than that value, include in the return
        # socre list format [('text', score), ....]
        text_list = [t[0] for t in scores_list]
        selected_index = set()
        for i, segment in enumerate(scores_list):
            if segment[1] >= threadhold_score_adjust:
                selected_index.add(i)
                j = 1 # the text before the target
                while len(reranker.tokenizer.encode('\n'.join(text_list[i-j:i]), add_special_tokens=False))<= extend_num_tokens:
                    if i-j < 0: break
                    selected_index.add(i-j)
                    j+=1
                    if i-j < 0: break
                k = 1 # the text after the target
                while len(reranker.tokenizer.encode('\n'.join(text_list[i+1:i+k+1]), add_special_tokens=False))<= extend_num_tokens:
                    if i + k >= len(text_list): break
                    selected_index.add(i+k)
                    k+=1
                    if i + k >= len(text_list): break

            output_segments = []
            for i in sorted(list(selected_index)):
                output_segments.append(scores_list[i])

            out_text = [t[0] for t in output_segments]
            if len(reranker.tokenizer.encode('\n'.join(out_text))) >=  max_tokens_out:
                return output_segments
        
    else:
        return output_segments


def targets_processed(target_list):
    post_targets_dict = {}
    for t in target_list:
        if t[0] not in post_targets_dict:
            post_targets_dict[t[0]] = {t[1]: {"name_dict": t[2]}}
        else:
            post_targets_dict[t[0]].update({t[1]: {"name_dict": t[2]}})
    return post_targets_dict

def index_to_order_cluster(index_list): # output the indices of segments in a descending order of matched score. The adjacent indice are relinked into a cluster to keep the integrity of input information 
    working_list = index_list
    cluster_list, temp_cluster = [], []
    while working_list != []:
        temp_cluster.append(working_list[0])
        working_list.remove(temp_cluster[0])
        left_index, right_index = temp_cluster[0]-1, temp_cluster[0]+1
        while left_index in working_list:
            temp_cluster.append(left_index)
            working_list.remove(left_index)
            left_index -= 1
        while right_index in working_list:
            temp_cluster.append(right_index)
            working_list.remove(right_index)
            left_index += 1
        cluster_list.append(temp_cluster)
        temp_cluster = []
    output_cluster = []
    for c in cluster_list:
        output_cluster += sorted(c)
    return output_cluster


def template_generate(protein_dict): # generate the protein targets for LLM searching. 
    out_str = ""
    i = 1
    for id in protein_dict:
        name = protein_dict[id] if protein_dict[id] != 'unknown' else ""
        out_str += f"Protein {i}: {name}. Uniprot_ID: {id}\n"
        i += 1
    return out_str

def llm_process(pdf_path):
    doi = pdf_path.split('/')[-1].replace('.txt', '') 
    model_name = model_mane
    
    try:
        # skip the txt with too low score
        selected_text_list = []
        with open(pdf_path, 'r') as f:
            segments = eval(f.read())

            buffer_ref_scores = buffer_Ref_score_dict[pdf_path.split('/')[-1]]
        if max(buffer_ref_scores) < 1:
            print(f"the max score is {max(buffer_ref_scores)}, lower than 1, skip!")
            return
        selected_text_buffer_ref_list_scores = select_sections(list(zip(segments, buffer_ref_scores)), threadhold_score = 11, max_tokens_out = 2048,  extend_num_tokens = 200)
        selected_text_list_buffer_ref = [t[0] for t in selected_text_buffer_ref_list_scores]

        refList_scores = Reflist_score_dict[pdf_path.split('/')[-1]]
        selected_text_list_scores = select_sections(list(zip(segments, refList_scores)), threadhold_score = 5, max_tokens_out = 3 * 2048,
                                                     extend_num_tokens = 100)
        selected_text_list_refList = [t[0] for t in selected_text_list_scores]

        if len(selected_text_list_buffer_ref) == 0:
            print("No text was selected because of low score of matching!, Skip!")
            return
        else:
            #print(selected_text_list)
            print(f'length of selected buffer ref text = {len(reranker.tokenizer.encode('\n'.join(selected_text_list_buffer_ref), add_special_tokens=False))} tokens')
            print(f'length of ref list text = {len(reranker.tokenizer.encode('\n'.join(selected_text_list_refList), add_special_tokens=False))} tokens')

        #load the previous json result
        name_dict = {} # farmat|  uni ID : name
        info_json = {}
        with open(f'{previous_result_path}{doi}_target.json', 'r') as j:
            prev_json = json.load(j)

            for uid in prev_json[0]["name_uniprotID_dict"]:
                if prev_json[0]["name_uniprotID_dict"][uid] != 'unknown':
                    name_dict[uid] = prev_json[0]["name_uniprotID_dict"][uid]["Target protein name"]

            info_json = prev_json[1]["id_mapping"]
            article_title = prev_json[0]["article title"]
            abstract = prev_json[0]["abstract"]

        #print('abstract:\n', abstract)
        abstract = "### Abstract \n\n" + abstract

        # ----------- the beginning of the second step of LLM processing. The design of the prompt structure significantly influences the extraction outcome and the following prompt is written in a 3-step-prompt style described in the paper. For the example of extracting the infomation of the buffers, compared to directly instructing the LLM to extract and classify buffers or chemicals, initiating the response with the copied sentences related to buffer details effectively reduces instances of model hallucination. This approach is particularly beneficial when mapping buffer relationships in articles that examine various protein types.
                    
        print(name_dict)  
        user_question_beginning = f'''Please analyze the whole context provided above and extract the information of buffers for the following target proteins:
        {template_generate(name_dict)}
        ''' 
        context = '\n\n'.join(selected_text_list_buffer_ref)
        buffer_list_text = '\n'.join(selected_text_list_refList)

        user_question1 = f'''{user_question_beginning}
            You need to answer the following questions:

            I am interested in the chemicals and buffers contributing to cell resuspension, cell lysis, protein isolation and purification, FPLC and sample storage of the target proteins. Those chemicals and buffers are served for target protein purification. Typically, the author will list the buffer details (components and concentration) to share how they isolating and purifying the target proteins for their study. However, in some situations, they omited partial or full details of the buffers because of the limitation of the word counts or the requirements of the journal. In such case, they may indicate that the protein purification methods (containing buffer details) can be found in some previous studies or the supplement files of this article. Focus on the protein purification method, you need to determine whether the context indicate that the author mentioned that more buffer details were reported in Previous studies or in the supplementary (supporting) materials, or both? 

            In the "sentences" key-value pairing, your need to copy the original sentences from the given context as your evidences to prove that you give the correct answers for the question above. You also need to convert the Latex syntax from the original sentence to plain text for your reply, if applicable. The sentences need to include the evidences of the references (reference serial or author name & year of publish) if you think more buffers details used for this protein purification can be found in these previous studies. For the same reason, if you think the supplements include more buffer details, you also need to list the raw sentences of the given context to support your judgement.

            1. In the case of the details were descibed in previous studies, you need to reply with the corresponding citations that mentioned the buffer details. In the JSON file you reply, Using "more_buffer_details" as the key, and the citations that mentioned more buffer details associated with the target proteins studied in the given context as the value. Format as a dictionary, use reference serial number as the key, the citation as the value bases on the reference list of this article. The citations need to include the author list, article title, journal, volumn and so on, if appliable. Such infomation can be found in the reference list. You just need to copy the relavant sentence there. If you identify the reference serial number but cannot find the contents of this citation, use reference serial number as the key and "unknown" as the value.
            2. In the case of in supplementary files, you reply with "T" as the value of "supplements" if you find that the context mentioned that more buffer details were in supplementary (supporting) materials, wheras reply with "F" if the auther did not indicate that they include any buffer details in supplementary files. 
            

            Format your response as a JSON object. Use the following keys for each object: "protein_name", "sentences", "more_buffer_details" and "supplements".

            If specific information is not provided in the given context, please use "unknown" as the value for that key. Don't try to make up an answer!

            The following JSON is an example for your reference:
            ```json
            [
                {{  
                    "protein_name": "Protein name X",
                    "uniprot_ID": "XXXXXX",
                    "sentences": {{
                    "evidence 1": "Expression and purification of the target protein in E.coli were done following previously described protocols.16,24",
                    "evidence 2": "...",
                    "evidence 3": "...",
                    }},
                    "more_buffer_details": {{
                    "citation 16": "16. Lawrence M, Barbosa J, Smith B, Hall N, Pilling P, Ooi H and Marcuccio S (1997) Structure and mechanism of a sub-family of enzymes related to $N\\cdot$ -acetylneuraminate lyase. J Mol Biol 266, 381–399.",
                    "citation 24": "24. Varki A (1993) Biological roles of oligosaccharides: all of the theories are correct. Glycobiology 3, 97–130.",
                    }},
                    "supplements": "F"
                }},
                {{
                ...
                }}
            ]

            You need to respond a JSON object wrapped in "[]" for your reply.

            '''
        Instruction = f"""You are a helpful AI assistant. Please use the following pieces of context to respond the instruction at the end. The context is an article related to protein structure study. Please correctly processing the context and extract the relavant data according our Instructions given below the context. If you don't know the answer of the questions below, just reply "unknown", don't try to make up an answer.

        Given context:
        '''
        {article_title}
        {abstract}
        {context}

        ### Reference list of this article
        {buffer_list_text}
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

        try: 
            output_json = eval(out_llm[start_index:stop_index]) # the output of LLM is converted to JSON format
            info_json['llm_model'] = model_name
            info_json['reranker_buffer_ref_score'] = selected_text_buffer_ref_list_scores
            info_json['reranker_ref_list_score'] = refList_scores

            output_json.append(info_json)
            think_section = {}
            think_section['LLM_think_2nd_step'] = think_text + '\n' 
            output_json.append(think_section)

            if os.path.exists(output_path) is False:
                os.mkdir(output_path)
            with open(output_path + pdf_path.split("/")[-1].replace(".txt","_buffer_extract.json"), 'w', encoding="utf_8") as file:
                json.dump(output_json, file, indent=4)
            with open(output_path  + pdf_path.split("/")[-1].replace(".txt","_buffer_extract.txt"), 'w', encoding="utf_8") as file:
                file.write(prompt1)
        except:
            if os.path.exists(output_path + 'error/') is False:
                os.mkdir(output_path+ 'error/')
            with open(output_path +"error/" + pdf_path.split("/")[-1].replace(".txt","_buffer_extract.json") , "w", encoding = 'utf-8') as f:
                f.write(out_llm.replace('```json', '') + "\n" + str(info_json).replace("\'", "\""))
            with open(output_path +"error/" +pdf_path.split("/")[-1].replace(".txt","_buffer_extract.txt"), 'w', encoding="utf_8") as file:
                file.write(prompt1)

        
    except Exception as e:
        print('error info:', e)
        try:
            if os.path.exists(output_path + 'error2/') is False:
                os.mkdir(output_path+ 'error2/')
            with open(output_path +"error2/" + pdf_path.split('/')[-1].replace(".txt","_target.json") , "w", encoding = 'utf-8') as f:
                f.write(str(e) + '\n\n' + str(prompt1))
        except Exception as e2:
            print('error info:', e2)     

def main():
    article_folder = os.path.join(parent_dir, "work_dir/") # the folder containing processed article segments txt files and the corresponding embeddings files
    article_path_list = ['/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/home_md_split/',
                         '/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/nas_md_split/',
                         '/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/office_md_split/',
                         ]
    print('number of articles folders = ',len(article_path_list))
    # import the target dois
    #target_dois = [d.split('/')[-1].replace('.md', '') for d in glob.glob('/mnt/029854D19854C4B7/pdb_article_database/md_test/*.md')]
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
                print("processed")
                continue
            if pdf_path.split('/')[-1] in precessed_files_error or pdf_path.split('/')[-1] in precessed_files_error2: 
                print("error file processed")
                continue

            pdf_path_list.append(pdf_path)
            

    print(f"length of file to be processed: {len(pdf_path_list)}")
    # Use multiprocessing to summarize documents
    with Pool(processes = 12) as pool:
        results = pool.map(llm_process, pdf_path_list)
            
  

if __name__ == "__main__":
    main()
