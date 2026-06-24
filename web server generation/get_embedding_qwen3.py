# Requires vllm>=0.8.5
import torch
import vllm
from vllm import LLM
import os
os.environ["CUDA_VISIBLE_DEVICES"] = "1"
import glob
import json
import re
import math

def get_detailed_instruct(task_description: str, query: str) -> str:
    return f'Instruct: {task_description}\nQuery:{query}'
# Each query must come with a one-sentence instruction that describes the task
task = 'Given a web search query, retrieve relevant passages that answer the query'
model = LLM(model="/home/chen/Downloads/qwen3_embedding", task="embed", tensor_parallel_size = 1, gpu_memory_utilization = 0.95)

def main():
    function_collections = []
    function_2_info = {}
    index = 0
    results = glob.glob('/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_buffer_Step_2_v6_total/*.json') +  glob.glob('/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_buffer_Step_2_v6_full_Ref/*.json')
    for i, path in enumerate(   (results)):

        with open (path, "r", encoding= "utf-8") as f:
            try:
                json_file = json.load(f)
            except:
                print(path)    
            map_dict = json_file[-1] # map the info of the uniprot and pdb id
            
            for entry in json_file:
                try:
                    doi = path.split('/')[-1].replace('_buffer_extract.json', '').replace('_', '/')
                    if 'uniprot_ID' not in entry: continue
                    if entry['uniprot_ID'].lower() == 'unknown': continue

                    processed_chemicals = []
                    for buffer_name in entry:

                        
                        if buffer_name not in ['uniprot_ID', 'protein_name']:
                            if 'components' not in entry[buffer_name]: continue
                            # buffer section
                            text = f'''
                            target protein: {entry['protein_name']}
                            buffer function: {entry[buffer_name]['functions']}'''
                            if text in function_2_info: continue
                            function_types = re.findall(r'<(.*?)>', entry[buffer_name]['functions'])
                            if 'X-ray protein crystallography: crystallization buffer' in function_types and len(function_types) == 1: continue
                            if 'cell culture medium for target protein expression' in function_types: continue
                            if 'synthesis' in entry[buffer_name]['functions'] and 'purification' in entry[buffer_name]['functions']: continue
        
                            function_2_info[text] = {'buffer_name': buffer_name, 'sentences': entry[buffer_name]['references'], 'buffers':entry[buffer_name]['components'], 'function_types': entry[buffer_name]['functions'], 'uniprot_ID': entry['uniprot_ID'], 'protein_name': entry['protein_name'], 'DOI': doi}
                            function_collections.append(text)
                            index += 1

                            buffer_dict = {'sentences': entry[buffer_name]['references'], 'buffers':entry[buffer_name]['components'], 'function_types': function_types}
                            #pd_dict['buffers'].append(str(buffer_dict))



                    if i%20 == 0: print(f"the number of valid entries processed = {i}", end = '\r')
            
                except Exception as e:
                    print(path)
                    print(str(e))

    print(len(function_collections))
    print(len(function_2_info))

    split = 3
    n = len(function_collections)
    chunk_size = math.ceil(n / split)
    for i in range(0, split):
        start = i * chunk_size
        end = min(start + chunk_size, n)
        if start >= end:
            break  # no more data

        batch = function_collections[start:end]
        # Run the model on just this batch
        with torch.no_grad():
            outputs = model.embed(batch)

        # Convert to a tensor (works whether each embedding is a list or a tensor)
        first = outputs[0].outputs.embedding
        if isinstance(first, torch.Tensor):
            embeddings = torch.stack([o.outputs.embedding for o in outputs], dim=0)
        else:
            embeddings = torch.tensor([o.outputs.embedding for o in outputs], dtype=torch.float32)
            
        torch.save(embeddings, f'/home/chen/Documents/word-search-app/embeddings_v3_part{i}.pt')
        print(f"Saved part {i}: items {start}:{end} -> {embeddings.shape}")
        # Assuming outputs is a list of objects and each has .outputs.embedding (which is a tensor or list)


if __name__ == "__main__":
    main()