import os
import requests
import concurrent.futures

def download_xml(pdb_id, dest_dir):
    """
    Download the compressed XML file for a given PDB ID and save it to dest_dir.
    
    Args:
        pdb_id (str): PDB identifier (e.g., '4hhb').
        dest_dir (str): Directory where the downloaded file will be saved.
    """
    url = f'https://files.rcsb.org/download/{pdb_id}.xml.gz'
    try:
        response = requests.get(url, stream=True)
        if response.status_code == 200:
            file_path = os.path.join(dest_dir, f'{pdb_id}.xml.gz')
            with open(file_path, 'wb') as f:
                for chunk in response.iter_content(chunk_size=1024):
                    if chunk:
                        f.write(chunk)
            print(f"[SUCCESS] Downloaded {pdb_id}")
        else:
            print(f"[ERROR] Failed to download {pdb_id} (HTTP {response.status_code})")
    except Exception as e:
        print(f"[EXCEPTION] Error downloading {pdb_id}: {e}")

def download_all(pdb_ids, dest_dir, num_threads=10):
    """
    Download XML files for a list of PDB IDs using multiple threads.
    
    Args:
        pdb_ids (list): List of PDB identifiers.
        dest_dir (str): Directory to save downloaded files.
        num_threads (int): Number of threads to use.
    """
    if not os.path.exists(dest_dir):
        os.makedirs(dest_dir)
    
    with concurrent.futures.ThreadPoolExecutor(max_workers=num_threads) as executor:
        # Submit download tasks for each pdb_id
        futures = {executor.submit(download_xml, pdb_id, dest_dir): pdb_id for pdb_id in pdb_ids}
        
        # Optionally, wait for all futures to complete
        for future in concurrent.futures.as_completed(futures):
            pdb_id = futures[future]
            try:
                future.result()  # Raises exception if download_xml encountered one.
            except Exception as exc:
                print(f"[EXCEPTION] {pdb_id} generated an exception: {exc}")

# Example usage:
if __name__ == '__main__':
    # List of PDB IDs (for example purposes, here are a few)
    with open ('/media/chen/4T黑盘/LLM-extraction-tool/uniprot2pdb_seq_dict.txt', 'r') as f:
        uniprot2pdb_seq_dict = eval(f.read())
    pdb_set = set()
    for uid in uniprot2pdb_seq_dict:
        for pdb_id in uniprot2pdb_seq_dict[uid]:
            pdb_set.add(pdb_id)
    print(len(pdb_set))

    # download the rest (not with uniprot data)
    url = "https://data.rcsb.org/rest/v1/holdings/current/entry_ids"
    response = requests.get(url)
    if response.status_code == 200:
        pdb_ids = response.json()
        print(f"Found {len(pdb_ids)} PDB entries")
        print("First 10 IDs:", pdb_ids[:10])
    else:
        print("Error retrieving PDB IDs:", response.status_code)

    rest_pdb = set(pdb_ids) - pdb_set
    
    # Destination directory where files will be saved
    dest_dir = '/media/chen/本地HDD/pdb_xml_rest_Feb25'
    
    # Number of threads to use (adjust as needed)
    num_threads = 24
    print('task length = ', len(rest_pdb))
    download_all(list(rest_pdb), dest_dir, num_threads)
