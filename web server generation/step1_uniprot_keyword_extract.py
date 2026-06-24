from lxml import etree
import glob
import json

uniprot_path = r"/mnt/029854D19854C4B7/uniprot_dataset/uniprot_reviewed2025_Apr/"
ns = {'ns0': 'https://uniprot.org/uniprot'}

with open(r"/mnt/A8AE2883AE284BDE/LLM-extraction-tool/util/Uniprot_keywords.txt", 'r', encoding='utf-8') as f:
    contents = ""
    count = 0
    for l in f.readlines():
        count += 1
        if count >= 50:
            if l == '//\n' :
                contents += '\n'
            else: contents += l[5:]
content_list = contents.split('\n\n')[:-1]
keyword_root_dict = {}
for kw in content_list:
    kw_lines = kw.split('\n')
    if str(kw_lines[0][:-1]) in ['Biological process', 'Cellular component', 'Coding sequence diversity', 'Developmental stage', 'Disease', 'Domain', 'Ligand', 'Molecular function', 'PTM', 'Technical term']: continue
    if str(kw_lines[1]) in ['KW-9999']: continue
    if str(kw_lines[-1][:-1]) not in ['Biological process', 'Cellular component', 'Coding sequence diversity', 'Developmental stage', 'Disease', 'Domain', 'Ligand', 'Molecular function', 'PTM', 'Technical term']: 
        print(kw)
    keyword_root_dict[kw_lines[1]] = str(kw_lines[-1][:-1])
keyword_root = ['Biological process', 'Cellular component', 'Coding sequence diversity', 'Developmental stage', 'Disease', 'Domain', 'Ligand', 'Molecular function', 'PTM', 'Technical term']
PTM_keywords = ['Acetylation', 'ADP-ribosylation', 'Amidation', 'Autocatalytic cleavage', 'Bromination', 'Citrullination', 'Cleavage on pair of basic residues', 'Covalent protein-DNA linkage', 'Covalent protein-RNA linkage', 'CTQ', 'D-amino acid', 'Disulfide bond', 'Formylation', 'Gamma-carboxyglutamic acid', 'Glutathionylation', 'Glycoprotein', 'Lipoprotein', 'Hydroxylation', 'Hypusine', 'Iodination', 'Isopeptide bond', 'LTQ', 'Methylation', 'Nitration', 'Organic radical', 'Oxidation', 'Peptidoglycan-anchor', 'Phosphopantetheine', 'Phosphoprotein', 'Pyrrolidone carboxylic acid', 'Quinone', 'S-nitrosylation', 'Sulfation', 'Thioester bond', 'Thioether bond', 'TPQ', 'TTQ', 'Ubl conjugation', 'Zymogen']
Technical_term = ["3D-structure", "ERV", "Extinct organism protein", "Genetically modified food", "Hybridoma", "Pharmaceutical", "Plasmid", "Proteomics identification", "Reference proteome", "Transposable element"]
domian_keywords = ['ANK repeat', 'Annexin', 'Bait region', 'Bromodomain', 'CBS domain', 'Coiled coil', 'Collagen', 'EGF-like domain', 'Glutamine amidotransferase', 'Homeobox', 'Immunoglobulin domain', 'Kelch repeat', 'Knottin', 'Kringle', 'Laminin EGF-like domain', 'Leucine-rich repeat', 'LIM domain', 'Lipoyl', 'Paired box', 'Transmembrane; Porin', 'Redox-active center', 'Repeat', 'SH2 domain', 'SH3 domain', 'SH3-binding', 'Signal', 'Transmembrane; Signal-anchor', 'Sushi', 'TonB box', 'TPR repeat', 'Transit peptide', 'Transmembrane', 'Transmembrane; Transmembrane beta strand', 'Transmembrane; Transmembrane helix', 'WD repeat', 'Zinc-finger']
Developmental_stage_keywors = ['Bradyzoite', 'Early protein', 'Fruiting body', 'Heterocyst', 'Late protein', 'Merozoite', 'Sporozoite', 'Tachyzoite', 'Trophozoite']

with open(r"/mnt/A8AE2883AE284BDE/LLM-extraction-tool/util/uniprot_keyword.txt", 'r', encoding='utf-8') as f:
    keyword_dict = eval(f.read())
    BO_keywords = keyword_dict['BO_keywords']
    CC_keywords = keyword_dict['CC_keywords']
    Coding_sequence_diversity_keywords = keyword_dict['Coding_sequence_diversity_keywords']
    disease_keywords = keyword_dict['disease_keywords']
    ligand_keywords = keyword_dict['ligand_keywords']
    MF_keywords = keyword_dict['MF_keywords']
def uniprotID_to_keywords(uniprotID, uniprot_database_path=uniprot_path):
    with open(uniprot_database_path + uniprotID + '.xml', 'r', encoding='utf-8') as f:
        content = f.read()

    root = etree.fromstring(content.encode('utf-8'))  # fix unicode error
    keyword_dict = {keyword: [] for keyword in keyword_root}

    # Find all <keyword> elements regardless of location
    Existences = root.findall('.//ns0:keyword', namespaces=ns)
    
    for e in Existences:
        kw_id = e.get('id')
        kw_text = e.text
        if kw_id in keyword_root_dict:
            keyword_dict[keyword_root_dict[kw_id]].append(kw_text)
        else:
            print(f"⚠️ Unknown keyword ID: {kw_id} ({kw_text})")

    return keyword_dict

    
def main():
    database_path_list = [r"/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_buffer_Step_2_v6_total/",
                          '/mnt/029854D19854C4B7/pdb_article_database/markdown_conversion/LLM_buffer_Step_2_v6_full_Ref/'] # dir of the JSON output
    articleDoi_uid_keywords_dict = {}
    for database_path in database_path_list:
        for i, path in enumerate(glob.glob(database_path+"/*json")):
            doi = path.split('/')[-1].replace('_buffer_extract.json', '')
            with open (path, "r", encoding= "utf-8") as f:
                try:
                    json_file = json.load(f)
                except:
                    print(path)    
                map_dict = json_file[-1] # map the info of the uniprot and pdb id
                articleDoi_uid_keywords_dict[doi] = {}
                for entry in json_file:
                    
                    try:
                        if 'uniprot_ID' not in entry: continue
                        if entry['uniprot_ID'].lower() == 'unknown': continue
                        keyword_dict = {}
                        try:
                            keyword_dict = uniprotID_to_keywords(entry['uniprot_ID'].upper())
                        except:
                            keyword_dict = uniprotID_to_keywords(entry['uniprot_ID'].upper(), uniprot_database_path = '/mnt/029854D19854C4B7/uniprot_dataset/uniprot_unreviewed2025_Apr/')

                        if keyword_dict != {}:
                            articleDoi_uid_keywords_dict[doi][entry['uniprot_ID'].upper()] = keyword_dict
                    except Exception as e:
                        print(e)

            if i % 100 == 0:

                print("processed = ", i, end='\r')

    with open('/mnt/A8AE2883AE284BDE/LLM-extraction-tool/util/articleDoi_uid_keywords_dict.txt', 'w', encoding='utf-8') as f:
        f.write(str(articleDoi_uid_keywords_dict))

    print(len(articleDoi_uid_keywords_dict))

if __name__ == "__main__":
    main()

