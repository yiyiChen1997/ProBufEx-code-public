import glob
import json
import ast
import re
import os
import Levenshtein
# update on 08-July-2025

def word_similarity(word1, word2):
    # Calculate Levenshtein distance
    distance = Levenshtein.distance(word1, word2)

    # Normalize by the length of the longer word for a similarity measure
    longest_word_length = max(len(word1), len(word2))
    similarity = 1 - (distance / longest_word_length)
    return similarity
def split_chemical(name):
    name = str(name)
    split_symbol_list = [';', ',', ' containing ', ' and ', ' with ', ' or ', " ", "]", "\["]
    split_string = '|'.join(split_symbol_list)
    name_list = re.split(split_string, name)
    # dicide them into differnet length
    output_list = []
    for i in range(1, len(name_list)+1):
        for j in range(0, len(name_list)+1-i):
            temp = " ".join(name_list[j:j+i])
            output_list.append(temp.strip("()").strip())
    return output_list
def convert_to_tuple(s):
    if s.lower() == 'unknown': return ('unknown', 'unknown', 'unknown')
    if '[' not in s.lower() and '(' not in s.lower(): return ('unknown', 'unknown', 'unknown')
    s = s[1:-1] # Step 1: Remove parentheses
    elements = [element.strip() for element in s.split(",") if element.strip() != ""] # Step 2 & 3: Split and strip whitespace
    # Step 4: Convert each element into a string literal
    if len(elements) < 3: 
        temp_elements = []
        for element in elements:
            temp_e = "\'" + element if element[0] not in ["\'", "\""] else element
            temp_e += "\'" if element[-1] not in ["\'", "\""] else ""
            temp_elements.append(temp_e)
        elements = temp_elements
    else:
        concentration = "\'" + elements[0]+ "\'" if elements[0][0] not in ["\'", "\""] else elements[0]
        unit = "\'" +  elements[1].replace("\'", "").replace("\"", "") +"\'" 
        name = "\'\'\'" +" ".join(elements[2:]).strip("\'")+ "\'\'\'"   
        temp_e = [concentration, unit, name]
        elements = temp_e
    tuple_str = "(" + ", ".join(elements) + ")"
    return ast.literal_eval(tuple_str)
def buffer_component_convertor (buffer_components_list):
    output = []
    if  type(buffer_components_list) == str and str(buffer_components_list).lower() != 'unknown': buffer_components_list=eval(buffer_components_list)
    for entry in buffer_components_list:
        if type(entry) == tuple: output.append(entry)
        if type(entry) == list: output.append(tuple(entry))
        if type(entry) == str: 
            if "(" not in entry: # correct "c,c,c" to "(c,c,c)"
                entry = f"({entry})"
            output.append(convert_to_tuple(entry))
    return output
def search_uniprotID (ID):
    for path in glob.glob(folder_path+"\\*json"): 
        try:
            with open(path, "r", encoding="utf-8") as file:
                entry_dict_list = json.load(file)
                for entry_dict in entry_dict_list:
                    if entry_dict['uniprot_id'] == ID:
                        print(entry_dict)
                        print(path)
        except Exception as e:
            print( f"Error: {e}")
def is_3_elements_tuple(tuple_input):
    is_concentration = True
    if type(tuple_input) != tuple: return False, False, False
    if len(tuple_input) != 3: return False, False, False
    concentration, unit, chemical_name = tuple_input  
    try: concentration = float(concentration)
    except: 
        concentration = concentration.replace('to','-').replace('--','-').replace('~','')
        if bool(re.search('\d\s*(-|or)\s*\d',  concentration)) == False and bool(re.search('\d\s*[X|x|×]',  concentration)) == False: is_concentration = False
    # analyze unit
    is_unit = False
    for u in ['mM', "M", "%", "v/v", 'mg/L','mg/ml','µg/ml', 'U/L', 'w/v','w/w','v/w','mol/L', 'mol', 'mm']:
        if u in unit: is_unit = True
    is_chemical_name = True
    #for u in ["v/v", 'mg/L','mg/ml','µg/ml', 'w/v','w/w','v/w', '%', ' mM ', ' mm ', ' M ', '1x']:
        #if u in chemical_name: is_chemical_name = False
    if is_chemical_name: is_chemical_name = bool(re.search('[a-zA-Z]', chemical_name))
    return is_concentration, is_unit, is_chemical_name # judge chemical_name

def get_buffer_function (buffer, entry_dict): # get the function of buffers
    if 'buffers' not in entry_dict or 'functions' not in entry_dict: return "" # in case of imcompleted record
    if entry_dict['buffers'][buffer] == 'inactive': return ""  
    if buffer in entry_dict['functions']: buffer_function = entry_dict['functions'][buffer] # same name found
    else: # eleminate the effect of "pH"
        f_buffer = buffer[:buffer.rfind('(')].strip() if buffer.rfind('(') != -1 else buffer
        buffer_function = ""
        if f_buffer in entry_dict['functions']: buffer_function = entry_dict['functions'][f_buffer]
        else:
            for key in entry_dict['functions']:
                f_key = key[:key.rfind('(')].strip() if key.rfind('(') != -1 else key
                if f_buffer.lower() == f_key.lower():
                    buffer_function = entry_dict['functions'][key]
                    break
    buffer_function = buffer.lower() + " " + str(buffer_function).lower()
    return buffer_function
def get_buffer_functionAndExperiment(buffer, entry_dict):
    function = get_buffer_function (buffer, entry_dict)
    experiments = re.findall(r'<(.*?)>', function)
    return function , experiments


def get_buffer_ph (buffer, content):
    pbs_list = ["PBS", "Phosphate-buffered saline", "phosphate buﬀered saline", 'phosphated saline', 'phosphate-buffered-saline', 'NaCl-phosphate-buffered saline', 'phosphate-based saline', 'phosphate buffer saline' "D-PBS", "DPBS", "Dulbecco's Phosphate Buffered Saline", "DPBS buffer", 'phosphate-buffered standard saline']
    # refine the format of the buffer first
    negative_words = ['around', 'approximately', 'approx.']
    for w in negative_words:
        buffer = buffer.replace(w, "~")
    mappings = re.findall("(pH\s*\d\.*\d*)", buffer) # most common format
    if mappings != []: return float(re.search("\d\.*\d*", mappings[0]).group(0))
    mappings = re.findall("(pH\s*[~|=|-|\*]\s*\d\.*\d*)", buffer) # most common format
    if mappings != []: return float(re.search("\d\.*\d*", mappings[0]).group(0))
    mappings = re.findall("(pH-\d\.*\d*)", buffer) # most common format
    if mappings != []: return float(re.search("\d\.*\d*", mappings[0]).group(0))
    # finding default pH buffer
    for item in buffer_component_convertor (content):
        for mapping_name in pbs_list:
            c_name = item[-1]
            for split_name in split_chemical(c_name):
                if word_similarity(split_name.lower(), mapping_name.lower()) >= 0.85:
                    return 7.4
    
    mappings = re.findall("(pH\s*[\?|unknown|Unknown])", buffer) # find if the pH is unknown
    if mappings != []: return 'unknown'
    mappings = re.findall("([\?|unknown|Unknown]\s*pH)", buffer) # find if the pH is unknown
    if mappings != []: return 'unknown'
    if '(' not in buffer: return 'unknown'
    elif re.findall("\(.*pH.*\)", buffer) == []: return 'unknown' # in case of pH not in ()
    return 'error'
def function_select_by_keyword (postive_keyword, negative_keyword, entry):
    if 'buffers' not in entry: return [], [], []
    select_buffer, unselect_buffer, miss_buffer = [], [], []
    for buffer in entry['buffers']:
        is_found = False
        buffer_function = get_buffer_function(buffer, entry)
        if buffer_function == "": continue
        is_negative = False
        for n_key in negative_keyword:
            if n_key in buffer_function: 
                unselect_buffer.append(buffer)
                is_negative = True
        if is_negative == False:                
            for p_key in postive_keyword:
                if p_key in buffer_function: 
                    select_buffer.append(buffer)
                    break
            else: miss_buffer.append(buffer_function)
    return select_buffer, unselect_buffer ,miss_buffer

chemical_mapping = {
  "1-thioglycerol": ["1-thioglycerol", "alpha thioglycerol", "3-mercapto-1,2-propanediol", "monothioglycerol", "thyoglycerol"],
  "α-Cyclodextrin": ["α-Cyclodextrin", "Alpha-Cyclodextrin"],
  "Anzergent": ["Anzergent"],
  "Asolectin": ["Asolectin"],
  "aprotinin": ["aprotinin", "aproti-nin"],
  "ATP": ["ATP", "dATP"],
  "ADP": ["ADP"],
  "ACN buffer": ["acetonitrile", "ACN", "MeCN"],
  "acetic acid": ["acetic acid", "ethanoic acid", "AcOH", "HOAc"],
  "acetyl-CoA": ["acetyl-CoA", "acetyl coenzyme A"],
  "AEBSF": ["AEBSF", "4-(2-aminoethyl) benzenesulfonyl fluoride hydrochloride", "4-(2-aminoethyl) benzenesulfonyl fluoride", 'aminoethylbenzenesulfonyl fluoride', '4-(2-aminoethyl)benzenesulfonyl', 'ABSF'],
  "ANS": ["ANS", "8-Anilino-1-naphthalenesulfonic acid"],
  "AMPSO": ["AMPSO", "AMPSO buffer", "((1,1-Dimethyl-2-hydroxyethyl)amino)-2-hydroxypropanesulfonic acid sodium salt"],
  "ammonium acetate": ["ammonium acetate", "NH4OAc", 'NH4Ac', 'NH OAc'],
  "ammonium bicarbonate": ["ammonium bicarbonate", "NH4(HCO3)", "(NH4)HCO3", "NH4HCO3", "(NH4)HC03", "NH HCOs"],
  "ammonium hydroxide": ["ammonium hydroxide", "NH4OH"],
  "ammonium formate": ["ammonium formate", "NH4HCO2"],
  "ammonium phosphate": ["ammonium phosphate", "(NH4)3PO4"],
  "ammonium sulfate": ["ammonium sulfate", "(NH4)2SO4", "ammonium sulphate", "Ammonium sulphate", "saturated ammonium sulfate", "(NH4).SO4", "(NH4)2SOx", "(NHs)2SOx", "(NH4)2SOxz", "(NH4)2SO", "(NHz)2SO4", "(NH4) SO4", "(15NH4)2SO4"],
  "ammonium chloride": ["ammonium chloride", "NH4Cl", "nh4cl", "15NH4Cl", 'NHCl', 'NH4C1', 'NH Cl', 'NH4 Cl', 'NH4gCl'],
  "aminocaproic acid": ["aminocaproic acid", "EACA"],
  "arginine": ["arginine", "arginine-HCl", 'L-Arginine', 'l-arginine'],
  "β-mercaptoethanol": ["β-mercaptoethanol", "β- mercaptoethanol", "2-Mercaptoethanol", "2-mercaptoethanol", "beta-mercaptoethanol", "β-ME", "B-ME", 'β -ME', "β-Me","2-ME", "2ME", "BMe", "βME", "mercaptoethanol", 'b-mercaptothehanol', "ß-ME", "f-ME", "£-ME", "8-ME", "2-βME", '2-mercaptoethernal', 'B-mercap- toethanol', 'B-mecarptoethanol', 'f-mercaptoe- thanol', 'f-mercap- toethanol', 'b-mercaptoe- thanol', 'f-mercaptoethonal', 'f-mercaptoetha- nol', 'f-mercaptanoethanol', 'b-mer- captoethanol', '£-mercaptoe- thanol', 'f-mercaptoeth- anol', '£-mercaptoetha- nol', 'b -ME', 'B- Me', 'b- ME', 'b-mercapto- ethanol', 'fB-mercapto- ethanol', 'B-mercaptoeth- anol', '-mercaptoet- hanol', '‐mercapto‐ ethanol', 'b -mercap- toethanol', 'beta-ME'],
  "Benzamidine": ["benzamidine", "benzamidine", "benzamidine", "benzamidine", "benzamidine", "benzamidine hcl", 'ben- zamidine', 'benzami- dine'],
  "bestatin": ["bestatin", "Bestatin"],
  "B-PER": ["B-PER", "B-PER Reagent", "B-PER detergent", 'B-PER®', 'Pierce BPER lysis buffer', 'BPER', 'B-PER™', 'B-PER®', 'Bacterial Protein Extraction Reagent'],
  "Bugbuster protein extraction reagent": ['Bugbuster protein extraction reagent', 'BugBuster™', 'BugBusterVR Protein Extraction Reagent', 'BugBuster®', 'BugBuster 10x Protein', 'BugBuster', 'Bug- Buster'],
  "BBS buffer": ["BBS", "Borate buffered saline", "Sodium borate", "Borate Buffer", 'borate buﬀer'],
  "BES buffer": ["BES", "N,N-Bis(2-hydroxyethyl)-2-aminoethanesulfonic Acid", "N,N-Bis(2-hydroxyethyl)taurine", "C6H15NO5S"],
  "bis-tris": ["bis-tris propane", "bis-tris", 'bis-tris-propane','tris-bis-trispropane', 'BisTris–HCl', 'Bis-Tris-HCl', 'HCl/bisTris', "bis[2-hydroxyethyl]amino-tris [hydroxymethyl]methane", "BTP- HCl", "Tris/Bis-Tris", "1,3-Bis[tris(hydroxymethyl)methylamino]propane", 'BisTris- HCl', 'Bis-Tris-propane-HCl','bistrispro-pane', 'bisH-SF', 'Bis(2-hydroxyethyl)amino-tris(hydroxymethyl)methane sulfonate', "BTP"],
  "Biotin": ["Biotin", "D-biotin"],
  "BSA": ["BSA", "Bovine serum albumin", 'bovine serum albumin(BSA)'],
  "Barium Chloride": ["Barium Chloride", "BaCl2"],
  "Barium Iodide": ["Barium Iodide"],
  "Brij": ["Brij 56", 'Brij35', 'Brij', 'Brij58', 'Brij56', 'Brij-'],
  "Benzonase": ["benzonase", "benzonase", "benzonase", "benzonase", "benzonase", 'benzo- nase', 'ben- zonase', 'benzonase nuclease'],
  "boric acid": ["boric acid", "orthoboric acid", "B(OH)3", "hydrogen orthoborate", "trihydroxidoboron", "boracic acid"],
  "Bicine buffer": ["Bicine", "bis(2-hydroxyethyl)amine", "C6H13NO4", "di(hydroxyethyl)glycine", "N,N-bis(2-hydroxyethyl)glycine", "Tris/Bicine", "NaBicine", "Bicine-HCl", 'bicine-NaOH', 'Bis-(2-hydroxy-ethyl)-amino- Tris(hydroxylmethyl)-methan'],
  "CaCl2": ["CaCl2", "calcium chloride", 'CaClz', 'CaClp', 'CaCly', 'CaC12', 'CaCI2', 'CaCl', 'CaCl₂'],
  "calcium acetate": ["calcium acetate", "Ca(Ac)2", "CaOAc", "Ca-Ac", "CaOAc2", "Ca–Ac", 'Ca[OAc]p', 'Ca(OAc)', "calcium acetate", "Ca(CH3COO)2", "Ca(CH3COO)s"],
  "Carbonate-Bicarbonate": ["Carbonate-Bicarbonate", "Carbonate buffer", "Sodium bicarbonate", "Sodium carbonate", "Na2CO3", "NaHCO3", 'NaHCOs', 'NaHCO', 'NaCO3', 'Na CO3'],
  "CAPS buffer": ["CAPS", "N-cyclohexyl-3-aminopropanesulfonic acid", "C9H19NO3S", "CAPS-NaOH", "CAPS-HCl", 'N-cyclohexyl-3-aminopropanesulphonate'],
  "carbamoyl phosphate": ["carbamoyl phosphate", "carbamoyl-P", "monocarbamoyl phosphate"],
  "CHES": ["CHES", "2-(N-Cyclohexylamino)ethanesulfonic acid", "2-(N-Cyclohexylamino) ethanesulfonic acid", "CHES-HCI", "CHES/NaOH"],
  "CHS": ["CHS", "cholesteryl hemisuccinate"],
  "CHAPS": ["CHAPS", "3-[(3-cholamidopropyl)dimethylammonio]propane-1-sulfonate", '3-[(3- cholamidopropyl) dimethylammonio]-1-propanesulfonate', '3-[(3-cholamidopropyl) dimethylammonio]-1-propanesulfonate', '3-[(3-cholamidopropyl) dimethylammonio]propanesulfonic acid', '3-[(3-cholamidopropyl)dimethylammonio]-1-propanesulfon-ate', '3-[(3-chol- amidopropyl)dimethylammonio]-1-propanesulfonate'],
  "CHAPSO": ['CHAPSO', '3-[(3-Cholamidopropyl)dimethylammonio]-2-hydroxy-1-propanesulfonate'],
  "citric acid": ["citric acid"],
  "CoCl2": ["CoCl2", "cobalt(II) chloride"],
  "CsCl": ["CsCl", "caesium chloride", "cesium chloride"],
  "Cs2CO3": ["Cs2CO3", "cesium carbonate", "caesium carbonate"], 
  "CTAB": ["CTAB", "Cationic detergent cetyltrimethylammonium bromide"],
  "CuSO4": ["CuSO4", "Copper(II) sulfate"],
  "choline chloride": ["choline chloride"],
  "D2O": ["D2O"],
  "DIPEA": ["DIPEA", "Diisopropylethylamine"],
  "DCM": ["DCM", "dichloromethane", "methylene chloride", "methylene bichloride", "CH2Cl2"],
  "DMF": ["DMF", "dimethylformamide"],
  "DDM": ["DDM", "n-dodecyl-b-D-maltoside", "β-DDM", "b-DDM", "n-dodecyl-β-d-maltopyranoside", "n-decyl--D- maltopyranoside", "n-dodecyl maltoside", "n-dodecyl-beta-D-maltopyranoside", "n-β-DDM", "dodecylmaltopyranoside", "dodecyl-‐maltoside", 'α-DDM', 'B-DM', 'B-DTM', 'a-DDM', 'β -DDM', 'decyl-B-p-maltoside', 'n-nonyl-b-D-maltoside', 'Decyl β-D-maltopyranoside', 'n-nonyl-B-p-maltopyranoside'], 
  "D-acetate": ["D-acetate"],
  "D-desthiobiotin": ["D-desthiobiotin", "desthiobiotin", "5-Methyl-2-oxo-4-imidazolidinehexanoic acid"],
  "Digitonin": ["Digitonin"],
  "Dimethylethylammoniumpropane sulfonate": ["Dimethylethylammoniumpropane sulfonate", "NDSB 195"],
  "3-(1-Pyridino)-1-propane sulfonate": ["3-(1-Pyridino)-1-propane sulfonate", "NDSB 201"],
  "DNAse I": ["DNAse I", "DNase I", "DNAse", "DNase-1", 'DNasel', 'DNAase', 'DNases', 'DNaseA'],
  "DMSO": ["DMSO", "Dimethyl sulfoxide", 'dimethylsulphoxide', 'dimethylsulfide', 'dimethyl-sulphoxide'],
  "DHPC": ["DHPC", "1,2-diheptanoyl-sn-glycero-3-phosphocholine"],
  "DMPC": ["DMPC", "1,2-dimyristoyl-sn-glycero-3-phosphocholine"],
  "DOPG": ["DOPG", "1,2-dioleoyl-sn-glycero-3-phosphoglycerol"],
  "DOPC": ["DOPC", "1,2-Dioleoyl-sn-glycero-3-phosphocholine"],
  "DPPC": ["DPPC", "1,2-dipalmitoyl-sn-glycero-3-phosphocholine", "1 2-dimyristoyl-sn-glycero-3-phosphocholine"],
  "DMNG": ["DMNG", "Decyl maltose neopentyl glycol"],
  "D-PBS": ["D-PBS", "DPBS", "Dulbecco's Phosphate Buffered Saline", "DPBS buffer", 'phosphate-buffered standard saline'],
  "DPC": ["DPC", "dodecylphosphorylcholine"],
  "dioxane": ["dioxane"],
  "DTT": ["DTT", "dithiothreitol", "DTE", "d-DTT", "-DTT", "dithio-erythritol", "OTT", "dio-DTT", "1 4-DTT", 'DL-dithiothreitol', 'DD-dithiothreitol'],
  "E-64": ["E-64", "E-64 Protease Inhibitor", "E−64", "E 64", "E64"],
  "EDTA": ["EDTA", "Ethylenediaminetetraacetic acid", "Na-EDTA", "Na2EDTA", "Ethylenedinitrilotetraacetic acid", "EDTA-Na", "EDTA/NaOH", 'ethylenediaminetetraacetate', 'ethylenediaminetetraacetic'],
  "EGTA": ["EGTA", "egtazic acid", "EGTA-NaOH"],
  "ethylene glycol": ["ethylene glycol", "EG"],
  "ethyl acetate": ["ethyl acetate", "EtOAc", "ETAC",  "EA", "AcOEt"],
  "FAD": ["FAD", "flavin adenine dinucleotide"],
  "FBS": ["FBS", "fetal bovine serum"],
  "Formic acid": ["Formic acid", "formic acid", "methanoic acid"],
  "FOM": ["FOM", "fluorinated octyl maltoside"],
  "FFC-8": ["FFC-8", "FFC8", "fluorinated Fos-Choline-8", "Fos-Choline-8, Fluorinated", "FLUORO-FOS CHOLINE 8"],
  "formamide": ["formamide"],
  "GDN": ["GDN101", "GDN", "glyco-diosgenin", "GDN101 (Anatrace)"],
  "glucose": ["glucose"],
  "glutamate": ["glutamate", "glutamic acid"],
  "glycerol": ["Glycerol", "glycerol", "Glycerin", "13C-glycerol", "gylcerol", 'glyc- erol', 'glycerol-d', 'glycer- ol', 'glyercol'],
  "glycine-HCl buffer": ["glycine-HCl", 'glycine•HCl', 'glycine HCl', "glycine-hydrochloride", "glycine", "Glycine-NaOH", "Glycine"],
  "Glycine betaine": ["Glycine betaine", "betaine"],
  "guanidine HCl": ["guanidine HCl", "guanidine hydrochloride", "Gua-HCl", "guanidine-HCl", "GdHCl", "Gdn-HCl", "GuHCl", "Gn HCl", "Gu- HCl", "guanidine", "guanidinium chloride", "guanidium chloride", "GnCl", "GdmCl", "GdnHCl", 'GdnCl', 'GdmHCl', 'Guanidinium HCl', 'guanidinium-HCl'],
  "GTP": ["GTP"],
  "GDP": ["GDP"],
  "GDN": ["GDN", "glyco-diosgenin", "Glyco-dendrimer"],
  "H2O": ["H2O", 'water'],
  "HCl": ["HCl"],
  "HBS buffer": ['HBS', 'HEPES-Buffered Saline', 'Hepes-buffered saline'],
  "HEPPS": ["HEPPS", "EPPS", "n-2-hydroxyethyl- piperazine-n’-2-ethanesulfonic acid", '2-[4-(2-hydroxyethyl)piperazine-1-yl] ethanesulfonic acid'],
  "HEPES": ["HEPES", "HEPES/NaOH", "Hepes", "HEPES buffer", 'NaHEPES', 'Na- HEPES', 'Na+–Hepes', 'KOH-HEPES', "hepes-koh", "n-(2-hydroxyethyl)piperazine n0-(2-ethanesulphonic acid)", "n-(2-hydroxyethyl)piperazine-n’-(2-ethanesulfonic acid) sodium salt (na-hepes)", "HEPES-Na", "HEPES-Na+", "HEPES/K+", "K-HEPES", "Na -HEPES", "Hepes-K*", "NaOH/Hepes", "4-(2-hydroxyethyl)-1- piperazineethanesulfonic acid", "HEPES-HCl", "HEPES-Cl", "(HEPES)-N", "NaHEPES-NaOH", "HEPES–KCl", "K*tHEPES", "HEPES-potassium", "Tris-Hepes", 'HEPES-NaCl', 'HEPES-—NaOH', 'HEPES–', 'HEPES—', 'Hepes/', 'Hepes-', 'HEPES·', 'Hepes-', 'HEPES-— KOH'],
  "Histidine": ["Histidine", 'L-histidine'],
  "HTG": ["HTG", "n-heptyl-β-D-thioglucopyranoside"],
  "imidazole": ["imidazole", "Imidazole", "imidazole/HCl", "Imidazole-HCl"],
  "iodoacetamide": ["iodoacetamide", "IAA", "2-Iodoacetamide"],
  "IGEPAL CA-630": ["IGEPAL CA-630", "CA-630", "IGEPAL-CA630", "Igepal-630", "IGEPAL", 'Igpal', 'CA630', 'IGAPAL'],
  "KCl": ["KCl", "potassium chloride", 'KCI', "KC1"],
  "L-Trp": ["L-Trp"],
  "Li2SO4": ["Li2SO4"],
  "LMNG":["LMNG", "Lauryl Maltose Neopentyl Glycol", "L-MNG", "2,2-didecylpropane-1,3-bis-β-D-maltopyranoside"],
  "LDAO":["LDAO", "N,N-dimethyl-1-dodecanamine, N-oxide", "Lauramine Oxide", "Lauryldimethylamine Oxide", "LDAD", "N N-dim-ethyldodecylamine N-oxide", 'dimethyldodecylamine-N-oxide'],
  "lysozyme": ["lysozyme", 'rlysozyme™', 'lyso- zyme'],
  "leupeptin": ["leupeptin", 'leu- peptin','leupep- tin', 'leupeptide' ],
  "Lauryl Sulfobetaine": ["Lauryl Sulfobetaine", "LDS"],
  "maltose": ["maltose"],
  "magnesium sulfate": ["magnesium sulfate", "MgSO4", 'MgSO 4', 'MgSO', 'MgSOq', 'MgsO', 'MgS04', 'MgSO,.7H2O', 'MgSOz'],
  "Magnesium Acetate": ["Magnesium Acetate", "Mg(Ac)s", "Mg(OAc)2", "MgOAc", "Mg-OAc", "MgOAc2", "Mg–OAc", 'Mg[OAc]p', 'Mg(OAc)', "Mg2+-acetate", "Mg acetate", "magnesium acetate", "Mg(CH3COO)2", "Mg(CH3COO)s"],
  "Mannitol": ["Mannitol", 'D-mannitol'],
  "Maleate buffer":["Maleate", "maleic acid", "potassium maleate"],
  "M-PER": ["M-PER", "Mammalian Protein Extraction Reagent", 'MPER', 'mammalian protein extraction (MPER) reagent'],
  "MOPS":["MOPS", "3-morpholinopropane-1-sulfonic acid", "tris/mops", "mops-hcl", "mops–koh", "mops–naoh", "mops-naoh", "mops-koh", "mops-hcl", "KMOPS", "MOPS-Tris", "MOPS-Na", "MOPS/NH", "NaMops", 'K-Mops', 'K–Mops', 'K-MOPS', 'MOPS:'],
  "MOPSO": ["3-(N-morpholino)-2- hydroxypropanesulfonic acid–HCl", "MOPSO Sodium", "MOPSO"],
  "MES buffer": ["MES/NaOH", "MES", 'MES– NaOH', "sodium MES", "2-(N-morpholino)-ethanesulfonic acid", "mes–sodium", "Na-mes", "mes–hcl", "4-morpholinepropanesulfonic acid–KOH", "MES/KOH", "MES-KOH", "4-morpholineethanesulphonic acid", "KMES", "MES/Tris", "MES·OH", "MesBisTris", "Tris-MES", "sodium 2-mercaptoethanesulfonate", "MESNa", "MES hydrate", "2-(4-morpholino)ethanesulfonic acid", "2-(N-morpholino)ethanesulfonic acid", "2-(4-morpholino)ethanesulfonic acid", "2-morpholinoethanesulfonic acid", "Mes-K", 'morpholino-ethane-sulphonic acid', '4-morpholineethanesulfonic acid–NaOH', 'MES–Na',  'Mes-Na', 'MES-Na', 'Mes-Bis-Tris', 'NaMES'],
  "MEA": ["MEA", "ETA", "Ethanolamine", "2-aminoethanol", "monoethanolamine", "tri-ethanolamine"],
  "MNG": ["MNG", "Maltose-neopentyl glycol", "MNG-3", "MNGs"],
  "MPD": ["MPD", "2-methyl-2,4-pentanediol"],
  "MTG": ["MTG", "malonate-derived tetraglucoside"],
  "MgCl2": ["MgCl2", "MgCl", "magnesium chloride", "Magnesium Chloride hexahydrate", "MgC1", "MgCh", 'MgC12', 'MgChL', 'MgCl.', 'MgCls', 'MgClz', 'MgClz2', 'MgCl₂'],
  "MnCl2": ["MnCl2", 'MnCl', 'MnClz', 'MnCly', 'MnCI2'],
  "MnSO4": ["MnSO4", "Manganese(II) sulfate"],
  "NaF": ["NaF", "Sodium fluoride"],
  "NADH": ["NADH"],
  "NADPH": ["NADPH"],
  "NADP+:": ["NADP+"],
  "Na2SO3": ["Na2SO3", "sodium sulfite", "sodium sulphite", 'Na2SOq'],
  "NaCl": ["NaCl", "sodium chloride", "NaCL", "nac1", "NaCI", "NaCl/Tris"],
  "NAD+": ["NAD+", "NADP, 'NADP+'"],
  "NaN3": ["NaN3", "sodium azide", "NaN", "NaNs", 'Na N3', 'NaNs3', 'NaNsz' , 'azide'],
  "NE-PER™ Nuclear": ["NE-PER™ Nuclear", "NE-PER Nuclear and Cytoplasmic Extraction Reagents,"],
  "NiSO4": ["NiSO4", "nickel sulfate", 'NiSO'],
  "NiCl2": ["NiCl2", "nickel(II) chloride", "nickel chloride"],
  "NP40": ["NP40", 'NP-40', 'Nonidet P-40', "NP-40-S", "octyl-phenoxypolyethoxyethanol", "NP4O", "NonIdet-P40",'NP-40/Igepal', 'NP 40', 'NP‐40', 'NP- 40', 'N-P40', 'Nonident P40', 'Nondiet P-40', 'Nonident P 40'],
  "NP50": ["NP50", 'NP-50', 'Nonidet P-50', "NP5O"],
  "oxidized glutathione": ["oxidized glutathione", "oxidised (GSSG) glutathione", "GSSG"],
  "OGNG": ["OGNG", "Octyl glucose neopentyl glycol"],
  "OG": ["n-octyl--D-thioglucopyranoside", "OG", "octylthioglucoside", 
  "n-octyl-β-D-glucopyranoside", "β-OG", "B-OG", "BOG", "β-octylglucoside", "octyl B-glucoside", "B-n-octyl-p-glucoside", "8-OG", "n-octyl-b-octylglucoside", "n-octyl-β-D-glucoside", "octyl glucoside", "OGOGP", "f-OG", "n-nonyl--b-glucopyrano-side", "octyl glucopyranoside", "n-nonyl B-p-glucopyranoside", 'b -OG', 'octyl B-p-glucopyranoside', 'β-D-octyl-glucoside'],
  "n-Decyl-β-D-maltoside": ["n-Decyl-β-D-maltoside", "decyl maltoside", 'B-decylmaltoside', "DM"],
  "n-Octyl β-D-maltoside": ["n-Octyl β-D-maltoside", "n-octyl-b-maltoside"],
  "PAM": ["PAM", "Polyacrylamide", "pAAM"],
  "PBS": ["PBS", "Phosphate-buffered saline", "phosphate buﬀered saline", 'phosphated saline', 'phosphate-buffered-saline', 'NaCl-phosphate-buffered saline', 'phosphate-based saline', 'phosphate buffer saline'],
  "PEI": ["PEI", "Polyethylenimine"],
  "PEP": ["PEP", "phosphoenolpyruvate", "2-phosphoenolpyruvate"],
  "phosphatase": ["phosphatase", 'protein phosphatase', 'alkaline phosphatase', 'phosphatase tablet'],
  "phosphatase inhibitors": ["phosphatase inhibitors", "PhosSTOP", "phosphatase-inhibitor cocktails", "pefabloc", "pefablock", "pefabloc protector solution", "pefablocsc", "Phosphatase Cocktail Inhibitor", "PhosphoSTOP", "phosphatase and protease inhibitors", "phosphatase/protease inhibitor cocktail", 'PhosSTOPTM', 'phosphatase (Pierce) inhibitors'],
  "Pipes buffer": ["Pipes buffer", "Pipes", "Na-PIPES", "PIPES-NaOH", 'PIPES-KOH', 'Pipes-KOH'],
  "pepstatin": ["pepstatinvin", "pepstatinvin A", "pepstatin", "pepstatin A", "pepstatine", 'pep- statin'],
  "POPG": ["POPG", "1-Palmitoyl-2-oleoyl-sn-glycero-3-phosphoglycerol"],
  "POPC": ["POPC", "1-palmitoyl-2-oleoyl-sn-glycero-3-phosphocholine"],
  "poly-ethyleneimine": ["poly-ethyleneimine", "PEI"],
  "potassium cyanide": ["potassium cyanide", 'KCN'],
  "potassium nitrate": ["potassium nitrate", "KNO3"],
  "potassium cacodylate": ["potassium cacodylate"],
  "potassium acetate": ["potassium acetate", "KAcetate", "KAc", "KOAc", 'K(OAc)'],
  "potassium carbonate": ["potassium carbonate", "K2CO3"],
  "potassium glutamate": ["potassium glutamate", "KGlu"],
  "potassium hydroxide": ["Potassium hydroxide", "KOH"],
  "potassium thiocyanate": ["potassium thiocyanate", "KSCN"],
  "potassium phosphate": ["KH2PO4", "potassium phosphate", "sodium/potassium phosphate", "potassium phosphate monobasic", "potassium dihydrogen orthophosphate", "K2HPO4", "KxHyPO4", "KPi", "KPi", "KP_i", "KP", "KPO4", "KH2PO3-KOH", "KH2PO4–K2HPO4", "KPO", "KH>POg", "KPB", "K HPO", "KH PO /K HPO", "KP04", "K2HPO4/KH2PO4", "KPOs", "KH P04", 'KH HPO', 'K PO', 'K HPOg', 'KHPO4', 'K2PO4', 'KzHPO4', 'KH PO4', 'KD2PO4', 'KH>PO4', 'KH>PO', 'K3PO4', 'K>PO4', 'K phosphate', 'K_ phosphate', 'K+ phosphate', 'K-phosphate', 'monopotassium phosphate', 'KH2POu', 'KH2PO2', 'KH2POx'],
  "Protease Inhibitor Cocktail": ["Protease Inhibitor Cocktail", "protease inhibitor cocktail", "protease inhibitors cocktail","protease inhibitor cocktail for histidine-tagged proteins", "EDTA-free protease inhibitor cocktail", "cOmplete-Protease Inhibitor Cocktail Tablets","cOmplete protease inhibitor", "cOmplete EDTA-free protease inhibitor cocktail", "EDTA-free protease inhibitor", "SIGMAFAST complete protease inhibitor cocktail", "Complete inhibitor cocktail", 'EDTA-free cOmplete protease inhibitor tablets', "complete ultra mini edta-free tablet", "Complete ULTRA Roche", "EDTA-free complete cocktail", "PIC-E tablet", "PIC", "Roche Complete tablets", "Roche protease inhibitor", "SIGMAFAST protease inhibitor", "SigmaFast EDTA-free inhibitor tablets", "cOmplete", "cocktail protease inhibitor", "protease inhibitor tablet", "cocktail and protease", "protease EDTA-free inhibitor", "EDTA-free inhibitor tablets", "protease-inhibitor mix HP Plus", "Protease Cocktail", "EDTA-free protease tablet", "EDTA-free protease mixture tablet", 'protease inhibitor (EDTA-free Sigma-Aldrich)', 'CompleteTM mini protease inhibitor', 'halt protease inhibitor single-use cocktail', 'Halt Protease Inhibitor', 'Sigma P2714 protease inhibitors', 'Halt Protease Inhibitor Single-Use Cocktail EDTA-free', '1× protease inhibitor mix', 'cocktail of EDTA- free anti-proteases','EDTA- free anti-proteases (Roche)', 'EDTA- free anti-proteases (Roche)', 'EDTA-free anti-protease tablets', 'ethylenediaminetetraacetic-acid-free protease inhibitors', 'antiprotease cocktail', 'Roche inhibitor tablet', 'Pierce protease inhibitor', 'single protease inhibitor mixture tablet', 'complete-EDTA free protease inhibitor', 'Pierce Protease Inhibitor', 'Sigma protease inhibitors', 'cOmpleteTM ULTRA protease inhibitors', '1XComplete EDTA-Free tables', 'protease inhibitor (EDTA-free CompleteTM; Roche)','anti-proteases (Roche CompleteTM EDTA-free)','protease inhibitors (CompleteTM tablets; Roche)', 'cOmplete–EDTA protease inhibitors', 'cocktail and protease (Roche)', 'cocktail of proteinase inhibitors', 'Protease Inhibitor Set V', 'Roche Inhibitor Cocktail tablet', 'Pierce Protease Inhibitor Mini Tablet', 'Mini-Protease Inhibitor tablets', 'protease inhibitor (PI) cocktail', 'protease inhibitor mix HP', 'protease inhibitor (Roche)', 'protease inhibitor mixture'],
  "proline": ["proline", "Proline"],
  "PMSF": ["PMSF", "phenylmethylsulfonyl fluoride", "PSMF", "PMSE", "phenylmethane sulphonylfluoride", "phenylmethylsulfonyl", "pAPMSF", 'PMSFP', 'APMSF', 'p-amino-phenylmethanesulfonyl fluoride hydrochloride', 'phenylmethanesulfonylﬂuoride', 'phenylmethanesulfo- nylfluoride', 'phenyl-methy! sulphonyl fluoride', 'phenylmethanesul- fonyl ﬂuoride', 'phenyl-methanesulfonyl ﬂuoride', 'phenylmethanesulfo- nyl fluoride', 'phe- nylmethanesulfonyl fluoride', 'phenyl- methanesulfonyl fluoride'],
  "pyruvate": ["pyruvate", "indole-3-pyruvate"],
  "reduced glutathione": ["reduced glutathione", "GSH", "glutathione"],
  "RIPA buffer": ["RIPA buffer", "RIPA", "1x-RIPA"],
  "RNase": ["RNase", "RNase A", 'RNaseI', 'RNaseH', 'RNAase'],
  "RNase inhibitor": ["RNase inhibitor","RNAsin ribonuclease inhibitor", "RNaseOUT™ Recombinant Ribonuclease Inhibitor", "RNasin® Ribonuclease Inhibitor", "Ribonuclease inhibitor"],
  "SDS": ["SDS", "sodium dodecyl sulfate", "sodium lauryl sulfate"],
  "sodium acetate": ["sodium acetate", "NaAC", "NaOAC", "acetate buffer", "AcONa/AcOH", "AcONa", "CH3COOH/NaOH", "acetate buffer", "CH3COONa", 'Na-acetate', 'Na-acetate buffer', 'sodium acetate-d3'],
  "sodium ascorbate": ["sodium ascorbate"],
  "sodium borohydride": ["sodium borohydride", "sodium tetrahydridoborate", "sodium tetrahydroborate", "NaBH4"],
  "sodium bromide": ["sodium bromide", "NaBr", "Na-bromide"],
  "sodium citrate": ["sodium citrate", "Tris-sodium citrate", "Na-citrate", "Na citrate", 'Na+- citrate'],
  "sodium cholate": ["sodium cholate", 'cholate', "Na-cholate", "sodium cholate hydrate"],
  "sodium cacodylate": ["sodium cacodylate", "TrihydrateSodium", "cacodylate", "sodium cacodylate-AcOH", "Na-cacodylate", "Na cacodylate–HCl", "cacodylate-HCl", "Sodium cacodylate trihydrate"],
  "sodium iodide": ["sodium iodide"],
  "sodium malonate": ["sodium malonate"],
  "sodium hydroxide": ["NaOH", "sodium hydroxide"],
  "sodium hydride": ["sodium hydride", "NaH"],
  "sodium nitrate": ["sodium nitrate", "NaNO3"],
  "sodium phosphate": ["sodium phosphate", "sodium/potassium phosphate", "Na-phosphate", "Na phosphate", "phosphate buffer", "Na3PO4", 'sodium phosphate buﬀer', "na2hpo4/nah2po4", "nah2po4/na2hpo4", "na2pho4", "nah2po4·h2o", "Na2HPO4-HCl", "Na2HPO4/NaOH", "NaPi", "NaPOx", 'NaH PO /Na HPO', 'NaHPO -NaH2PO', 'Na HPO -NaH PO', 'NaH PO', 'NaH2PO4–NaOH', 'Na>PO', 'NaH PO4/ NaOH', 'sodium inorganic phosphate', 'NayHPO /NaH>PO', 'NazHPOa', 'NaP', 'Na HPO', "Na2HPO4", "sodium phosphate dibasic", "HNa2O4P", "NaH2PO4", "monosodium phosphate", "NaPiPO4", "NagHPO", "NaH>POg", "NaJ:HPO", "NaH12CO3", "Na2HPO4.2H2O", "sodium pyrophosphate*10H2O", "Na+/K+ phosphate", "Na/KPO4", "NaxHxPO4", "sodium dihydrogen phosphate", 'Na;PO', 'Na+-phospate', 'Na*/K*-phosphate', 'Na2HPO4·12H2O', 'NaH2PO4.2H2O', 'Na2HPO4•7H2O', 'Na2HPO4•12H2O', 'NaPO4', 'NaPO4 2-', 'Na-PO4', 'NaPO4', 'Na»PO4', 'Na-PO4', 'NaH»PO', 'NaHzPO',  'NaH PO./NaOH', 'NazHPO./ NaHzPO', 'NaH PQ', 'NaPO3', 'NaPOg', 'NaPOs', 'Na-Pi', 'NaHPO4/NaHPOx', 'NaH>POq/Na2HPO', 'NaH2PO4*2H2O', 'KH2PO4:Na2HPO4', 'Phosphate Na', 'sodium monobasic phosphate', 'mono-sodium dihydrogen phosphate', 'sodium phosphate/Tris' ],
  "sodium β-glycerol phosphate": ["sodium b-glycerol phosphate", "β-Glycerophosphate", "beta-Glycerophosphate", "β-glycerol phosphate", "b-glycerolphosphate", "b-glycerolphosphate", "b-glycerolphosphate", "b-glycerolphosphate", 'β- glycerophosphate', 'b glyc- erol phosphate', 'beta-glycerophosphate', '- glycerophosphate', 'β-glycer- ophosphate', 'Beta-glycerophosphate'],
  "sodium pyrophosphate": ["sodium pyrophosphate", "Na4P2O7"],
  "sodium oxalate": ["sodium oxalate", "disodium oxalate"],
  "sodium orthovanadate": ["sodium orthovanadate", "Na3VO4", "NaVOx", "NaVOz", "sodium vanadate", "NavVO", "Na3;VO", "Na8V0O4", "NasVO.", "Na-orthovanadate", "Na2VO3", "NazVOxz", 'orthovanadate', 'NaVO3', 'Na VO3', 'Na3VO3', 'Na3;VO', 'Na3VO,' , 'Na,VO4', 'Na;VO4', 'Na3VOq',  'Na VO4', 'Na3VOu',  'Na3VOy', 'Na3VOg', 'Na3VOx', 'Na3VOz', 'NagVOz', 'NasVO4', 'Na;VO 4', 'NaVO', 'NaVO,', 'NagVO', 'sodium metavanadate'],
  "Sodium Deoxycholate": ["sodium deoxycholate", "Na cholate", "NaDC", "Na deoxycholate", 'Deoxycholate', 'Sodium deoxycholic acid'],
  "Sodium Dodecyl Sulfate": ["sodium dodecyl sulfate"],
  "sodium dithionite": ["sodium dithionite", "Sodium Hydrosulfite", "Na2S2O4", "NazS204"],
  "sodium tetraborate": ["sodium tetraborate", "Borax", "Na2B4O7"],
  "sorbitol": ["sorbitol"],
  "sucrose": ["sucrose"],
  "Spermidine": ["Spermidine", "Spermine"],
  "Sarcosine": ["Sarcosine", "N-Lauroyl Sarcosine Sodium", 'sodium lauroyl sarcosinate', 'sodium N-lauroyl sarcosinate'],
  "T-PER": ["T-PER", "T-PER Tissue Protein Extraction Reagent", "T-PER™", "T-PER Reagent", "TPER"],
  "TAPS Buffer": ["TAPS", "C7H17NO6S", " 3-((1,3-Dihydroxy-2-(hydroxymethyl)propan-2-yl)amino)propane-1-sulfonic acid, N-Tris(hydroxymethyl)methyl-3-aminopropanesulfonic Acid", "TAPS/KOH", "TAPS—NaOH"],
  "Tartrate buffer": ["Tartrate", "Na-tartrate", "K-tartrate", "Sodium Potassium Tartrate", "sodium tartrate"],
  'tacsimate': ["tacsimate"],
  "TCEP": ["TCEP", "Tris(2-carboxyethyl)phosphine-HCl", "Tris(2-carboxyethyl)phosphine", "Tris(2-carboxyethyl)phosphine hydrochloride", "tcep (tris (2-carboxyethyl) phosphine hydrochloride)", "TCEP-HCl", "TCEPHCl", "TECP", 'TCEP- NaOH', 'TCEPs', 'TCEDP'],
  "TAE buffer": ["TAE", "Tris-acetate", "Tris Acetate-EDTA"],
  "TBE buffer": ["TBE", "Tris—borate", "Tris/Borate/EDTA"],
  "TBS buffer": ["TBS", "Tris-buffered saline", "Tris-buffered saline/TBS"],
  "THF": ["THF", "THF-CH3", "Tetrahydrofuran", "Butylene oxide", "Oxolane", "Tetramethylene oxide"],
  "TEA": ["TEA", "triethanolamine/HCl", "triethanolamine", 'Triethanolamine Hydrochloride', "TEA-HCl", "(HOCH2CH2)3N·HCl", 'triethylamine', 'triethanolamine/NaOH', "Et3N"],
  "TEAB buffer": ["TEAB", "triethylamine carbonate", "triethylammonium bicarbonate"],
  "TEAA buffer": ["TEAA", "Triethylammonium acetate"], 
  "TES buffer": ["TES", "N-[Tris(hydroxymethyl)methyl]-2-aminoethanesulfonic acid sodium salt", "2-[(2-Hydroxy-1,1-bis(hydroxymethyl)ethyl)amino]ethanesulfonic acid", "NaTES"],
  "TFA": ["Trifluoroacetic acid", "TFA", 'triﬂuoroacetic acid', 'aqueous tfa', 'trifluoroacetate', 'TflA'],
  "TFAA": ["TFAA", "trifluoroacetic anhydride"],
  "TFE": ["TFE", "trifluoroethanol", "2,2,2-Trifluoroethanol"],
  "Trehalose": ["Trehalose", "D-(+)-Trehalose"],
  "Thesit": ["thesit", "polyoxyethylene(9)dodecyl ether", "polidocanol", "Thesit"],
  
  "Tris": ["Tris", "Tris/HCl", "Tris-HCl", "TRIS-HCl", "Trizma", "Tris-H*", "TRIS", "d11-Tris–HCl", "Tris–HCl", "TrisHCl", "TRIS.HCl", "Tris−HCl", "tris-Cl", 'tris hci', 'tris-base', "tris(hydroxymethyl)aminomethane", "tris–hydrochloride", "tris(hydroxymethyl)aminomethane (tris)-hcl", "Tris-SO4", "HCl/Tris", "Tris-sulfate", 'Tris-sulphate', "Tris/H SO4", "Tris-NaCl", "Tris-H2SO", "Tris/HOAc", "Tris–OAc", "MES/Tris", "MOPS-Tris", "Tris-HAc", "tris(hydroxymethyl)methylamine", "Tris-KC1", "Tris-HC1",  "Tris-d", "Tris-MES", "NaCl/Tris", "Tris/NaCl", 'Tris— HCl', 'Tris: HCl', 'Tris· HCl', 'Tris–', 'Tris— HC', 'Tris–H2SO4', 'Tris/ H2SO4', 'Trisma', 'd-Tris–HCl', 'trishydroxymethylaminomethane.HCl', 'Tris-hydrochloric acid'],
  "Tris-Phosphate-EDTA Buffer": ["Tris-Phosphate-EDTA Buffer", "Tris-Phospahate", "TPE"],
  "Tris-d11": ["Tris-d11"],
  "Tricine": ["Tris-Tricine", "Tris-Tricine Gel Buffer", "Tricine/NaOH", "Tricine NaOH", "Tricine", "Tricine-NaOH", "Tris/glycine", "Tris-glycine", 'Tricine-KOH'],
  "Triton-X": ["triton-x", "triton"],
  "Triton X-100": ["Triton X-100", "triton X-100", "Triton X100", "TrionX 100", "APX100", "anapoe x-100", "TDM", "X-Triton 100", 'Triton100', 'Trition-X100', 'Tritin-X100', 'Triton-100'],
  "Triton X-114": ["Triton X-114", "Triton X114"],
  "Triton X-305": ["Triton-X305", "Triton X-305", "Triton X305"],
  "Tridecyl β-D-maltoside": ["Tridecyl β-D-maltoside", "n-tridecyl-b-maltoside", "tridecyl beta-D-maltopyranoside"],
  "Trimethylamine N-oxide": ["Trimethylamine N-oxide", "TMAO"],
  "Tween-20": ["Tween-20", "Tween20", "PBS-Tween 20", "Tween 20", 'T-Tween 20', 'P-20 Polysorbate 20', 'Polysorbate 20', 'polyoxyethylene sorbitan monolaurate', "P20", "Polysorbate 20", "p-20 surfactant", "P-20"],
  "Tween-40": ["Tween-40", "Tween40", "Tween 40"],
  "Tween-80": ["Tween-80", "Tween80", "Tween 80"],
  "ribonuclease A": ["TurboNuclease", "ribonuclease A"],
  "urea": ["urea", "Urea"],
  "xylitol": ["xylitol"],
  "Y-PER": ["Y-PER", "Yeast Protein Extraction Reagent", 'Y-PER™', 'TPER tissue protein extraction reagent'],
  "Zn(acetate)2": ["Zn(acetate)2"],
  "ZnCl2": ["zncl2", "zncl", "zinc chloride", 'ZnClz', 'ZnCly', 'ZnCls'],
  "ZnSO4": ["ZnSO4", "zinc sulfate"],
  "Zwittergent 3-08": ["Zwittergent 3-08", "n-Octyl-N,N-dimethyl-3-ammonio-1-propanesulfonate", 'Zwittergent 3–12'],
  "λ-phosphatase": ["λ-phosphatase", 'lambda phosphatase', 'Lambda Protein Phosphatase'],

  "thrombin": ["thrombin"],
  "TEV protease": ["TEV protease", "Tobacco Etch Virus endopeptidase protease", "Tobacco Etch Virus endopeptidase", "GST-TEV protease", "TEVP", "tobacco etch virus protease"],
  "trypsin": ["trypsin", "Trypsin"],
  "papain": ["papain"],
  "factor Xa": ["factor Xa", "EC 3.4.21.6", "Stuart factor"],
  "enterokinase": ["enterokinase"],
  "SUMO protease": ["SUMO protease", "ULP1"],
  "DAPase": ["DAPase"],
  "PreScission protease": ["PreScission protease", "3C protease", "rhinovirus 3C protease", "HRV 3C protease"],
  "glutamyl endopeptidase": ["Glutamyl endopeptidase", "GluV8"],
  "Endoglycosidase H": ["Endoglycosidase H", "Endo-H"],
  "IdeS": ["IdeS"],
  "stromelysin-1": ["stromelysin-1", "matrix metalloproteinase-3", "MMP-3"],
  "intein": ["intein"],
  "pepsin": ["pepsin"],
  "chymotrypsin": ["chymotrypsin"],
  "pyroglutamate aminopeptidase": ["pyroglutamate aminopeptidase"],
  "DAPase": ["DAPase", "dapase", "TAGZyme"],
  "catalase": ["catalase"],
  "proteinase K": ["proteinase K", "protease K" , "endopeptidase K", "Tritirachium alkaline proteinase", "Tritirachium album serine proteinase", "Tritirachium album proteinase K"],
  "cellobiose": ["cellobiose"],
  "inorganic pyrophosphatase": ["inorganic pyrophosphatase", "inorganic diphosphatase", "PPase", "pyrophosphatase"],
  "lactate dehydrogenase": ["lactate dehydrogenase", "LDH", "LD"],

    'PEG': ["PEG", "polyethylene glycol"],
    'PEG 3350': ['PEG 3350', 'polyethylene glycol 3350', 'peg 3350', "polyethylene glycol 3,350"],
    'PEG 4000': ['PEG 4000', 'polyethylene glycol 4000', 'peg 4000', "polyethylene glycol 4,000", "polyethylene glycol 4K"],
    'PEG 6000': ['PEG 6000', 'polyethylene glycol 6000', 'peg 6000', "polyethylene glycol 6,000",
                 "polyethylene glycol 6K"],
    'PEG 8000': ['PEG 8000', 'polyethylene glycol 8000', 'peg 8000', "polyethylene glycol 8,000",
                 "polyethylene glycol 8K"],
    'PEG 1000': ['PEG 1000', 'polyethylene glycol 1000', 'peg 1000', "polyethylene glycol 1,000",
                 "polyethylene glycol 1K"],
    'PEG 1500': ['PEG 1500', 'polyethylene glycol 1500', 'peg 1500', "polyethylene glycol 1,500"],
    'PEG 2000': ['PEG 2000', 'polyethylene glycol 2000', 'peg 2000', "polyethylene glycol 2,000",
                 "polyethylene glycol 2K"],
    'PEG 3000': ['PEG 3000', 'polyethylene glycol 3000', 'peg 3000', "polyethylene glycol 3,000",
                 "polyethylene glycol 3K"],
    'PEG 5000 MME': ['PEG 5000 MME', 'methoxy polyethylene glycol 5000', 'peg 5000 mme', 'PEG monomethyl ether 5000', 'PEG5000MME'],
    'PEG 2000 MME': ['PEG 2000 MME', 'methoxy polyethylene glycol 2000', 'peg 2000 mme', 'PEG monomethyl ether 2000', 'PEG2000MME'],
    'PEG 200': ['PEG 200', 'polyethylene glycol 200', 'peg 200'],
    'PEG 400': ['PEG 400', 'polyethylene glycol 400', 'peg 400'],
    'PEG 550': ['PEG 550', 'polyethylene glycol 550', 'peg 550'],
    'PEG 550 MME': ['PEG 550 MME', 'methoxy polyethylene glycol 550', 'peg 550 mme', 'PEG monomethyl ether 550', 'PEG550MME'],
    'PEG 300': ['PEG 300', 'polyethylene glycol 300', 'peg 300'],
    "Perfluoropolyether cryoprotectant oil": ["Perfluoropolyether cryoprotectant oil"],

    "ethanol": ["ethanol", "ethyl alcohol", "EtOH"],
    "methanol": ["methanol", "MeOH"],
    "isopropanol": ["isopropanol", "propan-2-ol", "Isopropyl alcohol", "2-propanol"],
    "acetone": ["acetone", "2-propanone", "dimethyl ketone"],

    "ampicillin": ["ampicillin"],
    "kanamycin": ["kanamycin"],
    "chloramphenicol": ["chloramphenicol"],
    "streptomycin": ["streptomycin"],
    "penicillin": ["penicillin"],
    "carbenicillin": ["carbenicillin"],
    "penicillin": ["penicillin"]

}
Postive_chemical_word = ["protease inhibitor", "tween", "citrate", "phosphate", "brine", "Mg2+", "Ca2+", "Mn2+", "Zn2+", "Ni2+"]
base_buffers = ['ACN buffer', 'AMPSO', 'B-Glycerolphosphate', 'CAPS buffer', 'CHES', 'Carbonate-Bicarbonate', 'D-PBS', 'HEPES', 'HEPPS', "glycine-HCl buffer", 'guanidine HCl', 'potassium phosphate', "MES buffer", 'MOPS', 'Magnesium Acetate', 'PBS', 'Pipes buffer', 'RIPA buffer', 'TES buffer', 'Tricine', 'Tris', 'TEA',  "TBE buffer", 'TFA',  "TAE buffer", 'TAPS Buffer', 'ammonium acetate', 'ammonium bicarbonate', 'ammonium chloride', 'bis-tris', 'bisH-SF', 'potassium acetate', 'sodium acetate', 'sodium citrate', 'sodium phosphate', 'Sodium Deoxycholate', 'sodium tetraborate', 'urea']
detergents = ["Anzergent", "B-PER", "Brij", "CHS", "CHAPS", "CHAPSO", "CTAB", "DDM", "Digitonin", "Dimethylethylammoniumpropane sulfonate", "DMNG", "GDN", "GDN", "IGEPAL CA-630", "LMNG", "LDAO", "Lauryl Sulfobetaine", "MNG", "MTG", "NP40", "NP50", "OGNG", "OG", "n-Decyl-β-D-maltoside", "n-Octyl β-D-maltoside", "Polysorbate 20", "SDS", "sodium cholate", "Sodium Deoxycholate", "Sodium Dodecyl Sulfate", "Sarcosine", "Triton-X", "Triton X-100", "Triton X-114", "Triton X-305", "Tridecyl β-D-maltoside", "Tween-20", "Tween-40", "Tween-80", "Tween", "Zwittergent 3-08" ]
phospholipid = ["DOPG", "DOPC", "DPPC", "POPG", "POPC"]
reducing_agent = ["1-thioglycerol", "β-mercaptoethanol", "DTT", "sodium dithionite", "TCEP"]
protein_refolding_precipitation = ["α-Cyclodextrin", "Acetonitrile", "ammonium acetate", "ammonium sulfate", "ammonium chloride", "arginine", "Barium Chloride", "guanidine HCl", "magnesium sulfate", "Magnesium Acetate", "Na2SO3", "potassium acetate", "sodium cacodylate", "Trimethylamine N-oxide", "urea"]
protease_inhibitor = ["aprotinin", "AEBSF", "Benzamidine", "bestatin", "E-64", "leupeptin", "phosphatase inhibitors", "Protease Inhibitor Cocktail", "PMSF"]
emzymes = ["Benzonase", "DNAse I", "RNase", "thrombin", "ribonuclease A", "λ-phosphatase"]
phosphatase_inhibitor = ["sodium β-glycerol phosphate", "NaF", "sodium orthovanadate"]
Excipients = ["Mannitol", "Sorbitol", "Sucrose", "Trehalose"]
cryoprotectant = ['glycerol', 'ethylene glycol', 'PEG 3350', 'PEG 400', 'PEG 8000', 'PEG 4000', 'MPD', 'PEG 6000', 'PEG 200' ,'PEG 1000']

def chemical_name_mapping (input_name):
    input_name = input_name.replace('*', '')
    is_mapping, is_keyword  = False, False
    highest_mapping_socre, mapping_word, mapping_key = 0, "", ""
    for key in chemical_mapping:
        if is_mapping == False:
            for mapping_name in chemical_mapping[key]:
                split_name_list = split_chemical(input_name)
                for split_name in split_name_list:
                    score = word_similarity(split_name.lower(), mapping_name.lower())

                    if score > highest_mapping_socre:
                        highest_mapping_socre = score
                        mapping_word = mapping_name
                        mapping_key = key
                    elif score == highest_mapping_socre and len(mapping_name) > len(mapping_word):
                        mapping_word = mapping_name
                        mapping_key = key

    if highest_mapping_socre < 0.85:
        for keyword in Postive_chemical_word:
            if keyword in input_name.lower(): 
                return (-1, input_name, keyword, keyword)
                is_keyword = True
                break
            if "phosphate" == input_name.lower(): 
                return (0.85, input_name, "phosphate", "phosphate buffer")

    if input_name.lower() != "unknown" and is_keyword == False:
        return (highest_mapping_socre, input_name, mapping_word, mapping_key)
    else:
        return 0, None, None, None 
    
unit_dict = {
        "mM": ["mM", "mM_", "m M", "mm", "mМ", "Mu", "mu", "mu", 'mU', "mmol/l", "mmol/L", "mmol L–1", "mmol L−1", "mmol L^-1", "mmol L-1", "mmol L~!", "mmol L1", "mmol", "mmol·L-1", "mmolL~!"],
        "M": ["M", "1M", "4M", "11M", "14M", ".M" , 'mol', 'm', "mol/L", "mol L–1", "mol L−1", "mol L-1", "mol L~!", "mol L1", "mol%", "mol % ", "mol/mol"],
        "µM": ["µM", "μM", "uM", "μ M", "µmol/L", "μm", "um", "µmol", "μmol/L", "muM"],
        "nM": ["nM", "nmol", "nmol/L", 'nm'],
        "pM": ["pM", 'pmol'],
        "mg/L": ["mg/L", "mg/l", "mg l–1", "mg l^-1", "mg/liter", 'mg L−1'],
        "mg/mL": [
            "mg/ml", "mg/mL", "mg/ ml", "mg mL-1", "mg ml-1", "mg ml−1", "mg·mL-1", "mg·ml-1",
            "mgmL", "mgmL~", "mgmL~!", "mg-mL", "mg-mL~", "mg-mL~!", "mg ml21", "mg ml~", "mgml~!", "mg mL¢1", 'mg/m', "mg ml–1", 'mg mL−1'
        ],
        "mg/μL": ["mg/μL"],
        "mg": ["mg"],
        "g/L": ["g/L", "g/l", "g L-1", "g/liter", "g l^-1"],
        "g/mL": ["g/mL", "g/ml", "gmL~", ".g/mL"],
        "g": ["g", "g/kg"],
        "ng/mL": ["ng/mL", "ng/ml", "ng mL-1"],
        "ng/μL": ["ng/μL", "ng/µL", "ng/µl"],
        "pg/mL": ["pg/mL", "pg/ml", "pg-mL", "pgmL-", "pgmL-1", "pgmL~"],
        "µg/mL": [
            "µg/ml", "µg/mL", "µg mL-1", "µg ml-1", "µg ml−1", "µg·mL−1", "μg.mL-1", "μg/mL", "μg/ml", "μg·mL-1",
            "µg ml^-1", "μg ml−1", "µg/µl", "μg/μl", "µg/m"," ug/m", "μg/ml", "µg/ ml", "j1g/mL", "j1g/ml"
        ],
        "µg": ["µg", "μg", 'ug'],
        "µg/µL": ["µg/µl", "μg/μl", "ug/ul", "μg ul", "ug/uL", 'ug/ul', 'ug/uL', 'ug/ul'],
        "ug/mL": ["ug/mL", "ug/ml", "μg mL−1", "ug/m", "μg/ ml"],
        "µL": ["µL", "μL", "μL-", "µl", "μl", "ul", "uL"],
        "mL": ["mL"],
        "ml": ["ml"],
        "L": ["lL"],
        "units/mL": ["U/mL", "U/ml", "units/mL", "units/ml", "unit/mL", "unit/ml", "unit/ml", 'units/ mL'],
        "U": ["U",  "units/mg", "units", "unit", "Units"],
        "U/μL": ["U/μl", "U/µl"],
        "U/mg": ["U/mg", "unit/mg"],
        "mU/mL": ["mU/mL", "milliunits/mL"],
        "µg/µL": ["µg/µl", "μg/μl"],
        "U/L": ["U/L"],
        "U/m": ["U/m"],
        "μmol/L": ["μmol/L", "μmol/l"],
        "%": [
            "%", "% (v/v)", "% (w/v)", "w/v", "w/w", "v/w", "% (v:v)", "% (vol/vol)", "% (wt/ vol)",
            "% (wt/vol)", "% D", "% glyc- erol", "% or 100", "% sat.", "% saturated", "% saturation", "% to 26",
            "% v/v", "% vol/vol", "% w/v", "% wt/vol", "%(w/v)", "% (v/ v)", "% (w/w)", "% (w/ v)",
            "% W/V", "% V/V", "%-saturated", "% (vol./vol.)", "% (wt/vol.)", "% w/w", "%; w/v", "% [w/v]",
            "% [v/v]", "% w/vol", "%(v/v)", "% (V/V)", "% (W/V)", "% (w/vol)", "%w/v", "%(wt/vol)",
            "% (vol/ vol)", "vol/vol", "v:v", "wt/wt", "weight ratio", "ratio by volume", "v/v"
        ],
        "tablet": ["tablet", "tablets"],
        "fold": ["fold"],
        'molar equivalents':["molar equivalents", "molar equivalent", "equivalents", "equiv.", "equiv", "fold molar excess", "molar excess"],
        "x": ["x", "×", "x", "X"],
        "others": [
            "unknown",
        ]
        }

def map_unit(unit):
    if unit.lower() != "unknown":
        for key in unit_dict:
            for alt_unit in unit_dict[key]:
                if alt_unit == unit:
                    return key
    return None