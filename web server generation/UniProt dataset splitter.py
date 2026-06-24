import xml.etree.ElementTree as ET
from lxml import etree
import os

def split_uniprot_xml(input_file, output_dir):
    # Ensure the output directory exists
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    print("spliter is working")
    # Define the namespace
    ns = {'uniprot': 'http://uniprot.org/uniprot'}
    
    # Create an iterator for the XML elements
    context = etree.iterparse(input_file, events=('end',), tag='{http://uniprot.org/uniprot}entry')

    for event, elem in context:
        # Check for PDB reference
        pdb_ref = elem.find('.//uniprot:dbReference[@type="PDB"]', ns)
        if pdb_ref is not None:
            # Extract the UniProt ID
            accession = elem.find('uniprot:accession', ns)
            if accession is not None:
                uniprot_id = accession.text
                output_file = f"{output_dir}/{uniprot_id}.xml"

                # Write the entry to a new XML file
                with open(output_file, 'wb') as f:
                    f.write(ET.tostring(elem, encoding='utf-8'))

        # Clear the element to save memory
        elem.clear()
    
    print("work done!")

# Usage, please change the dir for your own work
input_file = r'M:\uniprot_trembl.xml' 
output_dir = r"H:\uniprot_dataset\uniprot_unreviewed2025"
split_uniprot_xml(input_file, output_dir)