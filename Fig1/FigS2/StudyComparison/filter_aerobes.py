import os
import re
from xml.etree import ElementTree as ET

positive_keywords = ['aeration', 'aerated', 'aerobic', 'aerobe', 'oxic']
negative_keywords = ['anaerobic', 'anaerobe', 'anoxic', 'toxic']
exact_match_keywords = ['aerobic', 'aerobe', 'oxic']
exact_match_patterns = [re.compile(r'\b' + re.escape(keyword) + r'\b', re.IGNORECASE) for keyword in exact_match_keywords]

with open('SRR_Acc_List_metaG.txt', 'r') as file:
    names = [line.strip() for line in file]
filtered_files = []
special_case_files = []
only_positive_files = []

def check_keywords_in_element(element):
    contains_positive = False
    contains_negative = False
    contains_exact_match = False    
    def check_text_or_attr(text_or_attr):
        nonlocal contains_positive, contains_negative, contains_exact_match
        if not text_or_attr or not text_or_attr.strip():
            return        
        lower_text = text_or_attr.lower().strip()
        contains_positive |= any(keyword in lower_text for keyword in positive_keywords)
        contains_negative |= any(keyword in lower_text for keyword in negative_keywords)
        contains_exact_match |= any(pattern.search(lower_text) for pattern in exact_match_patterns)
    check_text_or_attr(element.text)
    check_text_or_attr(element.tail)
    for attr_value in element.attrib.values():
        check_text_or_attr(attr_value)
    for child in element:
        pos, neg, exact = check_keywords_in_element(child)
        contains_positive |= pos
        contains_negative |= neg
        contains_exact_match |= exact
    return contains_positive, contains_negative, contains_exact_match

for name in names:
    xml_file = f"./metadata_collection/{name}_metadata.xml"    
    if not os.path.isfile(xml_file):
        print(f"Warning: File {xml_file} does not exist.")
        continue   
    try:
        tree = ET.parse(xml_file)
        root = tree.getroot()
        contains_positive, contains_negative, contains_exact_match = check_keywords_in_element(root)
        if contains_positive:
            if contains_negative and not contains_exact_match:
                continue 
            if contains_negative and contains_exact_match:
                special_case_files.append(name)
            filtered_files.append(name)
            if not contains_negative:
                only_positive_files.append(name)
    except ET.ParseError as e:
        print(f"Error parsing XML file {xml_file}: {e}")

output_filename = 'SRA_filtered_aerobes_all.txt'
with open(output_filename, 'w') as output_file:
    for filename in filtered_files:
        output_file.write(f"{filename}\n")
special_cases_output_filename = 'SRA_filtered_aerobes_ambiguous.txt'
with open(special_cases_output_filename, 'w') as output_file:
    for filename in special_case_files:
        output_file.write(f"{filename}\n")
only_positive_output_filename = 'SRA_filtered_aerobes_exact.txt'
with open(only_positive_output_filename, 'w') as output_file:
    for filename in only_positive_files:
        output_file.write(f"{filename}\n")
