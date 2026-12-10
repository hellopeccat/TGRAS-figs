import os
from xml.etree import ElementTree as ET

positive_keywords = ['wwtp', 'wastewater treatment', 'waste water treatment']
negative_keywords = ['reactor']

with open('SRR_Acc_List_metaG.txt', 'r') as file:
    names = [line.strip() for line in file]

filtered_files = []
special_case_files = []
only_positive_files = []

def check_keywords_in_element(element, log_file=None):
    contains_positive = False
    contains_negative = False    
    def check_text_or_attr(text_or_attr, element_tag, attr_name=None):
        nonlocal contains_positive, contains_negative
        if not text_or_attr or not text_or_attr.strip():
            return       
        lower_text = text_or_attr.lower().strip()
        contains_positive |= any(keyword in lower_text for keyword in positive_keywords)
        contains_negative |= any(keyword in lower_text for keyword in negative_keywords)
    check_text_or_attr(element.text, element.tag)
    check_text_or_attr(element.tail, element.tag)
    for attr_name, attr_value in element.attrib.items():
        check_text_or_attr(attr_value, element.tag, attr_name)
    for child in element:
        pos, neg = check_keywords_in_element(child, log_file)
        contains_positive |= pos
        contains_negative |= neg

    return contains_positive, contains_negative

for name in names:
    xml_file = f"./metadata_collection/{name}_metadata.xml"    
    if not os.path.isfile(xml_file):
        print(f"Warning: File {xml_file} does not exist.")
        continue   
    try:
        tree = ET.parse(xml_file)
        root = tree.getroot()
        contains_positive, contains_negative = check_keywords_in_element(root)
        if contains_positive:
            filtered_files.append(name)
            # if log_file:
            #     log_file.write(f"Added to filtered_files: {name}\n")
                
            if contains_negative:
                special_case_files.append(name)
                # if log_file:
                #     log_file.write(f"Added to special_case_files: {name}\n")
            else:
                only_positive_files.append(name)
                # if log_file:
                #     log_file.write(f"Added to only_positive_files: {name}\n")
        else:
            # if log_file:
            #     log_file.write(f"No positive keywords found in file: {name}\n")
            pass

    except ET.ParseError as e:
        print(f"Error parsing XML file {xml_file}: {e}")

output_filename = 'SRA_filtered_WTTPs_all.txt'
with open(output_filename, 'w') as output_file:
    for filename in filtered_files:
        output_file.write(f"{filename}\n")
special_cases_output_filename = 'SRA_filtered_WTTPs_ambiguous.txt'
with open(special_cases_output_filename, 'w') as output_file:
    for filename in special_case_files:
        output_file.write(f"{filename}\n")
only_positive_output_filename = 'SRA_filtered_WTTPs_exact.txt'
with open(only_positive_output_filename, 'w') as output_file:
    for filename in only_positive_files:
        output_file.write(f"{filename}\n")
