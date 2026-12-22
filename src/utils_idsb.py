
import os

def import_fastq_to_dict(input_path, as_tuple=False):
    """
    Import a FASTQ file into a dictionary.

    Args:
        input_path (str): The path to the FASTQ file.

    Returns:
        dict_fastq (dict): 
            - key (str): Read id with leading @ removed.
            - value (list[str] or tuple[str]): A list/tuple with four corresponding FASTQ lines.
    """
    dict_fastq = {}

    try:
        with open(input_path, 'r', encoding='utf-8') as file:

            while True:
                header = file.readline().strip()
                if not header:
                    break  # End of file
                
                seq = file.readline().strip()
                plus = file.readline().strip()
                qual = file.readline().strip()

                # Ensure valid FASTQ structure
                if not (seq and plus and qual):
                    raise ValueError(f"Incomplete FASTQ record found in {input_path}")

                read_id = header.split()[0].lstrip('@')
                record = (header, seq, plus, qual) if as_tuple else [header, seq, plus, qual]
                dict_fastq[read_id] = record

    except FileNotFoundError:
        print(f"Error: The file {input_path} was not found.")
        raise
    except IOError as e:
        print(f"Error reading {input_path}: {e}")
        raise
    except ValueError as ve:
        print(ve)
        raise

    return dict_fastq

def import_tsv_to_list(input_path, columns=None, skip_pattern=None):
    """
    Imports a TSV file and extracts either entire lines or specific columns, skipping header lines
    and optionally skipping lines that contain a specified pattern.

    Args:
        input_path (str): Path to the TSV file.
        columns (list[int], optional): List of column indices (0-based) to extract. 
                                       If None, the entire line is stored. Defaults to None.
        skip_pattern (str, optional): If set, lines containing this string in any column are skipped.

    Returns:
        extracted_data (list[tuple]): A list of tuples where each tuple represents a line from the input TSV.
            - If specific columns are extracted, the tuple contains only those columns.
            - If the entire line is extracted, the tuple contains a single string.          
    """
    extracted_data = []

    try:
        with open(input_path, 'r', encoding='utf-8') as file:

            for line_num, line in enumerate(file, start=1):
                fields = line.strip().split("\t")

                # Skip lines that contain the skip_pattern in any column
                if skip_pattern and any(skip_pattern in field for field in fields):
                    continue  

                # Store the entire line or extract specific columns
                if columns is None:
                    extracted_data.append((line.strip(),)) # ( ,) structure ensures the line is saved in a tuple
                else:
                    if any(col >= len(fields) for col in columns):  # Validate column indices
                        raise ValueError(f"Error: Column index out of range in line {line_num}.")
                    extracted_data.append(tuple(fields[i] for i in columns))

    except (FileNotFoundError, IOError) as e:
        print(f"Error reading {input_path}: {e}")
        raise
    except ValueError as ve:
        print(ve)
        raise

    return extracted_data


def write_fastq_from_list_of_strings(output_path, fastq_list):
    """ 
    Write FASTQ data to file. 

    Args:
        output_path (str): Path to the output FASTQ file.
        fastq_list (list[str]): A list of strings where every four consecutive strings represent a single FASTQ record.

    Returns:
        None: This function writes to the specified file and does not return any value.
    """
    try:
        with open(output_path, 'w') as output_fastq:
            for line in fastq_list:
                output_fastq.write(f"{line}\n")
    except IOError as e:
        print(f"Error writing to {output_path}: {e}")
        raise

def output_list_of_strings(output_path, input_list):
    """ 
    Output a list of strings as a file. 
    [e.g. A list of strings where every four consecutive strings represent a single FASTQ record.]
    [e.g. A list of strings where every two consecutive strings represent a single FASTA record.]

    Args:
        output_path (str): Path to the output file.
        list (list[str]): A list of strings. 

    Returns:
        None: This function writes to the specified file and does not return any value.
    """
    try:
        with open(output_path, 'w') as output_file:
            for line in input_list:
                output_file.write(f"{line}\n")
    except IOError as e:
        print(f"Error writing to {output_path}: {e}")
        raise


def write_tsv_from_list_of_tuples(output_path, list_of_tuples, header=None):
    """ 
    Write a list of tuples to a file, optionally adding a header.

    Args:
        output_path (str): Path to the output file.
        list_of_tuples (list[tuple[str]]): A list of tuples where each tuple represents a line to be written as a tab-separated entry in the file.
        header (str, optional): A string to be written as the header of the file.

    Returns:
        None: This function writes to the specified file and does not return any value.
    """
    try:
        with open(output_path, 'w') as file:
            if header:
                file.write(header + '\n')  
            for tup in list_of_tuples:
                file.write('\t'.join(map(str, tup)) + '\n')
    except IOError as e:
        print(f"Error writing to {output_path}: {e}")
        raise