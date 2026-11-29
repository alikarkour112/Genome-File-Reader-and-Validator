
import streamlit as st
import pandas as pd
import io
import gzip
import re
import html
import warnings

from collections import Counter
from Bio import SeqIO
from Bio.PDB import PDBParser, MMCIFParser


# =========================================================
# 1. APPLICATION CONFIGURATION
# =========================================================

st.set_page_config(
    page_title="Genome File Reader & Validator",
    page_icon="🧬",
    layout="wide"
)

st.title("Genome File Reader & Validator")

st.write(
    "Upload a biological sequence or structural file "
    "to detect its format, validate its basic structure, "
    "and display its contents."
)


# =========================================================
# 2. SUPPORTED FILE FORMATS
# =========================================================

SUPPORTED_FORMATS = {
    ".fasta": "FASTA",
    ".fa": "FASTA",
    ".fna": "FASTA",
    ".faa": "FASTA",
    ".gb": "GenBank",
    ".gbk": "GenBank",
    ".gbff": "GenBank",
    ".gff3": "GFF3",
    ".gff": "GFF",
    ".gtf": "GTF",
    ".vcf": "VCF",
    ".fastq": "FASTQ",
    ".fq": "FASTQ",
    ".pdb": "PDB",
    ".ent": "PDB",
    ".cif": "mmCIF",
    ".mmcif": "mmCIF"
}


# =========================================================
# 3. IUPAC AMBIGUOUS BASE DEFINITIONS
# =========================================================

IUPAC_AMBIGUOUS_BASES = {
    "R": "A or G",
    "Y": "C or T",
    "S": "G or C",
    "W": "A or T",
    "K": "G or T",
    "M": "A or C",
    "B": "C, G or T",
    "D": "A, G or T",
    "H": "A, C or T",
    "V": "A, C or G",
    "N": "A, C, G or T (unknown base)"
}

NUCLEOTIDE_ALPHABET = set(
    "ACGTURYSWKMBDHVN"
)


# =========================================================
# 4. FILE READING AND FORMAT DETECTION
# =========================================================

def read_uploaded_file(uploaded_file):

    file_bytes = uploaded_file.getvalue()

    if uploaded_file.name.lower().endswith(".gz"):
        file_bytes = gzip.decompress(file_bytes)

    return file_bytes.decode("utf-8", errors="replace")


def detect_format(filename):

    filename = filename.lower()

    if filename.endswith(".vcf.gz"):
        return "VCF"

    if filename.endswith((".fastq.gz", ".fq.gz")):
        return "FASTQ"

    if filename.endswith(
        (".fasta.gz", ".fa.gz", ".fna.gz", ".faa.gz")
    ):
        return "FASTA"

    if filename.endswith(
        (".gb.gz", ".gbk.gz", ".gbff.gz")
    ):
        return "GenBank"

    if filename.endswith(".gff3.gz"):
        return "GFF3"

    if filename.endswith(".gtf.gz"):
        return "GTF"

    if filename.endswith(".gff.gz"):
        return "GFF"

    if filename.endswith((".pdb.gz", ".ent.gz")):
        return "PDB"

    if filename.endswith((".cif.gz", ".mmcif.gz")):
        return "mmCIF"

    for extension, format_name in SUPPORTED_FORMATS.items():

        if filename.endswith(extension):
            return format_name

    return None


# =========================================================
# 5. GENERAL DISPLAY FUNCTIONS
# =========================================================

def show_dataframe(data, title=None):

    if title:
        st.subheader(title)

    if data:
        st.dataframe(
            pd.DataFrame(data),
            use_container_width=True,
            hide_index=True
        )


def show_status(errors, warnings_list):

    if errors:
        st.error("Invalid File")

        with st.expander("View Errors"):
            for error in errors:
                st.write(f"- {error}")

    elif warnings_list:
        st.warning("Valid with Warnings")

        with st.expander("View Warnings"):
            for warning in warnings_list:
                st.write(f"- {warning}")

    else:
        st.success("Valid File")


# =========================================================
# 6. AMBIGUOUS BASE ANALYSIS
# =========================================================

def analyze_ambiguous_bases(sequence):

    sequence = sequence.upper()

    positions = []

    for index, base in enumerate(sequence, start=1):

        if base in IUPAC_AMBIGUOUS_BASES:

            positions.append({
                "Position": index,
                "Base": base,
                "Meaning": IUPAC_AMBIGUOUS_BASES[base]
            })

    counts = Counter(
        item["Base"] for item in positions
    )

    summary = []

    for base, count in counts.items():

        summary.append({
            "Ambiguous Base": base,
            "Meaning": IUPAC_AMBIGUOUS_BASES[base],
            "Count": count
        })

    return summary, positions


def highlight_ambiguous_bases(sequence):

    sequence = sequence.upper()

    highlighted = []

    for base in sequence:

        safe_base = html.escape(base)

        if base in IUPAC_AMBIGUOUS_BASES:

            highlighted.append(
                '<span style="'
                'color:#D94F25;'
                'background-color:#FCE4D8;'
                'font-weight:bold;'
                'padding:2px;'
                '">'
                f'{safe_base}'
                '</span>'
            )

        else:

            highlighted.append(
                f'<span style="color:#222222;">'
                f'{safe_base}</span>'
            )

    return "".join(highlighted)


def display_sequence_analysis(sequence):

    summary, positions = analyze_ambiguous_bases(sequence)

    st.subheader("Ambiguous Bases Analysis")

    col1, col2 = st.columns(2)

    with col1:
        st.metric(
            "Total Ambiguous Bases",
            len(positions)
        )

    with col2:
        st.metric(
            "Different Ambiguous Symbols",
            len(summary)
        )

    st.markdown("#### Ambiguous Bases Summary")

    if summary:

        st.dataframe(
            pd.DataFrame(summary),
            use_container_width=True,
            hide_index=True
        )

    else:

        st.success("No ambiguous bases detected.")

    st.markdown("#### Ambiguous Bases Locations")

    if positions:

        st.dataframe(
            pd.DataFrame(positions),
            use_container_width=True,
            hide_index=True
        )

    else:

        st.success("No ambiguous positions found.")

    st.markdown("#### DNA/RNA Sequence Visualization")

    with st.expander("View Highlighted Sequence"):

        highlighted = highlight_ambiguous_bases(sequence)

        st.markdown(
            f"""
            <div style="
                background-color:#F4F4F4;
                padding:15px;
                border-radius:8px;
                overflow-wrap:anywhere;
                font-family:monospace;
                line-height:2;
                font-size:15px;
            ">
                {highlighted}
            </div>
            """,
            unsafe_allow_html=True
        )

        st.caption(
            "Orange symbols indicate ambiguous nucleotide bases."
        )


# =========================================================
# 7. FASTA VALIDATOR
# =========================================================

def validate_fasta(content):

    errors = []
    warnings_list = []
    records_data = []

    try:

        records = list(
            SeqIO.parse(io.StringIO(content), "fasta")
        )

        if not records:

            errors.append(
                "No FASTA records were found."
            )

            return errors, warnings_list, records_data

        identifiers = []

        for record in records:

            sequence = str(record.seq).upper()

            if not sequence:

                errors.append(
                    f"Empty sequence found: {record.id}"
                )

                continue

            identifiers.append(record.id)

            invalid_chars = sorted(
                set(sequence) - NUCLEOTIDE_ALPHABET
            )

            is_nucleotide = len(invalid_chars) == 0

            if invalid_chars:

                sequence_type = "Protein or unknown"

                warnings_list.append(
                    f"{record.id}: Characters not recognized "
                    f"as nucleotide symbols: {', '.join(invalid_chars)}"
                )

            else:

                sequence_type = "Nucleotide"

            ambiguous_summary, ambiguous_positions = (
                analyze_ambiguous_bases(sequence)
            )

            nucleotide_bases = [
                base for base in sequence
                if base in "ACGTU"
            ]

            gc_count = sum(
                1 for base in sequence
                if base in "GC"
            )

            gc_content = (
                gc_count / len(nucleotide_bases) * 100
                if nucleotide_bases else 0
            )

            records_data.append({

                "Sequence ID": record.id,

                "Description": record.description,

                "Sequence Type": sequence_type,

                "Length": len(sequence),

                "GC Content (%)": round(gc_content, 2),

                "Ambiguous Bases": len(ambiguous_positions),

                "Ambiguous Summary": ambiguous_summary,

                "Ambiguous Positions": ambiguous_positions,

                "Sequence": sequence

            })

        duplicate_ids = [
            identifier
            for identifier, count in Counter(identifiers).items()
            if count > 1
        ]

        if duplicate_ids:

            warnings_list.append(
                "Duplicate sequence IDs detected: "
                + ", ".join(duplicate_ids)
            )

        return errors, warnings_list, records_data

    except Exception as error:

        errors.append(
            f"FASTA parsing error: {str(error)}"
        )

        return errors, warnings_list, records_data


# =========================================================
# 8. GENBANK VALIDATOR
# =========================================================

def validate_genbank(content):

    errors = []
    warnings_list = []
    records_data = []

    try:

        records = list(
            SeqIO.parse(io.StringIO(content), "genbank")
        )

        if not records:

            errors.append("No GenBank records found.")

            return errors, warnings_list, records_data

        for record in records:

            features = record.features

            gene_count = sum(
                1 for feature in features
                if feature.type == "gene"
            )

            cds_count = sum(
                1 for feature in features
                if feature.type == "CDS"
            )

            records_data.append({

                "Accession / ID": record.id,

                "Description": record.description,

                "Organism": record.annotations.get(
                    "organism", "Unknown"
                ),

                "Molecule Type": record.annotations.get(
                    "molecule_type", "Unknown"
                ),

                "Length": len(record.seq),

                "Total Features": len(features),

                "Genes": gene_count,

                "CDS": cds_count

            })

        return errors, warnings_list, records_data

    except Exception as error:

        errors.append(
            f"GenBank parsing error: {str(error)}"
        )

        return errors, warnings_list, records_data


# =========================================================
# 9. GFF3 / GFF / GTF VALIDATOR
# =========================================================

def validate_gff(content, file_format):

    errors = []
    warnings_list = []
    records_data = []

    lines = content.splitlines()

    for line_number, line in enumerate(lines, start=1):

        if not line.strip():
            continue

        if line.startswith("#"):
            continue

        columns = line.split("\t")

        if len(columns) != 9:

            errors.append(
                f"Line {line_number}: Expected 9 columns, "
                f"found {len(columns)}."
            )

            continue

        try:

            start = int(columns[3])
            end = int(columns[4])

            if start < 1 or end < start:

                errors.append(
                    f"Line {line_number}: Invalid coordinates."
                )

                continue

            if columns[6] not in ["+", "-", ".", "?"]:

                errors.append(
                    f"Line {line_number}: Invalid strand."
                )

                continue

            if columns[7] not in ["0", "1", "2", "."]:

                errors.append(
                    f"Line {line_number}: Invalid phase."
                )

                continue

            records_data.append({

                "Sequence ID": columns[0],

                "Source": columns[1],

                "Feature Type": columns[2],

                "Start": start,

                "End": end,

                "Length": end - start + 1,

                "Strand": columns[6],

                "Phase": columns[7],

                "Attributes": columns[8]

            })

        except ValueError:

            errors.append(
                f"Line {line_number}: Coordinates must be integers."
            )

    if not records_data and not errors:

        errors.append("No annotation records found.")

    return errors, warnings_list, records_data


# =========================================================
# 10. VCF VALIDATOR
# =========================================================

def validate_vcf(content):

    errors = []
    warnings_list = []
    records_data = []

    lines = content.splitlines()

    header_found = False
    column_count = None

    for line_number, line in enumerate(lines, start=1):

        if not line.strip():
            continue

        if line.startswith("##"):
            continue

        if line.startswith("#CHROM"):

            header_found = True

            header = line.split("\t")
            column_count = len(header)

            if column_count < 8:

                errors.append(
                    "VCF header contains fewer than 8 columns."
                )

            continue

        if line.startswith("#"):
            continue

        if not header_found:

            errors.append(
                f"Line {line_number}: VCF header not found."
            )

            continue

        columns = line.split("\t")

        if len(columns) < 8:

            errors.append(
                f"Line {line_number}: Invalid VCF record."
            )

            continue

        if column_count is not None and len(columns) != column_count:

            errors.append(
                f"Line {line_number}: Record column count "
                f"does not match the header."
            )

            continue

        try:

            position = int(columns[1])

            if position < 1:

                errors.append(
                    f"Line {line_number}: Position must be positive."
                )

                continue

            records_data.append({

                "Chromosome": columns[0],

                "Position": position,

                "ID": columns[2],

                "REF": columns[3],

                "ALT": columns[4],

                "QUAL": columns[5],

                "FILTER": columns[6]

            })

        except ValueError:

            errors.append(
                f"Line {line_number}: Invalid position."
            )

    if not header_found:

        errors.append("VCF column header (#CHROM) is missing.")

    if not records_data and header_found and not errors:

        warnings_list.append(
            "VCF header found, but no variant records were detected."
        )

    return errors, warnings_list, records_data


# =========================================================
# 11. FASTQ VALIDATOR
# =========================================================

def validate_fastq(content):

    errors = []
    warnings_list = []
    records_data = []

    try:

        records = list(
            SeqIO.parse(io.StringIO(content), "fastq")
        )

        if not records:

            errors.append("No FASTQ reads found.")

            return errors, warnings_list, records_data

        total_bases = 0
        total_quality = 0
        total_quality_scores = 0

        for record in records:

            sequence_length = len(record.seq)

            qualities = record.letter_annotations.get(
                "phred_quality", []
            )

            average_quality = (
                sum(qualities) / len(qualities)
                if qualities else 0
            )

            total_bases += sequence_length

            total_quality += sum(qualities)
            total_quality_scores += len(qualities)

            records_data.append({

                "Read ID": record.id,

                "Length": sequence_length,

                "Average Phred Quality": round(
                    average_quality, 2
                )

            })

        average_length = total_bases / len(records)

        average_quality_all = (
            total_quality / total_quality_scores
            if total_quality_scores else 0
        )

        warnings_list.append(
            f"Total reads: {len(records)} | "
            f"Total bases: {total_bases} | "
            f"Average read length: {average_length:.2f} | "
            f"Overall average Phred quality: {average_quality_all:.2f}"
        )

        return errors, warnings_list, records_data

    except Exception as error:

        errors.append(
            f"FASTQ parsing error: {str(error)}"
        )

        return errors, warnings_list, records_data


# =========================================================
# 12. PDB VALIDATOR
# =========================================================

def validate_pdb(content):

    errors = []
    warnings_list = []
    records_data = []

    try:

        parser = PDBParser(QUIET=True)

        with warnings.catch_warnings(record=True) as caught:

            warnings.simplefilter("always")

            structure = parser.get_structure(
                "structure",
                io.StringIO(content)
            )

        for warning in caught:

            warnings_list.append(str(warning.message))

        models = list(structure.get_models())

        if not models:

            errors.append("No structural models found.")

            return errors, warnings_list, records_data

        total_atoms = 0
        total_residues = 0
        total_chains = 0

        for model in models:

            for chain in model:

                residues = list(chain.get_residues())

                atoms = list(chain.get_atoms())

                total_atoms += len(atoms)
                total_residues += len(residues)
                total_chains += 1

                records_data.append({

                    "Model": model.id,

                    "Chain ID": chain.id,

                    "Residues": len(residues),

                    "Atoms": len(atoms)

                })

        if total_atoms == 0:

            errors.append("No atoms found in the PDB structure.")

        warnings_list.append(
            f"Models: {len(models)} | "
            f"Chains: {total_chains} | "
            f"Residues: {total_residues} | "
            f"Atoms: {total_atoms}"
        )

        return errors, warnings_list, records_data

    except Exception as error:

        errors.append(
            f"PDB parsing error: {str(error)}"
        )

        return errors, warnings_list, records_data


# =========================================================
# 13. MMCIF VALIDATOR
# =========================================================

def validate_mmcif(content):

    errors = []
    warnings_list = []
    records_data = []

    try:

        parser = MMCIFParser(QUIET=True)

        with warnings.catch_warnings(record=True) as caught:

            warnings.simplefilter("always")

            structure = parser.get_structure(
                "structure",
                io.StringIO(content)
            )

        for warning in caught:

            warnings_list.append(str(warning.message))

        models = list(structure.get_models())

        if not models:

            errors.append("No structural models found.")

            return errors, warnings_list, records_data

        total_atoms = 0
        total_residues = 0
        total_chains = 0

        for model in models:

            for chain in model:

                residues = list(chain.get_residues())

                atoms = list(chain.get_atoms())

                total_atoms += len(atoms)
                total_residues += len(residues)
                total_chains += 1

                records_data.append({

                    "Model": model.id,

                    "Chain ID": chain.id,

                    "Residues": len(residues),

                    "Atoms": len(atoms)

                })

        if total_atoms == 0:

            errors.append("No atoms found in the mmCIF structure.")

        warnings_list.append(
            f"Models: {len(models)} | "
            f"Chains: {total_chains} | "
            f"Residues: {total_residues} | "
            f"Atoms: {total_atoms}"
        )

        return errors, warnings_list, records_data

    except Exception as error:

        errors.append(
            f"mmCIF parsing error: {str(error)}"
        )

        return errors, warnings_list, records_data


# =========================================================
# 14. MAIN VALIDATION ROUTER
# =========================================================

def validate_file(content, file_format):

    if file_format == "FASTA":
        return validate_fasta(content)

    elif file_format == "GenBank":
        return validate_genbank(content)

    elif file_format in ["GFF3", "GFF", "GTF"]:
        return validate_gff(content, file_format)

    elif file_format == "VCF":
        return validate_vcf(content)

    elif file_format == "FASTQ":
        return validate_fastq(content)

    elif file_format == "PDB":
        return validate_pdb(content)

    elif file_format == "mmCIF":
        return validate_mmcif(content)

    return (
        ["Unsupported file format."],
        [],
        []
    )


# =========================================================
# 15. APPLICATION INTERFACE
# =========================================================

st.divider()

st.subheader("Upload Biological File")

uploaded_file = st.file_uploader(
    "Choose a file",
    type=[
        "fasta", "fa", "fna", "faa",
        "gb", "gbk", "gbff",
        "gff", "gff3", "gtf",
        "vcf",
        "fastq", "fq",
        "pdb", "ent",
        "cif", "mmcif",
        "gz"
    ]
)


if uploaded_file is not None:

    file_format = detect_format(uploaded_file.name)

    st.write("**File Name:**", uploaded_file.name)

    if file_format:

        st.write("**Detected Format:**", file_format)

    else:

        st.error("Unsupported file format.")

    if st.button("Validate File", type="primary"):

        if not file_format:

            st.error(
                "The uploaded file format is not supported."
            )

        else:

            try:

                content = read_uploaded_file(uploaded_file)

                errors, warnings_list, records_data = (
                    validate_file(content, file_format)
                )

                st.divider()

                st.subheader("Validation Results")

                show_status(errors, warnings_list)

                if records_data:

                    st.subheader("File Summary")

                    st.metric(
                        "Total Records",
                        len(records_data)
                    )

                    if file_format == "FASTA":

                        summary_data = []

                        for record in records_data:

                            summary_data.append({

                                "Sequence ID": record["Sequence ID"],

                                "Description": record["Description"],

                                "Sequence Type": record["Sequence Type"],

                                "Length": record["Length"],

                                "GC Content (%)": record["GC Content (%)"],

                                "Ambiguous Bases": record["Ambiguous Bases"]

                            })

                        st.dataframe(
                            pd.DataFrame(summary_data),
                            use_container_width=True,
                            hide_index=True
                        )

                        # Detailed analysis for every FASTA record

                        st.divider()

                        st.header("Detailed FASTA Analysis")

                        for index, record in enumerate(
                            records_data, start=1
                        ):

                            with st.expander(
                                f"Sequence {index}: {record['Sequence ID']}",
                                expanded=(index == 1)
                            ):

                                col1, col2, col3 = st.columns(3)

                                col1.metric(
                                    "Sequence Length",
                                    f"{record['Length']:,} bp"
                                )

                                col2.metric(
                                    "GC Content",
                                    f"{record['GC Content (%)']}%"
                                )

                                col3.metric(
                                    "Ambiguous Bases",
                                    record["Ambiguous Bases"]
                                )

                                st.write(
                                    "**Description:**",
                                    record["Description"]
                                )

                                st.write(
                                    "**Sequence Type:**",
                                    record["Sequence Type"]
                                )

                                display_sequence_analysis(
                                    record["Sequence"]
                                )

                    else:

                        st.dataframe(
                            pd.DataFrame(records_data),
                            use_container_width=True,
                            hide_index=True
                        )

            except Exception as error:

                st.error(
                    f"An unexpected error occurred: {str(error)}"
                )


# =========================================================
# 16. FOOTER
# =========================================================

st.divider()

st.caption(
    "Genome File Reader & Validator | "
    "Basic biological file parsing and validation using Python."
)
