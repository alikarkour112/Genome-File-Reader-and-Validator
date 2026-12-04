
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
    layout="wide",
    initial_sidebar_state="expanded"
)


# =========================================================
# 2. PROFESSIONAL UI DESIGN
# =========================================================

st.markdown("""
<style>

/* =========================================
   GLOBAL BACKGROUND
========================================= */

.stApp {
    background-color: #F4F7FB;
}

.block-container {
    padding-top: 2rem;
    padding-bottom: 2rem;
    max-width: 1450px;
}


/* =========================================
   SECTION HEADINGS
========================================= */

.section-heading {
    color: #173B57;
    font-size: 22px;
    font-weight: 750;
    margin-top: 12px;
    margin-bottom: 17px;
}

.sub-heading {
    color: #24536F;
    font-size: 17px;
    font-weight: 700;
    margin-top: 15px;
    margin-bottom: 12px;
}


/* =========================================
   METRIC CARDS
========================================= */

div[data-testid="stMetric"] {
    background: white;
    border: 1px solid #E3EAF2;
    padding: 18px 20px;
    border-radius: 13px;

    box-shadow:
        0 3px 12px rgba(20, 50, 80, 0.04);
}

div[data-testid="stMetricLabel"] {
    color: #61758A;
    font-weight: 600;
}

div[data-testid="stMetricValue"] {
    color: #173B57;
    font-weight: 750;
}


/* =========================================
   SIDEBAR
========================================= */

section[data-testid="stSidebar"] {
    background-color: #102A43;
}

section[data-testid="stSidebar"] * {
    color: #F1F5F9;
}

section[data-testid="stSidebar"] hr {
    border-color: #35536B;
}


/* =========================================
   BUTTONS
========================================= */

.stButton > button {
    background: linear-gradient(
        100deg,
        #176B91,
        #087E8B
    );

    color: white;
    border: none;
    border-radius: 9px;

    padding: 10px 22px;
    font-weight: 650;

    transition: all 0.2s ease;
}

.stButton > button:hover {
    background: linear-gradient(
        100deg,
        #125575,
        #066873
    );

    color: white;
    border: none;

    transform: translateY(-1px);
}


/* =========================================
   DOWNLOAD BUTTONS
========================================= */

.stDownloadButton > button {
    background-color: #E6F3F5;
    color: #087E8B;

    border: 1px solid #B8DDE0;
    border-radius: 9px;

    font-weight: 650;
}

.stDownloadButton > button:hover {
    background-color: #D5ECEE;
    color: #075D68;
    border-color: #87C7CC;
}


/* =========================================
   FILE UPLOADER
========================================= */

[data-testid="stFileUploader"] {
    background-color: white;
    border: 1px dashed #9DBBCB;
    border-radius: 13px;
    padding: 18px;
}


/* =========================================
   DATAFRAMES
========================================= */

div[data-testid="stDataFrame"] {
    border: 1px solid #E3EAF2;
    border-radius: 10px;
    overflow: hidden;
}


/* =========================================
   EXPANDERS
========================================= */

div[data-testid="stExpander"] {
    background-color: white;
    border: 1px solid #E3EAF2;
    border-radius: 11px;
}


/* =========================================
   TABS
========================================= */

.stTabs [data-baseweb="tab-list"] {
    gap: 8px;
}

.stTabs [data-baseweb="tab"] {
    background-color: white;
    border-radius: 8px 8px 0 0;
    padding: 10px 18px;
    color: #35536B;
    font-weight: 600;
}

.stTabs [aria-selected="true"] {
    background-color: #E6F3F5 !important;
    color: #087E8B !important;
}


/* =========================================
   INFORMATION CARDS
========================================= */

.info-card {
    background-color: white;

    border: 1px solid #E3EAF2;
    border-left: 4px solid #087E8B;

    border-radius: 10px;

    padding: 16px 18px;
    margin: 10px 0;

    color: #35536B;
    line-height: 1.7;
}


/* =========================================
   STATUS LABELS
========================================= */

.status-valid {
    background-color: #E3F5EC;
    color: #167347;

    padding: 10px 16px;
    border-radius: 8px;

    font-weight: 700;
    display: inline-block;
}

.status-warning {
    background-color: #FFF3D8;
    color: #946200;

    padding: 10px 16px;
    border-radius: 8px;

    font-weight: 700;
    display: inline-block;
}

.status-invalid {
    background-color: #FCE8E8;
    color: #B42318;

    padding: 10px 16px;
    border-radius: 8px;

    font-weight: 700;
    display: inline-block;
}


/* =========================================
   SEQUENCE VISUALIZATION
========================================= */

.sequence-box {
    background-color: #F4F7FB;
    border: 1px solid #DCE5EE;

    padding: 18px;
    border-radius: 10px;

    overflow-wrap: anywhere;

    font-family: monospace;
    line-height: 2;
    font-size: 15px;
}


/* =========================================
   FOOTER
========================================= */

.footer-container {
    text-align: center;
    color: #8294A6;
    font-size: 13px;
    padding: 20px 0 5px 0;
}


/* =========================================
   RESPONSIVE DESIGN
========================================= */

@media (max-width: 768px) {

    .block-container {
        padding-left: 1rem;
        padding-right: 1rem;
    }

}

</style>
""", unsafe_allow_html=True)


# =========================================================
# 3. SIDEBAR
# =========================================================

with st.sidebar:

    st.markdown("## 🧬 Genome Tools")

    st.caption("BIOINFORMATICS WORKSPACE")

    st.divider()

    st.markdown("### About this tool")

    st.write(
        "Upload and validate biological files, "
        "inspect their contents, and explore "
        "sequence and structural information."
    )

    st.divider()

    st.markdown("### Supported Formats")

    st.markdown("""
    **Sequence Files**
    - FASTA
    - FASTQ
    - GenBank

    **Genome Annotation**
    - GFF
    - GFF3
    - GTF
    - VCF

    **Structural Files**
    - PDB
    - mmCIF
    """)

    st.divider()

    st.markdown("### Main Features")

    st.markdown("""
    - File format detection
    - Basic file validation
    - Sequence statistics
    - GC content analysis
    - Ambiguous base detection
    - Structural file inspection
    - CSV result export
    """)

    st.divider()

    st.caption("Built with Python and Biopython")

    st.caption("Version 1.0")


# =========================================================
# 4. SUPPORTED FILE FORMATS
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
# 5. IUPAC AMBIGUOUS BASE DEFINITIONS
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
# 6. FILE READING AND FORMAT DETECTION
# =========================================================

def read_uploaded_file(uploaded_file):

    file_bytes = uploaded_file.getvalue()

    if uploaded_file.name.lower().endswith(".gz"):

        try:
            file_bytes = gzip.decompress(file_bytes)

        except Exception as error:

            raise ValueError(
                f"Unable to decompress the GZIP file: {error}"
            )

    return file_bytes.decode(
        "utf-8",
        errors="replace"
    )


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
# 7. GENERAL DISPLAY FUNCTIONS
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

        st.markdown(
            '<div class="status-invalid">✕ Invalid File</div>',
            unsafe_allow_html=True
        )

        with st.expander("View Errors", expanded=True):

            for error in errors:
                st.error(error)

    elif warnings_list:

        st.markdown(
            '<div class="status-warning">⚠ Valid with Warnings</div>',
            unsafe_allow_html=True
        )

        with st.expander("View Warnings"):

            for warning in warnings_list:
                st.warning(warning)

    else:

        st.markdown(
            '<div class="status-valid">✓ Valid File</div>',
            unsafe_allow_html=True
        )


# =========================================================
# 8. AMBIGUOUS BASE ANALYSIS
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

    st.markdown("#### Ambiguous Bases Analysis")

    col1, col2 = st.columns(2)

    with col1:

        st.metric(
            "Total Ambiguous Bases",
            f"{len(positions):,}"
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
            <div class="sequence-box">
                {highlighted}
            </div>
            """,
            unsafe_allow_html=True
        )

        st.caption(
            "Orange symbols indicate ambiguous nucleotide bases."
        )


# =========================================================
# 9. FASTA VALIDATOR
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
# 10. GENBANK VALIDATOR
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
# 11. GFF3 / GFF / GTF VALIDATOR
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
# 12. VCF VALIDATOR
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
# 13. FASTQ VALIDATOR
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
# 14. PDB VALIDATOR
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
# 15. MMCIF VALIDATOR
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
# 16. MAIN VALIDATION ROUTER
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
# 17. PROFESSIONAL APPLICATION INTERFACE
# =========================================================

st.markdown(
    '<div class="section-heading">📂 Upload & Analyze Biological Files</div>',
    unsafe_allow_html=True
)

st.markdown("""
<div class="info-card">
Upload a biological file to identify its format, examine its
structure, and perform basic validation and sequence analysis.
</div>
""", unsafe_allow_html=True)


# ---------------------------------------------------------
# FILE UPLOADER
# ---------------------------------------------------------

uploaded_file = st.file_uploader(
    "Choose a biological file",
    type=[
        "fasta", "fa", "fna", "faa",
        "gb", "gbk", "gbff",
        "gff", "gff3", "gtf",
        "vcf",
        "fastq", "fq",
        "pdb", "ent",
        "cif", "mmcif",
        "gz"
    ],
    help=(
        "Supported formats include FASTA, GenBank, GFF, "
        "VCF, FASTQ, PDB and mmCIF."
    )
)


# ---------------------------------------------------------
# UPLOAD INFORMATION
# ---------------------------------------------------------

if uploaded_file is not None:

    file_format = detect_format(uploaded_file.name)

    file_size = uploaded_file.size

    file_size_kb = file_size / 1024

    st.markdown("### 📄 Uploaded File Information")

    info_col1, info_col2, info_col3 = st.columns(3)

    with info_col1:

        st.metric(
            "File Name",
            uploaded_file.name
        )

    with info_col2:

        st.metric(
            "File Size",
            f"{file_size_kb:,.2f} KB"
        )

    with info_col3:

        st.metric(
            "Detected Format",
            file_format if file_format else "Unknown"
        )

    if not file_format:

        st.error(
            "Unsupported file format. Please upload a supported biological file."
        )

    else:

        st.success(
            f"File successfully uploaded. Detected format: {file_format}"
        )

        st.divider()

        # -------------------------------------------------
        # VALIDATION BUTTON
        # -------------------------------------------------

        validate_clicked = st.button(
            "🔬 Validate & Analyze File",
            type="primary",
            use_container_width=True
        )

        if validate_clicked:

            try:

                with st.spinner(
                    "Reading and validating your biological file..."
                ):

                    content = read_uploaded_file(uploaded_file)

                    errors, warnings_list, records_data = (
                        validate_file(content, file_format)
                    )

                # -----------------------------------------
                # VALIDATION RESULTS
                # -----------------------------------------

                st.divider()

                st.markdown(
                    '<div class="section-heading">📊 Validation Results</div>',
                    unsafe_allow_html=True
                )

                show_status(
                    errors,
                    warnings_list
                )

                # -----------------------------------------
                # DISPLAY RESULTS
                # -----------------------------------------

                if records_data:

                    st.divider()

                    st.markdown(
                        '<div class="section-heading">📈 Analysis Overview</div>',
                        unsafe_allow_html=True
                    )

                    metric1, metric2 = st.columns(2)

                    with metric1:

                        st.metric(
                            "Total Records",
                            f"{len(records_data):,}"
                        )

                    with metric2:

                        st.metric(
                            "File Format",
                            file_format
                        )

                    # =====================================
                    # FASTA RESULTS
                    # =====================================

                    if file_format == "FASTA":

                        summary_data = []

                        for record in records_data:

                            summary_data.append({

                                "Sequence ID": record["Sequence ID"],

                                "Description": record["Description"],

                                "Sequence Type": record["Sequence Type"],

                                "Length (nt)": record["Length"],

                                "GC Content (%)": record["GC Content (%)"],

                                "Ambiguous Bases": record["Ambiguous Bases"]

                            })

                        overview_tab, detailed_tab, export_tab = st.tabs([
                            "📊 Sequence Overview",
                            "🔬 Detailed Sequence Analysis",
                            "📥 Export Results"
                        ])

                        # ---------------------------------
                        # TAB 1: OVERVIEW
                        # ---------------------------------

                        with overview_tab:

                            st.markdown("### FASTA Sequence Summary")

                            st.dataframe(
                                pd.DataFrame(summary_data),
                                use_container_width=True,
                                hide_index=True
                            )

                            st.markdown("### Overall Sequence Statistics")

                            total_length = sum(
                                record["Length"]
                                for record in records_data
                            )

                            total_ambiguous = sum(
                                record["Ambiguous Bases"]
                                for record in records_data
                            )

                            average_length = (
                                total_length / len(records_data)
                            )

                            average_gc = (
                                sum(
                                    record["GC Content (%)"]
                                    for record in records_data
                                ) / len(records_data)
                            )

                            stat1, stat2, stat3, stat4 = st.columns(4)

                            stat1.metric(
                                "Total Nucleotides",
                                f"{total_length:,}"
                            )

                            stat2.metric(
                                "Average Length",
                                f"{average_length:,.2f}"
                            )

                            stat3.metric(
                                "Average GC Content",
                                f"{average_gc:.2f}%"
                            )

                            stat4.metric(
                                "Ambiguous Bases",
                                f"{total_ambiguous:,}"
                            )

                            st.caption(
                                "Average GC content is the arithmetic mean "
                                "of the individual record GC percentages."
                            )

                        # ---------------------------------
                        # TAB 2: DETAILED ANALYSIS
                        # ---------------------------------

                        with detailed_tab:

                            st.markdown("### Individual Sequence Analysis")

                            st.caption(
                                "Expand a sequence to inspect its nucleotide "
                                "composition and ambiguous base positions."
                            )

                            for index, record in enumerate(
                                records_data,
                                start=1
                            ):

                                with st.expander(
                                    f"Sequence {index}: {record['Sequence ID']}",
                                    expanded=(index == 1)
                                ):

                                    col1, col2, col3 = st.columns(3)

                                    with col1:

                                        st.metric(
                                            "Sequence Length",
                                            f"{record['Length']:,} nt"
                                        )

                                    with col2:

                                        st.metric(
                                            "GC Content",
                                            f"{record['GC Content (%)']}%"
                                        )

                                    with col3:

                                        st.metric(
                                            "Ambiguous Bases",
                                            record["Ambiguous Bases"]
                                        )

                                    st.markdown("#### Sequence Information")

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

                        # ---------------------------------
                        # TAB 3: EXPORT
                        # ---------------------------------

                        with export_tab:

                            st.markdown("### Download Analysis Results")

                            summary_df = pd.DataFrame(summary_data)

                            csv_data = summary_df.to_csv(
                                index=False
                            ).encode("utf-8")

                            st.download_button(
                                label="📥 Download FASTA Summary (CSV)",
                                data=csv_data,
                                file_name="fasta_analysis_summary.csv",
                                mime="text/csv",
                                use_container_width=True
                            )

                            st.caption(
                                "The exported file contains sequence identifiers, "
                                "descriptions, lengths, GC content, and ambiguous base counts."
                            )

                    # =====================================
                    # OTHER FILE FORMATS
                    # =====================================

                    else:

                        st.markdown("### Parsed File Records")

                        results_df = pd.DataFrame(records_data)

                        st.dataframe(
                            results_df,
                            use_container_width=True,
                            hide_index=True
                        )

                        st.markdown("### Export Results")

                        csv_data = results_df.to_csv(
                            index=False
                        ).encode("utf-8")

                        st.download_button(
                            label="📥 Download Analysis Results (CSV)",
                            data=csv_data,
                            file_name=f"{file_format.lower()}_analysis.csv",
                            mime="text/csv",
                            use_container_width=True
                        )

                else:

                    if not errors:

                        st.info(
                            "The file was processed, but no records "
                            "are available for display."
                        )

            except Exception as error:

                st.error(
                    f"An unexpected error occurred: {str(error)}"
                )


# =========================================================
# 18. FOOTER
# =========================================================

st.divider()

st.markdown("""
<div class="footer-container">

    <strong>Genome File Reader & Validator</strong>

    <br>

    A bioinformatics tool for biological file parsing,
    validation, and sequence analysis.

    <br><br>

    Built with Python, Streamlit, Pandas, and Biopython.

</div>
""", unsafe_allow_html=True)
