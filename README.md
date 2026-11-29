# Genome File Reader & Validator

**A Python-based bioinformatics application for reading, inspecting, and validating biological data files used in genomics, molecular biology, and virology research.**

Built with **Python, Streamlit, Biopython, and Pandas**, this application provides an interactive environment for uploading biological data files, checking their structural integrity, identifying potential formatting errors, and extracting essential biological information.

---

# 1. Project Overview

Biological research involves working with different file formats that store genomic sequences, gene annotations, genetic variants, sequencing reads, and protein structures.

Before performing downstream analyses, researchers need to ensure that their input files can be correctly parsed and that their basic structural requirements are satisfied.

The **Genome File Reader & Validator** addresses this need by providing a unified application that supports nine commonly used biological file formats.

The application is particularly relevant to researchers and postgraduate students working in:

- Molecular Virology
- Microbial Genomics
- Genome Annotation
- Viral Genome Analysis
- Genetic Variation Analysis
- Next-Generation Sequencing (NGS)
- Structural Bioinformatics

## Main Objectives

1. Read and process commonly used biological data files.
2. Identify potential formatting and structural errors.
3. Extract useful biological information from uploaded files.
4. Display validation results in an accessible interface.
5. Provide an initial quality-control step before downstream bioinformatics analysis.

---

# 2. Supported File Formats

The application currently supports nine biological file formats.

| File Format | Common Extensions | Main Function |
|---|---|---|
| FASTA | `.fasta`, `.fa`, `.fna`, `.faa`, `.fas` | Stores nucleotide and protein sequences |
| GenBank | `.gb`, `.gbk`, `.genbank` | Stores biological sequences with annotations and features |
| GFF3 | `.gff3` | Stores genomic feature annotations |
| GTF | `.gtf` | Stores gene and transcript annotations |
| GFF | `.gff` | Stores genomic feature information |
| VCF | `.vcf`, `.vcf.gz` | Stores genetic variants and genotype information |
| FASTQ | `.fastq`, `.fq` | Stores sequencing reads and their quality scores |
| PDB | `.pdb`, `.ent` | Stores three-dimensional macromolecular structures |
| mmCIF | `.cif`, `.mmcif` | Stores macromolecular structural information |

---

# 3. Application Features

## 3.1 FASTA File Reader & Validator

Designed for inspecting nucleotide and protein sequence files.

Features:

- Reads multiple FASTA records.
- Identifies nucleotide and protein-like sequences.
- Checks for invalid sequence characters.
- Detects empty sequences.
- Identifies duplicate sequence IDs.
- Calculates sequence length.
- Estimates GC content for nucleotide sequences.
- Counts ambiguous nucleotide symbols.

## 3.2 GenBank File Reader & Validator

Designed for inspecting annotated genomic sequences.

Features:

- Reads GenBank records.
- Extracts accession IDs and descriptions.
- Identifies organism information.
- Retrieves molecule type annotations.
- Calculates sequence length.
- Counts annotated features.
- Identifies gene and coding sequence (CDS) features.

## 3.3 GFF3 File Reader & Validator

Designed for examining genomic feature annotations.

Features:

- Checks the nine-column structure.
- Validates genomic start and end coordinates.
- Checks strand information.
- Examines CDS phase values.
- Parses GFF3-style attributes.
- Identifies genomic feature types.

## 3.4 GTF File Reader & Validator

Designed for inspecting gene and transcript annotation files.

Features:

- Checks the nine-column structure.
- Validates genomic coordinates.
- Examines strand and phase values.
- Parses GTF-style attributes.
- Displays genomic feature information.

## 3.5 GFF File Reader & Validator

Designed for examining general genomic feature annotation files.

Features:

- Checks tab-separated annotation records.
- Validates genomic coordinates.
- Examines strand and phase information.
- Extracts feature types and sequence identifiers.
- Parses available attributes.

## 3.6 VCF File Reader & Validator

Designed for inspecting genetic variant information.

Features:

- Checks the presence of the required VCF header.
- Identifies metadata lines.
- Examines chromosome identifiers.
- Validates variant positions.
- Checks reference and alternative alleles.
- Extracts variant IDs and quality information.
- Identifies sample information.

## 3.7 FASTQ File Reader & Validator

Designed for inspecting raw sequencing read data.

Features:

- Reads FASTQ records.
- Checks sequence and quality-score consistency.
- Calculates read lengths.
- Calculates average Phred quality scores.
- Counts sequencing reads.
- Calculates total bases and average read length.

## 3.8 PDB File Reader & Validator

Designed for examining three-dimensional protein structures.

Features:

- Reads PDB structural files.
- Identifies structural models.
- Counts protein chains.
- Counts residues.
- Counts atoms.
- Displays chain-level structural information.

## 3.9 mmCIF File Reader & Validator

Designed for examining macromolecular structural data.

Features:

- Reads mmCIF structural files.
- Identifies structural models.
- Examines protein chains.
- Counts residues and atoms.
- Displays chain-level structural information.

---

# 4. Technologies Used

| Technology | Purpose |
|---|---|
| Python | Main programming language |
| Streamlit | Interactive web application interface |
| Biopython | Biological sequence and structural file parsing |
| Pandas | Organizing and displaying biological data |
| Regular Expressions | Parsing and examining annotation attributes |

---

# 5. Installation and Setup

## Requirements

- Python 3.9 or later
- pip package manager
- Internet connection for initial installation

## Step 1: Clone the Repository

```bash
git clone YOUR_REPOSITORY_URL
```

Replace `YOUR_REPOSITORY_URL` with your actual GitHub repository URL.

## Step 2: Enter the Project Directory

```bash
cd genome-file-reader-validator
```

## Step 3: Install Dependencies

Create a `requirements.txt` file containing:

```text
streamlit
biopython
pandas
```

Then install the dependencies:

```bash
pip install -r requirements.txt
```

## Step 4: Run the Application

Execute:

```bash
streamlit run app.py
```

The application will open in your default web browser.

---

# 6. Project Structure

The current project uses a simple structure:

```text
genome-file-reader-validator/
│
├── app.py
│
├── requirements.txt
│
└── README.md
```

- `app.py`: Contains the application interface, file detection, parsers, and validation functions.
- `requirements.txt`: Lists the required Python libraries.
- `README.md`: Provides project documentation and instructions.

---

# 7. How to Use the Application

Follow these steps to analyze a biological data file:

1. Open the application in your browser.
2. Upload a biological data file in one of the nine supported formats.
3. Allow the application to identify the file format based on its extension.
4. Select **Validate File**.
5. The application processes the uploaded file using the corresponding parser.
6. Review the validation status.
7. Examine any detected errors or warnings.
8. Review the extracted biological information in the results table.

## Understanding Validation Results

The application displays three possible validation statuses:

| Status | Meaning |
|---|---|
| Valid | The file passed the implemented checks without detected errors or warnings |
| Valid with warnings | The file was parsed, but potential issues were identified |
| Invalid | Errors were detected or the file could not be successfully processed |

A successful result indicates that the implemented checks were passed. It does not establish biological authenticity or scientific accuracy.

---

# 8. Testing and Quality Control

Testing is essential to determine whether the application works correctly.

A file reader should not only process valid files; it should also identify incorrect, incomplete, or improperly formatted files.

The following testing procedures are recommended.

## 8.1 FASTA Validator Testing

Five initial tests should be performed to evaluate the FASTA validation module.

### Test 1: Valid FASTA File

Upload a real FASTA file containing a valid nucleotide sequence.

Example:

```text
>Test_Viral_Genome
ATGCGTACGTAGCTAGCTAGCTAG
```

Expected results:

- Successful FASTA parsing.
- Correct sequence identification.
- Correct sequence length.
- Correct GC content.
- No parsing errors.

### Test 2: Empty FASTA File

Create an empty file with the `.fasta` extension.

Expected result:

The application should report that no FASTA records were detected.

### Test 3: Invalid Nucleotide Characters

Create a FASTA file containing:

```text
>Test_Viral_Genome
ATGCGTACGT123XYZ
```

Expected result:

The application should identify characters that are not valid nucleotide symbols when nucleotide validation is selected.

### Test 4: Multiple FASTA Records

Create a FASTA file containing three different sequences.

Example:

```text
>Virus_1
ATGCGTACGTAGCTAG

>Virus_2
ATGCGTACGTAG

>Virus_3
ATGCGTACGTAGCTAGCTAG
```

Expected results:

- Three sequence records.
- Three sequence IDs.
- Individual sequence lengths.
- Individual GC content calculations.

### Test 5: Duplicate Sequence IDs

Create a file containing:

```text
>Virus_1
ATGCGTACGT

>Virus_1
ATGCGTACGT
```

Expected result:

The application should identify the duplicate sequence ID and display a warning.

---

## 8.2 Extended FASTA Testing Checklist

After completing the initial five tests, additional tests should be performed.

| No. | Test | Expected Result |
|---|---|---|
| 1 | Valid FASTA file | Successful parsing |
| 2 | Empty FASTA file | Error detection |
| 3 | Invalid nucleotide characters | Invalid character detection |
| 4 | Multiple FASTA records | Correct record counting |
| 5 | Duplicate sequence IDs | Duplicate ID warning |
| 6 | Incorrect file extension | Appropriate format handling |
| 7 | DNA sequence with ambiguous bases | Correct ambiguous-base counting |
| 8 | Very large FASTA file | Successful processing or controlled error |
| 9 | RNA sequence containing U | Correct RNA recognition |
| 10 | Protein FASTA file | Correct protein sequence handling |

**Important:** The current FASTA implementation uses automatic sequence-type recognition. It should be improved with a user-selectable sequence type (DNA, RNA, Protein, or Automatic) to avoid incorrectly classifying nucleotide sequences as proteins.

---

## 8.3 Testing the Other Eight Formats

The same testing approach should be applied to the remaining formats.

| File Format | Recommended Test |
|---|---|
| GenBank | Upload a valid annotated genome and an empty or malformed file |
| GFF3 | Test valid annotations, incorrect column counts, and invalid coordinates |
| GTF | Test valid gene annotations and malformed attributes |
| GFF | Test valid feature records and incorrect coordinate values |
| VCF | Test valid variant records, missing headers, and invalid positions |
| FASTQ | Test valid reads and records with incorrect quality strings |
| PDB | Test a valid protein structure and a malformed structural file |
| mmCIF | Test a valid structural file and a malformed structural file |

The objective is to confirm that every module can process valid files and detect relevant structural problems.

---

# 9. Benchmark Testing and Independent Verification

Application testing should also include comparisons against independent biological databases and analysis tools.

This process is known as **benchmark testing**.

For example, when analyzing a viral or bacteriophage genome:

1. Upload the FASTA file into the application.
2. Record the accession number and sequence length.
3. Search for the same accession number in the NCBI Nucleotide Database.
4. Retrieve the corresponding reference sequence.
5. Independently calculate its GC content.
6. Compare the results obtained from both sources.

### Example: Bacteriophage Genome

An initial test was performed using:

**File:** `Escherichia phage vB_EcoM_FFH2.fna`

The application reported:

| Parameter | Result |
|---|---:|
| File Format | FASTA |
| Number of Records | 1 |
| Sequence ID | NC_024134.1 |
| Sequence Length | 139,020 bp |
| GC Content | 43.61% |
| Ambiguous Bases | 0 |

These results demonstrate that the application successfully parsed the uploaded record and generated basic sequence statistics.

However, the results should be independently checked against the corresponding reference sequence before being considered verified.

### Reference Database

[NCBI Nucleotide Database](https://www.ncbi.nlm.nih.gov/nuccore/)

Other independent tools can also be used to verify sequence statistics and file compatibility.

---

# 10. Applications in Virology Research

The application can support several stages of viral genome and structural analysis.

| Research Activity | Relevant File Formats |
|---|---|
| Viral genome sequence inspection | FASTA, GenBank |
| Viral gene annotation examination | GFF3, GTF, GFF |
| Viral mutation and variant inspection | VCF |
| Viral sequencing read inspection | FASTQ |
| Viral protein structure inspection | PDB, mmCIF |

For example, a researcher studying SARS-CoV-2 can use the application to:

- Inspect a viral genome in FASTA format.
- Examine annotated genomic features in GenBank or GFF3 format.
- Investigate reported variants in VCF format.
- Inspect viral protein structures in PDB or mmCIF format.

The application provides an initial inspection step before using more advanced tools for genome annotation, sequence comparison, mutation analysis, and structural bioinformatics.

---

# 11. Important Limitations

This application is currently designed for initial file inspection and basic structural validation.

Passing validation does not necessarily establish that:

- A sequence represents the correct biological organism.
- A viral genome is complete or free from contamination.
- Gene annotations are biologically accurate.
- Genetic variants are clinically or functionally significant.
- Protein structures are experimentally correct or biologically representative.

Some advanced format-specific validation rules and biological consistency checks are not yet implemented.

The application should therefore be considered an initial quality-control and file-inspection tool rather than a replacement for comprehensive bioinformatics pipelines.

---

# 12. Future Development

Potential improvements include:

- Advanced FASTA sequence quality assessment.
- User-selectable DNA, RNA, and protein validation.
- More comprehensive GenBank annotation validation.
- Gene and transcript relationship validation in GFF3 and GTF.
- More complete VCF specification and genotype validation.
- FASTQ quality distribution analysis.
- Sequence similarity analysis using BLAST.
- Multiple sequence alignment using MAFFT.
- Viral genome annotation and ORF identification.
- Integration with NCBI databases.
- Downloadable validation reports.
- Support for additional biological file formats.
- Modular architecture with separate validation modules.

---

# 13. Intended Users

This application is intended for:

- Undergraduate and postgraduate biology students.
- MSc and PhD researchers.
- Virologists and microbiologists.
- Bioinformatics beginners.
- Researchers working with genomic and structural biological data.

---

# 14. License

A license has not yet been specified. An appropriate open-source license should be added before distributing the project.

---

# 15. Author and Project Information

**Project:** Genome File Reader & Validator

**Programming Language:** Python

**Interface:** Streamlit

**Main Libraries:** Biopython, Pandas

**Research Domain:** Bioinformatics / Genomics / Virology

**Project Purpose:** Biological data inspection, file parsing, and initial structural validation.

---

**Development Note**

This project is being developed as part of a broader Python-based bioinformatics platform intended to provide accessible tools for genome analysis, microbial genomics, and molecular virology research.