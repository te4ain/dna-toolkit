# DNA Sequence Analysis Toolkit

A Python-based bioinformatics toolkit for DNA sequence analysis with an interactive Streamlit web interface. Designed for exploring fundamental molecular biology operations — from nucleotide statistics to pairwise sequence alignment.

## Features

- **Sequence Analysis** — GC content, nucleotide frequency, molecular weight estimation
- **ORF Finder** — Scan all three reading frames for open reading frames (ATG to stop codon)
- **Pairwise Alignment** — Needleman-Wunsch global alignment implemented from scratch with numpy
- **Transcription & Translation** — DNA to RNA to protein using the standard genetic code
- **FASTA Parser** — Upload or paste multi-sequence FASTA files
- **Interactive Dashboard** — Plotly charts, sortable tables, and side-by-side layouts

## Bioinformatics Concepts

| Concept | Description |
|---|---|
| **GC Content** | Percentage of guanine + cytosine bases. Higher GC correlates with greater thermal stability of the DNA double helix. |
| **Open Reading Frame (ORF)** | A stretch of DNA beginning with a start codon (ATG) and ending with a stop codon (TAA, TAG, TGA) that could encode a protein. |
| **Needleman-Wunsch** | A dynamic programming algorithm for global sequence alignment. Builds an (m+1)x(n+1) scoring matrix and traces back the optimal path to align two sequences end-to-end. |
| **Reverse Complement** | The sequence formed by complementing each base (A<->T, G<->C) and reversing the result. Represents the antiparallel strand of DNA. |
| **Transcription** | Conversion of DNA to messenger RNA by replacing thymine (T) with uracil (U). |
| **Translation** | Decoding RNA into a protein chain using the codon table — each triplet of nucleotides maps to one amino acid. |

## Tech Stack

- **Python 3.10+**
- **Streamlit** — web framework for the interactive dashboard
- **Plotly** — charts and visualizations
- **NumPy** — matrix operations for the alignment algorithm
- **Pandas** — tabular data handling
- **Biopython** — bioinformatics utilities (available for extended use)

## Setup

```bash
# Clone the repository
git clone https://github.com/boujeepants24/dna-toolkit.git
cd dna-toolkit

# Install dependencies
pip install -r requirements.txt

# Run the dashboard
streamlit run app.py
```

## Usage

1. Launch the app with `streamlit run app.py`
2. Upload a FASTA file or paste a raw DNA sequence in the sidebar
3. Navigate between tabs to explore different analyses
4. Adjust parameters (e.g., minimum ORF length, alignment scoring) interactively

## Screenshot

<!-- Add a screenshot of the running dashboard here -->
![Dashboard Screenshot](screenshot.png)

## Project Structure

```
dna-toolkit/
  analyzer.py        Core analysis functions
  alignment.py       Needleman-Wunsch pairwise alignment
  app.py             Streamlit web interface
  sample_data/
    sample.fasta     Example sequences (BRCA1, GFP, Insulin)
  requirements.txt
  .gitignore
  README.md
```

## License

MIT
