"""
DNA Sequence Analysis Toolkit — Core Functions

Provides functions for parsing FASTA files, computing sequence statistics,
finding open reading frames, and performing transcription/translation.
"""

import re
from typing import Dict, List, Tuple


# Standard codon table (RNA codons -> amino acids)
CODON_TABLE = {
    "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L",
    "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M",
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S",
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "UAU": "Y", "UAC": "Y", "UAA": "*", "UAG": "*",
    "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "UGU": "C", "UGC": "C", "UGA": "*", "UGG": "W",
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGU": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Average molecular weights of nucleotides (Da)
_NUCLEOTIDE_WEIGHTS = {"A": 331.2, "T": 322.2, "G": 347.2, "C": 307.2}

COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}

STOP_CODONS = {"TAA", "TAG", "TGA"}


def read_fasta(filepath: str) -> Dict[str, str]:
    """Parse a FASTA file and return a dict of {header: sequence}."""
    sequences: Dict[str, str] = {}
    current_header = None
    current_seq: list[str] = []

    with open(filepath, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_header is not None:
                    sequences[current_header] = "".join(current_seq)
                current_header = line[1:].strip()
                current_seq = []
            else:
                current_seq.append(line.upper())

    if current_header is not None:
        sequences[current_header] = "".join(current_seq)

    return sequences


def gc_content(sequence: str) -> float:
    """Calculate GC percentage of a DNA sequence."""
    sequence = sequence.upper()
    if len(sequence) == 0:
        return 0.0
    gc_count = sequence.count("G") + sequence.count("C")
    return (gc_count / len(sequence)) * 100


def nucleotide_frequency(sequence: str) -> Dict[str, int]:
    """Count occurrences of each nucleotide (A, T, G, C)."""
    sequence = sequence.upper()
    return {
        "A": sequence.count("A"),
        "T": sequence.count("T"),
        "G": sequence.count("G"),
        "C": sequence.count("C"),
    }


def find_orfs(
    sequence: str, min_length: int = 100
) -> List[Tuple[int, int, int, str]]:
    """
    Find all Open Reading Frames in a DNA sequence.

    Scans all three reading frames on the forward strand for regions
    beginning with ATG and ending at the nearest in-frame stop codon
    (TAA, TAG, TGA).

    Returns a list of tuples: (start, end, length, orf_sequence).
    Positions are 1-based.
    """
    sequence = sequence.upper()
    orfs: List[Tuple[int, int, int, str]] = []

    for frame in range(3):
        i = frame
        while i + 2 < len(sequence):
            codon = sequence[i : i + 3]
            if codon == "ATG":
                # Walk forward looking for a stop codon
                j = i + 3
                while j + 2 < len(sequence):
                    next_codon = sequence[j : j + 3]
                    if next_codon in STOP_CODONS:
                        orf_seq = sequence[i : j + 3]
                        orf_len = len(orf_seq)
                        if orf_len >= min_length:
                            orfs.append((i + 1, j + 3, orf_len, orf_seq))
                        i = j + 3  # continue scanning after stop
                        break
                    j += 3
                else:
                    # No stop codon found — move to next codon
                    i += 3
                    continue
                continue  # already advanced i
            i += 3

    orfs.sort(key=lambda x: x[0])
    return orfs


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    sequence = sequence.upper()
    return "".join(COMPLEMENT.get(nt, nt) for nt in reversed(sequence))


def transcribe(sequence: str) -> str:
    """Transcribe DNA to RNA (T -> U)."""
    return sequence.upper().replace("T", "U")


def translate(rna_sequence: str) -> str:
    """
    Translate an RNA sequence into a protein string.

    Translation starts at the first AUG and stops at the first stop codon.
    If no AUG is found, translates from the beginning.
    """
    rna = rna_sequence.upper()
    start = rna.find("AUG")
    if start == -1:
        start = 0

    protein: list[str] = []
    for i in range(start, len(rna) - 2, 3):
        codon = rna[i : i + 3]
        amino_acid = CODON_TABLE.get(codon, "?")
        if amino_acid == "*":
            break
        protein.append(amino_acid)

    return "".join(protein)


def sequence_stats(sequence: str) -> Dict:
    """
    Compute summary statistics for a DNA sequence.

    Returns a dict with: length, gc_percent, nucleotide_counts,
    and estimated molecular weight (single-stranded DNA).
    """
    sequence = sequence.upper()
    freq = nucleotide_frequency(sequence)
    mol_weight = sum(
        freq.get(nt, 0) * _NUCLEOTIDE_WEIGHTS.get(nt, 0)
        for nt in "ATGC"
    )
    # Subtract water molecules released during polymerization
    if len(sequence) > 1:
        mol_weight -= (len(sequence) - 1) * 18.02

    return {
        "length": len(sequence),
        "gc_percent": round(gc_content(sequence), 2),
        "nucleotide_counts": freq,
        "molecular_weight_da": round(mol_weight, 1),
    }
