"""
DNA Toolkit — Streamlit Web Interface

Interactive dashboard for DNA sequence analysis, ORF finding,
pairwise alignment, and transcription/translation.
"""

import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
import pandas as pd
import tempfile
import os

from analyzer import (
    read_fasta,
    gc_content,
    nucleotide_frequency,
    find_orfs,
    reverse_complement,
    transcribe,
    translate,
    sequence_stats,
)
from alignment import (
    needleman_wunsch,
    compute_identity,
    format_alignment,
)

# ── Page config ──────────────────────────────────────────────────────
st.set_page_config(
    page_title="DNA Toolkit",
    page_icon=":dna:",
    layout="wide",
)

st.title("DNA Sequence Analysis Toolkit")
st.caption("Upload a FASTA file or paste a sequence to get started.")

# ── Sidebar: sequence input ─────────────────────────────────────────
with st.sidebar:
    st.header("Input")
    input_method = st.radio("Choose input method", ["Upload FASTA", "Paste sequence"])

    sequences: dict[str, str] = {}

    if input_method == "Upload FASTA":
        uploaded = st.file_uploader("Upload a FASTA file", type=["fasta", "fa", "fna"])
        if uploaded is not None:
            with tempfile.NamedTemporaryFile(
                delete=False, suffix=".fasta", mode="w"
            ) as tmp:
                tmp.write(uploaded.getvalue().decode("utf-8"))
                tmp_path = tmp.name
            sequences = read_fasta(tmp_path)
            os.unlink(tmp_path)
    else:
        raw = st.text_area(
            "Paste DNA sequence (plain or FASTA)",
            height=200,
            placeholder="ATGCGCTA...",
        )
        if raw.strip():
            if raw.strip().startswith(">"):
                # Parse as inline FASTA
                with tempfile.NamedTemporaryFile(
                    delete=False, suffix=".fasta", mode="w"
                ) as tmp:
                    tmp.write(raw)
                    tmp_path = tmp.name
                sequences = read_fasta(tmp_path)
                os.unlink(tmp_path)
            else:
                clean = "".join(c for c in raw.upper() if c in "ATGC")
                if clean:
                    sequences = {"Manual Input": clean}

    if sequences:
        selected = st.selectbox("Select sequence", list(sequences.keys()))
    else:
        selected = None

# ── Main tabs ────────────────────────────────────────────────────────
tab1, tab2, tab3, tab4 = st.tabs(
    ["Sequence Analysis", "ORF Finder", "Alignment", "Transcription / Translation"]
)

# ── Tab 1: Sequence Analysis ────────────────────────────────────────
with tab1:
    if selected and selected in sequences:
        seq = sequences[selected]
        stats = sequence_stats(seq)

        col1, col2, col3, col4 = st.columns(4)
        col1.metric("Length (bp)", f"{stats['length']:,}")
        col2.metric("GC Content", f"{stats['gc_percent']:.1f}%")
        col3.metric("Mol. Weight", f"{stats['molecular_weight_da']:,.0f} Da")
        col4.metric("Sequences Loaded", len(sequences))

        st.divider()

        chart_col, info_col = st.columns([1, 1])

        with chart_col:
            freq = stats["nucleotide_counts"]
            fig = px.pie(
                names=list(freq.keys()),
                values=list(freq.values()),
                title="Nucleotide Composition",
                color=list(freq.keys()),
                color_discrete_map={
                    "A": "#2ecc71",
                    "T": "#e74c3c",
                    "G": "#3498db",
                    "C": "#f39c12",
                },
            )
            fig.update_traces(textinfo="percent+label+value")
            st.plotly_chart(fig, use_container_width=True)

        with info_col:
            st.subheader("Nucleotide Counts")
            freq_df = pd.DataFrame(
                list(freq.items()), columns=["Nucleotide", "Count"]
            )
            freq_df["Percentage"] = (
                freq_df["Count"] / freq_df["Count"].sum() * 100
            ).round(2)
            st.dataframe(freq_df, use_container_width=True, hide_index=True)

            st.subheader("Reverse Complement (first 100 bp)")
            rc = reverse_complement(seq)
            st.code(rc[:100] + ("..." if len(rc) > 100 else ""), language=None)

        # GC content across all loaded sequences
        if len(sequences) > 1:
            st.subheader("GC Content Comparison")
            gc_data = {h: gc_content(s) for h, s in sequences.items()}
            gc_df = pd.DataFrame(
                list(gc_data.items()), columns=["Sequence", "GC%"]
            )
            fig2 = px.bar(gc_df, x="Sequence", y="GC%", title="GC% by Sequence")
            st.plotly_chart(fig2, use_container_width=True)
    else:
        st.info("Load a sequence using the sidebar to begin analysis.")

# ── Tab 2: ORF Finder ───────────────────────────────────────────────
with tab2:
    if selected and selected in sequences:
        seq = sequences[selected]
        min_len = st.slider(
            "Minimum ORF length (bp)", min_value=30, max_value=500, value=100, step=10
        )
        orfs = find_orfs(seq, min_length=min_len)

        if orfs:
            st.success(f"Found {len(orfs)} ORF(s) with minimum length {min_len} bp.")
            orf_df = pd.DataFrame(
                orfs, columns=["Start", "End", "Length (bp)", "Sequence"]
            )
            orf_df.index += 1
            orf_df.index.name = "ORF #"

            st.dataframe(
                orf_df[["Start", "End", "Length (bp)"]],
                use_container_width=True,
            )

            # ORF map visualization
            fig = go.Figure()
            for idx, (start, end, length, _) in enumerate(orfs):
                fig.add_trace(
                    go.Bar(
                        x=[length],
                        y=[f"ORF {idx + 1}"],
                        base=[start],
                        orientation="h",
                        name=f"ORF {idx + 1}",
                        text=f"{start}-{end} ({length} bp)",
                        hoverinfo="text",
                    )
                )
            fig.update_layout(
                title="ORF Map",
                xaxis_title="Position (bp)",
                yaxis_title="",
                showlegend=False,
                height=max(200, len(orfs) * 50 + 100),
            )
            st.plotly_chart(fig, use_container_width=True)

            # Show selected ORF details
            orf_pick = st.selectbox(
                "Inspect ORF",
                range(1, len(orfs) + 1),
                format_func=lambda x: f"ORF {x} ({orfs[x-1][2]} bp)",
            )
            picked = orfs[orf_pick - 1]
            st.code(picked[3], language=None)
        else:
            st.warning(
                f"No ORFs found with minimum length {min_len} bp. "
                "Try lowering the threshold."
            )
    else:
        st.info("Load a sequence using the sidebar to search for ORFs.")

# ── Tab 3: Alignment ────────────────────────────────────────────────
with tab3:
    st.subheader("Pairwise Global Alignment (Needleman-Wunsch)")

    acol1, acol2 = st.columns(2)
    with acol1:
        seq1_input = st.text_area("Sequence 1", height=120, placeholder="ATGCGC...")
    with acol2:
        seq2_input = st.text_area("Sequence 2", height=120, placeholder="ATGCGC...")

    pcol1, pcol2, pcol3 = st.columns(3)
    with pcol1:
        match_score = st.number_input("Match score", value=1, step=1)
    with pcol2:
        mismatch_score = st.number_input("Mismatch penalty", value=-1, step=1)
    with pcol3:
        gap_score = st.number_input("Gap penalty", value=-2, step=1)

    if st.button("Align", type="primary"):
        s1 = "".join(c for c in seq1_input.upper() if c in "ATGCURYNWSMKHBVD-")
        s2 = "".join(c for c in seq2_input.upper() if c in "ATGCURYNWSMKHBVD-")
        if s1 and s2:
            aligned1, aligned2, score = needleman_wunsch(
                s1, s2, match=match_score, mismatch=mismatch_score, gap=gap_score
            )
            identity = compute_identity(aligned1, aligned2)

            rcol1, rcol2 = st.columns(2)
            rcol1.metric("Alignment Score", score)
            rcol2.metric("Sequence Identity", f"{identity:.1f}%")

            st.text("Alignment:")
            st.code(format_alignment(aligned1, aligned2), language=None)
        else:
            st.error("Please enter two valid sequences.")

# ── Tab 4: Transcription / Translation ──────────────────────────────
with tab4:
    if selected and selected in sequences:
        seq = sequences[selected]

        st.subheader("DNA to RNA (Transcription)")
        rna = transcribe(seq)
        st.code(rna[:300] + ("..." if len(rna) > 300 else ""), language=None)

        st.subheader("RNA to Protein (Translation)")
        protein = translate(rna)
        if protein:
            st.code(protein[:200] + ("..." if len(protein) > 200 else ""), language=None)
            st.caption(f"Protein length: {len(protein)} amino acids")
        else:
            st.warning("No start codon (AUG) found in the sequence.")

        st.subheader("Reverse Complement")
        rc = reverse_complement(seq)
        st.code(rc[:300] + ("..." if len(rc) > 300 else ""), language=None)
    else:
        st.info("Load a sequence using the sidebar to perform transcription/translation.")
