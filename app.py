#!/usr/bin/env python3
"""
Streamlit web app for the Plasmid Vector Designer.
Upload files or use demo data, get a plasmid map visualization + downloadable output.
"""

import tempfile
from pathlib import Path

import streamlit as st
from Bio import SeqIO

# Import our plasmid designer logic
import plasmid_designer

st.set_page_config(page_title="Universal Plasmid Designer", layout="wide")

st.title("🧬 Universal Plasmid Designer")
st.markdown(
    "Upload your genome/plasmid and design files to generate a tailored plasmid. "
    "Uses GC skew + DnaA box analysis for ORI detection and restriction site editing."
)

# Demo mode: use bundled files if available
demo_dir = Path(__file__).parent
demo_files = {
    "input": demo_dir / "pUC19.fa",
    "design": demo_dir / "Design_pUC19.txt",
    "markers": demo_dir / "markers.tab",
}
use_demo = st.checkbox("📁 Use demo files (pUC19 test case)", value=False)

if use_demo:
    if all(f.exists() for f in demo_files.values()):
        st.info("Using pUC19.fa, Design_pUC19.txt, and markers.tab from the repo.")
        input_file = design_file = markers_file = None
    else:
        st.warning("Demo files not found. Please upload files manually.")
        use_demo = False

if not use_demo:
    col1, col2, col3 = st.columns(3)
    with col1:
        input_file = st.file_uploader("Input.Fa (Genome/Plasmid)", type=["fa", "fasta", "fa.gz"])
    with col2:
        design_file = st.file_uploader("Design.txt", type=["txt"])
    with col3:
        markers_file = st.file_uploader("markers.tab", type=["tab", "txt"])

# Determine if we have all inputs
has_inputs = use_demo or (input_file and design_file and markers_file)

if has_inputs:
    if st.button("🚀 Build Plasmid", type="primary"):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            input_path = tmp / "input.fa"
            design_path = tmp / "design.txt"
            markers_path = tmp / "markers.tab"
            output_path = tmp / "output.fa"

            if use_demo:
                input_path.write_text(demo_files["input"].read_text())
                design_path.write_text(demo_files["design"].read_text())
                markers_path.write_text(demo_files["markers"].read_text())
            else:
                input_path.write_bytes(input_file.getvalue())
                design_path.write_bytes(design_file.getvalue())
                markers_path.write_bytes(markers_file.getvalue())

            try:
                plasmid_designer.run(
                    input_path,
                    design_path,
                    markers_path,
                    output_path,
                    gene_db_path=None,
                    silent=True,
                )

                output_content = output_path.read_text()
                record = SeqIO.read(str(output_path), "fasta")
                seq = str(record.seq)
                design = plasmid_designer.parse_design(design_path)

                st.success(f"Plasmid generated successfully! ({len(seq)} bp)")

                if design.get("markers"):
                    st.info(
                        f"🧬 **Backbone features included:** {', '.join(m[1] for m in design['markers'])}"
                    )

                # Plasmid map visualization
                st.subheader("📊 Plasmid Map")
                try:
                    from dna_features_viewer import CircularGraphicRecord, GraphicFeature
                    import matplotlib.pyplot as plt

                    features = []
                    colors = [
                        "#ff6b6b", "#4ecdc4", "#45b7d1", "#96ceb4",
                        "#ffeaa7", "#dfe6e9", "#fd79a8", "#a29bfe",
                    ]
                    for i, enzyme in enumerate(design.get("mcs_sites", [])):
                        positions = plasmid_designer.find_restriction_sites(seq, enzyme)
                        for pos in positions:
                            site_len = len(plasmid_designer.ENZYME_SITES.get(enzyme, "GAATTC"))
                            features.append(
                                GraphicFeature(
                                    start=pos,
                                    end=pos + site_len,
                                    strand=+1,
                                    color=colors[i % len(colors)],
                                    label=enzyme,
                                )
                            )

                    if features:
                        circular = CircularGraphicRecord(
                            sequence_length=len(seq),
                            features=features,
                        )
                    else:
                        st.info("No MCS sites found to display. Map shows plasmid backbone only.")
                        circular = CircularGraphicRecord(sequence_length=len(seq), features=[])

                    ax, _ = circular.plot(figure_width=10)
                    ax.set_title(f"Plasmid ({len(seq)} bp)")
                    st.pyplot(ax.figure)
                    plt.close(ax.figure)

                except ImportError as e:
                    st.warning(
                        "Install `dna_features_viewer` and `matplotlib` for plasmid map: "
                        "`pip install dna_features_viewer matplotlib`"
                    )
                    st.code(f"# {e}")

                # Download button
                st.download_button(
                    "⬇️ Download Output.Fa",
                    output_content,
                    file_name="Output.Fa",
                    mime="text/plain",
                )

            except Exception as e:
                st.error(f"Error: {e}")
                import traceback
                st.code(traceback.format_exc())

else:
    st.info("Please upload all three files (or enable demo mode) to proceed.")
