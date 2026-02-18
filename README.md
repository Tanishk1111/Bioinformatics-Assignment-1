# Plasmid Vector Designer

**[Live Web App](https://bioinformatics-assignment-1-nsorywope6q9koslje2bxh.streamlit.app)** · Try it in your browser—no installation required.

A Python CLI tool and **Streamlit web app** that automates the creation of plasmid vectors tailored for specific organisms. It finds the Origin of Replication (ORI) in input sequences, handles marker lookup, and performs plasmid assembly or editing including restriction site logic.

## Features

- **ORI Detection**: Implements GC skew analysis (per Ori-Finder / bacterial oriC literature) with optional DnaA box refinement
- **Input Parsing**: Reads FASTA genomes/plasmids and comma-separated Design.txt
- **Marker Database**: Uses `markers.tab` for restriction enzyme recognition sequences
- **Edit Mode**: Modifies existing plasmids (e.g. pUC19) to match design—removes restriction sites not in the MCS list
- **Assembly Mode**: For genomes, finds ORI, extracts it, and assembles with markers and MCS
- **Web App**: Streamlit UI with file upload, plasmid map visualization, and download

## Requirements

- **CLI**: Python 3.10+ (stdlib only)
- **Web App**: `pip install -r requirements.txt` (streamlit, biopython, matplotlib, dna_features_viewer)

## Quick Start (Web App)

```bash
# Create venv and install
python -m venv venv
venv\Scripts\activate          # Windows
# source venv/bin/activate      # Linux/Mac
pip install -r requirements.txt

# Run the app
streamlit run app.py
```

Then open http://localhost:8501. Use **"Use demo files (pUC19 test case)"** to try it without uploading.

## CLI Usage

```bash
python plasmid_designer.py -i Input.Fa -d Design.txt -m markers.tab -o Output.Fa
```

### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `-i, --input` | Input.Fa | Input FASTA (genome or plasmid) |
| `-d, --design` | Design.txt | Design specification file |
| `-m, --markers` | markers.tab | Markers/enzyme database |
| `-o, --output` | Output.Fa | Output FASTA file |
| `--gene-db` | — | Optional: gene sequences (name<TAB>sequence) for assembly mode |

### Design File Format

Comma-separated `FeatureName, DisplayName`:

```
BamHI_site, BamHI
HindIII_site, HindIII
AmpR_gene, Ampicillin
ori_pMB1, High_Copy_Replication
```

- **MCS sites**: Features ending in `_site` define the desired restriction sites. Sites present in the input but *not* in the design are removed.
- **Markers**: Antibiotic resistance or screening genes (e.g. `AmpR_gene`, `lacZ_alpha`).
- **ORI**: Origin name (e.g. `ori_pMB1`).

## Test Case: pUC19

```bash
python plasmid_designer.py -i pUC19.fa -d Design_pUC19.txt -m markers.tab -o Output.Fa
```

`Design_pUC19.txt` specifies an MCS without EcoRI. The tool edits pUC19 to remove the EcoRI site (GAATTC) by mutating one base, producing `Output.Fa` with no EcoRI recognition site.

## ORI Algorithm

1. **GC Skew**: Cumulative (G−C) along the sequence; the minimum typically marks oriC.
2. **DnaA Boxes**: Optional refinement using 9-mer consensus (e.g. TTATCCACA for E. coli) near the GC skew minimum.

## Deploy to Streamlit Cloud

1. Push this repo to GitHub.
2. Go to [share.streamlit.io](https://share.streamlit.io), sign in with GitHub.
3. New app → select repo, set main file to `app.py`.
4. Deploy. Share the live link in your submission.

## Error Handling

- Missing input/design files produce clear errors.
- Requested markers not in the gene database (assembly mode) raise readable errors.
- Restriction enzymes not in `markers.tab` fall back to the built-in enzyme table.
