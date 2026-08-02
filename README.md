# cell_annotation

A tool for annotating cell clusters in single-cell RNA-seq (scRNA-seq) data using large language models (LLMs). It leverages consensus-based annotation across multiple models to assign cell type labels to identified clusters.

## Description

This repository provides pipelines for automated cell type annotation of scRNA-seq clustering results. It supports two input formats:

- **`.h5ad` files** (AnnData format) — raw or preprocessed single-cell expression matrices, with optional Leiden clustering already performed.
- **CSV files** containing pre-computed marker genes per cluster.

The core annotation engine is powered by the `mllmcelltype` package, which queries LLM APIs to classify cell clusters based on their top marker genes and returns consensus annotations.

## Features

- Automatic preprocessing of `.h5ad` files (normalization, log-transformation, PCA, Leiden clustering)
- Marker gene extraction from ranked gene groups
- Consensus annotation using multiple LLM model calls with configurable thresholds
- Output in structured JSON format including consensus labels, proportions, entropy, and model-level annotations

## Installation

1. Clone the repository:
   ```bash
   git clone https://github.com/ZYM66/cell_annotation.git
   cd cell_annotation
   ```

2. Install the required Python packages:
   ```bash
   pip install scanpy mllmcelltype python-dotenv pandas
   ```

3. Set up your API key by creating a `.env` file in the project root:
   ```
   API_KEY=your_api_key_here
   ```

## Usage

### Annotating from an `.h5ad` file

Edit `analyse_h5ad.py` to point to your data file and configure parameters, then run:

```bash
python analyse_h5ad.py
```

This script will:
1. Load the `.h5ad` file
2. Perform Leiden clustering if not already present
3. Compute rank genes per cluster
4. Run consensus annotation and save results to `./data/output_cortex.json`

### Annotating from a marker gene CSV

Prepare a CSV file where rows represent clusters and columns represent marker genes (e.g., `data/example.csv`). Then run:

```bash
python analyse_marked.py
```

This will output consensus annotations to `./data/output.json`.

### Configuration

Key parameters can be adjusted in the scripts:

| Parameter | Description |
|-----------|-------------|
| `models` | List of LLM models to query for annotation |
| `consensus_threshold` | Minimum agreement proportion to accept a consensus label |
| `species` | Organism species (e.g., `"human"`, `"mouse"`) |
| `tissue` | Tissue context for annotation (e.g., `"cortex"`, `"lung"`) |
| `keep_gene_count` | Number of top marker genes to use per cluster |

## Output Format

Results are saved as JSON files containing:

- **`consensus`** — Final agreed-upon cell type labels per cluster
- **`consensus_proportion`** — Proportion of models agreeing on each label
- **`entropy`** — Entropy score per cluster (lower = more consensus)
- **`model_annotations`** — Individual model predictions per cluster
- **`metadata`** — Timestamp, models used, species, tissue, and thresholds

## Example Data

Sample input and output files are provided in the `data/` directory for reference and testing.
