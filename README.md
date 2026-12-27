# 🧬 Digital Parasite Twin (DPT)

**A Multi-Omics Computational Framework for *Plasmodium falciparum* Analysis and Drug Target Prioritization**

[![Python](https://img.shields.io/badge/Python-3.8%2B-blue.svg)](https://www.python.org/)
[![Streamlit](https://img.shields.io/badge/Streamlit-1.20%2B-red.svg)](https://streamlit.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

## 📖 Overview
The **Digital Parasite Twin (DPT)** is a comprehensive computational query and analytical engine designed to interface with a relational SQLite database containing multi-omics data for *Plasmodium falciparum*. Moving beyond simple data retrieval, this Python-based tool transforms raw genomic, transcriptomic, proteomic, and structural data into an interactive "Digital Twin." 

It enables researchers to perform batch multi-gene querying, visualize life-cycle expression dynamics, calculate molecular transitions between developmental stages, and execute a multi-parametric algorithm to prioritize novel drug targets.

## ✨ Key Features
- **Multi-Gene Batch Querying:** Seamlessly accepts multiple PlasmoDB Gene IDs simultaneously for comparative profiling.
- **Identifier-Agnostic Querying:** Seamlessly accepts PlasmoDB Gene IDs, Genome/Chromosome IDs, UniProt Protein IDs, and NCBI Accessions.
- **Multi-Omics Integration:** Retrieves and integrates data across 9 distinct relational tables (Genomics, Transcriptomics, Proteomics, Structural Biology, Interactomics, and Pathways).
- **Interactive GUI:** A Streamlit-based graphical interface with 11 specialized tabs for data exploration.
- **Interactive CLI:** User-friendly Command-Line Interface for real-time data exploration.
- **Life-Cycle Expression Profiling:** Maps gene expression dynamics across the intra-erythrocytic developmental cycle.
- **Molecular Transition Modeling:** Calculates quantitative differential expression between specific parasite life stages.
- **Advanced Analytics:** Built-in analytical engine (`analysis_engine.py`) for calculating stage-specificity (Tau), PPI network topology, and pathway enrichment.
- **Publication-Ready Visualizations:** Generates interactive Volcano plots for differential expression, heatmaps for stage-specific transitions, and bipartite Gene-to-Pathway networks.
- **Drug Target Prioritization:** Ranks potential therapeutic targets using a composite scoring system based on expression specificity, network centrality, structural confidence (AlphaFold pLDDT), and physicochemical druggability.
- **Robust Data Handling:** Implements custom UTF-8/Windows-1252 decoding fallbacks to safely process complex biological characters across different operating systems.

## 🛠️ Prerequisites & Installation

### Requirements
- **Python:** 3.8 or higher
- **Core Dependencies:** 
  - `streamlit` (for the GUI)
  - `pandas`, `numpy` (for data manipulation)
  - `plotly`, `networkx` (for interactive visualizations)
  - `scipy` (for statistical enrichment tests)
  - `sqlite3` (built-in Python standard library)

### Setup
1. Clone the repository:
   ```bash
   git clone https://github.com/YOUR_USERNAME/Digital_Malaria_Organoid.git
   cd Digital_Malaria_Organoid
	```
2. Install the required Python packages. e.g.,:
	 ```bash
      pip install streamlit pandas numpy plotly networkx scipy
	  ```
3. **Database Setup:** 
   Ensure the `digital_parasite_twin.db` SQLite database file is placed in the root directory of the project. *(Note: Due to GitHub file size limits, the `.db` file is not included in this repository and must be generated using the accompanying data import scripts or provided by the author).*
 
###🚀 Usage
The project provides two distinct interfaces for interacting with the Digital Parasite Twin:

1. Graphical User Interface (Recommended)

To launch the interactive Streamlit application, run:
	```bash
	streamlit run dpt_app_v1.py
	```
Features:
Batch Search: Enter multiple gene IDs (comma-separated) to compare profiles side-by-side.
Analytics & QC Tab: Generate Volcano plots for stage transitions and view PPI network metrics.
Pathways Tab: Visualize Gene-to-KEGG bipartite networks.	

2. Command-Line Interface (CLI)

For terminal-based querying and rapid data retrieval:

	```bash
	python dpt_query01.py
	```

Commands:
Once the engine is running, you can input the following commands:

| Command / Input | Description | Example |
| :--- | :--- | :--- |
| **Gene ID** | Retrieves full multi-omics profile for a specific gene. | `PF3D7_0100100` |
| **Genome ID** | Retrieves genome annotation and lists all genes on the chromosome. | `Pf3D7_01_v3` |
| **Protein ID** | Retrieves protein-specific data and maps back to the parent gene. | `Q8I5Q4` |
| **`rank`** or **`targets`** | Executes the Drug Target Prioritization algorithm and displays the top 10 ranked genes. | `rank` |
| **`exit`** | Closes the application. | `exit` |

###📂 Project Structure
```
Digital_Malaria_Organoid/
│
├── dpt_app_v1.py      			# Main Streamlit GUI (Multi-gene, Visualizations, Analytics)
├── dpt_analysis_engine_v1.py   # Backend analytical functions (Enrichment, PPI metrics, Tau)
├── dpt_query01.py           	# CLI query engine and text-based reporting
├── digital_parasite_twin.db 	# SQLite relational database (Not in repo)
├── .gitignore               	# Ignores .db, .csv, and environment files
├── LICENSE                  	# MIT License
└── README.md                	# Project documentation```

###🧬 Detailed Module Functionality

1. **dpt_app_v1.py (Graphical Interface)**
The unified frontend that integrates data retrieval with the analytical engine. It features a robust batch-fetching architecture that queries the database once per table, even when multiple genes are requested. It provides 11 interactive tabs covering everything from basic gene identity to advanced stage-comparison and pathway enrichment.

2. **dpt_analysis_engine_v1.py (Analytical Backend)**
The core analytical brain of the DPT. It utilizes Common Table Expressions (CTEs) and NetworkX to compute:
	=>Stage-Specificity (Tau): Quantifies how restricted a gene's expression is to a specific developmental stage.
	=>PPI Topology: Calculates degree centrality and betweenness centrality for protein interaction networks.
	=>Pathway Enrichment: Performs hypergeometric tests with Benjamini-Hochberg adjustment to identify over-represented biological pathways.
	=>Stage Contrasts: Fetches and visualizes pre-calculated differential expression results (log2FC and p-values) for specific developmental transitions.
	
3. **dpt_query01.py (Command-Line Interface)**
The foundational script for rapid, text-based data retrieval. It acts as a router, analyzing input strings to determine if they are Gene, Genome, or Protein identifiers, and routes the query to the appropriate SQL execution function. Basically it is the core logic of the Digital Parasite Twin. The script is modularized into the following functional blocks:

A. Data Retrieval & Identifier Resolution
The `identify_query_type()` function acts as a router, analyzing the input string to determine if it is a Gene (`PF3D7_...`), Genome (`Pf3D7_...`), or Protein (`P/Q/O...`) identifier. It then routes the query to the appropriate SQL execution function, ensuring accurate data extraction from the `Gene_Information`, `Genome_Annotation`, or `Proteome` tables.

B. Integrated Multi-Omics Profiling
The `search_gene()` and `integrated_gene_profile()` functions perform complex SQL `JOIN` operations across multiple tables. Instead of returning fragmented data, they synthesize a unified molecular profile for a given gene, combining:
- Genomic coordinates and functional descriptions.
- Transcriptomic expression values.
- Proteomic physicochemical properties.
- AlphaFold structural confidence scores (pLDDT).
- Gene Ontology (GO) terms and metabolic pathway associations.

C. Life-Cycle Expression & Molecular Transitions
The `stage_profile()` function extracts transcriptomic data mapped to the `Developmental_Stage` table, providing a chronological view of gene expression during the parasite's intra-erythrocytic cycle. 

Furthermore, the `compare_stages()` function utilizes self-referential SQL joins to calculate **molecular transitions**. By comparing the `Expression_Value` of a single gene across two distinct `Stage_ID`s, it quantifies the differential expression (upregulation or downregulation) as the parasite transitions between biological states (e.g., Ring to Trophozoite).

D. Analytical Module: Drug Target Prioritization
The `rank_drug_targets()` function transforms the system from a retrieval tool into an analytical engine. It executes a Common Table Expression (CTE) SQL query to calculate a composite **Overall Score** for every gene in the database based on four normalized metrics:

1. **Stage Specificity (25%):** Calculated from the maximum `Fold_Change` in transcriptomic data. High fold-change indicates tight developmental regulation, a desirable trait for stage-specific drug targeting.
2. **Network Score (25%):** Derived from the node degree in the `Protein_Interaction` table. Highly connected proteins (hubs) are often essential for parasite survival.
3. **Structure Confidence (25%):** Based on the AlphaFold `pLDDT` score from the `Protein_Structure` table. High confidence structures are prioritized for Structure-Based Drug Design (SBDD).
4. **Druggability (25%):** A heuristic score based on `Protein_Length_AA` from the `Proteome` table. Proteins falling within the 200–800 amino acid range are assigned the highest druggability score, as they are statistically more likely to possess viable binding pockets and be amenable to small-molecule inhibition.

###🗄️ Database Schema Overview
The underlying SQLite database (digital_parasite_twin.db) consists of 14 relational tables:

#Core Multi-Omics Tables:
1. **Gene_Information:** Core genomic coordinates, gene types, and descriptions.
2. **Genome_Annotation:** Chromosome/contig metadata and assembly statistics.
3. **Transcriptome:** Stage-specific RNA-seq expression data (TPM, Fold Change, P-values).
4. **Proteome:** Protein sequences, molecular weights, and subcellular localization.
5. **Protein_Structure:** PDB and AlphaFold structural models, resolution, and pLDDT scores.
6. **Functional_Annotation:** GO terms, EC numbers, Pfam domains, and InterPro IDs.
7. **Protein_Interaction:** Protein-protein interaction networks and combined confidence scores.
8. **Metabolic_Pathway:** Pathway database mappings (KEGG, Reactome) and enzyme functions.
9. **Developmental_Stage:** Ontology mapping for parasite life-cycle phases.

#Advanced Analytical Tables:
10. **Expression_Contrast:** Pre-calculated differential expression results (log2FC, p-values) for specific stage transitions.
11. **Stage_Transition:** Definitions and descriptions of biological transitions between developmental stages.
12. **Pathway_Gene:** Dedicated mapping table linking genes to specific pathway records and evidence sources.
13. **Pathway_Enrichment_Results:** Pre-computed statistical enrichment results for pathway analysis.
14. **Sample_Metadata:** Experimental metadata and provenance for transcriptomic samples.

###📝 Academic Citation & Thesis Context
This computational engine was developed as part of the **Digital Malaria Organoid** project. It serves as the foundational bioinformatics pipeline for querying and analyzing the *Plasmodium falciparum* Digital Parasite Twin. 

If you use this code or the underlying database architecture in your research, please cite the associated thesis/publication:
> *[Digital Malaria Organoid (DMO): Development of a computationally models that interactions among the parasite, human host tissues, immune system, and antimalarial interventions, James SA, Kaduna State University, 2026]*

## 📄 License
This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
