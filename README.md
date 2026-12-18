# Digital Parasite Twin (DPT) Query Engine

**A Multi-Omics Computational Framework for *Plasmodium falciparum* Analysis and Drug Target Prioritization**

## 📖 Overview
The **Digital Parasite Twin (DPT)** is a computational query engine designed to interface with a relational SQLite database containing multi-omics data for *Plasmodium falciparum*. Moving beyond simple data retrieval, this Python-based tool transforms raw genomic, transcriptomic, proteomic, and structural data into an interactive "Digital Twin." 

It enables researchers to query specific biological identifiers, visualize life-cycle expression dynamics, calculate molecular transitions between developmental stages, and execute a multi-parametric algorithm to prioritize novel drug targets.

## ✨ Key Features
- **Identifier-Agnostic Querying:** Seamlessly accepts PlasmoDB Gene IDs, Genome/Chromosome IDs, UniProt Protein IDs, and NCBI Accessions.
- **Multi-Omics Integration:** Retrieves and integrates data across 9 distinct relational tables (Genomics, Transcriptomics, Proteomics, Structural Biology, Interactomics, and Pathways).
- **Life-Cycle Expression Profiling:** Maps gene expression dynamics across the intra-erythrocytic developmental cycle.
- **Molecular Transition Modeling:** Calculates quantitative differential expression between specific parasite life stages.
- **Drug Target Prioritization Algorithm:** Ranks potential therapeutic targets using a composite scoring system based on stage-specificity, network centrality, structural confidence (AlphaFold pLDDT), and physicochemical druggability.
- **Interactive CLI:** User-friendly Command-Line Interface for real-time data exploration.

## 🛠️ Prerequisites & Installation

### Requirements
- **Python:** 3.8 or higher
- **Dependencies:** 
  - `pandas` (for data manipulation and tabular output)
  - `sqlite3` (built-in Python standard library)

### Setup
1. Clone the repository:
   ```bash
   git clone https://github.com/YOUR_USERNAME/digital-parasite-twin.git
   cd digital-parasite-twin
   ```
2. Install the required Python packages:
   ```bash
   pip install pandas
   ```
3. **Database Setup:** 
   Ensure the `digital_parasite_twin.db` SQLite database file is placed in the root directory of the project. *(Note: Due to GitHub file size limits, the `.db` file is not included in this repository and must be generated using the accompanying data import scripts or provided by the author).*

## 🚀 Usage

To launch the interactive Query Engine, run the following command in your terminal:

```bash
python dpt_query_v1.py
```

### Command-Line Interface (CLI) Commands

Once the engine is running, you can input the following commands:

| Command / Input | Description | Example |
| :--- | :--- | :--- |
| **Gene ID** | Retrieves full multi-omics profile for a specific gene. | `PF3D7_0100100` |
| **Genome ID** | Retrieves genome annotation and lists all genes on the chromosome. | `Pf3D7_01_v3` |
| **Protein ID** | Retrieves protein-specific data and maps back to the parent gene. | `Q8I5Q4` |
| **`rank`** or **`targets`** | Executes the Drug Target Prioritization algorithm and displays the top 10 ranked genes. | `rank` |
| **`exit`** | Closes the application. | `exit` |

## 🧬 Detailed Functionality of `dpt_query_v1.py`

The core logic of the Digital Parasite Twin is encapsulated within `dpt_query01.py`. The script is modularized into the following functional blocks:

### 1. Data Retrieval & Identifier Resolution
The `identify_query_type()` function acts as a router, analyzing the input string to determine if it is a Gene (`PF3D7_...`), Genome (`Pf3D7_...`), or Protein (`P/Q/O...`) identifier. It then routes the query to the appropriate SQL execution function, ensuring accurate data extraction from the `Gene_Information`, `Genome_Annotation`, or `Proteome` tables.

### 2. Integrated Multi-Omics Profiling
The `search_gene()` and `integrated_gene_profile()` functions perform complex SQL `JOIN` operations across multiple tables. Instead of returning fragmented data, they synthesize a unified molecular profile for a given gene, combining:
- Genomic coordinates and functional descriptions.
- Transcriptomic expression values.
- Proteomic physicochemical properties.
- AlphaFold structural confidence scores (pLDDT).
- Gene Ontology (GO) terms and metabolic pathway associations.

### 3. Life-Cycle Expression & Molecular Transitions
The `stage_profile()` function extracts transcriptomic data mapped to the `Developmental_Stage` table, providing a chronological view of gene expression during the parasite's intra-erythrocytic cycle. 

Furthermore, the `compare_stages()` function utilizes self-referential SQL joins to calculate **molecular transitions**. By comparing the `Expression_Value` of a single gene across two distinct `Stage_ID`s, it quantifies the differential expression (upregulation or downregulation) as the parasite transitions between biological states (e.g., Ring to Trophozoite).

### 4. Analytical Module: Drug Target Prioritization
The `rank_drug_targets()` function transforms the system from a retrieval tool into an analytical engine. It executes a Common Table Expression (CTE) SQL query to calculate a composite **Overall Score** for every gene in the database based on four normalized metrics:

1. **Stage Specificity (25%):** Calculated from the maximum `Fold_Change` in transcriptomic data. High fold-change indicates tight developmental regulation, a desirable trait for stage-specific drug targeting.
2. **Network Score (25%):** Derived from the node degree in the `Protein_Interaction` table. Highly connected proteins (hubs) are often essential for parasite survival.
3. **Structure Confidence (25%):** Based on the AlphaFold `pLDDT` score from the `Protein_Structure` table. High confidence structures are prioritized for Structure-Based Drug Design (SBDD).
4. **Druggability (25%):** A heuristic score based on `Protein_Length_AA` from the `Proteome` table. Proteins falling within the 200–800 amino acid range are assigned the highest druggability score, as they are statistically more likely to possess viable binding pockets and be amenable to small-molecule inhibition.

## 🗄️ Database Schema Overview

The underlying SQLite database (`digital_parasite_twin.db`) consists of 9 relational tables:

1. **`Gene_Information`**: Core genomic coordinates, gene types, and descriptions.
2. **`Genome_Annotation`**: Chromosome/contig metadata and assembly statistics.
3. **`Transcriptome`**: Stage-specific RNA-seq expression data (TPM, Fold Change, P-values).
4. **`Proteome`**: Protein sequences, molecular weights, and subcellular localization.
5. **`Protein_Structure`**: PDB and AlphaFold structural models, resolution, and pLDDT scores.
6. **`Functional_Annotation`**: GO terms, EC numbers, Pfam domains, and InterPro IDs.
7. **`Protein_Interaction`**: Protein-protein interaction networks and combined confidence scores.
8. **`Metabolic_Pathway`**: Pathway database mappings (KEGG, Reactome) and enzyme functions.
9. **`Developmental_Stage`**: Ontology mapping for parasite life-cycle phases (e.g., IDOMAL terms).

## 📂 Project Structure

```text
digital-parasite-twin/
│
├── dpt_query01.py          # Main Python query engine and CLI
├── digital_parasite_twin.db # SQLite relational database (Not in repo)
├── .gitignore              # Ignores .db and .csv files
└── README.md               # Project documentation
```

## 📝 Academic Citation & Thesis Context
This computational engine was developed as part of the **Digital Malaria Organoid** project. It serves as the foundational bioinformatics pipeline for querying and analyzing the *Plasmodium falciparum* Digital Parasite Twin. 

If you use this code or the underlying database architecture in your research, please cite the associated thesis/publication:
> *[Digital Malaria Organoid (DMO): Development of a computationally models that interactions among the parasite, human host tissues, immune system, and antimalarial interventions, James SA, Kaduna State University, 2026]*

## 📄 License
This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

***