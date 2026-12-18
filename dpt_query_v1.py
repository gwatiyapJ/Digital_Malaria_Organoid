"""
Digital Parasite Twin
Python Query Engine

Version: 1.0
Purpose:
    Query and integrate Tables 1-9 of the
    Plasmodium falciparum Digital Parasite Twin.

Supported queries:
    - Gene_ID
    - Genome_ID
    - Protein_ID
    - Transcript_ID

Example:
    PF3D7_0100100
    Pf3D7_01_v3
    Pf7G8_01
    CM019769.1
"""

import sqlite3
import pandas as pd
import json
from pathlib import Path


# ============================================================
# CONFIGURATION
# ============================================================

DATABASE = Path(   
    "digital_parasite_twin.db" 
)


# ============================================================
# DATABASE CONNECTION
# ============================================================

def get_connection():

    if not DATABASE.exists():

        raise FileNotFoundError(
            f"Database not found: {DATABASE}"
        )

    conn = sqlite3.connect(
        DATABASE
    )

    conn.row_factory = sqlite3.Row

    conn.execute(
        "PRAGMA foreign_keys = ON"
    )

    return conn


# ============================================================
# GENERIC QUERY FUNCTION
# ============================================================

def execute_query(
        sql,
        parameters=()
):

    conn = get_connection()

    try:

        dataframe = pd.read_sql_query(
            sql,
            conn,
            params=parameters
        )

    finally:

        conn.close()

    return dataframe


# ============================================================
# DETERMINE QUERY TYPE
# ============================================================

def identify_query_type(query):

    query = query.strip()

    # PlasmoDB gene IDs
    if query.upper().startswith("PF3D7_"):

        return "gene"

    # Chromosome/genome identifiers
    if query.startswith("Pf3D7_"):

        return "genome"

    if query.startswith("Pf7G8_"):

        return "genome"

    # NCBI accession
    if query.startswith("CM"):

        return "genome"

    # UniProt-like accession
    if query.startswith(
        ("P", "Q", "O")
    ) and len(query) >= 6:

        return "protein"

    return "unknown"


# ============================================================
# GENE INFORMATION
# TABLE 1
# ============================================================

def get_gene_information(
        gene_id
):

    sql = """

    SELECT
        Gene_ID,
        Genome_ID,
        Gene_Name,
        Gene_Type,
        Description,
        Chromosome,
        Start_Position,
        End_Position,
        Strand,
        Gene_Length,
        CDS_Length,
        Transcript_ID,
        Protein_ID,
        Source_Database

    FROM Gene_Information

    WHERE Gene_ID = ?

    """

    return execute_query(
        sql,
        (gene_id,)
    )


# ============================================================
# GENOME INFORMATION
# TABLE 2
# ============================================================

def get_genome_information(
        genome_id
):

    sql = """

    SELECT
        Genome_ID,
        Organism,
        Strain_Isolate,
        Genome_Type,
        Chromosome_Contig,
        Assembly,
        Accession,
        Sequence_Length,
        GC_Content,
        Gene_Count,
        Source_Database,
        Source_URL,
        Annotation_Version,
        Date_Retrieved

    FROM Genome_Annotation

    WHERE Genome_ID = ?

    """

    return execute_query(
        sql,
        (genome_id,)
    )


# ============================================================
# GENES ON A GENOME
# TABLE 1
# ============================================================

def get_genes_by_genome(
        genome_id
):

    sql = """

    SELECT
        Gene_ID,
        Gene_Name,
        Gene_Type,
        Description,
        Start_Position,
        End_Position,
        Strand,
        Gene_Length,
        CDS_Length,
        Transcript_ID,
        Protein_ID

    FROM Gene_Information

    WHERE Genome_ID = ?

    ORDER BY Start_Position

    """

    return execute_query(
        sql,
        (genome_id,)
    )


# ============================================================
# TRANSCRIPTOME
# TABLE 3
# ============================================================

def get_transcriptome(
        gene_id
):

    sql = """

    SELECT
        Expression_ID,
        Genome_ID,
        Gene_ID,
        Transcript_ID,
        Stage_ID,
        Stage_Name,
        Life_Cycle_Phase,
        Sample_ID,
        Expression_Value,
        Expression_Unit,
        Fold_Change,
        P_Value,
        Adjusted_P_Value,
        Experiment_ID,
        Data_Source

    FROM Transcriptome
   
    WHERE Gene_ID = ?

    ORDER BY Stage_ID

    """

    return execute_query(
        sql,
        (gene_id,)
    )

# ============================================================
# LIFE CYCLE EXPRESSION PROFILE
# ============================================================
def stage_profile(gene_id):
    sql = """
    SELECT
        t.Gene_ID,
        t.Transcript_ID,
        t.Stage_ID,
        s.Stage_Name,
        s.Life_Cycle_Phase,
        t.Expression_Value,
        t.Expression_Unit,
        t.Fold_Change,
        t.P_Value,
        t.Adjusted_P_Value
    
    FROM Transcriptome t
    
    JOIN Developmental_Stage s
        ON t.Stage_ID = s.Stage_ID
    
    WHERE t.Gene_ID = ?
    
    ORDER BY t.Stage_ID
    
    """
    return execute_query(sql, (gene_id,))

# ============================================================
# STAGE COMPARISON (MOLECULAR TRANSITIONS)
# ============================================================

def compare_stages(
        gene_id,
        stage1,
        stage2
):

    sql = """

    SELECT
        a.Gene_ID,

        a.Expression_Value AS Stage1_Expression,

        b.Expression_Value AS Stage2_Expression,

        (
            b.Expression_Value -
            a.Expression_Value
        ) AS Expression_Difference

    FROM Transcriptome a

    JOIN Transcriptome b
        ON a.Gene_ID = b.Gene_ID

    WHERE a.Gene_ID = ?

      AND a.Stage_ID = ?

      AND b.Stage_ID = ?

    """

    return execute_query(
        sql,
        (
            gene_id,
            stage1,
            stage2
        )
    )

# ============================================================
# PROTEOME
# TABLE 4
# ============================================================

def get_proteome(
        gene_id
):

    sql = """

    SELECT
        Protein_ID,
        Genome_ID,
        Gene_ID,
        Transcript_ID,
        Protein_Name,
        Protein_Length_AA,
        Molecular_Weight,
        Isoelectric_Point,
        UniProt_ID,
        UniProt_Entry_Name,
        Subcellular_Localization,
        Signal_Peptide,
        Transmembrane_Domains,
        Evidence_Level,
        Data_Source

    FROM Proteome

    WHERE Gene_ID = ?

    """

    return execute_query(
        sql,
        (gene_id,)
    )


# ============================================================
# PROTEIN STRUCTURE
# TABLE 5
# ============================================================

def get_structures(
        gene_id
):

    sql = """

    SELECT
        Structure_ID,
        Protein_ID,
        Gene_ID,
        Genome_ID,
        PDB_ID,
        AlphaFold_ID,
        Structure_Type,
        Resolution,
        pLDDT,
        PAE,
        Chain_ID,
        Ligand,
        Binding_Site,
        Catalytic_Residues,
        Structure_URL,
        Data_Source

    FROM Protein_Structure

    WHERE Gene_ID = ?

    """

    return execute_query(
        sql,
        (gene_id,)
    )


# ============================================================
# FUNCTIONAL ANNOTATION
# TABLE 6
# ============================================================

def get_functional_annotation(
        gene_id
):

    sql = """

    SELECT
        Annotation_ID,
        Gene_ID,
        Protein_ID,
        Genome_ID,
        GO_ID,
        GO_Term,
        GO_Category,
        EC_Number,
        InterPro_ID,
        Pfam_ID,
        Protein_Domain,
        Molecular_Function,
        Biological_Process,
        Cellular_Component,
        Annotation_Evidence,
        Data_Source

    FROM Functional_Annotation

    WHERE Gene_ID = ?

    """

    return execute_query(
        sql,
        (gene_id,)
    )


# ============================================================
# PROTEIN-PROTEIN INTERACTION
# TABLE 7
# ============================================================

def get_interactions(
        gene_id
):

    sql = """

    SELECT
        Interaction_ID,
        Genome_ID,
        Protein_A,
        Gene_A,
        Protein_B,
        Gene_B,
        Interaction_Type,
        Experimental_Score,
        Database_Score,
        Coexpression_Score,
        Association_Score,
        Combined_Score,
        Evidence,
        Data_Source

    FROM Protein_Interaction

    WHERE Gene_A = ?
       OR Gene_B = ?

    ORDER BY Combined_Score DESC

    """

    return execute_query(
        sql,
        (gene_id, gene_id)
    )


# ============================================================
# METABOLIC PATHWAYS
# TABLE 8
# ============================================================

def get_pathways(
        gene_id
):

    sql = """

    SELECT
        Pathway_Record_ID,
        Genome_ID,
        Gene_ID,
        Protein_ID,
        Pathway_Database,
        Pathway_ID,
        Pathway_Name,
        Pathway_Class,
        EC_Number,
        Enzyme_Function,
        Stage_ID,
        Stage_Name
    
    FROM Metabolic_Pathway

    WHERE Gene_ID = ?

    """

    return execute_query(
        sql,
        (gene_id,)
    )


# ============================================================
# DEVELOPMENTAL STAGE
# TABLE 9
# ============================================================

def get_developmental_stages():

    sql = """

    SELECT
        Stage_ID,
        Stage_Name,
        Life_Cycle_Phase,
        Biological_Context,
        Major_Biological_Event,
        Description

    FROM Developmental_Stage

    ORDER BY Stage_ID

    """

    return execute_query(
        sql
    )

# ============================================================
# INTEGRATED GENE PROFILE (SINGLE RECORD)
# ============================================================
def integrated_gene_profile(gene_id):
    conn = get_connection()
    sql = """
    SELECT
        g.Gene_ID,
        g.Gene_Name,
        g.Description,
        g.Genome_ID,
        p.Protein_ID,
        p.Protein_Name,
        p.Protein_Length_AA,
        p.UniProt_ID,
        p.Subcellular_Localization,
        s.PDB_ID,
        s.AlphaFold_ID,
        s.pLDDT,
        f.GO_ID,
        f.GO_Term,
        f.GO_Category,
        f.Molecular_Function,
        f.Biological_Process,
        f.Cellular_Component,
        mp.Pathway_ID,
        mp.Pathway_Name,
        mp.Pathway_Class
    FROM Gene_Information g
    LEFT JOIN Proteome p
        ON g.Gene_ID = p.Gene_ID
    LEFT JOIN Protein_Structure s
        ON p.Protein_ID = s.Protein_ID
    LEFT JOIN Functional_Annotation f
        ON g.Gene_ID = f.Gene_ID
    LEFT JOIN Metabolic_Pathway mp
        ON g.Gene_ID = mp.Gene_ID
    WHERE g.Gene_ID = ?
    """
    df = pd.read_sql_query(sql, conn, params=(gene_id,))
    conn.close()
    return df
    
# ============================================================
# INTEGRATED GENE QUERY
# ============================================================

def search_gene(
        gene_id
):

    result = {}

    result["query"] = gene_id

    result["query_type"] = "gene"

    result["gene_information"] = (
        get_gene_information(gene_id)
    )

    result["transcriptome"] = (
        get_transcriptome(gene_id)
    )
# --- ADD THIS LINE HERE ---
    result["stage_profile"] = stage_profile(gene_id)
    
    result["proteome"] = (
        get_proteome(gene_id)
    )

    result["structures"] = (
        get_structures(gene_id)
    )

    result["functional_annotation"] = (
        get_functional_annotation(gene_id)
    )

    result["interactions"] = (
        get_interactions(gene_id)
    )

    result["pathways"] = (
        get_pathways(gene_id)
    )

# --- ADD THIS BLOCK: Molecular transitions across key stages ---
    stage_transitions = {
        "ring_to_trophozoite": ("IDOMAL:0000655", "IDOMAL:0000656"),
        "trophozoite_to_schizont": ("IDOMAL:0000656", "IDOMAL:0000657"),
        "schizont_to_merozoite": ("IDOMAL:0000657", "IDOMAL:0000654"),
    }
    result["stage_transitions"] = {}
    for label, (s1, s2) in stage_transitions.items():
        result["stage_transitions"][label] = compare_stages(gene_id, s1, s2)
# ---------------------------------------------------------------
    return result

# ============================================================
# INTEGRATED GENOME QUERY
# ============================================================

def search_genome(
        genome_id
):

    result = {}

    result["query"] = genome_id

    result["query_type"] = "genome"

    result["genome_information"] = (
        get_genome_information(
            genome_id
        )
    )

    result["genes"] = (
        get_genes_by_genome(
            genome_id
        )
    )

    return result


# ============================================================
# PROTEIN QUERY
# ============================================================

def search_protein(
        protein_id
):

    sql = """

    SELECT
        Protein_ID,
        Genome_ID,
        Gene_ID,
        Transcript_ID,
        Protein_Name,
        Protein_Length_AA,
        Molecular_Weight,
        Isoelectric_Point,
        UniProt_ID,
        UniProt_Entry_Name,
        Subcellular_Localization,
        Signal_Peptide,
        Transmembrane_Domains,
        Evidence_Level,
        Data_Source

    FROM Proteome

    WHERE Protein_ID = ?
       OR UniProt_ID = ?

    """

    protein = execute_query(
        sql,
        (protein_id, protein_id)
    )

    if protein.empty:

        return {
            "query": protein_id,
            "query_type": "protein",
            "protein": protein
        }

    gene_id = protein.iloc[0]["Gene_ID"]

    return search_gene(
        gene_id
    )


# ============================================================
# MASTER QUERY FUNCTION
# ============================================================

def query_digital_twin(
        query
):

    query = query.strip()

    query_type = identify_query_type(
        query
    )

    if query_type == "gene":

        return search_gene(
            query
        )

    elif query_type == "genome":

        return search_genome(
            query
        )

    elif query_type == "protein":

        return search_protein(
            query
        )

    else:

        return {
            "query": query,
            "query_type": "unknown",
            "message":
                "Identifier type could not be determined."
        }


# ============================================================
# CONVERT DATAFRAME TO JSON
# ============================================================

def dataframe_to_records(
        dataframe
):

    if dataframe.empty:

        return []

    dataframe = dataframe.where(
        pd.notnull(dataframe),
        None
    )

    return dataframe.to_dict(
        orient="records"
    )


# ============================================================
# JSON REPORT
# ============================================================

def generate_json_report(
        query
):

    result = query_digital_twin(
        query
    )

    json_result = {}

    for key, value in result.items():

        if isinstance(
            value,
            pd.DataFrame
        ):

            json_result[key] = (
                dataframe_to_records(
                    value
                )
            )

        else:

            json_result[key] = value

    return json.dumps(
        json_result,
        indent=4,
        default=str
    )


# ============================================================
# HUMAN-READABLE SUMMARY
# ============================================================

def print_gene_report(
        gene_id
):

    result = search_gene(
        gene_id
    )

    print("\n")
    print("=" * 70)
    print("DIGITAL PARASITE TWIN")
    print("=" * 70)

    print(
        f"Query: {gene_id}"
    )

    print("\n--- GENE INFORMATION ---")

    print(
        result["gene_information"].to_string(
            index=False
        )
    )

    print("\n--- TRANSCRIPTOME ---")

    print(
        result["transcriptome"].to_string(
            index=False
        )
    )

# --- ADD THIS BLOCK HERE ---
    print("\n--- LIFE CYCLE EXPRESSION PROFILE ---")
    
    print(result["stage_profile"].to_string(index=False))
# ---------------------------

# --- ADD THIS BLOCK ---
    print("\n--- MOLECULAR TRANSITIONS BETWEEN STAGES ---")
    for label, df in result["stage_transitions"].items():
        print(f"\n  >> {label.replace('_', ' ').upper()}")
        if df.empty:
            print("     No data found for this transition.")
        else:
            print(df.to_string(index=False))
# ----------------------
  
    print("\n--- PROTEOME ---")

    print(
        result["proteome"].to_string(
            index=False
        )
    )

    print("\n--- STRUCTURE ---")

    print(
        result["structures"].to_string(
            index=False
        )
    )

    print("\n--- FUNCTION ---")

    print(
        result[
            "functional_annotation"
        ].to_string(
            index=False
        )
    )

    print("\n--- PROTEIN INTERACTIONS ---")

    print(
        result[
            "interactions"
        ].to_string(
            index=False
        )
    )

    print("\n--- PATHWAYS ---")

    print(
        result[
            "pathways"
        ].to_string(
            index=False
        )
    )

    print("\n")
    print("=" * 70)

# ============================================================
# ANALYTICAL MODULE: DRUG TARGET PRIORITIZATION
# ============================================================
def rank_drug_targets(top_n=10):
    """
    Calculates a composite score for all genes to prioritize drug targets.
    """
    conn = get_connection()
    
    sql = """
    WITH StageSpec AS (
        -- Calculate stage specificity based on max fold change
        SELECT Gene_ID, 
               MIN(MAX(Fold_Change) / 20.0, 1.0) as stage_score
        FROM Transcriptome
        GROUP BY Gene_ID
    ),
    Network AS (
        -- Calculate network score based on interaction count
        SELECT Gene_A as Gene_ID, COUNT(*) as degree
        FROM Protein_Interaction
        GROUP BY Gene_A
    ),
    Struct AS (
        -- Calculate structure score based on AlphaFold pLDDT
        SELECT Gene_ID, MAX(pLDDT) / 100.0 as struct_score
        FROM Protein_Structure
        GROUP BY Gene_ID
    ),
    Drug AS (
        -- Calculate druggability based on protein length (200-800 AA is ideal)
        SELECT Gene_ID,
               CASE
                   WHEN Protein_Length_AA BETWEEN 200 AND 800 THEN 0.9
                   WHEN Protein_Length_AA > 800 THEN 0.6
                   ELSE 0.4
               END as drug_score
        FROM Proteome
    )
    SELECT
        g.Gene_ID as Gene,
        ROUND(COALESCE(ss.stage_score, 0.0), 2) as Stage_Specificity,
        ROUND(COALESCE((n.degree * 1.0 / 10.0), 0.0), 2) as Network_Score,
        ROUND(COALESCE(st.struct_score, 0.0), 2) as Structure,
        ROUND(COALESCE(dr.drug_score, 0.5), 2) as Druggability,
        ROUND(
            (COALESCE(ss.stage_score, 0) * 0.25) +
            (COALESCE((n.degree * 1.0 / 10.0), 0) * 0.25) +
            (COALESCE(st.struct_score, 0) * 0.25) +
            (COALESCE(dr.drug_score, 0.5) * 0.25),
            2
        ) as Overall_Score
    FROM Gene_Information g
    LEFT JOIN StageSpec ss ON g.Gene_ID = ss.Gene_ID
    LEFT JOIN Network n ON g.Gene_ID = n.Gene_ID
    LEFT JOIN Struct st ON g.Gene_ID = st.Gene_ID
    LEFT JOIN Drug dr ON g.Gene_ID = dr.Gene_ID
    ORDER BY Overall_Score DESC
    LIMIT ?
    """
    
    df = pd.read_sql_query(sql, conn, params=(top_n,))
    conn.close()
    return df

# ============================================================
# COMMAND-LINE INTERFACE
# ============================================================

if __name__ == "__main__":

    print(
        "\nDIGITAL PARASITE TWIN QUERY ENGINE"
    )

    print(
        "Enter Gene ID, Genome ID or Protein ID"
    )
    
    print(
        "Type 'rank' or 'targets' to run Drug Target Prioritization"
    )
    
    print(
        "Type 'exit' to quit.\n"
    )

    while True:

        query = input(
            "DPT Query > "
        ).strip()

        if query.lower() == "exit":

            print(
                "Exiting Digital Parasite Twin."
            )

            break

# --- ADD THIS BLOCK FOR TARGET RANKING ---
        if query.lower() in ["rank", "targets", "rank_targets"]:
            print("\n" + "=" * 70)
            print("ANALYZING DRUG TARGET PRIORITIZATION...")
            print("=" * 70)
            try:
                # Get the top 10 targets
                targets_df = rank_drug_targets(top_n=10)
                if targets_df.empty:
                    print("No data available to rank targets.")
                else:
                    print(targets_df.to_string(index=False))
            except Exception as e:
                print(f"[ERROR] {e}")
            print("\n")
            continue
# -----------------------------------------

        if not query:

            continue

        try:

            query_type = identify_query_type(
                query
            )

            print(
                f"\nIdentifier type: {query_type}"
            )

            if query_type == "gene":

                print_gene_report(
                    query
                )

            else:

                result = query_digital_twin(
                    query
                )

                for key, value in result.items():

                    print(
                        f"\n--- {key.upper()} ---"
                    )

                    if isinstance(
                        value,
                        pd.DataFrame
                    ):

                        print(
                            value.to_string(
                                index=False
                            )
                        )

                    else:

                        print(value)

        except Exception as e:

            print(
                f"[ERROR] {e}"
            )