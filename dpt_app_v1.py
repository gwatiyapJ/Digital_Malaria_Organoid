"""
Digital Parasite Twin (DPT) - Unified Streamlit Application
Phase I-E: Graphical interface, multi-omics exploration, and analytics.
Run: streamlit run dpt_app.py
"""
import os
import sqlite3
from pathlib import Path
from typing import Optional

import pandas as pd
import streamlit as st
import numpy as np
import plotly.express as px
import plotly.graph_objects as go
import networkx as nx

#from analysis_engine import DPTAnalysis

# ---------------------------------------------------------------------
# Page Configuration
# ---------------------------------------------------------------------
st.set_page_config(
    page_title="Digital Parasite Twin",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ---------------------------------------------------------------------
# Database Connection & Encoding Fix
# ---------------------------------------------------------------------
DEFAULT_DB = Path(__file__).parent / "digital_parasite_twin.db"
DB_PATH = Path(os.getenv("DPT_DB_PATH", str(DEFAULT_DB)))

from analysis_engine import DPTAnalysis

# Initialize the analytical engine
engine = DPTAnalysis(DB_PATH)

TABLES = {
    "genome": "Genome_Annotation",
    "gene": "Gene_Information",
    "transcriptome": "Transcriptome",
    "proteome": "Proteome",
    "structure": "Protein_Structure",
    "function": "Functional_Annotation",
    "ppi": "Protein_Interaction",
    "pathway": "Metabolic_Pathway",
    "stage": "Developmental_Stage",
}

def decode_text(b):
    """Fallback decoder to handle Windows-1252 characters (like ♦) in SQLite."""
    if isinstance(b, bytes):
        try:
            return b.decode("utf-8")
        except UnicodeDecodeError:
            return b.decode("cp1252", errors="replace")
    return b

def get_connection():
    if not DB_PATH.exists():
        return None
    conn = sqlite3.connect(str(DB_PATH), check_same_thread=False)
    conn.row_factory = sqlite3.Row
    conn.text_factory = decode_text  # Prevents UTF-8 decode errors
    conn.execute("PRAGMA foreign_keys = ON")
    return conn

def safe_query(conn, sql: str, params=()) -> pd.DataFrame:
    try:
        return pd.read_sql_query(sql, conn, params=params)
    except (sqlite3.Error, pd.errors.DatabaseError):
        return pd.DataFrame()
        
def make_in_clause(column, values):
    """Creates a safe SQL IN clause for multiple gene IDs."""
    placeholders = ','.join(['?'] * len(values))
    return f"UPPER({column}) IN ({placeholders})", tuple(str(v).upper() for v in values)
# ---------------------------------------------------------------------
# Data Fetching Helpers
# ---------------------------------------------------------------------
def fetch_gene(conn, gene_id: str) -> pd.DataFrame:
    return safe_query(conn, "SELECT * FROM Gene_Information WHERE UPPER(Gene_ID)=UPPER(?)", (gene_id,))

def fetch_genome(conn, genome_id: str) -> pd.DataFrame:
    return safe_query(conn, "SELECT * FROM Genome_Annotation WHERE Genome_ID=?", (genome_id,))

def fetch_related(conn, table_key: str, gene_id: str) -> pd.DataFrame:
    table = TABLES[table_key]
    cols = {r["name"] for r in conn.execute(f'PRAGMA table_info("{table}")')}
    if "Gene_ID" in cols:
        return safe_query(conn, f'SELECT * FROM "{table}" WHERE UPPER(Gene_ID)=UPPER(?)', (gene_id,))
    return pd.DataFrame()

def fetch_ppi(conn, gene_id: str) -> pd.DataFrame:
    table = TABLES["ppi"]
    cols = {r["name"] for r in conn.execute(f'PRAGMA table_info("{table}")')}
    clauses, params = [], []
    if "Gene_A" in cols:
        clauses.append("UPPER(Gene_A)=UPPER(?)"); params.append(gene_id)
    if "Gene_B" in cols:
        clauses.append("UPPER(Gene_B)=UPPER(?)"); params.append(gene_id)
    if not clauses:
        return pd.DataFrame()
    return safe_query(conn, f'SELECT * FROM "{table}" WHERE {" OR ".join(clauses)}', tuple(params))

def fetch_stages(conn) -> pd.DataFrame:
    return safe_query(conn, "SELECT Stage_ID, Stage_Name, Life_Cycle_Phase FROM Developmental_Stage")

# ---------------------------------------------------------------------
# Header & Database Status
# ---------------------------------------------------------------------
st.title("🧬 Digital Parasite Twin")
st.caption("Phase I-E | Multi-omics query, analysis, and visualisation for *Plasmodium falciparum*")

conn = get_connection()
if conn is None:
    st.error(f"Database not found at: `{DB_PATH}`.")
    st.code("Digital_Parasite_Twin/\n├── dpt_app.py\n└── digital_parasite_twin.db")
    st.stop()

missing_tables = [name for name in TABLES.values() if not conn.execute(f"SELECT name FROM sqlite_master WHERE type='table' AND name='{name}'").fetchone()]

with st.sidebar:
    st.header("Database Status")
    st.write(f"**File:** `{DB_PATH.name}`")
    st.write(f"**Tables loaded:** {len(TABLES) - len(missing_tables)}/9")
    if missing_tables:
        st.warning("Missing: " + ", ".join(missing_tables))
    st.divider()
    st.markdown("**Identifier examples**")
    st.code("PF3D7_0100100\nPf3D7_01_v3\nCM019769.1")

# ---------------------------------------------------------------------
# Query Input
# ---------------------------------------------------------------------

with st.form("gene_query_form"):
    st.markdown("Enter one or more gene identifiers (comma-separated or one per line)")
    raw_input = st.text_area(
        "Gene Identifiers",
        value=st.session_state.get("raw_gene_input", "PF3D7_0100200, PF3D7_0100300, PF3D7_0304600"),
        height=100,
        placeholder="e.g. PF3D7_0100200, PF3D7_0100300"
    )
    submitted = st.form_submit_button("Search Genes", type="primary", use_container_width=True)

if submitted:
    st.session_state["raw_gene_input"] = raw_input

# Parse the input into a clean list of unique gene IDs
raw_input = st.session_state.get("raw_gene_input", "")
# Split by comma or newline, strip whitespace, remove empty strings
gene_ids = list(set([g.strip() for g in raw_input.replace('\n', ',').split(',') if g.strip()]))

if not gene_ids:
    st.info("Please enter at least one gene identifier.")
    conn.close()
    st.stop()

# --- BATCH FETCHING ---
# Create the IN clause for all queried genes
placeholders = ','.join(['?'] * len(gene_ids))
in_clause = f"UPPER(Gene_ID) IN ({placeholders})"
params = tuple(str(g).upper() for g in gene_ids)

# Fetch all matching genes at once
all_genes_df = safe_query(conn, f"SELECT * FROM Gene_Information WHERE {in_clause}", params)

if all_genes_df.empty:
    st.warning(f"None of the provided identifiers were found in the database.")
    conn.close()
    st.stop()

# Get the list of genes that ACTUALLY exist in the DB
found_gene_ids = all_genes_df["Gene_ID"].unique().tolist()

# --- GENE SELECTOR UI ---
if len(found_gene_ids) > 1:
    selected_gene = st.selectbox(
        f"Select a gene to view detailed profile ({len(found_gene_ids)} found):", 
        found_gene_ids
    )
else:
    selected_gene = found_gene_ids[0]

# Now, filter all your data for the SELECTED gene
selected_gene_row = all_genes_df[all_genes_df["Gene_ID"].str.upper() == selected_gene.upper()].iloc[0].to_dict()
genome_id = selected_gene_row.get("Genome_ID")

# Fetch related data for ALL queried genes (for efficiency), we will filter in the tabs
genome_df = fetch_genome(conn, str(genome_id)) if pd.notna(genome_id) else pd.DataFrame()

# Fetch batch data for all tabs
transcriptome_df = safe_query(conn, f"SELECT * FROM Transcriptome WHERE {in_clause}", params)
proteome_df = safe_query(conn, f"SELECT * FROM Proteome WHERE {in_clause}", params)
structure_df = safe_query(conn, f"SELECT * FROM Protein_Structure WHERE {in_clause}", params)
function_df = safe_query(conn, f"SELECT * FROM Functional_Annotation WHERE {in_clause}", params)

# PPI requires checking both Gene_A and Gene_B
ppi_df = safe_query(conn, f"SELECT * FROM Protein_Interaction WHERE UPPER(Gene_A) IN ({placeholders}) OR UPPER(Gene_B) IN ({placeholders})", params + params)
pathway_df = safe_query(conn, f"SELECT * FROM Metabolic_Pathway WHERE {in_clause}", params)

# Fetch the full stage reference table (no gene filter needed)
stages_df = safe_query(conn, "SELECT * FROM Developmental_Stage", ())

# Helper to filter dataframes by the selected gene
def filter_for_selected(df):
    if df.empty or "Gene_ID" not in df.columns:
        return df
    return df[df["Gene_ID"].str.upper() == selected_gene.upper()]

# Apply filter
tx_selected = filter_for_selected(transcriptome_df)
prot_selected = filter_for_selected(proteome_df)
struct_selected = filter_for_selected(structure_df)
func_selected = filter_for_selected(function_df)
ppi_selected = filter_for_selected(ppi_df)
path_selected = filter_for_selected(pathway_df)

# Update the header and metrics
st.subheader(f"Gene profile: {selected_gene}")
m1, m2, m3, m4, m5 = st.columns(5)
m1.metric("Genome / contig", str(genome_id) if genome_id else "N/A")
m2.metric("Transcript records", len(tx_selected))
m3.metric("Protein records", len(prot_selected))
m4.metric("Structure records", len(struct_selected))
m5.metric("PPI records", len(ppi_selected))

#--- Summary Metrics ---
st.subheader(f"Gene profile: {selected_gene}")
m1, m2, m3, m4, m5 = st.columns(5)
m1.metric("Genome / contig", str(genome_id) if genome_id else "N/A")
m2.metric("Transcript records", len(transcriptome_df))
m3.metric("Protein records", len(proteome_df))
m4.metric("Structure records", len(structure_df))
m5.metric("PPI records", len(ppi_df))

# ---------------------------------------------------------------------
# Tabs
# ---------------------------------------------------------------------
tabs = st.tabs([
    "Overview", "Genome", "Transcriptome", "Proteome", "Structure",
    "Function", "PPI Network", "Pathways", "Developmental Stage", 
    "Target Potential", "Analytics & QC"
])

# --- Overview ---
with tabs[0]:
    st.markdown("#### Gene Identity")
    preferred = ["Gene_ID", "Gene_Name", "Gene_Type", "Description", "Genome_ID", "Chromosome", "Start_Position", "End_Position", "Strand"]
    overview = {k: selected_gene_row.get(k) for k in preferred if k in selected_gene_row}
    st.dataframe(pd.DataFrame([overview]), use_container_width=True, hide_index=True)
        
    st.markdown("#### Integrated Evidence Inventory")
    evidence = pd.DataFrame({
        "Data layer": ["Genome", "Transcriptomics", "Proteomics", "Structures", "Function", "Interactions", "Pathways"],
        "Records": [len(genome_df), len(transcriptome_df), len(proteome_df), len(structure_df), len(function_df), len(ppi_df), len(pathway_df)]
    })
    st.dataframe(evidence, use_container_width=True, hide_index=True)

# --- Genome ---
with tabs[1]:
    st.markdown("#### Associated Genome / Contig")
    st.dataframe(genome_df, use_container_width=True, hide_index=True)

# --- Transcriptome ---
with tabs[2]:
    st.markdown("#### Expression Records")
    st.dataframe(tx_selected, use_container_width=True, hide_index=True)
    if not transcriptome_df.empty and "Stage_Name" in transcriptome_df.columns:
        val_col = next((c for c in ["Expression_Value", "TPM"] if c in transcriptome_df.columns), None)
        if val_col:
            fig = px.bar(transcriptome_df, x="Stage_Name", y=val_col, color="Sample_ID" if "Sample_ID" in transcriptome_df.columns else None, title="Expression by Stage")
            st.plotly_chart(fig, use_container_width=True)
        # --- ADD THIS TO THE END OF TAB 2 (Transcriptome) ---
    st.divider()
    st.markdown("#### Differential Expression (Contrasts)")
    contrasts = engine.get_expression_contrast(selected_gene)
    if contrasts.empty:
        st.info("No pre-calculated expression contrasts found for this gene.")
    else:
        st.dataframe(contrasts, use_container_width=True, hide_index=True)
        
# --- Proteome ---
with tabs[3]:
    st.markdown("#### Protein Records")
    st.dataframe(prot_selected, use_container_width=True, hide_index=True)

# --- Structure ---
with tabs[4]:
    st.markdown("#### Structural Records")
    st.dataframe(struct_selected, use_container_width=True, hide_index=True)
    if not structure_df.empty and "Structure_URL" in structure_df.columns:
        for url in structure_df["Structure_URL"].dropna().astype(str):
            if url.startswith(("http://", "https://")):
                st.markdown(f"- [Open Structure]({url})")

# --- Function ---
with tabs[5]:
    st.markdown("#### Functional Annotations")
    st.dataframe(func_selected, use_container_width=True, hide_index=True)
    if not function_df.empty and "GO_Category" in function_df.columns:
        counts = function_df["GO_Category"].fillna("Unclassified").value_counts().reset_index()
        counts.columns = ["GO Category", "Count"]
        st.plotly_chart(px.bar(counts, x="GO Category", y="Count", title="GO Terms by Category"), use_container_width=True)

# --- PPI Network ---
with tabs[6]:
    st.markdown("#### Protein-Protein Interactions")
    st.dataframe(ppi_selected, use_container_width=True, hide_index=True)
    if not ppi_df.empty and {"Protein_A", "Protein_B"}.issubset(ppi_df.columns):
        G = nx.Graph()
        for _, r in ppi_df.iterrows():
            if pd.notna(r.Protein_A) and pd.notna(r.Protein_B):
                G.add_edge(str(r.Protein_A), str(r.Protein_B))
        if G.number_of_edges():
            pos = nx.spring_layout(G, seed=42)
            edge_x, edge_y = [], []
            for u, v in G.edges():
                edge_x.extend([pos[u][0], pos[v][0], None])
                edge_y.extend([pos[u][1], pos[v][1], None])
            fig = go.Figure()
            fig.add_trace(go.Scatter(x=edge_x, y=edge_y, mode="lines", line=dict(width=1), hoverinfo="none"))
            nodes = list(G.nodes())
            fig.add_trace(go.Scatter(x=[pos[n][0] for n in nodes], y=[pos[n][1] for n in nodes], mode="markers+text", text=nodes, textposition="top center"))
            fig.update_layout(title="Interaction Network", height=500, xaxis_visible=False, yaxis_visible=False, showlegend=False)
            st.plotly_chart(fig, use_container_width=True)
            st.info(f"Network topology: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges.")

# --- Pathways ---
with tabs[7]:
    st.markdown("#### Pathway Associations")
    st.dataframe(path_selected, use_container_width=True, hide_index=True)
        # --- ADD THIS TO THE END OF TAB 7 (Pathways) ---
    st.divider()
    st.markdown("#### Pathway Enrichment Results")
    enrichment = engine.get_pathway_enrichment_results(selected_gene)
    if enrichment.empty:
        st.info("No pathway enrichment results available.")
    else:
        st.dataframe(enrichment, use_container_width=True, hide_index=True)

    st.markdown("#### Gene-Pathway Mappings")
    pathway_genes = engine.get_pathway_genes(selected_gene)
    if pathway_genes.empty:
        st.info("No specific gene-pathway mappings found.")
    else:
        st.dataframe(pathway_genes, use_container_width=True, hide_index=True)
    # --- PATHWAY VISUALIZATIONS ---
    if not enrichment.empty and 'P_Value' in enrichment.columns:
        st.markdown("#### Pathway Enrichment Visualizations")
        
        # 1. Enrichment Bar Plot (Top 15 by significance)
        st.markdown("**Top Enriched Pathways (Bar Plot)**")
        plot_enrich = enrichment.copy()
        plot_enrich['-log10(p)'] = -np.log10(plot_enrich['P_Value'].astype(float) + 1e-10)
        plot_enrich = plot_enrich.sort_values('-log10(p)', ascending=True).tail(15)
        
        fig_bar = px.bar(
            plot_enrich, 
            x='-log10(p)', 
            y='Pathway_Name', 
            orientation='h',
            title='Top 15 Enriched Pathways by Significance',
            color='-log10(p)',
            color_continuous_scale='Viridis'
        )
        st.plotly_chart(fig_bar, use_container_width=True)

        # 2. Enrichment Bubble Plot
        st.markdown("**Pathway Enrichment Bubble Plot**")
        if 'Overlap' in enrichment.columns and 'Adjusted_P_Value' in enrichment.columns:
            plot_bubble = enrichment.copy()
            plot_bubble['-log10(Adj_p)'] = -np.log10(plot_bubble['Adjusted_P_Value'].astype(float) + 1e-10)
            
            fig_bubble = px.scatter(
                plot_bubble,
                x='Overlap',
                y='Pathway_Name',
                size='-log10(Adj_p)',
                color='Adjusted_P_Value',
                hover_name='Pathway_Name',
                title='Pathway Overlap vs. Significance',
                color_continuous_scale='Reds'
            )
            st.plotly_chart(fig_bubble, use_container_width=True)

        # 3. Gene-to-Pathway Network (Simplified)
        st.markdown("**Gene-to-Pathway Network**")
        if not pathway_genes.empty and 'Pathway_ID' in pathway_genes.columns:
            import networkx as nx
            import plotly.graph_objects as go
            
            G = nx.Graph()
            # Add pathway nodes
            for pid in pathway_genes['Pathway_ID'].unique():
                G.add_node(pid, type='pathway', color='red')
            # Add gene nodes and edges
            for _, row in pathway_genes.iterrows():
                if pd.notna(row.get('Gene_ID')):
                    G.add_node(row['Gene_ID'], type='gene', color='blue')
                    G.add_edge(row['Gene_ID'], row['Pathway_ID'])
            
            if G.number_of_edges() > 0:
                pos = nx.spring_layout(G, seed=42)
                edge_x, edge_y = [], []
                for u, v in G.edges():
                    edge_x.extend([pos[u][0], pos[v][0], None])
                    edge_y.extend([pos[u][1], pos[v][1], None])
                
                fig_net = go.Figure()
                fig_net.add_trace(go.Scatter(x=edge_x, y=edge_y, mode='lines', line=dict(width=0.5, color='#888'), hoverinfo='none'))
                
                node_x, node_y, node_text, node_color = [], [], [], []
                for node in G.nodes():
                    x, y = pos[node]
                    node_x.append(x); node_y.append(y)
                    node_text.append(node)
                    node_color.append(G.nodes[node].get('color', 'blue'))
                
                fig_net.add_trace(go.Scatter(
                    x=node_x, y=node_y, mode='markers+text',
                    text=node_text, textposition="top center",
                    marker=dict(size=8, color=node_color)
                ))
                fig_net.update_layout(title="Gene-Pathway Interaction Network", showlegend=False, height=500)
                st.plotly_chart(fig_net, use_container_width=True)
    else:
        st.info("No enrichment data available to generate plots.")
    
    # --- GENE-TO-KEGG PATHWAY NETWORK ---
    st.divider()
    st.markdown("#### 🕸️ Gene-to-Pathway Network")
    network_df = engine.get_pathway_network(gene_ids)

    # DEBUG PANEL — expand this to see exactly what the SQL returned
    with st.expander("#### 🔍 Debug: raw Pathway query"):
        st.write(f"**Queried genes:** {gene_ids}")
        st.write(f"**Rows returned:** {len(network_df)}")
        st.dataframe(network_df, use_container_width=True)

    if network_df.empty:
        st.info(
            "No KEGG pathway associations found for these genes. "
            "Tip: query a gene that has KEGG evidence, e.g. **PF3D7_0304600** (CSP)."
        )
    else:
        import networkx as nx
        import plotly.graph_objects as go

        G = nx.Graph()
        for gene in network_df["Gene_ID"].unique():
            G.add_node(gene, node_type="gene")
        for _, row in network_df.iterrows():
            pid = str(row["Pathway_ID"])
            pname = str(row.get("Pathway_Name", pid))
            if pid not in G:
                G.add_node(pid, node_type="pathway", name=pname)
            G.add_edge(str(row["Gene_ID"]), pid)

        pos = nx.spring_layout(G, seed=42, k=0.6)
        for n, d in G.nodes(data=True):          # bipartite layout
            pos[n][0] = -2 if d["node_type"] == "gene" else 2

        fig = go.Figure()
        ex, ey = [], []
        for u, v in G.edges():
            ex += [pos[u][0], pos[v][0], None]
            ey += [pos[u][1], pos[v][1], None]
        fig.add_trace(go.Scatter(x=ex, y=ey, mode="lines",
                                 line=dict(width=1.5, color="#cccccc"),
                                 hoverinfo="none", showlegend=False))

        for ntype, color, sym, lab in [("gene","royalblue","circle","Gene: "),
                                       ("pathway","crimson","square","Pathway: ")]:
            nx_, ny_, txt = [], [], []
            for n, d in G.nodes(data=True):
                if d["node_type"] == ntype:
                    nx_.append(pos[n][0]); ny_.append(pos[n][1])
                    txt.append(f"{lab}{d.get('name', n)}")
            fig.add_trace(go.Scatter(x=nx_, y=ny_, mode="markers",
                                     marker=dict(size=16, color=color, symbol=sym,
                                                 line=dict(width=1, color="white")),
                                     text=txt, hoverinfo="text",
                                     name=ntype.capitalize()))

        fig.update_layout(
            title="Gene-to-KEGG Pathway Association Network",
            height=520, showlegend=True,
            xaxis=dict(visible=False), yaxis=dict(visible=False),
            plot_bgcolor="white", margin=dict(l=20, r=20, t=50, b=20),
        )
        st.plotly_chart(fig, use_container_width=True)
        st.dataframe(network_df, use_container_width=True, hide_index=True)
    
# --- Developmental Stage ---
with tabs[8]:
    st.markdown("#### Developmental Stage Ontology")
    st.dataframe(stages_df, use_container_width=True, hide_index=True)
        # --- ADD THIS TO THE END OF TAB 8 (Developmental Stage) ---
    st.divider()
    st.markdown("#### Defined Stage Transitions")
    transitions = engine.get_stage_transitions()
    if transitions.empty:
        st.info("No stage transition definitions found.")
    else:
        st.dataframe(transitions, use_container_width=True, hide_index=True)
        
# --- Target Potential ---
with tabs[9]:
    st.markdown("#### Evidence for Target Assessment")
    st.info("This module organizes evidence for future drug/vaccine target prioritization. No composite score is assigned until validation criteria are finalized.")
    target_evidence = [
        ("Stage-resolved expression", len(transcriptome_df)),
        ("Protein evidence", len(proteome_df)),
        ("Available structures", len(structure_df)),
        ("Functional annotations", len(function_df)),
        ("Interaction evidence", len(ppi_df)),
        ("Pathway associations", len(pathway_df)),
    ]
    st.dataframe(pd.DataFrame(target_evidence, columns=["Evidence Dimension", "Record Count"]), use_container_width=True, hide_index=True)
    st.markdown("**Recommended additional evidence:**\n- Essentiality / genetic perturbation\n- Conservation across isolates\n- Host selectivity\n- Druggability and structural quality")

# --- Analytics & QC ---
with tabs[10]:
    st.markdown("#### Expression Quality Control")
    qc_cols = ["Expression_Value", "Fold_Change", "P_Value"]
    existing_qc = [c for c in qc_cols if c in transcriptome_df.columns]
    
    if not transcriptome_df.empty and existing_qc:
        # CRITICAL FIX: Convert text columns to numeric values
        for col in existing_qc:
            transcriptome_df[col] = pd.to_numeric(transcriptome_df[col], errors='coerce')
            
        qc_data = transcriptome_df[existing_qc]
        col1, col2, col3, col4 = st.columns(4)
        col1.metric("Total Rows", len(transcriptome_df))
        col2.metric("Missing Values", int(qc_data.isnull().sum().sum()))
        
        if "Expression_Value" in qc_data.columns:
            # Now the < 0 comparison will work perfectly
            col3.metric("Negative Values", int((qc_data["Expression_Value"] < 0).sum()))
            
        col4.metric("Unique Stages", transcriptome_df["Stage_ID"].nunique() if "Stage_ID" in transcriptome_df.columns else 0)
    
    st.divider()
    st.markdown("#### Compare Developmental Stages")
    if not stages_df.empty and {"Stage_ID", "Stage_Name"}.issubset(stages_df.columns):
        opts = {str(r.Stage_ID): f"{r.Stage_Name} ({r.Stage_ID})" for r in stages_df.itertuples()}
        ids = list(opts.keys())
        a, b = st.columns(2)
        sa = a.selectbox("Stage A", ids, format_func=lambda x: opts[x], key="sa")
        sb = b.selectbox("Stage B", ids, index=min(1, len(ids)-1), format_func=lambda x: opts[x], key="sb")
        
        if st.button("Calculate Transition"):
            val_col = "Expression_Value" if "Expression_Value" in transcriptome_df.columns else "TPM"
            if val_col in transcriptome_df.columns:
                df_a = transcriptome_df[transcriptome_df["Stage_ID"] == sa][val_col]
                df_b = transcriptome_df[transcriptome_df["Stage_ID"] == sb][val_col]
                if not df_a.empty and not df_b.empty:
                    diff = df_b.values[0] - df_a.values[0]
                    st.success(f"Expression difference ({opts[sb]} minus {opts[sa]}): **{diff}**")
                else:
                    st.warning("One or both stages have no expression data for this gene.")
    else:
        st.info("Stage data not available for comparison.")
    
    st.divider()
    st.markdown("### 🧬 Stage-Transition Analysis (Volcano Plot)")
    st.caption("Visualize differential expression for a specific developmental transition.")

    # 1. Fetch available transitions
    transitions_df = engine.get_available_transitions()
    
    if transitions_df.empty:
        st.info("No Expression_Contrast data available in the database.")
    else:
        # Create dropdown options
        transition_options = {str(row['Transition_ID']): row['Transition'] for _, row in transitions_df.iterrows()}
        selected_transition_id = st.selectbox(
            "Select a Stage Transition:", 
            list(transition_options.keys()), 
            format_func=lambda x: transition_options[x]
        )
        
        if st.button("Generate Volcano Plot", type="primary"):
            # 2. Fetch contrast data for the selected transition
            contrast_df = engine.get_contrast_by_transition(selected_transition_id)
            
            if contrast_df.empty:
                st.warning("No data found for this transition.")
            else:
                st.success(f"Loaded {len(contrast_df)} genes for '{transition_options[selected_transition_id]}'.")
                
                # 3. Prepare data for plotting (Robust to column name variations)
                contrast_df['Log2_Fold_Change'] = pd.to_numeric(contrast_df['Log2_Fold_Change'], errors='coerce')
                
                # Dynamically find the Adjusted P-value column (handles spaces, underscores, casing)
                p_col = next((col for col in contrast_df.columns if 'adjusted' in col.lower() and 'p' in col.lower()), None)
                
                if p_col is None:
                    st.error("Could not find an 'Adjusted P-value' column. Current columns: " + str(list(contrast_df.columns)))
                    st.stop()
                    
                contrast_df['neg_log10_p'] = -np.log10(pd.to_numeric(contrast_df[p_col], errors='coerce') + 1e-10)
                
                # Map Comparison_Status to colors (Matching your image)
                color_map = {
                    'Upregulated': 'red',
                    'Downregulated': 'blue',
                    'Unchanged': 'grey'
                }
                contrast_df['Color'] = contrast_df['Comparison_Status'].map(color_map).fillna('grey')
                
                # 4. Create Volcano Plot using Plotly Graph Objects for precise control
                fig = go.Figure()
                
                # Plot each category separately to get the legend right
                for status, color in color_map.items():
                    subset = contrast_df[contrast_df['Comparison_Status'] == status]
                    fig.add_trace(go.Scatter(
                        x=subset['Log2_Fold_Change'],
                        y=subset['neg_log10_p'],
                        mode='markers',
                        name=status,
                        marker=dict(color=color, size=8, opacity=0.7),
                        hovertemplate="<b>%{text}</b><br>log2FC: %{x:.2f}<br>-log10(p): %{y:.2f}<extra></extra>",
                        text=subset['Gene_Symbol'].fillna(subset['Gene_ID'])
                    ))
                
                # Add threshold lines (dashed)
                p_threshold = 0.05
                log2fc_threshold = 1.0
                neg_log10_p_threshold = -np.log10(p_threshold) # ~1.3
                
                fig.add_vline(x=log2fc_threshold, line_dash="dash", line_color="black", annotation_text="log2FC = 1")
                fig.add_vline(x=-log2fc_threshold, line_dash="dash", line_color="black", annotation_text="log2FC = -1")
                fig.add_hline(y=neg_log10_p_threshold, line_dash="dash", line_color="black", annotation_text="p = 0.05")
                
                # Label top significant genes (Top 3 Up and Top 3 Down, like TP53/VEGFA in your image)
                top_up = contrast_df[contrast_df['Comparison_Status'] == 'Upregulated'].nlargest(3, 'neg_log10_p')
                top_down = contrast_df[contrast_df['Comparison_Status'] == 'Downregulated'].nlargest(3, 'neg_log10_p')
                top_genes = pd.concat([top_up, top_down])
                
                if not top_genes.empty:
                    fig.add_trace(go.Scatter(
                        x=top_genes['Log2_Fold_Change'],
                        y=top_genes['neg_log10_p'],
                        mode='text',
                        text=top_genes['Gene_Symbol'].fillna(top_genes['Gene_ID']),
                        textposition='top center',
                        textfont=dict(size=10, color='black'),
                        showlegend=False,
                        hoverinfo='skip'
                    ))
                
                fig.update_layout(
                    title=f"RNA-seq differential expression volcano plot: {transition_options[selected_transition_id]}",
                    xaxis_title="log2 fold change",
                    yaxis_title="-log10 adjusted p-value",
                    legend_title="Significance",
                    height=600,
                    width=900,
                    xaxis=dict(range=[-4, 4]), 
                    yaxis=dict(range=[0, max(contrast_df['neg_log10_p'].max() * 1.1, 10)])
                )
                
                st.plotly_chart(fig, use_container_width=True)
                
                # Show raw data table
                st.markdown("#### Expression_Contrast Table")
                st.dataframe(contrast_df.sort_values('neg_log10_p', ascending=False), use_container_width=True)
    
    if transitions_df.empty:
        st.info("No Expression_Contrast data available in the database.")

    else:
        st.info("Stage data not available for comparison.")
conn.close()
st.divider()
st.caption("Digital Parasite Twin Prototype | Phase I-E. Results are limited to records present in the local database.")