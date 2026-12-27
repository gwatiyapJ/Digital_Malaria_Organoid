"""DPT Phase I-E analytical functions. Analyses use only the local SQLite records."""
from pathlib import Path
import sqlite3
import numpy as np
import pandas as pd
import networkx as nx
from scipy.stats import hypergeom

class DPTAnalysis:
    def __init__(self, db):
        self.db = Path(db)
        if not self.db.exists():
            raise FileNotFoundError(self.db)

    def read(self, sql, params=()):
        with sqlite3.connect(self.db) as c:
            # Decode Windows-1252 bytes (♦, –, etc.) instead of crashing on UTF-8
            c.text_factory = (
                lambda b: b.decode("cp1252", errors="replace")
                if isinstance(b, bytes) else b
            )
            return pd.read_sql_query(sql, c, params=params)

    def has_table(self, name):
        with sqlite3.connect(self.db) as c:
            return c.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (name,)).fetchone() is not None

    def columns(self, name):
        with sqlite3.connect(self.db) as c:
            return {r[1] for r in c.execute(f'PRAGMA table_info("{name}")')}

    # --- EXISTING METHODS (Kept for fallback) ---
    def expression_data(self, gene_id=None):
        if not self.has_table("Transcriptome"): return pd.DataFrame()
        sql = """SELECT t.*, s.Stage_Name, s.Life_Cycle_Phase
                 FROM Transcriptome t LEFT JOIN Developmental_Stage s ON t.Stage_ID=s.Stage_ID"""
        df = self.read(sql + (" WHERE UPPER(t.Gene_ID)=UPPER(?)" if gene_id else ""),
                       (gene_id,) if gene_id else ())
        return df.loc[:, ~df.columns.duplicated()].copy()

    def expression_qc(self, gene_id=None):
        d = self.expression_data(gene_id)
        if d.empty:
            return {"records": 0, "missing": 0, "negative": 0, "duplicate_keys": 0,
                    "units": [], "warnings": ["No expression records found."]}
        v = pd.to_numeric(d.get("Expression_Value"), errors="coerce")
        keys = [x for x in ["Gene_ID","Stage_ID","Sample_ID","Experiment_ID"] if x in d]
        units = sorted(d["Expression_Unit"].dropna().astype(str).unique()) if "Expression_Unit" in d else []
        warnings = []
        if v.isna().any(): warnings.append("Missing or non-numeric expression values detected.")
        if (v.dropna() < 0).any(): warnings.append("Negative expression values detected; check source data.")
        if len(units) > 1: warnings.append("Multiple expression units detected; harmonise before comparing.")
        dup = int(d.duplicated(keys).sum()) if keys else 0
        if dup: warnings.append("Duplicate gene/stage/sample/experiment keys detected.")
        return {"records":len(d), "missing":int(v.isna().sum()), "negative":int((v.dropna()<0).sum()),
                "duplicate_keys":dup, "units":units, "warnings":warnings or ["No basic QC flags detected."]}

    def stage_profile(self, gene_id):
        d = self.expression_data(gene_id)
        if d.empty: return d
        d["Expression_Value"] = pd.to_numeric(d["Expression_Value"], errors="coerce")
        keys = [x for x in ["Stage_ID","Stage_Name","Life_Cycle_Phase"] if x in d]
        if not keys: return pd.DataFrame()
        return d.groupby(keys, dropna=False)["Expression_Value"].agg(
            n="count", mean="mean", median="median", sd="std", minimum="min", maximum="max"
        ).reset_index()

    def tau(self, gene_id):
        p = self.stage_profile(gene_id)
        if p.empty: return None
        x = p["mean"].dropna().to_numpy(float)
        if len(x)<2 or np.any(x<0) or x.max()<=0: return None
        return float(np.clip(np.sum(1-x/x.max())/(len(x)-1),0,1))

    def compare_stages(self, gene_id, stage_a, stage_b, pseudocount=1e-9):
        d = self.expression_data(gene_id)
        if d.empty or "Stage_ID" not in d: return pd.DataFrame()
        d["Expression_Value"] = pd.to_numeric(d["Expression_Value"], errors="coerce")
        a = d.loc[d.Stage_ID.astype(str)==str(stage_a),"Expression_Value"].dropna()
        b = d.loc[d.Stage_ID.astype(str)==str(stage_b),"Expression_Value"].dropna()
        if a.empty or b.empty:
            return pd.DataFrame([{"Gene_ID":gene_id,"Stage_A":stage_a,"Stage_B":stage_b,
                                  "Status":"Insufficient records for one or both stages."}])
        ma, mb = float(a.mean()), float(b.mean())
        return pd.DataFrame([{"Gene_ID":gene_id,"Stage_A":stage_a,"Stage_B":stage_b,
            "N_A":len(a),"N_B":len(b),"Mean_A":ma,"Mean_B":mb,
            "Descriptive_log2FC_B_vs_A":float(np.log2((mb+pseudocount)/(ma+pseudocount)))}])

    def ppi(self, gene_id=None):
        if not self.has_table("Protein_Interaction"): return pd.DataFrame()
        cols = self.columns("Protein_Interaction")
        where, params = [], []
        if gene_id:
            for col in ["Gene_A","Gene_B"]:
                if col in cols: where.append(f'UPPER("{col}")=UPPER(?)'); params.append(gene_id)
        sql = 'SELECT * FROM Protein_Interaction' + (" WHERE "+" OR ".join(where) if where else "")
        return self.read(sql, tuple(params))

    def ppi_metrics(self, gene_id):
        d = self.ppi(gene_id)
        if d.empty or not {"Protein_A","Protein_B"}.issubset(d.columns):
            return pd.DataFrame(), {"nodes":0,"edges":0}
        g = nx.Graph()
        for _, r in d.iterrows():
            if pd.notna(r.Protein_A) and pd.notna(r.Protein_B):
                g.add_edge(str(r.Protein_A),str(r.Protein_B))
        if not g: return pd.DataFrame(), {"nodes":0,"edges":0}
        deg, btw = nx.degree_centrality(g), nx.betweenness_centrality(g)
        out = pd.DataFrame([{"Protein_ID":n,"Degree":g.degree(n),
            "Degree_Centrality":deg[n],"Betweenness_Centrality":btw[n]} for n in g])
        out = out.sort_values(["Degree","Betweenness_Centrality"],ascending=False)
        q = next((n for n in g if n.upper()==gene_id.upper()),None)
        return out, {"nodes":g.number_of_nodes(),"edges":g.number_of_edges(),
                     "query_node_degree":g.degree(q) if q else None,
                     "density":nx.density(g)}

    def pathway_enrichment(self, selected_gene_ids, background_gene_ids=None):
        if not self.has_table("Metabolic_Pathway"): return pd.DataFrame()
        d = self.read("""SELECT Gene_ID,Pathway_ID,Pathway_Name FROM Metabolic_Pathway
                         WHERE Gene_ID IS NOT NULL AND Pathway_ID IS NOT NULL""")
        if d.empty: return d
        bg = set(map(str,background_gene_ids)) if background_gene_ids is not None else set(d.Gene_ID.astype(str))
        selected = set(map(str,selected_gene_ids)) & bg
        if not selected or not bg: return pd.DataFrame()
        N, n = len(bg), len(selected)
        rows=[]
        for (pid,pname), grp in d.groupby(["Pathway_ID","Pathway_Name"],dropna=False):
            members=set(grp.Gene_ID.astype(str)) & bg
            overlap=selected & members
            if overlap:
                rows.append({"Pathway_ID":pid,"Pathway_Name":pname,"Overlap":len(overlap),
                    "Pathway_Genes_in_Background":len(members),"Selected_Set_Size":n,
                    "Background_Size":N,"Genes":", ".join(sorted(overlap)),
                    "P_Value":float(hypergeom.sf(len(overlap)-1,N,len(members),n))})
        if not rows: return pd.DataFrame()
        out=pd.DataFrame(rows).sort_values("P_Value").reset_index(drop=True)
        p=out.P_Value.to_numpy(); m=len(p); order=np.argsort(p)
        q=np.minimum.accumulate((p[order]*m/np.arange(1,m+1))[::-1])[::-1]
        adj=np.empty(m); adj[order]=np.clip(q,0,1)
        out["Adjusted_P_Value_BH"]=adj
        return out.sort_values("Adjusted_P_Value_BH").reset_index(drop=True)

    def evidence_inventory(self,gene_id):
        specs=[("Transcriptome","Gene_ID"),("Proteome","Gene_ID"),("Protein_Structure","Gene_ID"),
               ("Functional_Annotation","Gene_ID"),("Metabolic_Pathway","Gene_ID")]
        rows=[]
        for table,col in specs:
            n=0
            if self.has_table(table) and col in self.columns(table):
                n=int(self.read(f'SELECT COUNT(*) n FROM "{table}" WHERE UPPER("{col}")=UPPER(?)',(gene_id,)).iloc[0,0])
            rows.append({"Evidence_Dimension":table,"Records":n})
        rows.append({"Evidence_Dimension":"Protein_Interaction","Records":len(self.ppi(gene_id))})
        return pd.DataFrame(rows)

    def get_available_transitions(self):
        """Fetch unique transitions from Expression_Contrast for the dropdown."""
        if not self.has_table("Expression_Contrast"):
            return pd.DataFrame()
        return self.read("SELECT DISTINCT Transition_ID, Transition FROM Expression_Contrast ORDER BY Transition_ID")

    def get_contrast_by_transition(self, transition_id):
        """Fetch all genes for a specific transition from Expression_Contrast."""
        if not self.has_table("Expression_Contrast"):
            return pd.DataFrame()
        return self.read("SELECT * FROM Expression_Contrast WHERE Transition_ID = ?", (transition_id,))
    
    def get_pathway_network(self, gene_ids):
        """Return Gene_ID / Pathway_ID / Pathway_Name for all linked pathways."""
        if not gene_ids:
            return pd.DataFrame()
        placeholders = ",".join(["?"] * len(gene_ids))
        params = tuple(str(g).upper() for g in gene_ids)

        # 1) Pathway_Gene table (Removed strict KEGG filter to show all sources)
        try:
            sql = f"""
                SELECT Gene_ID,
                       Pathway_Record_ID AS Pathway_ID,
                       Pathway_Name,
                       Evidence_Source AS Pathway_Database
                FROM Pathway_Gene
                WHERE UPPER(Gene_ID) IN ({placeholders})
            """
            df = self.read(sql, params)
            if not df.empty:
                return df
        except Exception as e:
            print(f"[DEBUG] Pathway_Gene query failed: {e}")

        # 2) Metabolic_Pathway fallback
        try:
            sql = f"""
                SELECT Gene_ID,
                       Pathway_ID,
                       Pathway_Name,
                       Pathway_Database
                FROM Metabolic_Pathway
                WHERE UPPER(Gene_ID) IN ({placeholders})
            """
            df = self.read(sql, params)
            if not df.empty:
                return df
        except Exception as e:
            print(f"[DEBUG] Metabolic_Pathway query failed: {e}")

        return pd.DataFrame()
    
    # --- NEW METHODS FOR YOUR 5 NEW TABLES ---

    def get_sample_metadata(self, sample_id=None):
        """Fetches metadata for experimental samples."""
        if not self.has_table("Sample_Metadata"): return pd.DataFrame()
        sql = "SELECT * FROM Sample_Metadata"
        if sample_id: sql += " WHERE UPPER(Sample_ID)=UPPER(?)"
        return self.read(sql, (sample_id,) if sample_id else ())

    def get_expression_contrast(self, gene_id=None):
        """Fetches pre-calculated differential expression results."""
        if not self.has_table("Expression_Contrast"): return pd.DataFrame()
        sql = "SELECT * FROM Expression_Contrast"
        if gene_id: sql += " WHERE UPPER(Gene_ID)=UPPER(?)"
        return self.read(sql, (gene_id,) if gene_id else ())

    def get_stage_transitions(self):
        """Fetches defined biological stage transitions."""
        if not self.has_table("Stage_Transition"): return pd.DataFrame()
        return self.read("SELECT * FROM Stage_Transition")

    def get_pathway_genes(self, gene_id=None):
        """Fetches gene-to-pathway mappings from the dedicated table."""
        if not self.has_table("Pathway_Gene"): return pd.DataFrame()
        sql = "SELECT * FROM Pathway_Gene"
        if gene_id: sql += " WHERE UPPER(Gene_ID)=UPPER(?)"
        return self.read(sql, (gene_id,) if gene_id else ())

    def get_pathway_enrichment_results(self, gene_id=None):
        """Fetches pre-computed pathway enrichment results."""
        if not self.has_table("Pathway_Enrichment_Results"): return pd.DataFrame()
        cols = self.columns("Pathway_Enrichment_Results")
        sql = "SELECT * FROM Pathway_Enrichment_Results"
        # If the table is linked to specific genes, filter by gene_id
        if gene_id and "Gene_ID" in cols:
            sql += " WHERE UPPER(Gene_ID)=UPPER(?)"
            return self.read(sql, (gene_id,))
        return self.read(sql)