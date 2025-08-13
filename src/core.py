"""Core domain logic for EGFR coverage gap assessment.
Separated from Streamlit UI for testability & reuse.
"""
from __future__ import annotations
import math, json, requests, pathlib
import pandas as pd, numpy as np
from Bio.Seq import Seq
import edlib

CHR, START, END = "chr7", 55173000, 55193000
UCSC_URL = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={CHR};start={START};end={END}"

DEFAULT_WEIGHTS = {
    "TH_DX_DEL19_TOTAL":51.85,
    "TH_DX_L858R":36.11,
    "TH_DX_UNCOMMON_G719X_L861Q":4.63,
    "TH_DX_EX20INS":1.85,
    "TH_DX_T790M_PRIMARY":0.93,
    "TH_DX_T790M_COMMON_PLUS":1.85,
    "RES_W_T790M":60.0,
    "RES_W_C797S":40.0
}

RISK_THRESHOLD_DX = 5.0

def fetch_sequence(timeout: int = 30) -> str:
    r = requests.get(UCSC_URL, timeout=timeout)
    r.raise_for_status()
    return r.json()["dna"].upper()

def rc(s: str) -> str:
    return str(Seq(s).reverse_complement())

def covered_row(h, amps_df: pd.DataFrame) -> bool:
    kind=str(h['kind']).upper()
    if kind in ('SNV','SUB'):
        pos_val=h.get('pos',np.nan)
        if pd.isna(pos_val): return False
        return any(pd.notna(r['start']) and pd.notna(r['end']) and r['start']<=pos_val<=r['end'] for _,r in amps_df.iterrows())
    s=h.get('start',np.nan); e=h.get('end',np.nan)
    if kind in ('INS','DUP'):
        if pd.isna(s): return False
        return any(pd.notna(r['start']) and pd.notna(r['end']) and r['start']<=s<=r['end'] for _,r in amps_df.iterrows())
    if pd.isna(s) or pd.isna(e): return False
    return any(pd.notna(r['start']) and pd.notna(r['end']) and r['start']<=s and r['end']>=e for _,r in amps_df.iterrows())

def pick_subset_for_variant(h,amps_df:pd.DataFrame):
    a=str(h['assay'])
    if a.startswith('EGFR del19'):
        return amps_df[amps_df['assay'].str.contains('del19',case=False,regex=False)]
    key = a.replace('EGFR ','')
    subset = amps_df[amps_df['assay'].str.contains(key, case=False, regex=False)]
    if subset.empty and str(h['kind']).upper() in ('INS','DUP'):
        subset = amps_df[amps_df['assay'].str.contains('exon20', case=False, regex=False)]
    return subset

def safe_pos_or_span(h):
    kind=str(h['kind']).upper()
    if kind in ('SNV','SUB'):
        pos_val=h.get('pos',np.nan)
        return str(int(pos_val)) if pd.notna(pos_val) else 'N/A'
    s=h.get('start',np.nan); e=h.get('end',np.nan)
    if pd.notna(s) and pd.notna(e): return f"{int(s)}-{int(e)}"
    if pd.notna(s): return str(int(s))
    return 'N/A'

def score_panel(amps_df:pd.DataFrame, hotspots_df:pd.DataFrame)->pd.DataFrame:
    rows=[]
    for _,h in hotspots_df.iterrows():
        subset=pick_subset_for_variant(h,amps_df)
        cov=covered_row(h,subset) if not subset.empty else False
        rows.append({
            "Assay":h['assay'],
            "kind":h['kind'],
            "pos_or_span":str(safe_pos_or_span(h)),
            "covered":bool(cov),
            "thai_weight_dx":float(h.get('thai_weight_dx',0.0)),
            "thai_weight_res":float(h.get('thai_weight_res',0.0))
        })
    df = pd.DataFrame(rows)
    df['pos_or_span'] = df['pos_or_span'].astype(str)
    return df

def risk_from(df:pd.DataFrame, weight_col:str):
    total=df[weight_col].sum(); missed=df.loc[~df['covered'],weight_col].sum(); pct=(missed/total*100) if total>0 else 0.0; return missed,total,pct

BASE_DIR = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / 'data'

def _load_hotspot_schema():
    with open(DATA_DIR / 'hotspots.schema.json','r') as f:
        return json.load(f)

def build_hotspots(w:dict)->pd.DataFrame:
    schema=_load_hotspot_schema()
    rows=[]
    # Partition logic for groups
    del19_total=w['TH_DX_DEL19_TOTAL']
    uncommon_total=w['TH_DX_UNCOMMON_G719X_L861Q']
    ex20_total=w['TH_DX_EX20INS']
    # percentages reflective of previous hard-coded allocation
    del19_common_fraction=0.646
    del19_other_fracs={'EGFR del19 c.2240_2257del (L747_P753delinsS)':0.084,'EGFR del19 c.2240_2254del (L747_T751del)':0.043,'EGFR del19 c.2237_2251del (E746_T751delinsA)':0.034}
    # Remaining del19 weight after explicit others -> allocate to common archetypes equally
    explicit_other=sum(del19_other_fracs.values())
    remaining_for_common=del19_common_fraction
    for h in schema['hotspots']:
        assay=h['assay']; kind=h['kind']
        entry={k:h[k] for k in ('assay','kind') if k in h}
        if kind in ('SNV','SUB'):
            entry['pos']=h['pos']
        else:
            entry['start']=h['start']; entry['end']=h['end']
        # Weight assignment
        dx=0.0; rs=0.0
        if 'T790M' in assay:
            dx=w['TH_DX_T790M_PRIMARY']+w['TH_DX_T790M_COMMON_PLUS']; rs=w['RES_W_T790M']
        elif 'C797S' in assay:
            rs=w['RES_W_C797S']
        elif 'L858R' in assay:
            dx=w['TH_DX_L858R']
        elif assay.startswith('EGFR G719') or 'L861Q' in assay:
            dx=uncommon_total/4.0  # simplistic split
        elif 'S768I' in assay:
            dx=0.0
        elif 'del19' in assay:
            if assay in del19_other_fracs:
                dx=del19_total*del19_other_fracs[assay]
            else:
                dx=del19_total*(remaining_for_common/2)  # two common archetypes
        elif 'exon20 ins' in assay or 'dup' in assay:
            dx=ex20_total/2.0
        entry['thai_weight_dx']=dx
        entry['thai_weight_res']=rs
        rows.append(entry)
    return pd.DataFrame(rows)

def tidy_table(df:pd.DataFrame,profile:str):
    view=df[df[profile]>0][['Assay','kind','pos_or_span','covered',profile]].copy()
    view['pos_or_span']=view['pos_or_span'].astype(str)
    view.columns=['Hotspot_Variant','Variant_Type','Position_or_Span','Covered','Thai_weight_%']
    return view.sort_values('Thai_weight_%',ascending=False).reset_index(drop=True)

__all__ = [
    'CHR','START','END','UCSC_URL','DEFAULT_WEIGHTS','RISK_THRESHOLD_DX',
    'fetch_sequence','build_hotspots','score_panel','risk_from','tidy_table'
]
