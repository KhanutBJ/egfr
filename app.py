"""EGFR hotspot coverage gap estimator Streamlit app."""
from __future__ import annotations
import json, pandas as pd, numpy as np, plotly.graph_objects as go, streamlit as st
from src.core import (
    CHR, START, END, DEFAULT_WEIGHTS, RISK_THRESHOLD_DX,
    build_hotspots, score_panel, risk_from
)
# Distinct colors for amplicons (consistent across panels)
AMPLICON_COLOR_MAP = {
    'EGFR T790M':'#1f77b4',
    'EGFR L858R':'#ff7f0e',
    'EGFR del19 (broad)':'#2ca02c',
    'EGFR del19 (narrow E746_A750)':'#d62728',
    'EGFR del19 (cobas set)':'#9467bd',
    'EGFR S768I':'#8c564b',
    'EGFR L861Q':'#e377c2',
    'EGFR exon20 ins (subset)':'#7f7f7f',
    'EGFR C797S':'#17becf'
}

# Clinical metadata mapping (actionability categories & therapy relevance notes)
THERAPY_META = {
    'EGFR L858R': ('Sensitizing', 'First-line EGFR TKI responsive (e.g., osimertinib)'),
    'EGFR del19 c.2235_2249del (E746_A750)': ('Sensitizing (Ex19)', 'Common exon19 deletion archetype'),
    'EGFR del19 c.2236_2250del (E746_A750)': ('Sensitizing (Ex19)', 'Common exon19 deletion archetype'),
    'EGFR del19 c.2240_2257del (L747_P753delinsS)': ('Sensitizing (Ex19)', 'Less frequent exon19 deletion'),
    'EGFR del19 c.2240_2254del (L747_T751del)': ('Sensitizing (Ex19)', 'Exon19 deletion variant'),
    'EGFR del19 c.2237_2251del (E746_T751delinsA)': ('Sensitizing (Ex19)', 'Exon19 deletion variant'),
    'EGFR G719A': ('Uncommon sensitizing', 'Uncommon EGFR activating (G719X) - EGFR TKI sensitive'),
    'EGFR G719S': ('Uncommon sensitizing', 'Uncommon EGFR activating (G719X)'),
    'EGFR G719C': ('Uncommon sensitizing', 'Uncommon EGFR activating (G719X)'),
    'EGFR L861Q': ('Uncommon sensitizing', 'Uncommon sensitizing - TKI responsive'),
    'EGFR S768I': ('Uncommon sensitizing', 'Often co-occurs; TKI responsive'),
    'EGFR T790M': ('Resistance (1st/2nd gen)', 'Gatekeeper; confers resistance to 1st/2nd-gen, target for osimertinib'),
    'EGFR C797S': ('Resistance (post-osimertinib)', 'Resistance to third-generation EGFR TKIs'),
    'EGFR exon20 ins (c.2308_2309insCCAGCGTGG)': ('Exon20 insertion', 'Generally lower sensitivity; different therapy considerations'),
    'EGFR A767_V769dup (c.2300_2308dup)': ('Exon20 insertion/dup', 'Exon20 alteration; targeted by specific inhibitors')
}

def amplicon_color(name:str)->str:
    return AMPLICON_COLOR_MAP.get(name, '#1f77b4')
def build_hotspots(w:dict)->pd.DataFrame:
    HOTSPOTS=[{"assay":"EGFR T790M","kind":"SNV","pos":55181378,"thai_weight_dx":w['TH_DX_T790M_PRIMARY']+w['TH_DX_T790M_COMMON_PLUS'],"thai_weight_res":w['RES_W_T790M']},{"assay":"EGFR C797S","kind":"SNV","pos":55181398,"thai_weight_dx":0.0,"thai_weight_res":w['RES_W_C797S']},{"assay":"EGFR L858R","kind":"SNV","pos":55191822,"thai_weight_dx":w['TH_DX_L858R'],"thai_weight_res":0.0},{"assay":"EGFR G719A","kind":"SNV","pos":55174015,"thai_weight_dx":w['TH_DX_UNCOMMON_G719X_L861Q']/4.0,"thai_weight_res":0.0},{"assay":"EGFR G719S","kind":"SNV","pos":55174014,"thai_weight_dx":w['TH_DX_UNCOMMON_G719X_L861Q']/4.0,"thai_weight_res":0.0},{"assay":"EGFR G719C","kind":"SNV","pos":55174014,"thai_weight_dx":w['TH_DX_UNCOMMON_G719X_L861Q']/4.0,"thai_weight_res":0.0},{"assay":"EGFR L861Q","kind":"SNV","pos":55191831,"thai_weight_dx":w['TH_DX_UNCOMMON_G719X_L861Q']/4.0,"thai_weight_res":0.0},{"assay":"EGFR S768I","kind":"SNV","pos":55181312,"thai_weight_dx":0.0,"thai_weight_res":0.0},{"assay":"EGFR del19 c.2235_2249del (E746_A750)","kind":"DEL","start":55174772,"end":55174786,"thai_weight_dx":w['TH_DX_DEL19_TOTAL']*(0.646/2),"thai_weight_res":0.0},{"assay":"EGFR del19 c.2236_2250del (E746_A750)","kind":"DEL","start":55174773,"end":55174787,"thai_weight_dx":w['TH_DX_DEL19_TOTAL']*(0.646/2),"thai_weight_res":0.0},{"assay":"EGFR del19 c.2240_2257del (L747_P753delinsS)","kind":"DEL","start":55174777,"end":55174794,"thai_weight_dx":w['TH_DX_DEL19_TOTAL']*0.084,"thai_weight_res":0.0},{"assay":"EGFR del19 c.2240_2254del (L747_T751del)","kind":"DEL","start":55174775,"end":55174789,"thai_weight_dx":w['TH_DX_DEL19_TOTAL']*0.043,"thai_weight_res":0.0},{"assay":"EGFR del19 c.2237_2251del (E746_T751delinsA)","kind":"DEL","start":55174774,"end":55174788,"thai_weight_dx":w['TH_DX_DEL19_TOTAL']*0.034,"thai_weight_res":0.0},{"assay":"EGFR exon20 ins (c.2308_2309insCCAGCGTGG)","kind":"INS","start":55181318,"end":55181318,"thai_weight_dx":w['TH_DX_EX20INS']/2.0,"thai_weight_res":0.0},{"assay":"EGFR A767_V769dup (c.2300_2308dup)","kind":"DUP","start":55181317,"end":55181318,"thai_weight_dx":w['TH_DX_EX20INS']/2.0,"thai_weight_res":0.0}]
    return pd.DataFrame(HOTSPOTS)
## Removed build_panels: now probes come only from user-uploaded CSV demo/template.
from src.core import tidy_table as core_tidy_table
def plot_panel_profile(amps_df:pd.DataFrame,cov_df:pd.DataFrame,profile_label:str,weight_col:str,title_suffix:str):
    view=cov_df[cov_df[weight_col]>0].copy(); missed,total,pct=risk_from(view,weight_col); fig=go.Figure()
    for _,r in amps_df.iterrows():
        if pd.isna(r['start']) or pd.isna(r['end']): continue
        c = amplicon_color(r['assay'])
        fig.add_trace(go.Scatter(x=[r['start'],r['end']],y=[0.1,0.1],mode='lines',line=dict(width=14,color=c),name=r['assay'],hovertemplate=f"{r['assay']} amplicon<br>{r['start']:,}–{r['end']:,}<extra></extra>"))
    for _,h in view.iterrows():
        covered=h['covered']; col='#2ca02c' if covered else '#d62728'; shape='circle' if covered else 'x'; wt=h[weight_col]; label=h['Assay']; pos_or_span=h['pos_or_span']
        # Accept numeric strings (since we stringify for Arrow compatibility)
        if (isinstance(pos_or_span,(int,float)) and not pd.isna(pos_or_span)) or (isinstance(pos_or_span,str) and pos_or_span.isdigit()):
            pos=int(pos_or_span)
            fig.add_trace(go.Scatter(x=[pos],y=[0.3],mode='markers+text',marker=dict(size=14,color=col,symbol=shape),text=[label],textposition='top center',hovertemplate=f"{label} @ {pos:,}<br>Covered: {covered}<br>{profile_label}: {wt:.2f}%<extra></extra>",showlegend=False))
        elif isinstance(pos_or_span,str) and '-' in pos_or_span:
            try:
                s,e=map(int,pos_or_span.split('-'))
                fig.add_trace(go.Scatter(x=[s,e],y=[0.3,0.3],mode='lines',line=dict(width=10,color=col,dash='solid'),hovertemplate=f"{label} {s:,}–{e:,}<br>Covered: {covered}<br>{profile_label}: {wt:.2f}%<extra></extra>",showlegend=False))
            except Exception: pass
    fig.update_layout(title=f"EGFR (hg38) coverage — {title_suffix}<br>{profile_label} risk: {missed:.2f}/{total:.2f} = {pct:.1f}%",xaxis_title=f"{CHR} coordinate (bp)",yaxis=dict(visible=False,range=[0,0.45]),height=480,legend_title='Amplicons',margin=dict(t=90,l=40,r=10,b=40),
                      annotations=[dict(text='Hotspots: Green circle = covered; Red X = uncovered',showarrow=False,xref='paper',yref='paper',x=0,y=1.05,font=dict(size=11,color='#444'))])
    return fig
def bullets_for_misses(panel_label:str,cov_df:pd.DataFrame,weight_col:str,label:str):
    miss=cov_df[(cov_df[weight_col]>0)&(~cov_df['covered'])].copy()
    if miss.empty: return [f"No {label} blind-spots for {panel_label}."]
    out=[f"Thai {label} blind-spots — {panel_label}:"]
    for _,r in miss.sort_values(weight_col,ascending=False).iterrows():
        w=r[weight_col]; out.append(f"• {r['Assay']} ({r['pos_or_span']}) outside targets → {w:.2f}% of Thai {label} mix → consider ddPCR/NGS reflex.")
    return out
def reflex_advice(panel_label:str,cov_df:pd.DataFrame):
    dx_pct=risk_from(cov_df,'thai_weight_dx')[2]; rs_pct=risk_from(cov_df,'thai_weight_res')[2]; recs=[]
    if dx_pct>=RISK_THRESHOLD_DX: recs.append(f"({panel_label}, Dx) Blind-spot risk ≥{RISK_THRESHOLD_DX:.0f}% → broaden exon19 or reflex NGS.")
    if rs_pct>0: recs.append(f"({panel_label}, Resistance) Resistance blind-spot → add exon20 (incl. C797S) or reflex NGS.")
    return recs
def tidy_table(df:pd.DataFrame, profile:str):
    base=core_tidy_table(df, profile)
    # Enrich with therapy meta if present
    cats=[]; notes=[]
    for v in base['Hotspot_Variant']:
        cat, note = THERAPY_META.get(v, _infer_meta(v))
        cats.append(cat); notes.append(note)
    base['Clinical_Category']=cats
    base['Therapy_Relevance']=notes
    return base

def _infer_meta(name:str):
    # Fallback simple inference
    if 'del19' in name:
        return ('Sensitizing (Ex19)', 'Exon19 deletion class')
    if 'G719' in name:
        return ('Uncommon sensitizing', 'G719X uncommon sensitizing')
    if 'L861Q' in name or 'S768I' in name:
        return ('Uncommon sensitizing', 'Uncommon EGFR sensitizing')
    if 'exon20' in name or 'dup' in name:
        return ('Exon20 alteration', 'Exon20 alteration class')
    if 'T790M' in name:
        return ('Resistance', 'T790M resistance mechanism')
    if 'C797S' in name:
        return ('Resistance', 'C797S post-osimertinib resistance')
    return ('Other','')

def classify_gap(pct:float)->str:
    if pct < 2: return 'LOW'
    if pct < 5: return 'MODERATE'
    if pct < 10: return 'HIGH'
    return 'VERY HIGH'

def suitability_statement(cov_df:pd.DataFrame, weight_col:str, profile:str)->str:
    # Rules: Diagnostic requires L858R AND any exon19 del covered. Resistance requires T790M; C797S if its weight >0.
    needed=[]; reasons=[]
    subset=cov_df[[ 'Assay','covered', weight_col ]]
    def covered(assay_substr):
        rows=subset[subset['Assay'].str.contains(assay_substr, case=False, regex=False)]
        return any(rows['covered']) if not rows.empty else False
    if profile=='Initial Dx':
        if not covered('L858R'): reasons.append('L858R not covered')
        if not any(subset['Assay'].str.contains('del19', case=False, regex=False) & subset['covered']): reasons.append('No exon19 deletion archetype covered')
    else:  # Resistance
        if not covered('T790M'): reasons.append('T790M not covered')
        # Require C797S only if weight >0
        c797_weight=subset[subset['Assay'].str.contains('C797S', case=False, regex=False)][weight_col].sum()
        if c797_weight>0 and not covered('C797S'): reasons.append('C797S not covered')
    # Gap risk severity
    missed,total,pct=risk_from(cov_df[cov_df[weight_col]>0],weight_col); sev=classify_gap(pct)
    if reasons:
        return f"Suitability: INADEQUATE ({sev} gap). Reasons: {', '.join(reasons)}"
    # If no structural reasons and severity moderate or low => acceptable
    if sev in ('LOW','MODERATE'):
        return f"Suitability: ACCEPTABLE ({sev} gap)"
    return f"Suitability: BORDERLINE ({sev} gap)"

# --- Added utility functions to expose full probe/reference context ---
def build_probe_catalog(panelA_df:pd.DataFrame,panelB_df:pd.DataFrame,panelC_df:pd.DataFrame)->pd.DataFrame:
    """Return unified probe (amplicon) catalog with panel membership."""
    frames=[]
    for label,df in [('Panel A',panelA_df),('Panel B',panelB_df),('Panel C',panelC_df)]:
        if df is None: continue
        tmp=df.copy(); tmp['Panel']=label; frames.append(tmp)
    if not frames:
        return pd.DataFrame(columns=['Assay','start','end','Panel','length','Panels'])
    merged=pd.concat(frames,ignore_index=True)
    # group to collect panel membership
    grouped=(merged.groupby(['assay','start','end'])['Panel']
                  .apply(lambda x: sorted(set(x))).reset_index())
    grouped['length']=(grouped['end']-grouped['start']+1).astype('Int64')
    grouped['Panels']=grouped['Panel'].apply(lambda lst: ', '.join(lst))
    grouped.rename(columns={'assay':'Assay','start':'Start','end':'End'},inplace=True)
    return grouped[['Assay','Start','End','length','Panels']].sort_values(['Start','End']).reset_index(drop=True)

def extract_probe_sequences(catalog_df:pd.DataFrame, seq:str)->pd.DataFrame:
    """Add reference sequence slice for each amplicon (Start/End within region)."""
    if catalog_df.empty: return catalog_df.assign(Sequence=[])
    out=catalog_df.copy()
    out['Sequence']=out.apply(lambda r: seq[(int(r['Start'])-START):(int(r['End'])-START+1)] if pd.notna(r['Start']) and pd.notna(r['End']) else '',axis=1)
    return out

def fasta_wrap(seq:str,width:int=60)->str:
    return '\n'.join(seq[i:i+width] for i in range(0,len(seq),width))
st.set_page_config(page_title='EGFR Hotspot Coverage Gap Estimator',layout='wide')
st.title('EGFR Hotspot Coverage Gap Estimator (Thai-weighted)')
with st.expander('Upload Your Test / Amplicon List', expanded=True):
    st.markdown('''Provide a CSV describing the genomic footprint your laboratory test actually covers. The app will highlight clinically important EGFR hotspots that lie OUTSIDE those footprints and quantify a prevalence‑weighted "gap risk" for two clinical contexts (Initial diagnosis vs acquired resistance).''')
    st.download_button('Download template CSV', data=open('probe_template.csv','r').read(), file_name='probe_template.csv', mime='text/csv')
    uploaded=st.file_uploader('Upload amplicon list (CSV with columns: assay,start,end; hg38 coordinates)', type=['csv'])
    custom_probes_df=None
    if uploaded is not None:
        try:
            custom_probes_df=pd.read_csv(uploaded)
            st.success(f"Loaded {len(custom_probes_df)} amplicons from your test")
        except Exception as e:
            st.error(f"Could not parse uploaded file: {e}")
with st.expander('Clinical Explanation / Method / References', expanded=False):
    st.markdown(
        f"""
**What it is**  
Decision support view showing which actionable EGFR mutation loci (sensitizing, representative exon19 deletions, exon20 insertions/duplications, T790M, C797S, select uncommon G719X/L861Q/S768I) are physically covered by your test's defined amplicon footprint on hg38 (region {CHR}:{START}-{END}).

**What it reports**  
For each clinical context (Initial Dx, Resistance) it sums the prevalence weights of uncovered loci / total weighted loci = coverage gap %. A higher gap % means greater risk your test misses a clinically important class of variants seen in that context.

**How it works (simplified)**  
1. Loads your amplicon genomic intervals.  
2. Compares each predefined hotspot coordinate/interval against those intervals (simple containment).  
3. Tags loci as covered vs uncovered.  
4. Sums user‑adjustable prevalence weights to compute a weighted gap %.  
5. Generates a visual map and a ranked table of uncovered ("blind‑spot") variants with suggested reflex considerations.

**Intended clinical use**  
Fast triage of whether an EGFR assay footprint is sufficiently comprehensive for common Thai NSCLC driver / resistance patterns, and to justify reflex comprehensive NGS when notable gaps exist.

**NOT what this is**  
It is not analytical validation, does not assess limit of detection, read depth, bioinformatics, complex indel breakpoint nuances, compound mutations, or cfDNA dynamics. Purely positional.

**References / Rationale**  
- Regional EGFR prevalence patterns (Asian NSCLC cohorts) for L858R, del19, uncommon (G719X/L861Q) categories.  
- Resistance biology (T790M, C797S emergence).  
- UCSC Genome Browser API for hg38 reference slice.  
- Edlib alignment for internal sequence mapping (primer orientation logic).  

**Disclaimer**  
Exploratory educational tool; not a regulated diagnostic. Clinical decisions must integrate full pathology and molecular context.
"""
    )
with st.expander('Detailed Use Steps / Caveats'):
    st.markdown(f'''**Steps**  
1. (Optional) Adjust population weights in the sidebar if your cohort differs.  
2. Download template, paste your test's EGFR amplicon start & end (hg38) coordinates.  
3. Upload the CSV.  
4. Review Key Coverage Gap Summary (top after upload).  
5. Inspect plot (green = covered, red X = uncovered hotspot).  
6. Read blind‑spot bullets & reflex suggestions.  
7. Export tables for tumour board or validation documentation.

**CSV requirements**: columns assay,start,end (case‑insensitive); coordinates within {CHR}:{START}-{END}. Out‑of‑range rows ignored.

**Interpretation caveats**  
- Gap % reflects weighted prevalence omitted, not sensitivity/PPV.  
- Exon19 deletions model common archetypes only (weights partition del19 total).  
- Uncommon variant bucket (G719A/S/C, L861Q) evenly divides its weight unless adjusted.  
- Resistance profile currently models T790M and C797S only (adjust weights if broader mechanisms are relevant).

**When to consider reflex NGS**  
- Diagnostic gap ≥ 5% (default threshold) OR any clinically critical locus (e.g., C797S when monitoring osimertinib resistance) is uncovered and clinically suspected.  
''')
with st.sidebar:
    st.header('Mode / Weights')
    simple_mode=st.toggle('Simple mode (hide weight inputs)', value=True)
    weight_inputs={}
    if not simple_mode:
        st.caption('Adjust only if your patient mix differs.')
        with st.expander('Initial Diagnosis Weights (% EGFR+ cases)', expanded=False):
            for w_key in ['TH_DX_DEL19_TOTAL','TH_DX_L858R','TH_DX_UNCOMMON_G719X_L861Q','TH_DX_EX20INS','TH_DX_T790M_PRIMARY','TH_DX_T790M_COMMON_PLUS']:
                weight_inputs[w_key]=st.number_input(w_key,value=float(DEFAULT_WEIGHTS[w_key]),min_value=0.0,step=0.01,key=f"dx_{w_key}")
        with st.expander('Resistance Weights (% progression events)', expanded=False):
            for w_key in ['RES_W_T790M','RES_W_C797S']:
                weight_inputs[w_key]=st.number_input(w_key,value=float(DEFAULT_WEIGHTS[w_key]),min_value=0.0,step=0.1,key=f"res_{w_key}")
    else:
        # use defaults silently
        weight_inputs = DEFAULT_WEIGHTS.copy()
    show_profiles=st.multiselect('Clinical Context(s)',['Initial Dx','Resistance'],default=['Initial Dx','Resistance'])
    st.markdown('---')
    st.markdown('**Exports** (after upload)')
    if st.session_state.get('export_all_ready'):
        st.download_button(label='Coverage CSV', data=st.session_state['export_all_csv'], file_name='egfr_coverage_uploaded_assay.csv', mime='text/csv')
        st.download_button(label='Coverage JSON', data=st.session_state['export_all_json'], file_name='egfr_coverage_uploaded_assay.json', mime='application/json')
hotspots_df=build_hotspots(weight_inputs)
custom_amplicons_df=None
if 'custom_probes_df' in locals() and custom_probes_df is not None:
    expected_cols={'assay','start','end'}
    if expected_cols.issubset({c.lower() for c in custom_probes_df.columns}):
        rename_map={c:c.lower() for c in custom_probes_df.columns}
        custom_amplicons_df=custom_probes_df.rename(columns=rename_map)[list(expected_cols)]
        # Validation: coerce numeric & filter invalid
        before_len=len(custom_amplicons_df)
        for col in ['start','end']:
            custom_amplicons_df[col]=pd.to_numeric(custom_amplicons_df[col], errors='coerce')
        custom_amplicons_df=custom_amplicons_df.dropna(subset=['start','end'])
        custom_amplicons_df=custom_amplicons_df[custom_amplicons_df['start']<=custom_amplicons_df['end']]
        custom_amplicons_df=custom_amplicons_df[(custom_amplicons_df['start']>=START)&(custom_amplicons_df['end']<=END)]
        # Remove exact duplicates
        custom_amplicons_df=custom_amplicons_df.drop_duplicates(subset=['assay','start','end'])
        after_len=len(custom_amplicons_df)
        dropped=before_len-after_len
        st.markdown('**Uploaded Amplicons**')
        st.dataframe(custom_amplicons_df,use_container_width=True)
        if dropped>0:
            st.warning(f"{dropped} invalid/duplicate/out-of-range rows were removed during validation.")
    else:
        st.warning('Invalid columns; expecting assay,start,end')
else:
    st.info('Upload a probe CSV to compute coverage.')

panel_scores={}
if custom_amplicons_df is not None and not custom_amplicons_df.empty:
    # Treat uploaded probes as a single assay label
    panel_df=custom_amplicons_df.rename(columns={'assay':'assay','start':'start','end':'end'})
    score_df=score_panel(panel_df,hotspots_df)
    panel_scores['Uploaded Assay']=score_df
# Prepare export aggregates
if panel_scores:
    export_rows=[]
    for p_label, df in panel_scores.items():
        tmp=df.copy(); tmp['Panel']=p_label; export_rows.append(tmp)
    export_all=pd.concat(export_rows,ignore_index=True)
    export_all_csv=export_all.to_csv(index=False)
    export_all_json=json.dumps(export_all.to_dict(orient='records'), indent=2)
    st.session_state['export_all_csv']=export_all_csv
    st.session_state['export_all_json']=export_all_json
    st.session_state['export_all_ready']=True
    profile_map={'Initial Dx':'thai_weight_dx','Resistance':'thai_weight_res'}
    cov_df=panel_scores['Uploaded Assay']
    # Key summary metrics (top)
    st.subheader('Key Coverage Gap Summary')
    profile_map={'Initial Dx':'thai_weight_dx','Resistance':'thai_weight_res'}
    summary_cols=st.columns(len(show_profiles)) if show_profiles else []
    for i,profile in enumerate(show_profiles):
        weight_col=profile_map[profile]
        missed,total,pct=risk_from(cov_df[cov_df[weight_col]>0],weight_col)
        classification=classify_gap(pct)
        label=f"{profile} Gap"; value=f"{pct:.1f}%"; help_txt=f"Uncovered weight {missed:.2f} / {total:.2f} ({classification})"; (summary_cols[i] if summary_cols else st).metric(label,value,help=help_txt)
    # Suitability statements
    for profile in show_profiles:
        weight_col=profile_map[profile]
        st.markdown(f"> {suitability_statement(cov_df, weight_col, profile)}")
    st.subheader('Coverage Map')
    for profile in show_profiles:
        weight_col=profile_map[profile]
        fig=plot_panel_profile(custom_amplicons_df,cov_df,f"Thai w({'Dx' if profile=='Initial Dx' else 'Res'})",weight_col,f"Uploaded Assay — {profile}")
        st.plotly_chart(fig,use_container_width=True)
    st.markdown('### Coverage Tables & Advice')
    tcols=st.columns(len(show_profiles)) if show_profiles else []
    for i,profile in enumerate(show_profiles):
        weight_col=profile_map[profile]; subdf=tidy_table(cov_df,weight_col); missed,total,pct=risk_from(cov_df[cov_df[weight_col]>0],weight_col)
        header=f"{profile} risk: {missed:.2f}/{total:.2f} = {pct:.1f}% ({classify_gap(pct)})"; (tcols[i] if tcols else st).markdown(f"**{header}**"); (tcols[i] if tcols else st).dataframe(subdf,use_container_width=True)
    export_panel_csv=cov_df.assign(Assay='Uploaded Assay').to_csv(index=False)
    export_panel_json=json.dumps(cov_df.assign(Assay='Uploaded Assay').to_dict(orient='records'),indent=2)
    # Markdown summary
    md_lines=["# EGFR Coverage Gap Summary","","Uploaded Assay","",f"Region: {CHR}:{START}-{END}"]
    for profile in show_profiles:
        weight_col=profile_map[profile]
        missed,total,pct=risk_from(cov_df[cov_df[weight_col]>0],weight_col)
        md_lines.append(f"## {profile} \nGap: {pct:.1f}% (missed {missed:.2f} / {total:.2f})")
        md_lines.append(suitability_statement(cov_df, weight_col, profile))
        subdf=tidy_table(cov_df,weight_col)
        md_lines.append("\n### Uncovered Hotspots")
        uncovered=subdf[~subdf['Covered']]
        if uncovered.empty:
            md_lines.append("All weighted hotspots covered.")
        else:
            for _,r in uncovered.iterrows():
                md_lines.append(f"- {r['Hotspot_Variant']} ({r['Position_or_Span']}) {r['Clinical_Category']} | {r['Therapy_Relevance']} | Weight {r['Thai_weight_%']:.2f}%")
    markdown_summary='\n'.join(md_lines)
    # PDF generation (improved formatting)
    pdf_error=None
    try:
        from fpdf import FPDF
        import textwrap

        def sanitize(text:str)->str:
            # Normalize dashes / spaces and strip non latin-1 for Helvetica core font
            repls={"\u2010":"-","\u2011":"-","\u2012":"-","\u2013":"-","\u2014":"-","\u2015":"-","\u00A0":" ","\t":" "}
            for k,v in repls.items():
                text=text.replace(k,v)
            return text.encode('latin-1','ignore').decode('latin-1')

        class SummaryPDF(FPDF):
            def header(self):
                pass  # minimal header

        pdf=SummaryPDF()
        pdf.set_auto_page_break(auto=True, margin=15)
        pdf.add_page()

        def heading(txt:str, level:int=1):
            sizes={1:16,2:13,3:11}
            pdf.set_font('Helvetica','B',sizes.get(level,11))
            pdf.multi_cell(pdf.epw,6,sanitize(txt))
            pdf.ln(2 if level==1 else 1)
            pdf.set_font('Helvetica','',11)

        def paragraph(txt:str):
            pdf.set_font('Helvetica','',11)
            clean=sanitize(txt.strip())
            if not clean:
                pdf.ln(2); return
            # Hard-wrap long uninterrupted tokens to avoid width errors
            tokens=[]
            for tok in clean.split(' '):
                if len(tok)>60:
                    tokens.extend([tok[i:i+45] for i in range(0,len(tok),45)])
                else:
                    tokens.append(tok)
            wrapped=' '.join(tokens)
            pdf.multi_cell(pdf.epw,5,wrapped)
            pdf.ln(1)

        def bullet_list(lines:list[str]):
            for line in lines:
                if not line.strip():
                    continue
                paragraph(f"- {line.lstrip('- ').strip()}")

        # Build structured content rather than raw markdown lines
        heading('EGFR Coverage Gap Summary',1)
        paragraph(f"Region: {CHR}:{START}-{END}")
        for profile in show_profiles:
            weight_col=profile_map[profile]
            missed,total,pct=risk_from(cov_df[cov_df[weight_col]>0],weight_col)
            heading(f"{profile} Gap: {pct:.1f}% (missed {missed:.2f} / {total:.2f})",2)
            paragraph(suitability_statement(cov_df, weight_col, profile))
            # Uncovered hotspots list
            subdf=tidy_table(cov_df,weight_col)
            uncovered=subdf[~subdf['Covered']]
            heading('Uncovered Hotspots',3)
            if uncovered.empty:
                paragraph('All weighted hotspots covered.')
            else:
                lines=[]
                for _,r in uncovered.iterrows():
                    lines.append(f"{r['Hotspot_Variant']} ({r['Position_or_Span']}) | {r['Clinical_Category']} | {r['Therapy_Relevance']} | Weight {r['Thai_weight_%']:.2f}%")
                bullet_list(lines)
        # Footer / provenance
        pdf.ln(4)
        pdf.set_font('Helvetica','I',8)
        paragraph('Generated by EGFR hotspot coverage gap estimator (exploratory tool).')

        out_buf=pdf.output(dest='S')
        pdf_bytes=bytes(out_buf) if isinstance(out_buf,(bytes,bytearray)) else str(out_buf).encode('latin-1','ignore')
    except Exception as e:
        pdf_bytes=None
        pdf_error=str(e)
    ec1, ec2 = st.columns(2)
    with ec1:
        st.download_button(label='Download coverage CSV', data=export_panel_csv, file_name='uploaded_panel_coverage.csv', mime='text/csv')
    with ec2:
        st.download_button(label='Coverage JSON', data=export_panel_json, file_name='uploaded_panel_coverage.json', mime='application/json')
    ec3, ec4 = st.columns(2)
    with ec3:
        st.download_button(label='Markdown Summary', data=markdown_summary, file_name='egfr_coverage_summary.md', mime='text/markdown')
    with ec4:
        if pdf_bytes:
            st.download_button(label='PDF Summary', data=pdf_bytes, file_name='egfr_coverage_summary.pdf', mime='application/pdf')
        else:
            st.button('PDF Summary (unavailable)', disabled=True, help=pdf_error or 'PDF generation failed')
    st.markdown('#### Blind-spot Bullets')
    for profile in show_profiles:
        weight_col=profile_map[profile]; label='Initial Dx' if profile=='Initial Dx' else 'Resistance'
        for b in bullets_for_misses('Uploaded Assay',cov_df,weight_col,label): st.markdown(f"- {b}")
    advice=reflex_advice('Uploaded Assay',cov_df)
    if advice:
        st.markdown('#### Reflex Advice')
        for a in advice: st.markdown(f"- {a}")
else:
    st.info('Awaiting probe upload to calculate coverage gaps.')
st.markdown('---'); st.caption('Exploratory modeling tool; adjust weights & footprints to test coverage scenarios.')
