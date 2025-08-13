import pandas as pd
from src.core import build_hotspots, DEFAULT_WEIGHTS, score_panel, risk_from, START

# Simple synthetic amplicons covering only part of region

def test_score_panel_snv_covered():
    w = DEFAULT_WEIGHTS.copy()
    hotspots = build_hotspots(w)
    # pick L858R position
    l858r_pos = int(hotspots[hotspots['assay']=='EGFR L858R']['pos'].iloc[0])
    amps = pd.DataFrame([{'assay':'Amp1','start':l858r_pos-5,'end':l858r_pos+5}])
    scored = score_panel(amps, hotspots)
    row = scored[scored['Assay']=='EGFR L858R'].iloc[0]
    assert row['covered'] is True


def test_score_panel_snv_uncovered():
    w = DEFAULT_WEIGHTS.copy()
    hotspots = build_hotspots(w)
    # Amp far away
    amps = pd.DataFrame([{'assay':'Amp1','start':START+50,'end':START+80}])
    scored = score_panel(amps, hotspots)
    assert not scored[scored['Assay']=='EGFR L858R']['covered'].any()


def test_risk_from_sum():
    w = DEFAULT_WEIGHTS.copy()
    hotspots = build_hotspots(w)
    # Cover nothing
    amps = pd.DataFrame([{'assay':'Amp1','start':55173050,'end':55173080}])
    scored = score_panel(amps, hotspots)
    missed,total,pct = risk_from(scored[scored['thai_weight_dx']>0], 'thai_weight_dx')
    assert abs(missed - total) < 1e-6
    assert pct > 0
