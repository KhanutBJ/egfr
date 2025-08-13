# EGFR Coverage Gap Assessment Tool

Production‑oriented Streamlit app that quantifies prevalence‑weighted coverage gaps for uploaded EGFR amplicon (probe) designs across key diagnostic and resistance hotspots.

## Key Benefits

* Rapid epidemiology‑weighted gap quantification (diagnostic vs resistance contexts).
* Clear visualization (distinct amplicon colors; covered vs uncovered hotspot symbols).
* Flexible prevalence weighting to localize cohort assumptions.
* Simple CSV probe upload workflow; no code edits needed for new designs.
* Downloadable CSV/JSON outputs for design reviews, validation protocols, or regulatory documentation drafts.

## Architecture & Organization

```text
app.py               # Streamlit UI (presentation layer)
src/core.py          # Core domain logic (hotspots, scoring, risk, tables)
probe_template.csv   # Example probe design template for upload
requirements.txt     # Locked dependency list (pin as needed for prod)
```

Separation of concerns: business logic lives in `src/core.py` enabling future unit tests or alternate front‑ends (CLI, API) without duplicating logic.

## Quick Start

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

Navigate to the local Streamlit URL (default: <http://localhost:8501> ).

## Usage Workflow

1. Adjust prevalence weights in sidebar (diagnostic & resistance mixes).  
2. Download `probe_template.csv`, populate with your amplicon genomic coordinates (hg38), and upload.  
3. Select clinical profiles (Initial Dx / Resistance).  
4. Inspect plot: colored bars = amplicons; red X hotspots = uncovered (coverage gaps).  
5. Review gap percentages & bullet list; export CSV/JSON for documentation.  
6. Iterate design (add / extend amplicons) until gap risk within acceptable threshold.  

## Interpreting Metrics

Weighted coverage gap = sum(weights of uncovered loci) / sum(weights of all loci with weight>0) × 100 for that profile. This is not analytical sensitivity; it is a prevalence‑weighted omission score to prioritize design improvements or reflex strategies.

## Extending / Production Hardening

| Area | Recommendation |
|------|---------------|
| Dependency control | Pin versions in `requirements.txt` (e.g. `streamlit==1.x.y`). |
| Testing | Add pytest suite targeting `src/core.py` (hotspot coverage edge cases). |
| CI/CD | GitHub Actions: lint (flake8 / ruff), test, build, deploy (container or Streamlit Cloud). |
| Security | Validate & clamp uploaded coordinate ranges to region; reject oversized files. |
| Performance | Cache sequence & hotspot build (already using `st.cache_data`). |
| Logging | Add structured logging for uploads and risk calculations. |

## Roadmap Ideas

* Multi‑gene support (parameterize region & hotspot catalog).
* Primer design QC (GC content, length, off‑target checks).
* Longitudinal cfDNA trend modeling layer.
* Role‑based access & audit trail (if deployed internally).

## Disclaimer

Exploratory modeling & design aid only. Not a validated diagnostic device. Clinical deployment requires additional wet‑lab validation, analytical performance characterization, and regulatory compliance.
