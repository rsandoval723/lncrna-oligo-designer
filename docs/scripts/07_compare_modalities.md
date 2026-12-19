import pandas as pd
from Bio.Seq import Seq

# 1. Load ranked outputs from both modalities (index_col=0 aligns the unnamed index column in 04)
aso_df = pd.read_csv("results/04_final_vetted_asos.csv", index_col=0)
aso_df.columns = aso_df.columns.str.strip()

crispri_df = pd.read_csv("results/06_crispri_sgrnas_ranked.csv")

# 2. Format top 5 Gapmer ASOs
top_asos = aso_df.head(5).copy()
aso_summary = pd.DataFrame({
    "modality": "Gapmer ASO (RNase H1)",
    "candidate_id": [f"MALAT1_ASO_{int(r['start'])}_{int(r['end'])}" for _, r in top_asos.iterrows()],
    "locus_region": [f"Transcript +{int(r['start'])}..+{int(r['end'])} nt" for _, r in top_asos.iterrows()],
    "strand": "-",
    "core_sequence_5to3": top_asos["aso_seq"].astype(str).str.strip(),
    "gc_percent": top_asos["gc_percent"],
    "specificity_summary": [f"{int(r['offtarget_hits_17plus'])} BLAST hits (>=17/20)" for _, r in top_asos.iterrows()],
    "wetlab_order_notes": [
        f"5-10-5 LNA/MOE-PS gapmer (Tm={r['tm_celsius']}C, score={r['design_score']})"
        for _, r in top_asos.iterrows()
    ],
})

# 3. Format top 5 CRISPRi sgRNAs + generate BsmBI cloning oligos (pLKO.1 / lentiGuide-Puro)
top_guides = crispri_df.head(5).copy()

def make_bsmbi_oligos(spacer):
    s = spacer if spacer.startswith("G") else "G" + spacer
    fwd_oligo = f"5'-CACCG{s[1:]}-3'" if spacer.startswith("G") else f"5'-CACC{s}-3'"
    rev_comp = str(Seq(s).reverse_complement())
    rev_oligo = f"5'-AAAC{rev_comp}-3'"
    return f"Fwd: {fwd_oligo} | Rev: {rev_oligo}"

crispri_summary = pd.DataFrame({
    "modality": "CRISPRi sgRNA (dCas9-KRAB)",
    "candidate_id": top_guides["guide_id"],
    "locus_region": [f"Promoter {r['pam_tss_offset']:+d} bp (PAM: {r['pam']})" for _, r in top_guides.iterrows()],
    "strand": top_guides["strand"],
    "core_sequence_5to3": top_guides["spacer_seq"],
    "gc_percent": top_guides["gc_percent"],
    "specificity_summary": [
        f"0mm:{r['ot_0mm']}, 1mm:{r['ot_1mm']}, 2mm:{r['ot_2mm']} (GENCODE v47)"
        for _, r in top_guides.iterrows()
    ],
    "wetlab_order_notes": top_guides["spacer_seq"].apply(make_bsmbi_oligos),
})

# 4. Combine into one unified wet-lab validation shortlist
shortlist = pd.concat([aso_summary, crispri_summary], ignore_index=True)
shortlist.to_csv("results/07_final_therapeutic_shortlist.csv", index=False)

print("Saved unified therapeutic shortlist to results/07_final_therapeutic_shortlist.csv\n")
print(shortlist[["modality", "candidate_id", "locus_region", "gc_percent", "specificity_summary"]].to_string(index=False))
