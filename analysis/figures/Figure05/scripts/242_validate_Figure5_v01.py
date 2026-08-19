#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
from PIL import Image
import subprocess
P=Path(__file__).resolve().parents[1]; S=P/'source_data'; O=P/'outputs'
checks=[]
def add(n,ok,v): checks.append({'check':n,'status':'PASS' if ok else 'FAIL','value':v})
a=pd.read_csv(S/'Figure5b_McrA69_haplotype_annotations_v01.tsv',sep='\t'); m=pd.read_csv(S/'Figure5b_PTM_proximal_matrix_long_v01.tsv',sep='\t'); f=pd.read_csv(S/'Figure5c_fixed_differences_structure_map_v01.tsv',sep='\t'); e=pd.read_csv(S/'Figure5d_C452A_evidence_v01.tsv',sep='\t'); r=pd.read_csv(S/'Figure5e_raw_read_validation_summary_v01.tsv',sep='\t'); c=pd.read_csv(S/'Figure5e_competitive_remap_summary_v01.tsv',sep='\t'); k=pd.read_csv(S/'Figure5e_kmer_mappability_v01.tsv',sep='\t')
cm=dict(zip(c.metric,c.value)); focal=k[k.region=='focal_codon_overlapping_kmers']
add('haplotypes_69',len(a)==69,len(a)); add('matrix_rows_1173',len(m)==1173,len(m)); add('fixed_differences_67',len(f)==67,len(f)); add('mapped_66',int(f.mapped_to_1MRO.astype(bool).sum())==66,int(f.mapped_to_1MRO.astype(bool).sum())); add('C452A_haplotypes_3',len(e)==3,len(e)); add('variant_templates_31',int(r.iloc[0].variant_codon_templates)==31,int(r.iloc[0].variant_codon_templates)); add('canonical_templates_0',int(r.iloc[0].canonical_codon_templates)==0,int(r.iloc[0].canonical_codon_templates)); add('candidate_specific_31',int(float(cm['focal_candidate_specific_templates']))==31,cm['focal_candidate_specific_templates']); add('focal_kmer_unique',all(focal.unique_vs_competitors_fraction==1.0),focal.unique_vs_competitors_fraction.tolist())
for ext in ['pdf','svg','png']:
 p=O/f'Figure5_McrA_PTM_C452A_validation_v01.{ext}'; add(f'output_{ext}',p.exists(),str(p))
png=O/'Figure5_McrA_PTM_C452A_validation_v01.png'; im=Image.open(png); add('png_dimensions',im.width>3000 and im.height>4000,f'{im.width}x{im.height}')
pdf=O/'Figure5_McrA_PTM_C452A_validation_v01.pdf'; info=subprocess.run(['pdfinfo',str(pdf)],capture_output=True,text=True); pages='Pages:           1' in info.stdout or 'Pages:          1' in info.stdout or 'Pages: 1' in info.stdout; add('pdf_one_page',pages,info.stdout.splitlines())
df=pd.DataFrame(checks); df.to_csv(P/'QA/Figure5_final_validation_v01.tsv',sep='\t',index=False); print(df.to_string(index=False)); raise SystemExit(0 if (df.status=='PASS').all() else 1)
