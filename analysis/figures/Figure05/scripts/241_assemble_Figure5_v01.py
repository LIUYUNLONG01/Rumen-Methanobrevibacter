#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import textwrap
import zipfile
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import FancyBboxPatch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image, ImageChops

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT
OLD = ROOT
REAL = ROOT
WORK = ROOT

COLORS = {
    'MCRI': '#376A9D',
    'MCRII': '#D56A3A',
    'C452A': '#7A4E9D',
    'fusion': '#3B8B75',
    'dark': '#2D3338',
    'mid': '#72777D',
    'light': '#E8EAED',
    'near5': '#B33A3A',
    'near10': '#D49A3A',
    'teal': '#2B8C8C',
    'green': '#3B8B75',
    'gray': '#A5A9AD',
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def setup_dirs():
    if OUT.exists():
        shutil.rmtree(OUT)
    for d in ['inputs', 'source_data', 'scripts', 'outputs/structure_renders', 'outputs/panels', 'QA', 'docs', 'provenance']:
        (OUT / d).mkdir(parents=True, exist_ok=True)


def copy_inputs_and_source():
    # Frozen upstream analytical inputs.
    input_map = {
        OLD / 'inputs/Methanobrevibacter_McrA69_aligned_v01.faa': 'Methanobrevibacter_McrA69_aligned_v01.faa',
        OLD / 'inputs/Methanobrevibacter_McrA69.treefile': 'Methanobrevibacter_McrA69.treefile',
        OLD / 'inputs/McrA_reference_PTM_sites_v01.tsv': 'McrA_reference_PTM_sites_v01.tsv',
        OLD / 'inputs/McrA_fixed_differences_1MRO_structure_map_v01.tsv': 'McrA_fixed_differences_1MRO_structure_map_v01.tsv',
        OLD / 'inputs/McrA69_MCRI_MCRII_fixed_differences_v01.tsv': 'McrA69_MCRI_MCRII_fixed_differences_v01.tsv',
        OLD / 'inputs/C452A_codon_state_unrooted_split_v01.tsv': 'C452A_codon_state_unrooted_split_v01.tsv',
        WORK / '瘤胃产甲烷菌/18_manuscript_evidence_synthesis/01_tables/C452A_final_candidate_evidence_table_v01.tsv': 'C452A_final_candidate_evidence_table_v01.tsv',
        WORK / 'phase8eA/16_A_project_level_read_screen/01_runs/ERR3525315/run_summary_v04.tsv': 'ERR3525315_raw_read_run_summary_v04.tsv',
        WORK / 'phase8f/17_competitive_McrA_contig_QA/02_results/ERR3525315_focal_template_competitive_assignments_v01.tsv': 'ERR3525315_focal_template_competitive_assignments_v01.tsv',
        WORK / 'phase8f/17_competitive_McrA_contig_QA/03_kmer_mappability/A_candidate_kmer_mappability_summary_v01.tsv': 'A_candidate_kmer_mappability_summary_v01.tsv',
        WORK / '瘤胃产甲烷菌/18_manuscript_evidence_synthesis/01_tables/phase8f_competitive_QA_corrected_v02.tsv': 'phase8f_competitive_QA_corrected_v02.tsv',
        REAL / 'inputs/1MRO_experimental_coordinates_v01.cif': '1MRO_experimental_coordinates_v01.cif',
        REAL / 'inputs/1MRO_coordinate_provenance_v02.txt': '1MRO_coordinate_provenance_v02.txt',
    }
    for src, name in input_map.items():
        if not src.exists():
            raise FileNotFoundError(src)
        shutil.copy2(src, OUT / 'inputs' / name)

    source_map = {
        OLD / 'source_data/Figure3a_PTM_parent_site_conservation_v01.tsv': 'Figure5a_PTM_parent_site_conservation_v01.tsv',
        OLD / 'source_data/Figure3ab_selected_site_metadata_v01.tsv': 'Figure5ab_selected_site_metadata_v01.tsv',
        OLD / 'source_data/Figure3b_McrA69_haplotype_annotations_v01.tsv': 'Figure5b_McrA69_haplotype_annotations_v01.tsv',
        OLD / 'source_data/Figure3b_active_site_matrix_long_v01.tsv': 'Figure5b_PTM_proximal_matrix_long_v01.tsv',
        OLD / 'source_data/Figure3c_fixed_differences_structure_map_v01.tsv': 'Figure5c_fixed_differences_structure_map_v01.tsv',
        OLD / 'source_data/Figure3d_C452A_evidence_v01.tsv': 'Figure5d_C452A_evidence_v01.tsv',
        OLD / 'source_data/Figure3d_C452A_clade_summary_v01.tsv': 'Figure5d_C452A_clade_summary_v01.tsv',
        OLD / 'source_data/Figure3_key_metrics_v01.tsv': 'Figure5_key_metrics_v01.tsv',
    }
    for src, name in source_map.items():
        shutil.copy2(src, OUT / 'source_data' / name)

    # Update final evidence tier to A+ where validated.
    ev_path = OUT / 'source_data/Figure5d_C452A_evidence_v01.tsv'
    ev = pd.read_csv(ev_path, sep='\t')
    ev.loc[ev.haplotype_id == 'MCRA_HAP0021', 'evidence_level'] = 'A+'
    ev.to_csv(ev_path, sep='\t', index=False)

    run = pd.read_csv(OUT / 'inputs/ERR3525315_raw_read_run_summary_v04.tsv', sep='\t')
    run.to_csv(OUT / 'source_data/Figure5e_raw_read_validation_summary_v01.tsv', sep='\t', index=False)
    comp = pd.read_csv(OUT / 'inputs/phase8f_competitive_QA_corrected_v02.tsv', sep='\t')
    comp.to_csv(OUT / 'source_data/Figure5e_competitive_remap_summary_v01.tsv', sep='\t', index=False)
    assign = pd.read_csv(OUT / 'inputs/ERR3525315_focal_template_competitive_assignments_v01.tsv', sep='\t')
    assign.to_csv(OUT / 'source_data/Figure5e_focal_template_assignments_v01.tsv', sep='\t', index=False)
    km = pd.read_csv(OUT / 'inputs/A_candidate_kmer_mappability_summary_v01.tsv', sep='\t')
    km.to_csv(OUT / 'source_data/Figure5e_kmer_mappability_v01.tsv', sep='\t', index=False)

    # Copy already rendered true-coordinate structure panels; rerender script included below.
    shutil.copy2(REAL / 'outputs/real3D/Figure3a_1MRO_PTM_map_clean_v02.png', OUT / 'outputs/structure_renders/Figure5a_1MRO_PTM_map_real3D_v01.png')
    shutil.copy2(REAL / 'outputs/real3D/Figure3c_1MRO_fixed_differences_clean_v02.png', OUT / 'outputs/structure_renders/Figure5c_1MRO_fixed_differences_real3D_v01.png')


def setup_style():
    mpl.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'DejaVu Sans'],
        'font.size': 7.4,
        'axes.titlesize': 8.7,
        'axes.labelsize': 7.5,
        'xtick.labelsize': 6.3,
        'ytick.labelsize': 6.3,
        'legend.fontsize': 6.3,
        'axes.linewidth': 0.7,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'svg.fonttype': 'none',
        'figure.facecolor': 'white',
        'savefig.facecolor': 'white',
    })


def panel_label(ax, label):
    ax.text(-0.07, 1.04, label, transform=ax.transAxes, fontsize=11, fontweight='bold', va='top')


def trim_white(path: Path, margin=10):
    image = Image.open(path).convert('RGB')
    bg = Image.new('RGB', image.size, (255, 255, 255))
    diff = ImageChops.difference(image, bg).convert('L')
    bbox = diff.point(lambda x: 255 if x > 8 else 0).getbbox()
    if bbox:
        l,t,r,b = bbox
        image = image.crop((max(0,l-margin), max(0,t-margin), min(image.width,r+margin), min(image.height,b+margin)))
    return np.asarray(image)


def draw_a(ax, ptm):
    ax.set_title('PTM parent sites on experimental McrA', loc='left', fontweight='bold', pad=3)
    panel_label(ax, 'a')
    ax.axis('off')
    img = trim_white(OUT / 'outputs/structure_renders/Figure5a_1MRO_PTM_map_real3D_v01.png')
    iax = ax.inset_axes([0.02, 0.35, 0.96, 0.64])
    iax.imshow(img, interpolation='lanczos'); iax.axis('off'); iax.set_zorder(0)
    ax.set_zorder(2); ax.patch.set_alpha(0)
    items = [
        ('MHS257 / H257', COLORS['near10']), ('AGM271 / R271', COLORS['near10']), ('MGN400 / Q400', COLORS['near10']),
        ('GL3_445 / G445', COLORS['near10']), ('DYA450 / D450', COLORS['near10']), ('SMC452 / C452', COLORS['C452A'])]
    positions = [(0.02,0.25),(0.35,0.25),(0.68,0.25),(0.02,0.17),(0.35,0.17),(0.68,0.17)]
    for (label,col),(x,y) in zip(items,positions):
        ax.scatter([x],[y], transform=ax.transAxes, s=13, color=col, edgecolor='white', linewidth=0.35)
        ax.text(x+0.025,y,label,transform=ax.transAxes,fontsize=4.9,va='center',color=col if col==COLORS['C452A'] else COLORS['dark'])
    ax.text(0.015,0.090,'5/6 PTM parent residues invariant',transform=ax.transAxes,fontsize=5.7,color=COLORS['dark'],va='center')
    ax.text(0.70,0.090,'F430 shown in teal',transform=ax.transAxes,fontsize=5.1,color=COLORS['teal'],va='center')
    ax.text(0.015,0.018,'SMC452: C in 66/69; A in 3 MCRII haplotypes',transform=ax.transAxes,fontsize=5.5,color=COLORS['C452A'],va='bottom')


def draw_b(ax, annotations, matrix, sites):
    ax.set_title('PTM-proximal variation across 69 McrA haplotypes', loc='left', fontweight='bold', pad=3)
    panel_label(ax, 'b')
    anns = annotations.sort_values('display_order')
    site_order = sites.sort_values('site_order')
    hap_order = anns.haplotype_id.tolist(); col_order = site_order.display_label.tolist()
    state_code = {'MCRI_signature':0,'MCRII_signature':1,'PTM_parent':2,'PTM_variant':3,'other':4,'gap':5}
    pivot = matrix.pivot(index='haplotype_id', columns='display_label', values='residue_state').reindex(index=hap_order, columns=col_order)
    arr = pivot.apply(lambda c: c.map(state_code)).astype(float).to_numpy()
    cmap=ListedColormap([COLORS['MCRI'],COLORS['MCRII'],'#F5F5F5',COLORS['C452A'],'#555B61','#FFFFFF'])
    ax.imshow(arr,aspect='auto',interpolation='nearest',cmap=cmap,vmin=-0.5,vmax=5.5)
    ax.set_xticks(np.arange(len(col_order))); ax.set_xticklabels(col_order,rotation=90,ha='center',va='top')
    key=set(anns.loc[anns.is_C452A | anns.cultured_reference,'haplotype_id']); key.update(['MCRA_HAP0058','MCRA_HAP0127','MCRA_HAP0151'])
    pos=[i for i,h in enumerate(hap_order) if h in key]
    ax.set_yticks(pos); ax.set_yticklabels([hap_order[i].replace('MCRA_','') for i in pos]); ax.tick_params(length=0,pad=1.3)
    classes=anns.paralog_class.tolist()
    for i in range(1,len(classes)):
        if classes[i]!=classes[i-1]:
            ax.axhline(i-0.5,color='white',lw=1.6); ax.axhline(i-0.5,color='#757575',lw=0.45)
    neighborhoods=site_order.nearest_PTM_site.tolist()
    for j in range(1,len(neighborhoods)):
        if neighborhoods[j]!=neighborhoods[j-1]: ax.axvline(j-0.5,color='white',lw=1.5)
    ncol=len(col_order); x1,x2,x3=ncol+0.15,ncol+0.70,ncol+1.25
    class_col={'MCRI_LIKE':COLORS['MCRI'],'MCRII_MrtA_LIKE':COLORS['MCRII'],'MIXED_OR_UNRESOLVED':COLORS['gray']}
    qual_col={'HQ':'#30343B','MQ':'#80858B','Below MQ':'#D2D5D8','Unknown':'white'}
    for i,row in anns.reset_index(drop=True).iterrows():
        ax.add_patch(Rectangle((x1,i-0.5),0.35,1,facecolor=class_col.get(row.paralog_class,'white'),edgecolor='none'))
        ax.add_patch(Rectangle((x2,i-0.5),0.35,1,facecolor=qual_col.get(row.quality_label,'white'),edgecolor='none'))
        ax.add_patch(Rectangle((x3,i-0.5),0.35,1,facecolor=COLORS['C452A'] if row.is_C452A else 'white',edgecolor='#D0D0D0',linewidth=0.15))
    for x,l in [(x1,'L'),(x2,'Q'),(x3,'A')]: ax.text(x+0.17,0.995,l,transform=ax.get_xaxis_transform(),ha='center',va='top',fontsize=5.2,fontweight='bold')
    ax.set_xlim(-0.5,ncol+1.75)
    handles=[mpl.patches.Patch(color=COLORS['MCRI'],label='MCRI signature'),mpl.patches.Patch(color=COLORS['MCRII'],label='MCRII signature'),mpl.patches.Patch(color='#F5F5F5',ec='#C0C0C0',label='PTM parent'),mpl.patches.Patch(color=COLORS['C452A'],label='PTM variant')]
    ax.legend(handles=handles,loc='upper left',bbox_to_anchor=(0.008,0.993),ncol=2,frameon=True,facecolor='white',edgecolor='#D3D6D8',framealpha=0.93,handlelength=1.0,columnspacing=1.0,borderaxespad=0.2,borderpad=0.25)


def draw_c(ax):
    ax.set_title('MCRI–MCRII fixed differences on McrA', loc='left', fontweight='bold', pad=3)
    panel_label(ax,'c'); ax.axis('off')
    img=trim_white(OUT/'outputs/structure_renders/Figure5c_1MRO_fixed_differences_real3D_v01.png',margin=16)
    iax=ax.inset_axes([0.22,0.015,0.78,0.94]); iax.imshow(img,interpolation='lanczos'); iax.axis('off'); iax.set_zorder(0)
    ax.set_zorder(2); ax.patch.set_alpha(0)
    ax.text(0.015,0.945,'67 fixed differences\n66 mapped to 1MRO',transform=ax.transAxes,ha='left',va='top',fontsize=5.8,bbox=dict(boxstyle='round,pad=0.23',fc='white',ec='#C9CDD1',lw=0.55,alpha=0.94))
    for k,(col,label) in enumerate([(COLORS['near5'],'5 within ±5 columns'),(COLORS['near10'],'11 within ±10 columns'),('#A5A9AD','other mapped differences')]):
        y=0.675-0.105*k; ax.scatter([0.038],[y],transform=ax.transAxes,s=16,color=col,edgecolor='white',linewidth=0.35); ax.text(0.069,y,label,transform=ax.transAxes,fontsize=5.3,va='center')


def draw_d(ax,evidence,clade):
    ax.set_title('C452A lineage and evidence hierarchy',loc='left',fontweight='bold',pad=3); panel_label(ax,'d'); ax.axis('off'); ax.set_xlim(0,1); ax.set_ylim(0,1)
    ax.plot([0.08,0.20],[0.57,0.57],color=COLORS['dark'],lw=0.9); ax.plot([0.20,0.20],[0.30,0.82],color=COLORS['dark'],lw=0.9)
    ys=[0.79,0.56,0.33]
    for y,hap in zip(ys,['HAP0021','HAP0025','HAP0054']):
        ax.plot([0.20,0.36],[y,y],color=COLORS['dark'],lw=0.9); ax.scatter([0.36],[y],s=22,color=COLORS['C452A']); ax.text(0.39,y,hap,va='center',fontsize=6.4)
    row=clade.iloc[0]; ax.text(0.07,0.66,f'SH-aLRT {row.SH_aLRT:g}\nUFBoot {row.UFBoot:g}',fontsize=6.0,ha='left'); ax.text(0.07,0.18,'Exact unrooted split\nModerate support',fontsize=5.9,color=COLORS['mid'])
    tier_y={'A+':0.76,'B':0.51,'C':0.26}; tier_col={'A+':COLORS['C452A'],'B':'#8D75A8','C':'#B9AACA'}
    for _,r in evidence.sort_values('checkm2_completeness',ascending=False).iterrows():
        tier=str(r.evidence_level); y=tier_y[tier]
        ax.add_patch(FancyBboxPatch((0.53,y-0.085),0.44,0.17,boxstyle='round,pad=0.012,rounding_size=0.015',facecolor='white',edgecolor=tier_col[tier],lw=0.9))
        ax.add_patch(Rectangle((0.53,y-0.085),0.060,0.17,facecolor=tier_col[tier],edgecolor='none'))
        ax.text(0.560,y,tier,color='white',fontweight='bold',ha='center',va='center',fontsize=6.9)
        comp=f'{r.checkm2_completeness:.1f}% comp.; {r.checkm2_contamination:.1f}% cont.'
        status='raw-read validated' if tier=='A+' else ('complete locus' if tier=='B' else 'fragmented locus')
        ax.text(0.61,y+0.035,r.haplotype_id.replace('MCRA_',''),fontsize=6.1,va='center',fontweight='bold'); ax.text(0.61,y-0.012,comp,fontsize=5.3,color=COLORS['mid'],va='center'); ax.text(0.61,y-0.052,status,fontsize=5.2,color=tier_col[tier],va='center')


def card(ax,x,y,w,h,title):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.012,rounding_size=0.015',facecolor='white',edgecolor='#C8CDD1',lw=0.65))
    ax.text(x+0.02,y+h-0.05,title,fontsize=6.2,fontweight='bold',va='top',color=COLORS['dark'])


def draw_e(ax,run,comp,kmer):
    ax.set_title('Raw reads and competitive remapping validate the HAP0021 C452A allele',loc='left',fontweight='bold',pad=3); panel_label(ax,'e'); ax.axis('off'); ax.set_xlim(0,1); ax.set_ylim(0,1)
    r=run.iloc[0]; cm=dict(zip(comp.metric,comp.value))
    card(ax,0.015,0.10,0.305,0.78,'Whole-contig support')
    ax.text(0.04,0.72,'7,917 bp candidate contig',fontsize=5.8)
    # breadth bars
    for y,label,val,col in [(0.59,'Contig breadth ≥1×',float(r.whole_contig_breadth_1x),COLORS['MCRI']),(0.47,'Contig breadth ≥10×',float(r.whole_contig_breadth_10x),COLORS['teal']),(0.35,'McrA gene breadth ≥5×',float(r.gene_breadth_5x),COLORS['MCRII'])]:
        ax.text(0.04,y+0.035,label,fontsize=5.2,va='bottom'); ax.add_patch(Rectangle((0.04,y),0.22,0.032,facecolor='#E7EAED',edgecolor='none')); ax.add_patch(Rectangle((0.04,y),0.22*val,0.032,facecolor=col,edgecolor='none')); ax.text(0.275,y+0.016,f'{100*val:.1f}%',fontsize=5.2,va='center',ha='right')
    ax.text(0.04,0.23,f'Mean depth {float(r.whole_contig_mean_depth):.1f}×; median {float(r.whole_contig_median_depth):.0f}×',fontsize=5.3)
    ax.text(0.04,0.16,f'Focal codon depth: {int(r.focal_codon_depth_position_1)}/{int(r.focal_codon_depth_position_2)}/{int(r.focal_codon_depth_position_3)}×',fontsize=5.3,color=COLORS['mid'])

    card(ax,0.345,0.10,0.305,0.78,'Allele and strand support')
    # allele bars
    maxn=31
    for y,label,n,col in [(0.62,'Variant AGC',int(r.variant_codon_templates),COLORS['C452A']),(0.48,'Canonical ACA',int(r.canonical_codon_templates),COLORS['gray']),(0.34,'Other codons',int(r.other_codon_templates),COLORS['gray'])]:
        ax.text(0.37,y+0.038,label,fontsize=5.4,va='bottom'); ax.add_patch(Rectangle((0.37,y),0.20,0.045,facecolor='#ECEEEF',edgecolor='none')); ax.add_patch(Rectangle((0.37,y),0.20*(n/maxn),0.045,facecolor=col,edgecolor='none')); ax.text(0.59,y+0.022,str(n),fontsize=5.7,fontweight='bold',va='center')
    fwd=int(r.variant_forward_templates); rev=int(r.variant_reverse_templates); total=fwd+rev
    ax.text(0.37,0.24,'Orientation balance',fontsize=5.2)
    ax.add_patch(Rectangle((0.37,0.18),0.20,0.045,facecolor='#ECEEEF',edgecolor='none'))
    ax.add_patch(Rectangle((0.37,0.18),0.20*fwd/total,0.045,facecolor=COLORS['MCRI'],edgecolor='none'))
    ax.add_patch(Rectangle((0.37+0.20*fwd/total,0.18),0.20*rev/total,0.045,facecolor=COLORS['MCRII'],edgecolor='none'))
    ax.text(0.37,0.145,f'Forward {fwd}',fontsize=5.0,color=COLORS['MCRI']); ax.text(0.57,0.145,f'Reverse {rev}',fontsize=5.0,color=COLORS['MCRII'],ha='right')

    card(ax,0.675,0.10,0.310,0.78,'Competitive specificity')
    vals=[('Candidate-only',int(float(cm['focal_candidate_only_templates'])),COLORS['C452A']),('Unique best',int(float(cm['focal_candidate_unique_best_templates'])),COLORS['green']),('Tied/competitor',int(float(cm['focal_tied_best_templates'])+float(cm['focal_competitor_best_templates'])),COLORS['gray'])]
    for i,(label,n,col) in enumerate(vals):
        y=0.64-i*0.12; ax.text(0.70,y+0.038,label,fontsize=5.3,va='bottom'); ax.add_patch(Rectangle((0.70,y),0.19,0.04,facecolor='#ECEEEF',edgecolor='none')); ax.add_patch(Rectangle((0.70,y),0.19*n/31,0.04,facecolor=col,edgecolor='none')); ax.text(0.91,y+0.020,str(n),fontsize=5.5,fontweight='bold',va='center')
    ax.text(0.70,0.30,'31/31 candidate-specific templates',fontsize=5.5,fontweight='bold',color=COLORS['C452A'])
    focal=kmer[kmer.region=='focal_codon_overlapping_kmers'].sort_values('kmer_size')
    y=0.22
    for _,kr in focal.iterrows():
        ax.text(0.70,y,f"{int(kr.kmer_size)}-mer focal uniqueness",fontsize=5.1,va='center'); ax.text(0.95,y,f"{100*float(kr.unique_vs_competitors_fraction):.0f}%",fontsize=5.3,fontweight='bold',ha='right',va='center',color=COLORS['teal']); y-=0.075
    ax.text(0.015,0.025,'Evidence supports the genomic AGC codon and its contig assignment; PTM state and catalytic effect remain untested.',fontsize=5.3,color=COLORS['mid'])


def assemble():
    setup_style(); sd=OUT/'source_data'; out=OUT/'outputs'
    anns=pd.read_csv(sd/'Figure5b_McrA69_haplotype_annotations_v01.tsv',sep='\t')
    sites=pd.read_csv(sd/'Figure5ab_selected_site_metadata_v01.tsv',sep='\t')
    matrix=pd.read_csv(sd/'Figure5b_PTM_proximal_matrix_long_v01.tsv',sep='\t')
    ptm=pd.read_csv(sd/'Figure5a_PTM_parent_site_conservation_v01.tsv',sep='\t')
    ev=pd.read_csv(sd/'Figure5d_C452A_evidence_v01.tsv',sep='\t')
    cl=pd.read_csv(sd/'Figure5d_C452A_clade_summary_v01.tsv',sep='\t')
    run=pd.read_csv(sd/'Figure5e_raw_read_validation_summary_v01.tsv',sep='\t')
    comp=pd.read_csv(sd/'Figure5e_competitive_remap_summary_v01.tsv',sep='\t')
    km=pd.read_csv(sd/'Figure5e_kmer_mappability_v01.tsv',sep='\t')
    fig=plt.figure(figsize=(7.09,8.6),constrained_layout=False)
    gs=fig.add_gridspec(4,2,width_ratios=[0.43,0.57],height_ratios=[0.22,0.27,0.24,0.27],left=0.07,right=0.985,bottom=0.045,top=0.972,wspace=0.20,hspace=0.42)
    axes=[fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0:3,1]),fig.add_subplot(gs[1,0]),fig.add_subplot(gs[2,0]),fig.add_subplot(gs[3,:])]
    draw_a(axes[0],ptm); draw_b(axes[1],anns,matrix,sites); draw_c(axes[2]); draw_d(axes[3],ev,cl); draw_e(axes[4],run,comp,km)
    base=out/'Figure5_McrA_PTM_C452A_validation_v01'
    fig.savefig(base.with_suffix('.pdf'))
    fig.savefig(base.with_suffix('.svg'))
    fig.savefig(base.with_suffix('.png'),dpi=600)
    fig.savefig(out/'Figure5_McrA_PTM_C452A_validation_v01_preview.png',dpi=180)
    # individual panels
    for label,ax in zip('abcde',axes):
        bbox=ax.get_window_extent().transformed(fig.dpi_scale_trans.inverted()).expanded(1.08,1.12)
        fig.savefig(out/f'panels/Figure5_panel_{label}_v01.png',dpi=300,bbox_inches=bbox,pad_inches=0.03)
    plt.close(fig)


if __name__ == '__main__':
    # The distributed script operates only on the frozen Figure 5 package.
    OUT = Path(__file__).resolve().parents[1]
    assemble()
