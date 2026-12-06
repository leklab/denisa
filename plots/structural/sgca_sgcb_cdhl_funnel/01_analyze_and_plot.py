#!/usr/bin/env python3
"""SGCA 49 -> CDHL 12 interface analysis, with SGCB comparison.

SOURCE/OUTPUT DESIGN (reviewer revision, 2026-11-18)
----------------------------------------------------
- Structural model: deposited rabbit DGC cryo-EM, PDB 9C3C (auth chains a/b/d/g).
- Contact: >=1 heavy atom <= 5.0 A from a *different sarcoglycan* chain.
  Multiple atomic contacts to the same partner position count once.
- Exposure: isolated-chain Shrake-Rupley SASA / Wilke maximum SASA >= 0.25.
  Probe = 1.4 A; sphere sample points = 200. RSA does NOT imply contact.
- SGCA funnel: 49 (contact AND exposed) -> 12 with HUMAN CDHL 24-131.
- Main null: exposed positions with NO contact to ANY of the other three SGCs.
  No SGCA-SGCA / SGCB-SGCB self contacts are considered.
- SGCA fitness: mean HIGH-confidence Missense fitness_normalized per HUMAN
  position, using only assay scores, never zero-imputing missing values.
- SGCB fitness: published Li et al., JCI 2023 Table S2 Functional_Score.
  The supplied mapped 19-substitution table is audited against per-site means.
  SGCA and SGCB score scales are NOT directly interchangeable.
- ClinVar: at a modeled position, *any* P/LP missense classification wins.
  Primary table denominator = ALL modeled positions in each group; absence
  of P/LP does NOT mean benign. Annotation-only analysis is also output.
  SGCA uses the 2026-02-06 updated column of supplied manuscript dataset;
  SGCB uses the 2023 published clinical subset Table S3 ClinVar column,
  NOT an exhaustive or up-to-date ClinVar download. Do not directly
  interpret SGCA and SGCB ClinVar fractions as comparable ascertainment.
- Tests: 2-sided Mann-Whitney U on one mean per residue and Fisher's exact
  on one P/LP flag per site. Site-level observations, exploratory/unadjusted.
- Substitution classes: EXPLORATORY, no significance tests; individual
  missense substitutions are not independent across the same residue.
- Critically, B-factors are *experimental refinement quantities*, NOT pLDDT.
  Region B-factors motivate focus but do not establish a hard confidence cutoff.

RUN
---
python 01_analyze_and_plot.py \\
  --cif '../9C3C (1).cif' \\
  --sgca '../sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf_updateClinVar_v2.tsv' \\
  --sgcb-variants '../04_SGCB_all_variant_scores_mapped(1).tsv' \\
  --sgcb-means '../02_SGCB_rabbit_9C3C_position_means(1).tsv' \\
  --sgcb-xlsx '../JCI168156.sdt1-6(1).xlsx' \\
  --out .

REQUIRES: Python 3.10+, numpy, scipy, biopython, matplotlib.
Does not require R, pandas, openpyxl, or a separate ClinVar download.
"""

from __future__ import annotations
import argparse
import csv
from collections import defaultdict
from copy import deepcopy
from hashlib import sha256
from math import isfinite
from pathlib import Path
import sys
from zipfile import ZipFile
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import fisher_exact, mannwhitneyu
from Bio.PDB import MMCIFParser, Polypeptide
from Bio.PDB.DSSP import residue_max_acc
from Bio.PDB.SASA import ShrakeRupley

CONTACT_A = 5.0
RSA_MIN = 0.25
CHAIN_NAMES = {'a': 'SGCA', 'b':'SGCB', 'd':'SGCD', 'g':'SGCG'}
CDHL_LOW, CDHL_HIGH = 24, 131  # HUMAN SGCA coordinates
EXPECTED_12 = (63,68,69,70,71,74,106,108,110,111,113,115)
FIG2E = {71,108,113,275,277}  # rabbit positions highlighted in Nature Fig 2e
AA20 = tuple('ACDEFGHIKLMNPQRSTVWY')
# Explicit, pragmatic chemistry classes for descriptive visualization ONLY.
# Pro and Gly are separated because their backbone effects are distinctive.
AA_CLASS = {**dict.fromkeys('AVILMFWY','Nonpolar'),
            **dict.fromkeys('STNQC','Polar'),
            **dict.fromkeys('DEKRH','Charged'),
            **dict.fromkeys('GP','Gly/Pro')}
assert set(AA_CLASS) == set(AA20)


def load_tsv(path):
    with open(path, encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(path, rows, columns=None):
    rows=list(rows)
    if columns is None:
        columns=list(rows[0]) if rows else []
    with open(path, 'w', encoding='utf-8', newline='') as f:
        w=csv.DictWriter(f, delimiter='\t', fieldnames=columns, extrasaction='ignore', lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:fmt(row.get(k)) for k in columns})


def fmt(x):
    if x is None: return ''
    if isinstance(x, (np.integer,)): return int(x)
    if isinstance(x, (np.floating, float)):
        return f'{float(x):.12g}' if isfinite(float(x)) else ''
    if isinstance(x,bool): return 'Yes' if x else 'No'
    return x


def n_float(x):
    if x is None or str(x).strip().upper() in ('','NA','NAN','NONE','-','.'): return None
    try: v=float(x)
    except (ValueError,TypeError): return None
    return v if isfinite(v) else None


def median(numbers):
    numbers=[float(x) for x in numbers if x is not None and isfinite(float(x))]
    return float(np.median(numbers)) if numbers else None


def mean(numbers):
    numbers=[float(x) for x in numbers if x is not None and isfinite(float(x))]
    return float(np.mean(numbers)) if numbers else None


def rabbit_to_human_sgca(r):
    # CORRECTED manuscript mapping; do not use the old residue-52 deletion.
    if r==1: return 1
    if r==2: return None
    if 3<=r<=54: return r-1
    if r>=55: return r
    raise ValueError(f'Unexpected SGCA rabbit number {r}')


def sgca_domain(h):
    if h is None:return 'Unmapped'
    if h<=23: return 'SP'
    if h<=131: return 'CDHL'
    if h<=251: return 'SEA'
    if h<=285: return 'TM-proximal'
    if h<=315: return 'TM'
    return 'Cytoplasmic'


def read_sgcb_table_s3(path):
    """Read ONLY clinical Table S3, ClinVar column, from published OOXML.

    Direct OOXML reader prevents sheet-selection and field-misalignment issues.
    Does not use SGCB's 'Consensus_Pathogenicity' as if it were ClinVar.
    """
    main='http://schemas.openxmlformats.org/spreadsheetml/2006/main'
    reln='http://schemas.openxmlformats.org/officeDocument/2006/relationships'
    with ZipFile(path) as z:
        workbook=ET.fromstring(z.read('xl/workbook.xml'))
        rel=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        destinations={r.get('Id'):r.get('Target').lstrip('/') for r in rel}
        target_sheet=next((s for s in workbook.find(f'{{{main}}}sheets')
                           if s.get('name')=='Table S3 (Clinical Variants)'),None)
        if target_sheet is None: raise ValueError('Missing clinical Table S3')
        target=destinations[target_sheet.get(f'{{{reln}}}id')]
        name=target if target.startswith('xl/') else 'xl/'+target
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            strings=[''.join(t.text or '' for t in si.iter(f'{{{main}}}t'))
                     for si in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        sheet=ET.fromstring(z.read(name))
        rows=[]
        for r in sheet.find(f'{{{main}}}sheetData'):
            data={}
            for cell in r:
                ref=cell.get('r'); col=''.join(c for c in ref if c.isalpha())
                v=cell.find(f'{{{main}}}v'); inline=cell.find(f'{{{main}}}is')
                if v is not None:
                    val=v.text or ''
                    if cell.get('t')=='s': val=strings[int(val)]
                elif inline is not None:
                    val=''.join(t.text or '' for t in inline.iter(f'{{{main}}}t'))
                else:continue
                data[col]=str(val).strip()
            if data:rows.append(data)
    if not rows: raise ValueError('Clinical Table S3 empty')
    reverse={name:col for col,name in rows[0].items()}
    keys=('AA1','Position','AA2','Variant','Consequence','ClinVar')
    if not set(keys)<=set(reverse): raise ValueError(f'SGCB S3 missing {set(keys)-set(reverse)}')
    out=[]
    for r in rows[1:]:
        d={k:r.get(reverse[k],'') for k in keys}
        if d['Consequence'].lower() != 'missense': continue
        d['Position']=int(d['Position'])
        # Published Table S3 contains a known Variant-label typo (e.g. M100K
        # vs AA1=M, position=100, AA2=L). As with the supplied mapping script,
        # treat AA1/Position/AA2 as authoritative; retain an audit flag.
        d['variant_label_matches_columns']=(d['Variant']==d['AA1']+str(d['Position'])+d['AA2'])
        out.append(d)
    assert len(out)==168, f'Unexpected SGCB Table S3 row count: {len(out)}'
    return out


def classify_clinvar(text):
    """Order of operations protects 'Conflicting ... pathogenicity' labels."""
    v=str(text or '').strip().lower()
    if v in ('','na','nan','-','not provided','not specified','none'):
        return 'Unannotated'
    if 'conflict' in v: return 'Conflicting'
    if 'pathogenic' in v:return 'P/LP'
    if 'uncertain' in v or v=='vus':return 'VUS'
    if 'benign' in v:return 'B/LB'
    return 'Other/ambiguous'


PRIORITY=('P/LP','Conflicting','VUS','B/LB','Other/ambiguous','Unannotated')

def site_clinvar(variants, position_key, classification_key):
    group=defaultdict(list)
    for v in variants:
        p=int(v[position_key])
        group[p].append(classify_clinvar(v[classification_key]))
    return {p:min(g,key=PRIORITY.index) for p,g in group.items()}


def clean_chain(model,chain_id):
    chain=deepcopy(model[chain_id])
    for r in list(chain):
        if r.id[0] != ' ':chain.detach_child(r.id)
    return chain


def xyz_and_residue(chain):
    xyz=[];pos=[]
    for residue in chain:
        assert residue.id[2]==' ',f'Insertion code in chain {chain.id}'
        for atom in residue:
            if atom.element.strip().upper() in ('H','D'):continue
            xyz.append(atom.coord);pos.append(residue.id[1])
    return np.asarray(xyz,dtype=float), np.asarray(pos,dtype=int)


def collect_structure(model,focus):
    """Isolated-chain accessibility and all SGC partner contact pairs."""
    focal=clean_chain(model,focus)
    ShrakeRupley(probe_radius=1.4,n_points=200).compute(focal, level='R')
    xyz, positions=xyz_and_residue(focal)
    tree=cKDTree(xyz)
    contacts=[]
    partners_by_site=defaultdict(set)
    dist_by_site=defaultdict(list)
    for cid in CHAIN_NAMES:
        if cid==focus:continue
        pchain=clean_chain(model,cid)
        pxyz,ppos=xyz_and_residue(pchain)
        nbrs=tree.query_ball_tree(cKDTree(pxyz),CONTACT_A)
        closest={}
        for i, js in enumerate(nbrs):
            for j in js:
                pair=(int(positions[i]),int(ppos[j]))
                dist=float(np.linalg.norm(xyz[i]-pxyz[j]))
                if dist<closest.get(pair,float('inf')):closest[pair]=dist
        part_by_number={r.id[1]:r for r in pchain}
        for (i,j),dist in sorted(closest.items()):
            assert dist<=CONTACT_A+0.000001
            pb=median(a.bfactor for a in part_by_number[j] if a.element.strip().upper() not in ('H','D'))
            contacts.append(dict(focal=CHAIN_NAMES[focus],focal_rabbit=i,
                                 partner=CHAIN_NAMES[cid],partner_rabbit=j,
                                 min_distance_A=dist,partner_B_A2=pb))
            partners_by_site[i].add(CHAIN_NAMES[cid]);dist_by_site[i].append(dist)
    rows=[]
    for residue in focal:
        i=residue.id[1]
        res3=residue.resname
        if res3 not in Polypeptide.protein_letters_3to1:raise ValueError(f'Nonstandard {res3} at {i}')
        asa_max=residue_max_acc['Wilke'][res3]
        rsa=float(residue.sasa)/asa_max
        b=median(a.bfactor for a in residue if a.element.strip().upper() not in ('H','D'))
        ps=partners_by_site.get(i,set())
        rows.append(dict(protein=CHAIN_NAMES[focus],rabbit_position=i,
                         rabbit_WT=Polypeptide.protein_letters_3to1[res3],
                         RSA_isolated=rsa,SGCA_or_SGCB_B_A2=b,
                         any_partner_contact=bool(ps),contact_AND_RSA=bool(ps) and rsa>=RSA_MIN,
                         exposed_noncontact=not ps and rsa>=RSA_MIN,
                         exposed=rsa>=RSA_MIN,partners=','.join(sorted(ps)),
                         partner_pairs_n=len(dist_by_site[i]),
                         minimum_distance_A=min(dist_by_site[i]) if dist_by_site[i] else None))
    return rows, contacts


def add_sgca_scores(sites,raw):
    site_ref=defaultdict(set);values=defaultdict(list);variants=[]
    filtered=[r for r in raw if r['classification'].strip().lower()=='missense']
    for r in filtered:
        site=int(r['codon'])
        site_ref[site].add(r['WT_AA'])
        if r['confidence'].strip().upper() != 'HIGH': continue
        v=n_float(r['fitness_normalized'])
        if v is None:continue
        values[site].append(v)
        variants.append(dict(human_position=site,ref=r['WT_AA'],alt=r['Variant_AA'],
                             score=v,site=r.get('site',''),variant_key=r.get('variant_key_simple','')))
    assert max(map(len,site_ref.values()))==1,'Multiple WT AAs for one human SGCA codon'
    for r in sites:
        human=rabbit_to_human_sgca(r['rabbit_position'])
        r['human_position']=human
        r['human_WT']=next(iter(site_ref[human])) if human in site_ref else None
        r['WT_conserved']=r['human_WT']==r['rabbit_WT']
        r['mean_assay_score']=mean(values.get(human,[]))
        r['n_scored_variant_rows']=len(values.get(human,[]))
        r['human_domain']=sgca_domain(human)
        r['nature_Fig2e']=r['rabbit_position'] in FIG2E
    assert len(sites)==317
    assert len({r['human_position'] for r in sites})==317
    assert 54 not in {r['human_position'] for r in sites}
    assert len([r for r in sites if r['contact_AND_RSA']])==49
    assert {r['rabbit_position'] for r in sites if r['contact_AND_RSA'] and r['human_domain']=='CDHL'}==set(EXPECTED_12)
    assert all(r['WT_conserved'] for r in sites if r['rabbit_position'] in EXPECTED_12)
    return filtered,variants


def add_sgcb_scores(sites,variant_rows,means_rows):
    ref=defaultdict(set);by_pos=defaultdict(list)
    for v in variant_rows:
        i=int(v['human_position']);ref[i].add(v['human_WT_AA'])
        assert v['variant']==v['human_WT_AA']+str(i)+v['mutant_AA']
        by_pos[i].append(v)
    assert all(len(s)==1 for s in ref.values())
    assert all(len(g)==19 for g in by_pos.values()),'Incomplete SGCB 19-substitution matrix'
    mapped={int(r['rabbit_position']):r for r in means_rows}
    assert len(mapped)==len(sites)==262
    nonmatched=[]
    for r in sites:
        i=r['rabbit_position']
        m=mapped[i]
        assert m['rabbit_WT_AA']==r['rabbit_WT']
        human=int(m['human_position']) if m['human_position'] else None
        r['human_position']=human
        r['human_WT']=m['human_WT_AA'] or None
        r['WT_conserved']=r['human_WT']==r['rabbit_WT']
        vs=by_pos.get(human,[])
        nums=[n_float(v['Functional_Score']) for v in vs]
        nums=[v for v in nums if v is not None]
        r['mean_assay_score']=mean(nums)
        r['n_scored_variant_rows']=len(nums)
        reference_mean=n_float(m.get('mean_Functional_Score'))
        if reference_mean is None:assert not nums
        else:assert r['mean_assay_score'] is not None and abs(r['mean_assay_score']-reference_mean)<1e-9
        assert r['n_scored_variant_rows']==int(m['n_scored_substitutions'])
        if human is not None:assert human==i
        else:nonmatched.append(i)
    assert nonmatched==[318],f'SGCB mapping unexpected unscored positions {nonmatched}'
    assert sum(r['contact_AND_RSA'] for r in sites)==210
    assert sum(r['any_partner_contact'] for r in sites)==227
    return by_pos


def comparison(protein,analysis,sites,selected_fn,control_fn):
    s=[r for r in sites if selected_fn(r)]
    c=[r for r in sites if control_fn(r)]
    assert not {r['rabbit_position'] for r in s}&{r['rabbit_position'] for r in c}
    x=np.array([r['mean_assay_score'] for r in s if r['mean_assay_score'] is not None])
    y=np.array([r['mean_assay_score'] for r in c if r['mean_assay_score'] is not None])
    if len(x)<2 or len(y)<2:raise ValueError(f'Insufficient assay scores {protein}/{analysis}')
    mw=mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=True)
    return dict(protein=protein,analysis=analysis,
                selected_sites_n=len(s),selected_scored_n=len(x),
                control_sites_n=len(c),control_scored_n=len(y),
                selected_mean=float(x.mean()),control_mean=float(y.mean()),
                selected_median=float(np.median(x)),control_median=float(np.median(y)),
                mean_difference=float(x.mean()-y.mean()),
                MW_U=float(mw.statistic),rank_biserial=2*float(mw.statistic)/(len(x)*len(y))-1,
                MW_two_sided_p=float(mw.pvalue))


def clinvar_comparison(protein,analysis,sites,selected_fn,control_fn):
    s=[r for r in sites if selected_fn(r)];c=[r for r in sites if control_fn(r)]
    assert {r['rabbit_position'] for r in s}.isdisjoint({r['rabbit_position'] for r in c})
    a=sum(r['clinvar_group']=='P/LP' for r in s)
    b=sum(r['clinvar_group']=='P/LP' for r in c)
    f=fisher_exact([[a,len(s)-a],[b,len(c)-b]],alternative='two-sided')
    ann=lambda group:[r for r in group if r['clinvar_group'] in ('P/LP','VUS','B/LB')]
    sa,ca=ann(s),ann(c)
    a_ann=sum(r['clinvar_group']=='P/LP' for r in sa)
    b_ann=sum(r['clinvar_group']=='P/LP' for r in ca)
    ann_p=fisher_exact([[a_ann,len(sa)-a_ann],[b_ann,len(ca)-b_ann]]).pvalue if sa and ca else None
    return dict(protein=protein,analysis=analysis,
                selected_PLP_sites=a,selected_total_sites=len(s),
                selected_PLP_fraction=a/len(s) if s else None,
                control_PLP_sites=b,control_total_sites=len(c),
                control_PLP_fraction=b/len(c) if c else None,
                Fisher_OR=f.statistic,Fisher_two_sided_p=f.pvalue,
                selected_annotated_sites_n=len(sa),control_annotated_sites_n=len(ca),
                selected_PLP_annotated=a_ann,control_PLP_annotated=b_ann,
                annotated_only_Fisher_p=ann_p,
                selected_VUS_n=sum(r['clinvar_group']=='VUS' for r in s),
                control_VUS_n=sum(r['clinvar_group']=='VUS' for r in c),
                selected_conflicting_n=sum(r['clinvar_group']=='Conflicting' for r in s),
                control_conflicting_n=sum(r['clinvar_group']=='Conflicting' for r in c),
                selected_unannotated_n=sum(r['clinvar_group']=='Unannotated' for r in s),
                control_unannotated_n=sum(r['clinvar_group']=='Unannotated' for r in c))


def install_plot_style():
    # Lightweight publication plotting conventions used with Azrael scripts:
    # clear axes, uncluttered ticks, fixed palettes, vector-PDF exports.
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'axes.titleweight':'bold','axes.labelcolor':'#262626',
                         'pdf.fonttype':42,'ps.fonttype':42,'savefig.bbox':'tight'})


def plot_comparison(protein,analysis,sites,selector,control,out,score_label,p):
    keep=[r['mean_assay_score'] for r in sites if selector(r) and r['mean_assay_score'] is not None]
    null=[r['mean_assay_score'] for r in sites if control(r) and r['mean_assay_score'] is not None]
    fig,ax=plt.subplots(figsize=(6,4.7))
    ax.boxplot([keep,null],positions=[1,2],patch_artist=True,showfliers=False,
               widths=.54,medianprops=dict(color='#191919',linewidth=1.8),
               boxprops=dict(facecolor='#97B0AC',edgecolor='#414141'),
               whiskerprops=dict(color='#555555'),capprops=dict(color='#555555'))
    rng=np.random.default_rng(1729)
    for idx,values,color in [(1,keep,'#146A64'),(2,null,'#858D94')]:
        x=idx+rng.uniform(-.18,.18,len(values))
        ax.scatter(x,values,s=22,color=color,alpha=.70,edgecolor='white',linewidth=.25,zorder=3)
    ax.set_xticks([1,2],['Contacts + RSA\n(n = %d)'%len(keep),
                         'Exposed, no contacts\n(n = %d)'%len(null)])
    ax.set_ylabel(score_label)
    ax.set_title(protein+' — '+analysis,fontsize=12,pad=12)
    ax.text(.02,.98,'Two-sided Wilcoxon p = '+f'{p:.3g}',transform=ax.transAxes,
            va='top',ha='left',fontsize=10)
    ax.axhline(0,color='#BBBBBB',linestyle=':',linewidth=1,zorder=0)
    fig.tight_layout();fig.savefig(out);plt.close(fig)


def plot_clinvar(protein,analysis,summary,out):
    vals=[summary['selected_PLP_fraction'],summary['control_PLP_fraction']]
    n=[summary['selected_total_sites'],summary['control_total_sites']]
    k=[summary['selected_PLP_sites'],summary['control_PLP_sites']]
    fig,ax=plt.subplots(figsize=(5.8,4.5))
    bars=ax.bar([0,1],vals,color=['#146A64','#929AA0'],width=.55)
    for bar,num,den in zip(bars,k,n):
        ax.text(bar.get_x()+bar.get_width()/2,bar.get_height()+.025,
                f'{num}/{den}',ha='center',va='bottom',weight='bold')
    ax.set_ylim(0,max(.45,max(vals)+.14))
    ax.set_ylabel('Fraction of modeled positions with known P/LP')
    ax.set_xticks([0,1],['Contacts + RSA','Exposed, no contacts'])
    ax.set_title(protein+' — '+analysis,fontsize=12,pad=12)
    ax.text(.02,.98,f"Fisher p = {summary['Fisher_two_sided_p']:.3g}",
            transform=ax.transAxes,va='top',ha='left')
    fig.tight_layout();fig.savefig(out);plt.close(fig)


def plot_funnel(sites,contacts,out):
    labels=['All contacts\n(≤5 Å)','Contact + RSA\n(≥0.25)','CDHL focus']
    ns=[sum(r['any_partner_contact'] for r in sites),
        sum(r['contact_AND_RSA'] for r in sites),
        sum(r['contact_AND_RSA'] and r['human_domain']=='CDHL' for r in sites)]
    fig,ax=plt.subplots(figsize=(7,3.8))
    bars=ax.barh(range(3),ns,height=.56,color=['#9BA5AA','#4B9C93','#176B65'])
    ax.invert_yaxis();ax.set_yticks(range(3),labels)
    for bar,n in zip(bars,ns):ax.text(n+.8,bar.get_y()+bar.get_height()/2,str(n),va='center',weight='bold')
    ax.set_xlim(0,59);ax.set_xlabel('Unique SGCA positions in 9C3C')
    ax.set_title('Structural prioritization: SGCA 52 → 49 → 12',fontsize=12)
    fig.tight_layout();fig.savefig(out);plt.close(fig)


def plot_region_bfactors(region_rows,out):
    labels=[r['region'] for r in region_rows]
    x=np.arange(len(labels));w=.34
    fig,ax=plt.subplots(figsize=(7.5,4.3))
    a=[r['SGCA_median_B_A2'] for r in region_rows]
    b=[r['partner_median_B_A2'] for r in region_rows]
    ax.bar(x-w/2,a,width=w,color='#256A66',label='SGCA-side median B')
    ax.bar(x+w/2,b,width=w,color='#80929C',label='Interacting partner-side median B')
    ax.set_xticks(x,labels)
    ax.set_ylabel('Deposited median B-factor (Å²)')
    ax.set_title('B-factors on both sides of SGCA contact regions',fontsize=12)
    ax.legend(frameon=False,loc='upper left')
    fig.tight_layout();fig.savefig(out);plt.close(fig)


def plot_chem_heatmap(variant_rows,cdhl_positions,out):
    # Each cell = mean across multiple high-confidence SNV implementations
    # of SAME amino-acid substitution, if applicable.
    lookup=defaultdict(list)
    for r in variant_rows:
        if r['human_position'] in cdhl_positions and r['alt'] in AA20:
            lookup[(r['human_position'],r['alt'])].append(r['score'])
    aa=sorted(AA20)
    pos=sorted(cdhl_positions)
    mat=np.full((len(pos),len(aa)),np.nan)
    for i,p in enumerate(pos):
        for j,a in enumerate(aa):
            if (p,a) in lookup:mat[i,j]=mean(lookup[(p,a)])
    fig,ax=plt.subplots(figsize=(12.8,6.5))
    cmap=plt.colormaps['RdBu_r'].copy()
    cmap.set_bad('#D9DEE1')
    im=ax.imshow(mat,interpolation='none',cmap=cmap,vmin=-2.5,vmax=2.5,aspect='auto')
    ax.set_xticks(range(len(aa)),aa)
    ax.set_yticks(range(len(pos)),[cdhl_positions[p]+str(p) for p in pos])
    ax.set_xlabel('Mutant amino acid (high-confidence observed SNVs only)')
    ax.set_ylabel('Human SGCA position')
    ax.set_title('SGCA CDHL interface (12 sites): substitution-specific SMuRF')
    fig.colorbar(im,ax=ax,shrink=.78,label='Mean SMuRF (blue = lower; red = higher)')
    fig.tight_layout(rect=[0,0.055,1,1])
    fig.text(.5,.018,'Gray = unmeasured / low-confidence substitution (not zero effect); WT is excluded',
             fontsize=9,ha='center',va='bottom')
    fig.savefig(out);plt.close(fig)
    return mat,aa,pos


def plot_class_summary(rows,out):
    display=[r for r in rows if r['n_unique_substitutions']>=2]
    if not display:return
    display=sorted(display,key=lambda r:r['mean_variant_score'])
    fig,ax=plt.subplots(figsize=(8,max(3.8,len(display)*.42+1.4)))
    ypos=np.arange(len(display));yy=[r['mean_variant_score'] for r in display]
    ax.barh(ypos,yy,color=['#B55656' if y<0 else '#3D8B80' for y in yy],height=.65)
    ax.set_yticks(ypos,[f"{r['substitution_class']} (n={r['n_unique_substitutions']})" for r in display])
    ax.invert_yaxis();ax.axvline(0,color='#999999',linewidth=1)
    ax.set_xlabel('Mean SMuRF across unique amino-acid substitutions')
    ax.set_title('SGCA CDHL: substitution chemistry (descriptive only)',fontsize=11)
    fig.tight_layout();fig.savefig(out);plt.close(fig)


def main():
    ap=argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter,description=__doc__)
    ap.add_argument('--cif',type=Path,required=True)
    ap.add_argument('--sgca',type=Path,required=True)
    ap.add_argument('--sgcb-variants',type=Path,required=True)
    ap.add_argument('--sgcb-means',type=Path,required=True)
    ap.add_argument('--sgcb-xlsx',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args();out=args.out;res=out/'results';plots=out/'plots'
    res.mkdir(parents=True,exist_ok=True);plots.mkdir(exist_ok=True)
    inputs=[args.cif,args.sgca,args.sgcb_variants,args.sgcb_means,args.sgcb_xlsx]
    for p in inputs:assert p.exists(),f'Missing required input: {p}'

    structure=MMCIFParser(QUIET=True,auth_chains=True,auth_residues=True).get_structure('9C3C',str(args.cif))
    model=next(structure.get_models())
    assert set(CHAIN_NAMES)<=set(model.child_dict),'Wrong 9C3C chain ID mapping'
    sgca,pairs_a=collect_structure(model,'a')
    sgcb,pairs_b=collect_structure(model,'b')
    v_ca=load_tsv(args.sgca)
    required={'codon','WT_AA','Variant_AA','fitness_normalized','classification','confidence',
              'Clinvar_clinical_significance','Clinvar_clinical_significance_02062026'}
    assert required<=set(v_ca[0]),f'Missing SGCA columns: {required-set(v_ca[0])}'
    miss_ca,fit_ca=add_sgca_scores(sgca,v_ca)
    v_cb=load_tsv(args.sgcb_variants);m_cb=load_tsv(args.sgcb_means)
    add_sgcb_scores(sgcb,v_cb,m_cb)

    ca_clin=site_clinvar(miss_ca,'codon','Clinvar_clinical_significance_02062026')
    ca_old=site_clinvar(miss_ca,'codon','Clinvar_clinical_significance')
    cb_clin_rows=read_sgcb_table_s3(args.sgcb_xlsx)
    cb_clin=site_clinvar(cb_clin_rows,'Position','ClinVar')
    for r in sgca:
        r['clinvar_group']=ca_clin.get(r['human_position'],'Unannotated')
        r['clinvar_group_old']=ca_old.get(r['human_position'],'Unannotated')
    for r in sgcb:r['clinvar_group']=cb_clin.get(r['human_position'],'Unannotated')
    assert sum(r['any_partner_contact'] for r in sgca)==52
    assert sum(r['contact_AND_RSA'] for r in sgca)==49
    assert sum(r['exposed_noncontact'] for r in sgca)==158
    assert sum(r['contact_AND_RSA'] for r in sgcb)==210

    selected_ca=lambda r:r['contact_AND_RSA'] and r['human_domain']=='CDHL'
    ctrl=lambda r:r['exposed_noncontact']
    cdhl_ctrl=lambda r:r['exposed_noncontact'] and r['human_domain']=='CDHL'
    selected_cb=lambda r:r['contact_AND_RSA']
    selected49=lambda r:r['contact_AND_RSA']
    comps=[('SGCA','CDHL_12_vs_exposed_noncontact',sgca,selected_ca,ctrl),
           ('SGCB','all_210_vs_exposed_noncontact',sgcb,selected_cb,ctrl)]
    stats=[comparison(*row) for row in comps]
    clinical=[clinvar_comparison(*row) for row in comps]
    sensitivity=[comparison('SGCA','CDHL_12_vs_CDHL_exposed_noncontact',sgca,selected_ca,cdhl_ctrl),
                 comparison('SGCA','all_49_vs_exposed_noncontact',sgca,selected49,ctrl),
                 comparison('SGCB','conserved_WT_sites_vs_exposed_noncontact',sgcb,
                            lambda r:selected_cb(r) and r['WT_conserved'],
                            lambda r:ctrl(r) and r['WT_conserved'])]
    clinical_sensitivity=[clinvar_comparison('SGCA','CDHL_12_vs_CDHL_exposed_noncontact',sgca,selected_ca,cdhl_ctrl),
                          clinvar_comparison('SGCA','all_49_vs_exposed_noncontact',sgca,selected49,ctrl)]
    # Old vs updated ClinVar check; do not mix two snapshots in same comparison.
    for r in sgca:r['clinvar_group']=r['clinvar_group_old']
    old_clin=clinvar_comparison('SGCA','CDHL_12_old_ClinVar_vs_exposed_noncontact',sgca,selected_ca,ctrl)
    for r in sgca:r['clinvar_group']=ca_clin.get(r['human_position'],'Unannotated')
    clinical_sensitivity.append(old_clin)

    # Two compact, copy/pasteable deliverables (the detailed tables remain below).
    simple_s=[]
    simple_c=[]
    for r in stats:
        group='CDHL 12' if r['protein']=='SGCA' else 'All SGCB contacts 210'
        simple_s.append(dict(Protein=r['protein'],Group=group,
                             Selected_scored_n=r['selected_scored_n'],
                             Control_scored_n=r['control_scored_n'],
                             Selected_mean=round(r['selected_mean'],3),
                             Control_mean=round(r['control_mean'],3),
                             Wilcoxon_p=round(r['MW_two_sided_p'],6)))
    for r in clinical:
        group='CDHL 12' if r['protein']=='SGCA' else 'All SGCB contacts 210'
        simple_c.append(dict(Protein=r['protein'],Group=group,
                             P_LP_selected=f"{r['selected_PLP_sites']}/{r['selected_total_sites']}",
                             P_LP_control=f"{r['control_PLP_sites']}/{r['control_total_sites']}",
                             Fisher_p=round(r['Fisher_two_sided_p'],6),
                             ClinVar_source=('Updated SGCA (2026-02-06)' if r['protein']=='SGCA' else 'SGCB published Table S3 (2023; limited subset)')))
    write_tsv(res/'00_SIMPLE_SMURF.tsv',simple_s)
    write_tsv(res/'00_SIMPLE_CLINVAR.tsv',simple_c)
    write_tsv(res/'01_SMURF_primary.tsv',stats)
    write_tsv(res/'02_ClinVar_primary.tsv',clinical)
    write_tsv(res/'03_SMURF_sensitivity.tsv',sensitivity)
    write_tsv(res/'04_ClinVar_sensitivity.tsv',clinical_sensitivity)

    # Structural funnel, with B-factors assessed on both sides.
    region_rows=[]
    for dom in ('CDHL','TM-proximal','TM','Cytoplasmic'):
        ss=[r for r in sgca if r['human_domain']==dom and r['contact_AND_RSA']]
        pp=[r for r in pairs_a if r['focal_rabbit'] in {s['rabbit_position'] for s in ss}]
        partner_b={(p['partner'],p['partner_rabbit']):p['partner_B_A2'] for p in pp}
        region_rows.append(dict(region=dom,SGCA_sites_n=len(ss),unique_contact_pairs_n=len(pp),
                                SGCA_median_B_A2=median(r['SGCA_or_SGCB_B_A2'] for r in ss),
                                partner_median_B_A2=median(partner_b.values()),
                                decision='Primary_CDHL' if dom=='CDHL' else 'Context_only',
                                Nature_Fig2e_example_sites_n=sum(s['nature_Fig2e'] for s in ss)))
    assert [r['SGCA_sites_n'] for r in region_rows]==[12,17,12,8]
    assert sum(r['unique_contact_pairs_n'] for r in region_rows)==132
    write_tsv(res/'05_SGCA_structural_funnel.tsv',region_rows)
    plot_region_bfactors(region_rows,plots/'09_SGCA_two_sided_Bfactor_regions.pdf')
    write_tsv(res/'06_SGCA_all_modeled_sites.tsv',sgca)
    write_tsv(res/'07_SGCB_all_modeled_sites.tsv',sgcb)
    write_tsv(res/'08_SGCA_CDHL_12_sites.tsv',[r for r in sgca if selected_ca(r)])
    site_review=[]
    for r in sgca:
        if not selected_ca(r):continue
        pp=[p for p in pairs_a if p['focal_rabbit']==r['rabbit_position']]
        site_review.append(dict(human_position=r['human_position'],
                                rabbit_position=r['rabbit_position'],
                                amino_acid=r['human_WT'],partners=r['partners'],
                                contact_pairs_n=r['partner_pairs_n'],
                                closest_partner_distance_A=r['minimum_distance_A'],
                                SGCA_B_A2=r['SGCA_or_SGCB_B_A2'],
                                partner_median_B_A2=median(set(p['partner_B_A2'] for p in pp)),
                                RSA=r['RSA_isolated'],mean_SMURF=r['mean_assay_score'],
                                n_high_conf_SNV=r['n_scored_variant_rows'],
                                ClinVar_status_updated=r['clinvar_group']))
    write_tsv(res/'08b_CDHL_12_PI_review.tsv',site_review)
    write_tsv(res/'09_SGCA_all_contact_pairs.tsv',pairs_a)
    write_tsv(res/'10_SGCB_all_contact_pairs.tsv',pairs_b)

    # AA-specific scores; average independent SNV measurements mapping to same
    # AA change, but do not confuse this with position means across SNV rows.
    cdhl={r['human_position']:r['human_WT'] for r in sgca if selected_ca(r)}
    grouped=defaultdict(list)
    for v in fit_ca:
        if v['human_position'] not in cdhl:continue
        assert v['ref']==cdhl[v['human_position']],f'Mis-mapped SGCA WT at {v}'
        if v['alt'] in AA_CLASS and v['alt']!=v['ref']:
            grouped[(v['human_position'],v['ref'],v['alt'])].append(v['score'])
    aa_rows=[]
    for (p,ref,alt),vals in sorted(grouped.items()):
        aa_rows.append(dict(human_position=p,rabbit_position=p,WT=ref,mutant=alt,
                            variant=f'{ref}{p}{alt}',WT_class=AA_CLASS[ref],
                            mutant_class=AA_CLASS[alt],
                            substitution_class=AA_CLASS[ref]+' -> '+AA_CLASS[alt],
                            mean_SMURF=mean(vals),n_SNVs=len(vals)))
    write_tsv(res/'11_SGCA_CDHL_12_mutation_scores.tsv',aa_rows)
    aa_by_class=defaultdict(list)
    for r in aa_rows:aa_by_class[r['substitution_class']].append(r)
    class_rows=[]
    for label,vs in sorted(aa_by_class.items()):
        class_rows.append(dict(substitution_class=label,
                               n_unique_substitutions=len(vs),
                               n_positions=len(set(r['human_position'] for r in vs)),
                               mean_variant_score=mean(r['mean_SMURF'] for r in vs),
                               median_variant_score=median(r['mean_SMURF'] for r in vs)))
    write_tsv(res/'12_CDHL_substitution_class_descriptive.tsv',class_rows)
    write_tsv(res/'13_SGCB_2023_tableS3_ClinVar_source.tsv',cb_clin_rows)

    install_plot_style()
    plot_funnel(sgca,pairs_a,plots/'01_SGCA_52_to_49_to_12.pdf')
    plot_comparison('SGCA','CDHL interface (12 sites)',sgca,selected_ca,ctrl,
                    plots/'02_SGCA_CDHL_vs_exposed_noncontact.pdf','Mean SMuRF (lower = more damaging)',stats[0]['MW_two_sided_p'])
    plot_clinvar('SGCA','CDHL interface (12 sites)',clinical[0],plots/'03_SGCA_CDHL_ClinVar_PLP.pdf')
    plot_comparison('SGCB','All contacts + RSA (210 sites)',sgcb,selected_cb,ctrl,
                    plots/'04_SGCB_contacts_vs_exposed_noncontact.pdf','Published SGCB functional score (lower = worse)',stats[1]['MW_two_sided_p'])
    plot_clinvar('SGCB','Published ClinVar subset',clinical[1],plots/'05_SGCB_ClinVar_PLP_exploratory.pdf')
    plot_comparison('SGCA','CDHL within-domain control',sgca,selected_ca,cdhl_ctrl,
                    plots/'06_SGCA_CDHL_within_domain_sensitivity.pdf','Mean SMuRF',sensitivity[0]['MW_two_sided_p'])
    mat,cols,pids=plot_chem_heatmap(fit_ca,cdhl,plots/'07_SGCA_CDHL_12_substitution_heatmap.pdf')
    plot_class_summary(class_rows,plots/'08_SGCA_CDHL_substitution_classes.pdf')
    matrix=[dict(human_position=p,WT=cdhl[p],**{aa:(float(mat[i,j]) if np.isfinite(mat[i,j]) else None) for j,aa in enumerate(cols)}) for i,p in enumerate(pids)]
    write_tsv(res/'14_SGCA_CDHL_substitution_heatmap_matrix.tsv',matrix)

    checks={
      'SGCA modeled positions':len(sgca),
      'SGCA within 5 A of another SGC':sum(r['any_partner_contact'] for r in sgca),
      'SGCA contact AND RSA >= 0.25':sum(r['contact_AND_RSA'] for r in sgca),
      'SGCA CDHL selected positions':','.join(map(str,sorted(cdhl))),
      'SGCA exposed noncontact controls':sum(r['exposed_noncontact'] for r in sgca),
      'SGCA selected WT matches rabbit/human':all(r['WT_conserved'] for r in sgca if selected_ca(r)),
      'SGCA 5 Fig2e in 49':sum(r['nature_Fig2e'] for r in sgca if selected49(r)),
      'SGCA Fig2e in CDHL 12':sum(r['nature_Fig2e'] for r in sgca if selected_ca(r)),
      'SGCB modeled positions':len(sgcb),
      'SGCB within 5 A of another SGC':sum(r['any_partner_contact'] for r in sgcb),
      'SGCB contact AND RSA >= 0.25':sum(r['contact_AND_RSA'] for r in sgcb),
      'SGCB exposed noncontact controls':sum(r['exposed_noncontact'] for r in sgcb),
      'SGCB published Table S3 clinical missense variants (including unannotated)':len(cb_clin_rows),
      'SGCB published Table S3 discrepant variant text labels':sum(not r['variant_label_matches_columns'] for r in cb_clin_rows),
      'SGCA isolated-chain RSA >1 sites (review normalization)':','.join(str(r['rabbit_position']) for r in sgca if r['RSA_isolated']>1.0),
      'SGCB isolated-chain RSA >1 sites (review normalization)':','.join(str(r['rabbit_position']) for r in sgcb if r['RSA_isolated']>1.0),
      'SGCA high confidence missense SNV rows at selected 12':sum(r['n_scored_variant_rows'] for r in sgca if selected_ca(r)),
      'SGCA 12 distinct AA substitution scores':len(aa_rows),
      'SGCA within CDHL exposed noncontact sensitivity p':sensitivity[0]['MW_two_sided_p'],
      'SGCA within CDHL ClinVar sensitivity p':clinical_sensitivity[0]['Fisher_two_sided_p']}
    with open(res/'15_quality_control.txt','w') as o:
        for k,v in checks.items():o.write(f'{k}: {v}\n')
        o.write('\nINPUT SHA256\n')
        for p in inputs:o.write(f'{p.name}\t{sha256(p.read_bytes()).hexdigest()}\n')
        o.write('\nSOFTWARE\n')
        o.write(f'Python: {sys.version.split()[0]}\nNumPy: {np.__version__}\n')
    print('===== PRIMARY SMuRF =====')
    for r in stats:print(r)
    print('===== PRIMARY CLINVAR =====')
    for r in clinical:print(r)
    print('===== DOMAIN SENSITIVITY =====')
    print(sensitivity[0]);print(clinical_sensitivity[0])
    print('RESULTS:',res)

if __name__=='__main__':main()
