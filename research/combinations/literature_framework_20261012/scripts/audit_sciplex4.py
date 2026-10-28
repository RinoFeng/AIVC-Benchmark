#!/usr/bin/env python3
"""Metadata and sparse-coordinate integrity only; no biological demultiplexing."""
import gzip,json
from pathlib import Path
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parents[1];D=R.parent/'data/SciPlex4_GSE225775'
def path(s):return D/('GSM7056151_sciPlex_4_'+s)
cells=pd.read_csv(path('cell.annotations.txt.gz'),sep='\t',header=None)
genes=pd.read_csv(path('gene.annotations.txt.gz'),sep='\t',header=None)
sheet=pd.read_csv(path('hash_sample_sheet.txt.gz'),sep='\t',header=None)
labels=sheet[0].drop_duplicates();design=labels.str.split('_',expand=True)
design.columns=['plate','dose_partner_label','partner_label','dose_trametinib_label','replicate_label']
design.to_csv(R/'tables/sciplex4_hash_design.csv',index=False)
mn=np.array([2**63-1]*2,dtype=np.int64);mx=np.zeros(2,dtype=np.int64);nnz=0;vmin=float('inf');vmax=0
for i,c in enumerate(pd.read_csv(path('UMI.count.matrix.gz'),sep='\t',header=None,chunksize=1000000)):
    a=c.to_numpy()
    if a.shape[1]!=3 or not np.isfinite(a).all() or (a!=np.floor(a)).any():raise ValueError('Invalid coordinate/count values')
    mn=np.minimum(mn,a[:,:2].min(axis=0));mx=np.maximum(mx,a[:,:2].max(axis=0));vmin=min(vmin,float(a[:,2].min()));vmax=max(vmax,float(a[:,2].max()));nnz+=len(a)
    if i%10==0:print('coordinate rows',nnz,flush=True)
if (mn<1).any() or vmin<0:raise ValueError('Negative count or invalid index')
possible=[]
if mx[0]<=len(genes) and mx[1]<=len(cells):possible.append('gene_cell')
if mx[0]<=len(cells) and mx[1]<=len(genes):possible.append('cell_gene')
if not possible:raise ValueError('Indices outside annotation bounds')
summary={'raw_annotation_cells':len(cells),'raw_annotation_genes':len(genes),'duplicate_cell_keys':int(cells.duplicated().sum()),'coordinate_rows':nnz,'coordinate_min':mn.tolist(),'coordinate_max':mx.tolist(),'count_min':vmin,'count_max':vmax,'possible_orientation':possible,'hash_rows':len(sheet),'unique_design_labels':len(labels),'partner_labels':sorted(design.partner_label.unique().tolist()),'partner_dose_labels':sorted(design.dose_partner_label.unique().tolist()),'trametinib_dose_labels':sorted(design.dose_trametinib_label.unique().tolist()),'replicate_labels':sorted(design.replicate_label.unique().tolist()),'status':'raw_integrity_only_not_training_ready','limitations':['No hash assignment or doublet/QC performed','No cell-line assignment from RT barcode yet','Dose labels/units and four-arm support require processed metadata','RDS gzip validated but not deserialized; no R/Monocle runtime tested','Coordinate duplicates not globally checked; positive integer counts validated']}
(R/'tables/sciplex4_raw_integrity.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2),flush=True)
