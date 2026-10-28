"""Metadata-only audit; no large expression read or fit."""
import gc,shutil
import h5py,numpy as np,pandas as pd
from common import *
sys.path.insert(0,'/data/zyfeng/State/Script/sle_external_validation')
from sle_validation_utils import read_column,gene_symbols

def index_values(f):
 k=f['obs'].attrs.get('_index','_index');k=k.decode() if isinstance(k,bytes) else str(k)
 return read_column(f['obs'],k)
def donor_id(v):
 # Only normalize exact duplicated genotype IDs (1004_1004 -> 1004).
 s=str(v);a=s.split('_');return a[0] if len(a)==2 and a[0]==a[1] else s

def main():
 out=ROOT/'audit';out.mkdir(parents=True,exist_ok=True)
 log('Read Parse annotation columns, not expression matrix')
 with h5py.File(PARSE) as f:
  po=pd.DataFrame({k:read_column(f['obs'],k) for k in ['donor','cell_type','cytokine']},index=pd.Index(index_values(f),name='barcode'))
  pg=gene_symbols(f).astype(str);assert po.index.is_unique and len(set(pg))==len(pg)
  po['source_row']=np.arange(len(po));assert set(po.donor)==TRAIN|TEST|{'Donor1'}
  po['split']=np.where(po.donor.isin(TRAIN),'train',np.where(po.donor.eq('Donor1'),'val','test'))
  po['reference_batch']='Parse';po['scanvi_label']=po.cell_type;po['cohort']='Parse';po['analysis_state']='Perturbation';po['reference_eligible']=po.split.eq('train')
  npar=int(np.diff(f['X/indptr'][:])[po.reference_eligible].sum())
 log('Read all SLE annotations; keep ambiguous cells, exclude them only from supervised labels')
 with h5py.File(SLE) as f:
  so=pd.DataFrame({k:read_column(f['obs'],k) for k in ['donor_id','disease','disease_state','Processing_Cohort','cell_type','ct_cov']})
  sg=gene_symbols(f,'raw/var').astype(str);so.index=pd.Index(['SLE_'+str(i) for i in range(len(so))],name='barcode');so['source_row']=np.arange(len(so))
  so['donor']=so.donor_id.map(donor_id);so['cohort']=so.Processing_Cohort.astype(str).str.removesuffix('.0');so['analysis_state']=np.where(so.disease.eq('normal'),'Healthy',so.disease_state.str.title())
  so['original_cell_type']=so.cell_type
  mapped=[mapping(b,c) for b,c in zip(so.original_cell_type,so.ct_cov)]
  so[['cell_type','mapping_status','provisional_cell_type']]=pd.DataFrame(mapped,index=so.index)
  types=sorted(po.cell_type.unique());assert set(so.cell_type)-{'Unknown'}<=set(types)
  # Freeze C4 and donor identities found there, including repeated controls.
  c4=set(so.loc[so.cohort.eq('4'),'donor']);valid_id=~so.donor.str.contains('ICC|pool|unknown',case=False,regex=True)&~so.donor.isin(['NA','nan',''])
  so['reference_eligible']=so.analysis_state.eq('Healthy')&so.cohort.isin(['1','2','3'])&~so.donor.isin(c4)&valid_id
  so['reference_exclusion']=np.select([~so.analysis_state.eq('Healthy'),so.cohort.eq('4'),so.donor.isin(c4),~valid_id],['not_Healthy','C4_frozen','donor_seen_in_C4','ambiguous_donor_id'],default='eligible')
  so['scanvi_label']=so.cell_type;so['reference_batch']='SLE';so['split']=np.where(so.reference_eligible,'reference','query');so['cytokine']='unobserved'
  nsle=int(np.diff(f['raw/X/indptr'][:])[so.reference_eligible].sum())
 pc=pd.Series(pg).value_counts();sc=pd.Series(sg).value_counts();genes=[x for x in pg if pc[x]==1 and sc.get(x,0)==1 and x not in ('','NA','nan')]
 assert len(genes)>15000
 gene_table=pd.DataFrame({'gene':genes,'parse_column':pd.Index(pg).get_indexer(genes),'sle_column':[int(np.flatnonzero(sg==x)[0]) for x in genes]})
 gene_table.to_csv(out/'gene_columns.tsv',sep='\t',index=False)
 pd.DataFrame({'gene':pg,'sle_occurrences':[int(sc.get(x,0)) for x in pg]}).query('sle_occurrences != 1').to_csv(out/'excluded_genes.tsv',sep='\t',index=False)
 po.to_csv(out/'parse_metadata.tsv.gz',sep='\t');so.to_csv(out/'sle_metadata.tsv.gz',sep='\t')
 po.groupby(['split','donor','cell_type','cytokine'],observed=True).size().rename('n_cells').to_csv(out/'parse_strata.csv')
 so.groupby(['cohort','analysis_state','donor','original_cell_type','ct_cov','cell_type','mapping_status','reference_exclusion'],observed=True).size().rename('n_cells').to_csv(out/'sle_strata.csv')
 counts=so.groupby(['original_cell_type','ct_cov','cell_type','mapping_status','provisional_cell_type'],observed=True,dropna=False).size().rename('n_cells').reset_index();counts.to_csv(out/'annotation_crosswalk.csv',index=False)
 coverage=so.groupby(['analysis_state','cell_type'],observed=True).agg(n_cells=('donor','size'),n_donors=('donor','nunique'));coverage.to_csv(out/'sle_coverage.csv')
 nnz=npar+nsle;upper=int(nnz*8+(int(po.reference_eligible.sum())+int(so.reference_eligible.sum())+1)*8)
 c=dict(experiment_scope='FORMAL_ALL_TYPES_ALL_CELLS_NOT_PILOT',parse=str(PARSE),sle=str(SLE),sources={str(x):{'size':x.stat().st_size,'mtime_ns':x.stat().st_mtime_ns} for x in [PARSE,SLE]},types=types,n_genes=len(genes),gene_hash=sha(out/'gene_columns.tsv'),n_parse=len(po),n_sle=len(so),n_parse_reference=int(po.reference_eligible.sum()),n_sle_reference=int(so.reference_eligible.sum()),n_sle_reference_donors=int(so.loc[so.reference_eligible,'donor'].nunique()),sle_labelled=int(so.cell_type.ne('Unknown').sum()),sle_unknown=int(so.cell_type.eq('Unknown').sum()),cell_cap=None,latent_dim=128,reference_batch=['Parse','SLE'],c4_id_exclusion=True,fit_matrix_upper_bytes=upper,latent_bytes=(len(po)+len(so))*128*4,reference_genes='all unambiguous observed overlap; no disease-based gene selection',annotation_rule='compatible broad and fine; ambiguous retained as unlabeled; provisional excluded from primary State inference',identity_caveat='exact normalized donor IDs only; different aliases for the same person cannot be excluded without an identity crosswalk')
 old=out/'contract.json'
 if old.exists():assert json.loads(old.read_text())==c,'Audit changed: use a new ALLTYPE_ROOT'
 js(old,c)
 text=f'''# 全类型正式实验：数据审计\n\n本次不是pilot。无每donor/类型/干预的固定细胞上限。\n\n- Parse: {len(po):,}细胞，{len(types)}类；reference允许的8个训练donor细胞{c['n_parse_reference']:,}。\n- SLE: {len(so):,}细胞全部保留；可靠注释匹配{c['sle_labelled']:,}，未确定类型{c['sle_unknown']:,}。\n- C1-C3 Healthy reference纳入{c['n_sle_reference']:,}细胞/{c['n_sle_reference_donors']} donor；排除C4及C4出现过的同ID donor、含混ID。\n- 全部无歧义共同基因{len(genes):,}个，不沿用六类挑选的6000基因集。\n- reference训练矩阵未压缩CSR保守上界{upper/2**30:.1f}GiB；全部latent {(len(po)+len(so))*128*4/2**30:.2f}GiB。\n- CD8 cytotoxic至CD8 Memory、progenitor至HSPC目前仅候选对应，不施加监督标签；不会为了覆盖率强行匹配。\n- 全部SLE可以编码，但Unknown不能直接当作已验证的State细胞类型输入。\n- 对照不同cohort的同患者识别仅基于可用ID，不能保证识别所有别名。\n\n## 类型对应明细\n\n见 annotation_crosswalk.csv、sle_coverage.csv、sle_strata.csv。\n\n## 科学边界\n\n扩大reference并不保证跨域预测更好；不要求UMAP完全混合。模型选取不得依赖疾病相似性或Kang成绩。C4曾在旧实验被查看，此次冻结并不等于全新独立盲测。\n'''
 (out/'audit_report_zh.md').write_text(text);log(text)
if __name__=='__main__':main()
