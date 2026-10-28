from analyze import *
x=np.arange(1,201,dtype=float)
assert abs(score(x,x)['relative_l2_gain']-1)<1e-10
assert abs(score(x,-x)['relative_l2_gain']+1)<1e-10
assert score(x,np.zeros_like(x))['relative_l2_gain']==0
assert np.isnan(score(x,np.zeros_like(x))['cosine'])
a=pd.read_csv(R/'ST_HVG/input_cells.csv');b=pd.read_csv(R/'ST_SE/input_cells.csv');pd.testing.assert_frame_equal(a,b)
assert len(a)==4440 and a.barcode.is_unique
for branch in ['ST_HVG','ST_SE']:
    v=np.load(R/branch/'predicted_means.npz');m=pd.read_csv(R/branch/'manifest.csv');assert len(m)==24 and v['means'].shape[0]==24 and np.isfinite(v['means']).all()
d=pd.read_csv(R/'evaluation/all_context_metrics.csv');assert len(d[(d.method=='ST_SE') & d.eligible])==23
v=np.load(R/'evaluation/delta_vectors.npz');assert len(v['genes'])==1779 and np.isfinite(v['delta']).all()
assert (R/'Kang_IFNB_transfer_report_zh.md').is_file()
files=list(Path('/data/zyfeng/State/Script/kang_ifnb_transfer').glob('*.py'))+list(Path('/data/zyfeng/State/Script/kang_ifnb_transfer').glob('*.sh'))
(R/'script_sha256.json').write_text(json.dumps({str(p):sha(p) for p in files},indent=2))
(R/'VALIDATION.json').write_text(json.dumps({'score_unit_tests':'passed','same_control_cells_and_sets_across_models':True,'finite_predictions':True,'all_contexts':24,'primary_contexts':23,'observed_genes':1779},indent=2))
print('ALL FINAL VALIDATIONS PASSED')
