from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import umap
O=R.parent/'sle_three_branch_20261013/comparison'
OUT=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/SE_diagonal_UMAP_comparison_20261015');OUT.mkdir(parents=True,exist_ok=True)
a=pd.read_csv(O/'fixed_umap_cells.csv',keep_default_na=False,dtype={'cohort':str,'donor':str});a['previous_row']=np.arange(len(a))
ad=np.load(R/'adapter.npz');supported=set(ad['cell_types'])
a=a[a.cell_type.isin(supported)].copy()
# Fixed balanced display, not a new adapter fit; same cells across every panel.
rng=np.random.default_rng(42);ids=[]
for ct in sorted(supported):
 groups=[a[a.cell_type.eq(ct)&a.domain.eq(d)] for d in ['Parse','SLE']];n=min(750,*[len(g) for g in groups])
 for g in groups:ids.extend(rng.choice(g.index,n,False))
a=a.loc[sorted(ids)].reset_index(drop=True)
so=pd.read_csv(R/'sle_metadata.tsv.gz',sep='\t',dtype={'cohort':str,'donor':str});pm=pd.read_csv(OLD/'parse_pbs_manifest.csv')
import h5py
po_audit=pd.read_csv(AUDIT/'parse_metadata.tsv.gz',sep='\t',index_col=0,keep_default_na=False)
with h5py.File(PARSE) as f:
 key=f['obs'].attrs['_index'];barcodes=f['obs'][key].asstr()[:]
lookup=pd.Series(np.arange(len(pm)),index=barcodes[pm.source_row.to_numpy()])
parse_barcodes=po_audit.index.to_numpy()[a.loc[a.domain.eq('Parse'),'original_row'].to_numpy(dtype=int)]
smap=pd.Series(so.latent_row.to_numpy(),index=so.source_row);pmap=pd.Series(np.arange(len(pm)),index=pm.source_row)
sx=np.load(OLD/'sle_all_healthy_x_state.npy',mmap_mode='r');px=np.load(OLD/'parse_pbs_x_state.npy',mmap_mode='r')
z=np.empty((len(a),2058),np.float32)
for d,mp,x in [('Parse',pmap,px),('SLE',smap,sx)]:
 mask=a.domain.eq(d);ix=(pd.Series(parse_barcodes).map(lookup) if d=='Parse' else a.loc[mask,'source_row'].astype(int).map(mp));assert ix.notna().all();z[mask]=x[ix.to_numpy(dtype=int)]
mask=a.domain.eq('SLE').to_numpy();zd=z.copy();zd[mask]=transform(z[mask],a.loc[mask,'cell_type'].to_numpy(),ad)
a.to_csv(OUT/'fixed_display_cells.csv',index=False)
emb={}
for b in ['unadapted','mapping','joint']:emb[b]=np.load(O/f'{b}_umap.npy')[a.previous_row]
for name,x in [('SE unadapted',z),('SE diagonal',zd)]:
 f=OUT/(name.replace(' ','_')+'_umap.npy')
 if f.exists():e=np.load(f)
 else:
  log('UMAP '+name+f' n={len(a)}');e=umap.UMAP(n_neighbors=30,min_dist=.3,metric='euclidean',random_state=42,n_jobs=1).fit_transform(x[:,:2048]);np.save(f,e)
 emb[name]=e
colors={'Parse':'#dd8c27','SLE':'#168773'};cts=sorted(supported);tc={ct:plt.get_cmap('tab20')(i) for i,ct in enumerate(cts)}
for names,filename in [(list(emb),'five_views'),(['SE unadapted','SE diagonal'],'SE_before_after')]:
 fig,axs=plt.subplots(2,len(names),figsize=(6*len(names)+3,11),squeeze=False);fig.subplots_adjust(left=.025,right=.89,top=.89,bottom=.05,wspace=.13,hspace=.12)
 for j,name in enumerate(names):
  e=emb[name]
  for row,key,palette in [(0,'domain',colors),(1,'cell_type',tc)]:
   ax=axs[row,j]
   order=rng.permutation(len(a))
   ax.scatter(e[order,0],e[order,1],c=[palette[v] for v in a.iloc[order][key]],s=3,alpha=.55,rasterized=True)
   ax.set_xticks([]);ax.set_yticks([])
   if row==0:ax.set_title({'unadapted':'scANVI unadapted','mapping':'scANVI mapping','joint':'scANVI joint'}.get(name,name),fontsize=18,pad=14)
   if j==len(names)-1:
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([],[],marker='o',linestyle='',color=c,label=n) for n,c in palette.items()],loc='upper left',bbox_to_anchor=(1.02,1),fontsize=11 if row else 15)
 axs[0,0].set_ylabel('Data source',fontsize=18);axs[1,0].set_ylabel('Cell type',fontsize=18)
 fig.suptitle('Matched cells; independent UMAP coordinates\nscANVI: subset of existing layout | SE: new paired layouts (biological 2048 dimensions)',fontsize=18)
 for ext in ['png','pdf']:fig.savefig(OUT/f'{filename}.{ext}',dpi=180,bbox_inches='tight')
 plt.close(fig)
text=f'''# 三分支与 SE Diagonal 的 UMAP 补充比较

## 目的与方法
保留原报告的 scANVI 未适配、mapping 和 joint reference；新增原始 SE 未适配与 Diagonal 两张配对图。Diagonal 使用本次重训的 14 类扩展版本，不是历史六类参数直接套用。

五个面板展示完全相同的 {len(a):,} 个细胞，限 14 个支持类型，每种类型两个来源等量、各最多 750 个，seed=42。这是绘图抽样，不是 adapter 拟合规模；完整细胞清单见 fixed_display_cells.csv。并未保证每位 donor 等权展示，不可据图推断 donor 泛化。

原三个面板复用既有 100,000 细胞拟合的 UMAP 坐标后取子集；两个 SE 面板在相同展示子集上分别重新拟合，n_neighbors=30、min_dist=0.3、Euclidean、seed=42。由于背景拟合细胞和 latent 不同，五面板不能视为严格方法排行榜；SE 前后配对是本次主要对照。不同面板的轴位置和簇间距离不可直接比较。

## 五视图总览
![五视图](five_views.png)

## SE Diagonal 配对对照
![SE 前后](SE_before_after.png)

## Diagonal 具体含义
冻结 SE 编码器，只处理前 2048 个生物学维度，最后 10 个数据集维度保留且不用于本图。对每种类型：

`z_new = z + 0.25 * [(mu_Parse - mu_SLE) + (z - mu_SLE) * (s - 1)]`

`s = clip(sd_Parse / sd_SLE, 0.5, 2)`。

均值和方差使用 donor 等权矩估计；Parse 仅训练 donor PBS，SLE 仅 C2 合格 Healthy donor；不使用 Flare，排除 C4 donor 身份。参数固定，不因图是否混合而再调参。

## 如何解读与风险
优先比较 SE 前后同类细胞的来源分离，同时检查不同类型是否被混在一起。来源靠近仅说明几何位置改变，不证明保留 cytokine 响应。UMAP 为非线性降维，视觉分离不能单独否定迁移，视觉混合也不能证明有效。

这不是 State 预测后 UMAP。两条 State 重训仍需通过 Parse 留出真实扰动评价及 SLE 排名稳定性分析；本图不能替代上述结果。既有 scANVI 高维 domain AUROC 仍较高的结论不因二维图改变而被推翻。
'''
(OUT/'SE_diagonal_UMAP_comparison_zh.md').write_text(text)
js(OUT/'COMPLETE.json',{'n_cells':len(a),'adapter_sha256':sha(R/'adapter.npz'),'same_display_cells':True,'refit_adapter':False,'disease_used':False})
log('DONE '+str(OUT))
