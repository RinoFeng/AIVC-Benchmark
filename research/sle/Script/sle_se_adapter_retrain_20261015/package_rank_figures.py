from pathlib import Path
import shutil,zipfile,hashlib,csv,json
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
P=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/SLE_five_branch_cytokine_rankings_20261016')
B=P/'SLE_five_branch_figure_package';F=B/'figures';T=B/'tables'
F.mkdir(parents=True,exist_ok=True);T.mkdir(exist_ok=True)
# Re-render the stability plot as both vector PDF and PNG.
labels=['scANVI unadapted','scANVI mapping','scANVI joint','SE unadapted','SE diagonal']
s=pd.read_csv(P/'pairwise_stability_median.csv')
fig,axs=plt.subplots(1,2,figsize=(16,7))
for ax,key,title in zip(axs,['spearman','top10_overlap'],['Median rank Spearman across 14 cell types','Median Top10 overlap across 14 cell types']):
 m=pd.DataFrame(np.eye(5)*(1 if key=='spearman' else 10),index=labels,columns=labels)
 for _,r in s.iterrows():m.loc[r.branch_a,r.branch_b]=m.loc[r.branch_b,r.branch_a]=r[key]
 im=ax.imshow(m,vmin=-1 if key=='spearman' else 0,vmax=1 if key=='spearman' else 10,cmap='coolwarm' if key=='spearman' else 'YlGnBu')
 ax.set_xticks(range(5),labels,rotation=35,ha='right',fontsize=11);ax.set_yticks(range(5),labels,fontsize=11);ax.set_title(title,fontsize=13)
 for i in range(5):
  for j in range(5):
   value=m.iloc[i,j];color='white' if (abs(value)>.75 if key=='spearman' else value>6) else 'black'
   ax.text(j,i,f'{value:.2f}' if key=='spearman' else f'{value:g}',ha='center',va='center',fontsize=11,color=color)
 fig.colorbar(im,ax=ax,shrink=.7)
fig.tight_layout()
for ext in ['png','pdf']:fig.savefig(P/f'stability.{ext}',dpi=180,bbox_inches='tight')
plt.close(fig)
pngs=sorted(P.glob('*.png'))
for p in pngs:
 with Image.open(p) as im:im.verify()
 pdf=p.with_suffix('.pdf');assert pdf.exists(),pdf
 for src in [p,pdf]:shutil.copy2(src,F/src.name)
for name in ['five_branch_ranks_wide.csv','pairwise_stability_by_celltype.csv','pairwise_stability_median.csv','bubble_selection_mean_ranks.csv','top3_by_type_and_branch.csv']:
 shutil.copy2(P/name,T/name)
text='''# 五分支 SLE cytokine 排名：简明读图报告

## 这组图回答什么问题？
比较三个 scANVI 分支（未适配、mapping、joint reference）与两个原始 SE 分支（未适配、Diagonal），看看因子排序是否随细胞类型和处理方法变化。

统一分析 C3：将 State 预测的 cytokine−PBS 效应，与真实 Flare−Healthy 群体差异比较。每类细胞内对 Healthy donor 的 cosine 等权平均，再对90因子从高到低排名。1代表最同方向，90代表最靠后。包含14类细胞、239个Healthy donor×类型组合；五分支输入身份集合一致。

**排名靠前不是预测准确率高，也不是治疗有效。** 疾病同方向仅是“疾病模拟方向候选”，不能直接据此判定阻断有效。所有跨分支图片只比较排名，不直接比较不同latent空间的cosine数值。

## 1. 前20因子气泡矩阵：先看整体模式

![前20气泡矩阵](figures/bubble_top20.png)

[高清PDF](figures/bubble_top20.pdf)

- 作用：同时观察因子、细胞类型、方法和排名，适合汇报主图。
- 横轴：14类细胞；纵轴：20个因子；五个面板：五种方法。
- 越大、越黄表示排名越靠前。气泡面积是排名的非线性编码，不是效应量、细胞数或显著性。
- 选取规则：对14类细胞和五个方法等权平均名次，选平均名次最小的20个；从上到下由靠前到靠后。
- 读法：横看某因子是否偏向特定细胞；跨面板看该模式是否依赖方法。
- 限制：全局前20可能漏掉只在一种细胞里重要的因子，需结合完整图。

## 2. 完整90因子矩阵：查所有结果

![完整90因子](figures/heatmap_all90.png)

[高清PDF，建议放大](figures/heatmap_all90.pdf)

- 作用：补充主图未展示的70个因子，查看细胞类型特异模式。
- 与气泡矩阵同样的横轴、面板和统一1–90色标，改用色块表示排名。
- 行依然按14类型×五方法的平均名次排序；黄色靠前，紫色靠后。
- 两张矩阵的细胞类型均按英文名称排序，不是细胞数、可靠性或分化顺序。

## 3. 跨类型平均名次：看各方法的总体偏好

![平均名次](figures/overall_mean_rank.png)

[高清PDF](figures/overall_mean_rank.pdf)

- 行是因子，列是方法；每格数字是该方法对14类细胞等权平均的名次，显示时四舍五入。
- 只展示至少一个方法的跨类型平均排名进入前10的因子；行按五方法的平均名次排序。
- 作用：快速看方法整体偏好哪些因子。
- 限制：可能掩盖相反的细胞类型模式；平均名次不是某个具体细胞类型的名次，也不是cosine。

## 4. 方法一致性：结果对方法有多敏感？

![一致性](figures/stability.png)

[高清PDF](figures/stability.pdf)

- 横轴和纵轴均是五个方法。
- 左图数字：每类细胞中90因子排序的Spearman相关性，再取14类的中位数。接近1表示排序一致，接近0表示一致性弱，负数表示趋向相反。
- 右图数字：每类细胞中两方法Top10共同因子数，再取14类中位数。6代表中位数为6个；1.5是中位数，不是半个因子。
- 对角线为自己与自己，固定为1或10。
- 作用：识别方法敏感性，不衡量谁更准确。

## 5. 分细胞类型图：解释具体候选

每种细胞有两张图，都提供PNG和PDF：

- `top10_类型`：五方法Top10因子的并集。行是因子、列是方法，格内数字是90因子中的实际名次；例如72表示该因子在此方法下排第72，并非Top10。
- `all90_类型`：该类型的全部90个因子，主要用颜色看排名，精确数值见表格。
- 两类图都按该类型内五方法平均名次从小到大排序。可看同一因子是否五列均靠前，还是只被一两个方法支持。

'''
cts=pd.read_csv(P/'top3_by_type_and_branch.csv').cell_type
text+='| 细胞类型 | Top10并集 | 全部90因子 |\n|---|---|---|\n'
for ct in cts:
 slug=ct.replace('/','_').replace(' ','_')
 text+=f'| {ct} | [PNG](figures/top10_{slug}.png) / [PDF](figures/top10_{slug}.pdf) | [PNG](figures/all90_{slug}.png) / [PDF](figures/all90_{slug}.pdf) |\n'
text+='''
## 简要结论与注意事项

1. 两个SE分支最一致：Spearman中位数0.83，Top10重叠中位数6个。
2. scANVI joint与SE分支部分一致：相关性中位数约0.37–0.38，Top10重叠中位数3个。
3. 14类细胞均没有五分支共同Top10因子，候选仍明显受表示空间和方法影响。
4. 一致性不代表正确；多数SLE因子distance gain仍为负。当前SE预测在Parse留出验证中也未超过真实效应搬用基线，不能将排名直接作为临床靶点结论。
5. Healthy包含拟合见过的身份，不是全部独立验证；Plasmablast等低支持类型需要谨慎。图中没有统一五分支显著性检验，不能从颜色或气泡判断统计显著。

## 打包内容

- `figures/`：32张图，每张均有PNG和PDF，共64个图片文件。
- `tables/`：完整排名矩阵、逐类型及中位数一致性、前20选择依据和各类型Top3表。
- `figure_index.csv`：每张图的名称、类别与文件路径。
- `checksums_sha256.csv`：包内文件校验值。
- 原始预测结果和训练文件未改动；此次只是整理展示。
'''
(B/'简明读图报告.md').write_text(text)
(P/'简明读图报告_打包版.md').write_text(text.replace('](figures/', '](SLE_five_branch_figure_package/figures/'))
# A portable browser-readable report with relative local image paths.
import html
# Markdown dependency is optional; fallback preserves every line and hyperlink in MD.
try:
 import markdown
 body=markdown.markdown(text,extensions=['tables'])
except ImportError:
 body='<h1>五分支排名读图说明</h1><p>详细说明见同目录 简明读图报告.md。下列图片可直接浏览。</p>'
 for p in pngs:body+=f'<h2>{html.escape(p.stem)}</h2><a href="figures/{p.stem}.pdf">PDF</a><br><img src="figures/{p.name}">'
(B/'图片浏览.html').write_text('<meta charset="utf-8"><style>body{max-width:1500px;margin:32px auto;font:17px sans-serif;line-height:1.65}img{max-width:100%}td,th{border:1px solid #aaa;padding:6px}table{border-collapse:collapse}</style>'+body)
with (B/'figure_index.csv').open('w') as h:
 w=csv.writer(h);w.writerow(['figure','category','png','pdf'])
 for p in pngs:w.writerow([p.stem,'celltype_top10' if p.stem.startswith('top10_') else 'celltype_all90' if p.stem.startswith('all90_') else 'overview','figures/'+p.name,'figures/'+p.stem+'.pdf'])
with (B/'checksums_sha256.csv').open('w') as h:
 w=csv.writer(h);w.writerow(['file','size_bytes','sha256'])
 for p in sorted(B.rglob('*')):
  if p.is_file() and p.name!='checksums_sha256.csv':w.writerow([str(p.relative_to(B)),p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest()])
z=P/'SLE_five_branch_figure_package_20261016.zip'
with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED,compresslevel=3) as archive:
 for p in sorted(B.rglob('*')):
  if p.is_file():archive.write(p,str(p.relative_to(B.parent)))
with zipfile.ZipFile(z) as archive:assert archive.testzip() is None
assert len(pngs)==32
print(json.dumps({'figures':len(pngs),'png_pdf_files':len(pngs)*2,'zip':str(z),'size_MiB':round(z.stat().st_size/2**20,2),'zip_integrity':'passed'},ensure_ascii=False))
