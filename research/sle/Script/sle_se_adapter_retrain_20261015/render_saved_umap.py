from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys
sys.path.insert(0,'/data/zyfeng/State/Script/sle_se_adapter_retrain_20261015')
from common import R,js,sha,log
OUT=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/SE_diagonal_UMAP_comparison_20261015')
O=R.parent/'sle_three_branch_20261013/comparison'
a=pd.read_csv(OUT/'fixed_display_cells.csv',low_memory=False);supported=set(a.cell_type);rng=np.random.default_rng(42)
emb={b:np.load(O/f'{b}_umap.npy')[a.previous_row] for b in ['unadapted','mapping','joint']}
for name in ['SE unadapted','SE diagonal']:emb[name]=np.load(OUT/(name.replace(' ','_')+'_umap.npy'))
s=Path('/data/zyfeng/State/Script/sle_se_adapter_retrain_20261015/plot_umap_comparison.py').read_text();exec(s[s.index("colors={'Parse'"):])
p=OUT/'SE_diagonal_UMAP_comparison_zh.md'
p.write_text(p.read_text()+'''\n## 本次图片观察\nSE 未适配与 Diagonal 后均存在明显来源分离，未见同类细胞广泛跨来源混合。不能将两个面板中簇位置的旋转、移动解释为定量距离改善。该结果不支持“Diagonal 已消除跨域差异”的说法；是否改善扰动预测仍由正在进行的 State 配对实验判断。\n''')
