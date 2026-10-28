# 本轮文献追溯发现的数据与下载记录

日期：2026-10-12。新增实验数据以原始来源去重，而不是按论文引用次数计数。

## 1. 已下载：sciPlex4

**来源**：[GSE225775](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225775)，样本[GSM7056151](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7056151)，[原论文](https://www.cell.com/cell-genomics/fulltext/S2666-979X(23)00339-7)。本轮由PHAROS官方复现流程追溯到原始GEO，不是从PHAROS预测结果取“真值”。

本地目录：

```text
/data/zyfeng/CellFlow/combination_resources_20261012/data/SciPlex4_GSE225775/
```

下载官方6份压缩文件，合计约1.37GiB；另保存GEO SOFT说明。全部HTTP下载成功、gzip全流读取校验通过，逐文件记录字节和SHA256：[下载收据](../../../docs/local_only_research_sources.md#source-bc09feb08bbf85c0)。SHA256为本地取得文件的指纹，并非声称GEO提供了同值外部checksum。

| 文件 | 内容 | 本轮检查 |
|---|---|---|
| `*_UMI.count.matrix.gz` | 无MatrixMarket头的三列稀疏坐标表 | 全部192,432,512条记录扫描；整数/有限/非负检查通过 |
| `*_cell.annotations.txt.gz` | barcode和文库标签 | 266,662条，复合细胞键无重复 |
| `*_gene.annotations.txt.gz` | Ensembl和symbol | 58,347条原始基因注释，不等于protein-coding基因数 |
| `*_hashTable.out.txt.gz` | 各barcode的hash UMI | 已下载/压缩完整；尚未做可信hash分配 |
| `*_hash_sample_sheet.txt.gz` | hash到药物/剂量/重复的设计 | 384行、372唯一设计标签 |
| `*_preprocessed_cds.list.rds.gz` | 作者处理后的R对象列表 | gzip完整；尚未反序列化，不能称已确认QC后细胞数 |

**原始矩阵维度**：58,347 genes × 266,662 barcodes。坐标从1开始，最大值与注释一致；计数范围1–4,765；全局重复坐标尚未去重检查。原始barcode数不是最终高质量单细胞数，不能与其他已QC的h5ad直接比较。

**生物设计**：A172、T98G、U87MG三个人胶质母细胞瘤细胞系；多种小分子有/无Trametinib共同暴露；GEO记载sciPlex4收获于处理后72小时。hash设计包含22种partner＋vehicle，partner与Trametinib剂量标签均含0/0.01/0.1/1/10、rep1/rep2。这些只是设计标签，尚不能直接宣布完整5×5剂量矩阵或者22组均满足四臂。

**重要异常/工作点**：GEO文字与hash名有简写/拼写差异，例如KU-5933与KU55933、BM3-345541与BMS345541；需要以作者处理metadata、化合物标识和原论文核准，不自动按字符串近似合并。设计里vehicle也带数值标签，不应把所有非零标签当成真实药物。细胞系须由RT barcode/作者metadata映射，原始cell annotation第二列只是文库名，不是细胞系。

## 2. 为什么它值得加入

相较单背景A549的ComboSciPlex，sciPlex4提供另一个实验体系，可研究：

1. 同细胞系、同剂量下的未见药物组合。
2. 同组合在三种细胞系中的背景依赖。
3. 如果严格四臂覆盖足够，检验剂量依赖的interaction。
4. PHAROS串联预测与真正同时给药真值的差距。

PHAROS公开流程曾将0.1/1/10µM合并，说明有些条件细胞少；本研究不默认这样做。若分剂量不足，给低覆盖标记，另开pooled-dose描述分支，不把合并后的交互当作同剂量药理交互。

## 3. 使用前仍需完成

优先在单独R环境读取`cds.list.rds`，确认对象类、原始counts、cell-line、dose、replicate和QC；不能只因为复现文档写Seurat就断言该R对象一定为Seurat。与原始barcode精确连接，保留来源；再转AnnData。

随后输出每`cell line×partner×dose_A×dose_Trametinib×replicate`的C/A/B/AB覆盖、细胞数、QC、响应强度和分半/跨重复一致性。观察设计重复是否真为独立培养重复，不把hash标签自动当donor。

本轮未运行R环境安装、细胞demultiplex、h5ad转换或模型训练，**因此状态是“已下载且原始完整性通过，尚非训练就绪”**。[审计JSON](tables/sciplex4_raw_integrity.json)、[剂量设计表](tables/sciplex4_hash_design.csv)、[日志](../../../docs/local_only_research_sources.md#source-8dd13da6f8ce8d65)。

## 4. 其他新发现：没有假称完成下载

| 资源 | 官方入口 | 本轮决定 |
|---|---|---|
| 4i成像，Squidiff双药验证 | [CellOT发布](https://www.research-collection.ethz.ch/handle/20.500.11850/609681) | 网页403/429，记录待下载；不以其他同名4i替代。属于蛋白/形态特征，不是RNA |
| PDGrapher遗传processed | [Zenodo15375990](https://zenodo.org/records/15375990) | split约6.6MiB、genetic约20.2GiB；主包超过本轮12GiB单文件上限，仅登记 |
| PDGrapher化学processed | [Zenodo15390483](https://zenodo.org/records/15390483) | 约34.7GiB，主要LINCS任务，非新的多药单细胞数据，暂不下载 |
| PHAROS A549派生文件 | [Zenodo21925263](https://zenodo.org/records/21925263) | 约50.5MiB SE600M文件源自已有GSE206741；不当新独立数据，也不重复下载8GiB以上Tahoe参考包 |
| 其他论文中的sci-Plex3/L1000/Replogle | 各模型Data availability | 单扰动预训练/先验，登记而不无差别下载大库 |

来源失败是下载限制，不表示数据不存在。上述暂不取得的大包若后续确需复现，再单独申请预算和权重/数据反序列化安全检查。

## 5. 复查命令

```bash
ROOT=/data/zyfeng/CellFlow/combination_resources_20261012/literature_framework_20261012
PY=/home/ziyao_feng/miniforge3/envs/cellflow/bin/python
cd "$ROOT"
# 取得/登记官方文件；已有文件不重新下载。完整gzip复查见下方命令。
"$PY" -u scripts/download_sciplex4.py \
  > "logs/download_sciplex4.$(date +%Y%m%d_%H%M%S).log" 2>&1
# 检查所有现有压缩文件，不修改它们。
for f in ../data/SciPlex4_GSE225775/*.gz; do gzip -t "$f" || exit 1; done
# 低内存扫描稀疏坐标；不加载成全量dense。
"$PY" -u scripts/audit_sciplex4.py \
  > "logs/audit_sciplex4.$(date +%Y%m%d_%H%M%S).log" 2>&1
```

## 6. 新增：iNeuron组合形态发生因子筛选

由CellFlow论文Methods 3.8和官方dataset loader追溯。原研究为Lin/Janssens等的 *Human neuron subtype programming through combinatorial patterning with scRNA-seq readouts*；通过NGN2诱导后加入AP/DV调控因子组合、剂量变化，观察神经元命运和区域身份。

官方处理数据：[theislab/cellflow-datasets](https://huggingface.co/datasets/theislab/cellflow-datasets)，`ineurons.h5ad`，7,235,766,706字节（约6.74GiB）。来源入口由官方[`datasets.py`](https://github.com/theislab/CellFlow/blob/main/src/cellflow/datasets.py)确认，副本已存 `papers/cellflow_dataset_loader.py`。与Parse PBMC、sciPlex4均为不同实验。

**用途**：检验组合是否产生不同于两个single混合/中间态的新群体，重点看细胞状态比例、分布、通路，而不是套用SLE病人表型。原CellFlow论文训练包含所有single和部分组合，且覆盖所有剂量的组合整组留出，属于T2而非T1。其训练PCA仅拟合训练细胞；使用Union及Wasserstein barycenter两种分布基线，值得补到我们的分布评价。

本轮已启动官方版本固定commit的下载程序，实际状态以 `../data/iNeurons_CellFlow/download_manifest.json` 为准：只有 `downloaded_verified` 才表示大小、HDF头和远端LFS SHA256校验完成。**下载启动不等于已完成，更不等于已生物学审计。** 进度：`logs/download_ineurons.log`。该文件是作者预处理版，训练前仍需检查counts层、既有HVG选择范围、组合/剂量/实验重复字段，不能默认可用于无泄漏raw-count重训。

**本轮最终快照**：下载程序已退出，原因是`download budget/free-space floor`。约15:35复查`/data`仅余133GiB，低于150GiB保护线；iNeuron大文件未写入。本轮实际新增为sciPlex4约1.37GiB＋文献/脚本约32MiB，未清理或移动他人数据。iNeuron状态为“官方元数据/commit/checksum已记录，待释放空间后下载”，不是后台仍在下载。释放足够空间后可执行：

```bash
ROOT=/data/zyfeng/CellFlow/combination_resources_20261012/literature_framework_20261012
cd "$ROOT"
nohup /home/ziyao_feng/miniforge3/envs/cellflow/bin/python -u scripts/download_ineurons.py \
  > "logs/download_ineurons.$(date +%Y%m%d_%H%M%S).log" 2>&1 &
```
