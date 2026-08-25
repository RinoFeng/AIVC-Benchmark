# Environment Boundary

## 评估环境

Cell-Eval+ 核心脚本需要以下 Python 包：

```text
anndata
h5py
joblib
matplotlib
numpy
pandas
scikit-learn
scipy
seaborn
```

原始服务器主要通过 `state_env` 运行。可用以下命令做导入检查：

```bash
conda run -n state_env python -c \
  'import anndata,h5py,joblib,numpy,pandas,scipy,sklearn; print("evaluation imports OK")'
make validate
```

本仓库未根据当前服务器环境生成伪精确的 lock file，因为其中还混有 State 训练、报告/PPT、
CUDA 和本地 editable package。未来应为纯评估 CLI 建立独立容器与 pinned lock。

## 模型环境

训练和预测必须使用各模型官方项目环境：

| 模型 | 环境边界 |
|---|---|
| State ST+HVG/ST+SE | State 源码、State embedding、Cell-Eval 与 GPU 环境 |
| CellFlow | CellFlow 源码、JAX/训练环境及 prepared embeddings |
| PerturbDiff | 外部 PerturbDiff 项目及 diffusion 训练依赖 |
| Stack | 外部 Stack 项目、base checkpoint 和 native gene list |

这些外部项目源码和 checkpoint 不由本仓库重新分发。其参数记录位于 `configs/models`，workflow
只保留本次 benchmark 的调用与后处理逻辑。

## 报告环境

报告和 PPT 脚本还可能需要：

```text
python-pptx
Pillow
reportlab or a Markdown/PDF renderer
presentation-skill-specific tooling
```

若只查看仓库内已有 PDF/PPTX，不需要安装这些依赖。

## 可移植路径

历史 Shell/Python 文件中的 `/data/...` 与 `/data_fast/...` 是 provenance，不是跨机器默认值。
迁移时优先：

1. 在 workflow 已支持的环境变量中覆盖路径；
2. 把路径集中到本地未提交的 `configs/local/`；
3. 不直接改动已用于历史结果的 artifact 和 source manifest。
