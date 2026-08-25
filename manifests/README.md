# Provenance Manifests

该目录记录 benchmark 项目文件从原始服务器工作区进入 Git 仓库的范围与校验信息。

| 文件 | 作用 |
|---|---|
| `backup_sources.tsv` | 原始 source path、仓库 destination 与筛选规则 |
| `excluded_large_files.tsv` | 因体积、隐私或可再生性而未提交的文件审计 |
| `file_inventory.tsv` | 当前仓库文件大小和 SHA-256 |

`backup_sources.tsv` 的文件名保留历史兼容，但它现在承担的是**数据与产物 provenance**，
不是项目定位。benchmark 的规范定义位于 `configs/`，复现流程位于 `docs/`。

刷新 inventory：

```bash
make inventory
```

刷新精选 artifact 只适用于原始服务器：

```bash
make sync
make inventory
make validate
```

同步脚本不会复制 H5AD、checkpoint、运行日志或超过筛选阈值的大型中间表。
