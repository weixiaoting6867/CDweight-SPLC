# wSPLC 单节点分析流程说明

本说明文档针对 `wSPLC_1node_pipeline.py`，介绍其功能、依赖环境与使用方法。

---

## 一、脚本功能概述

`wSPLC_1node_pipeline.py` 将原来分散在多个脚本（4.1–4.7）中的步骤整合为一个完整的分析流程，用于：

1. 以某篇文献（focal DOI）为中心，构建其周围的一阶引文子网络；
2. 在该子网络内部补齐所有引用边（构成完整局部引文网络）；
3. 为子网络中的所有文献导出元数据（id–date 映射）；
4. 构建 CD 指标计算所需的“前身/后继”关系；
5. 计算每个节点的 `cdindex`、`mcdindex` 和 `cd_fixed`；
6. 利用 mpa_splc 包（`src.algorithms`）计算（加权、优化的）SPLC，并给出主路径（Main Path）及可视化结果。

---

## 二、输入数据与依赖文件

脚本默认假定当前目录为 APS_re 根目录（即与下列文件同级）：

- 元数据：`2.1_APS_meta.csv`  
  - 必须包含列：`id`, `date`（`date` 形如 `YYYY-MM-DD`）。
- 全量引文数据：`aps-dataset-citations-2022.csv`  
  - 必须包含列：`citing_doi`, `cited_doi`。
- SPLC 算法实现：`src/algorithms/` 目录  
  - `edge_weights.py`（`calculate_splc`）  
  - `dag.py`（`simplify`, `remove_cycles`, `get_syncs`, `get_sources` 等）  
  - `paths.py`（`main_path`）。

如需更换路径，可在调用 `run_pipeline(root=...)` 时显式指定根目录。

---

## 三、环境与依赖库

推荐使用 Python 3.9+，需要安装以下第三方库：

- `pandas`
- `networkx`
- `matplotlib`

示例安装命令：

```bash
pip install pandas networkx matplotlib
```

（如果 `src/algorithms` 中依赖额外库，请根据报错信息补充安装。）

---

## 四、主要函数说明

### 1. `run_pipeline(...)`

脚本的主入口，执行从数据读取到可视化的完整流程：

```python
run_pipeline(
    focal_doi: str = DEFAULT_FOCAL_DOI,
    root: str | Path | None = None,
    save_intermediate: bool = True,
)
```

- `focal_doi`：分析的关键文献 DOI，默认值在脚本顶部 `DEFAULT_FOCAL_DOI` 中设置；
- `root`：APS_re 根目录路径；
  - `None`（默认）：使用脚本所在目录；
  - 可传入绝对路径或 `Path` 对象；
- `save_intermediate`：是否保存各步骤的中间 CSV 文件（`True` 默认保存）。

### 2. 其他关键函数

仅供理解流程时参考，一般无需单独调用：

- `build_focal_ego_edges(...)`：构建 focal 一阶子网络（对应原 4.1）；
- `build_internal_edges(...)`：在子网络节点内部补齐引用边（对应原 4.2）；
- `build_focal_meta(...)`：导出子网络节点的 id–date 映射（对应原 4.3）；
- `build_cd_series(...)`：构建前身/后继文献列表（对应原 4.4）；
- `compute_cd_indices(...)`：计算 `cdindex` / `mcdindex` / `cd_fixed`（对应原 4.5）；
- `build_graph_for_splc(...)`、`run_splc_and_main_path(...)`、`visualize_main_path(...)`：构建图、计算 SPLC 与主路径并可视化（对应原 4.6）。

---

## 五、运行方式

### 1. 命令行直接运行

在 APS_re 目录下：

```bash
python wSPLC_1node_pipeline.py
```

- 使用脚本中默认的 `DEFAULT_FOCAL_DOI`；
- 进度与关键结果会打印在终端中。

### 2. 在其他脚本中调用

```python
from pathlib import Path
from wSPLC_1node_pipeline import run_pipeline

run_pipeline(
    focal_doi="10.1103/PhysRevA.95.011402",  # 或者你的 DOI
    root=Path(r"E:/Anaconda/chengxu/keynode/APS_re"),
    save_intermediate=True,
)
```

---

## 六、输出文件说明

在 `save_intermediate=True` 时，脚本会在根目录下生成以下文件：

1. `4.1_wSPLC_1node_citation_year.csv`  
   - 一阶子网络（以 focal 为中心）的引文边：`citing`, `cited`, `year`（citing 端年份）。
2. `4.2_wSPLC_1node_citation_sup.csv`  
   - 在子网络节点内部补齐后的全部引用边，格式同上。
3. `4.3_wSPLC_1node_CD_focalmeta.csv`  
   - 子网络中所有节点的元数据：`id`, `date`。
4. `4.4_wSPLC_1node_CD_series.csv`  
   - CD 计算所需的结构信息：
     - `focal_id`
     - `predecessors`：该节点引用的前身文献列表
     - `citing_focal`：引用该节点的文献列表（限制在子网络节点内）
     - `citing_predecessors`：引用前身文献的文献列表（限制在子网络节点内）
5. `4.5_wSPLC_1node_CD_calculate.csv`  
   - 每个 `focal_id` 的 CD 指标结果：`cdindex`, `mcdindex`, `cd_fixed`。
6. `4.6_wSPLC_1node_cal&vi.png`  
   - 引文网络可视化图，主路径（Main Path）以红色高亮显示，边上标注 SPLC 权重值（若已计算）。

---

## 七、常见调整点

1. **更换 focal 文献**  
   - 修改脚本顶部的 `DEFAULT_FOCAL_DOI`，或在调用 `run_pipeline(focal_doi="...")` 时传入新的 DOI。

2. **关闭中间结果输出**  
   - 调用时设置 `save_intermediate=False`，只在内存中计算，不写出各步的 CSV；

3. **变更数据所在目录**  
   - 使用 `run_pipeline(root=...)` 指定新的 APS_re 路径；
   - 或保持脚本与数据文件放在同一根目录下，使用默认设置。

如需要将 focal DOI 通过命令行参数传入（例如：`python wSPLC_1node_pipeline.py --focal 10.xxx/...`），可以在脚本中加入 `argparse`，如有需要可再单独扩展。