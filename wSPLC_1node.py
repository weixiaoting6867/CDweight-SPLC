"""wSPLC 单节点加权主路径分析完整流水线（使用优化 SPLC）

将原来分散在多个脚本（4.1–4.5、4.6、4.7）中的步骤整合为一个脚本：
1. 以给定 DOI 为中心构建一阶引文子网络；
2. 在子网络内部补齐所有引用边；
3. 准备 CD 指标计算所需的结构数据；
4. 计算 cdindex / mcdindex / cd_fixed；
5. 使用优化的加权 SPLC（calculate_splc_optimized_weighted）计算边权，并提取主路径；
6. 将结果可视化并保存为 PNG。

所有主要函数都增加了中文注释，便于后续维护与复用。
"""
from __future__ import annotations

import os
from pathlib import Path
from typing import Iterable, List, Tuple

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd

from src.algorithms.edge_weights import calculate_splc_optimized_weighted
from src.algorithms.dag import simplify, remove_cycles, get_syncs
from src.algorithms.paths import main_path


# =========================
# 全局默认参数
# =========================

# 默认根目录：脚本所在目录（即 APS_re）
DEFAULT_ROOT = Path(__file__).resolve().parent
# 默认 focal 文献 DOI，可以根据需要修改
DEFAULT_FOCAL_DOI = "10.1103/PhysRevA.95.011402"


# =========================
# 工具函数
# =========================

def _ensure_path(p: os.PathLike | str | None) -> Path:
    """将传入的路径统一转换为 Path 对象；None 时使用默认根目录。"""
    if p is None:
        return DEFAULT_ROOT
    return Path(p).resolve()


def _safe_parse_list(cell) -> List[str]:
    """将 DataFrame 单元格中存储的“列表字符串”安全解析为 Python 列表。

    支持的输入示例：
    - "['A', 'B']"
    - "A, B"
    - NaN / 空字符串 / "[]" / "None"
    """
    if pd.isna(cell):
        return []
    s = str(cell).strip()
    if not s or s.lower() in {"nan", "none", "[]"}:
        return []
    # 去掉外层中括号
    if s.startswith("[") and s.endswith("]"):
        s = s[1:-1]
    parts = [p.strip().strip("'").strip('"') for p in s.split(",")]
    return [p for p in parts if p]


# =========================
# 步骤 1：构建 focal 一阶引文子集（对应原 4.1）
# =========================

def build_focal_ego_edges(
    metadata: pd.DataFrame,
    pairs: pd.DataFrame,
    focal_doi: str,
) -> pd.DataFrame:
    """围绕 focal_doi 构建一阶引文子集。

    输出列：citing, cited, year（citing 端出版年份）。
    """
    # id -> year
    id_to_year = dict(zip(metadata["id"], metadata["date"].str.split("-").str[0]))

    # 构建两种方向的映射
    citing_to_cited: dict[str, List[str]] = {}
    cited_to_citing: dict[str, List[str]] = {}

    for citing, cited in pairs[["citing_doi", "cited_doi"]].itertuples(index=False):
        citing_to_cited.setdefault(citing, []).append(cited)
        cited_to_citing.setdefault(cited, []).append(citing)

    results: List[Tuple[str, str, str]] = []

    # 情形 1：focal 作为引用者（citing）
    for cited in citing_to_cited.get(focal_doi, []):
        year = id_to_year.get(focal_doi)
        if year:
            results.append((focal_doi, cited, year))

    # 情形 2：focal 作为被引用者（cited）
    for citer in cited_to_citing.get(focal_doi, []):
        year = id_to_year.get(citer)
        if year:
            results.append((citer, focal_doi, year))

    return pd.DataFrame(results, columns=["citing", "cited", "year"])


# =========================
# 步骤 2：在子网络内部补齐引用边（对应原 4.2）
# =========================

def build_internal_edges(
    citation_df: pd.DataFrame,
    ego_edges: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    """在一阶子网络节点集合内部，补齐所有引用边。

    - citation_df: 全量引用数据（citing_doi, cited_doi）
    - ego_edges: 步骤 1 生成的子集边（citing, cited, year）
    - metadata: 元数据（id, date），用于取年份
    """
    # 子网络节点集合（所有 citing 和 cited 的并集）
    all_nodes = set(ego_edges["citing"]).union(set(ego_edges["cited"]))

    # 全网引用关系映射
    cited_to_citing: dict[str, List[str]] = {}
    citing_to_cited: dict[str, List[str]] = {}

    for citing, cited in citation_df[["citing_doi", "cited_doi"]].itertuples(index=False):
        cited_to_citing.setdefault(cited, []).append(citing)
        citing_to_cited.setdefault(citing, []).append(cited)

    # id -> year
    id_to_year = dict(zip(metadata["id"], metadata["date"].str.split("-").str[0]))

    results: List[Tuple[str, str, str]] = []

    for node in all_nodes:
        # node -> 其引用的文献（作为 citing）
        for cited in citing_to_cited.get(node, []):
            if cited in all_nodes:
                year = id_to_year.get(node)
                if year:
                    results.append((node, cited, year))
        # node <- 引用它的文献（作为 cited）
        for citer in cited_to_citing.get(node, []):
            if citer in all_nodes:
                year = id_to_year.get(citer)
                if year:
                    results.append((citer, node, year))

    return pd.DataFrame(results, columns=["citing", "cited", "year"])


# =========================
# 步骤 3：导出子网络节点元数据（对应原 4.3）
# =========================

def build_focal_meta(
    metadata: pd.DataFrame,
    ego_edges: pd.DataFrame,
) -> pd.DataFrame:
    """为子网络中所有节点导出 id–date 映射。"""
    nodes = set(ego_edges["citing"]).union(set(ego_edges["cited"]))
    id_to_date = dict(zip(metadata["id"], metadata["date"]))

    pairs = {node: id_to_date[node] for node in nodes if node in id_to_date}
    return pd.DataFrame(list(pairs.items()), columns=["id", "date"])


# =========================
# 步骤 4：构建 CD 计算所需结构（对应原 4.4，列名保持中文兼容原脚本）
# =========================

def build_cd_series(
    focal_meta: pd.DataFrame,
    pairs: pd.DataFrame,
) -> pd.DataFrame:
    """构建 CD 指标计算所需的结构信息。

    输出列：
    - focal_id：当前焦点文献
    - 前身文献：该文献直接引用的文献列表
    - 引用了关键节点的文献：所有引用 focal 的文献列表（限制在子网络节点集合内）
    - 引用了前身文献的文献：所有引用“前身文献”的文献列表（限制在子网络节点集合内）
    """
    # 全网引用映射
    citing_to_cited: dict[str, List[str]] = {}
    cited_to_citing: dict[str, List[str]] = {}

    for citing, cited in pairs[["citing_doi", "cited_doi"]].itertuples(index=False):
        citing_to_cited.setdefault(citing, []).append(cited)
        cited_to_citing.setdefault(cited, []).append(citing)

    # 仅在子网络节点集合内做筛选
    node_set = set(focal_meta["id"])

    results: List[List[object]] = []

    for _, row in focal_meta.iterrows():
        fid = row["id"]

        # 1）前身文献：fid 直接引用的所有文献
        predecessors = citing_to_cited.get(fid, [])

        # 2）引用 focal 的文献
        citer_raw_1 = cited_to_citing.get(fid, [])

        # 3）引用前身文献的文献
        citer_raw_2: List[str] = []
        for pid in predecessors:
            citer_raw_2.extend(cited_to_citing.get(pid, []))

        # 只保留在子网络节点集合内的文献
        citer_filtered_1 = [c for c in citer_raw_1 if c in node_set]
        citer_filtered_2 = [c for c in citer_raw_2 if c in node_set]

        results.append([
            fid,
            predecessors,
            str(citer_filtered_1),
            str(citer_filtered_2),
        ])

    return pd.DataFrame(
        results,
        columns=["focal_id", "前身文献", "引用了关键节点的文献", "引用了前身文献的文献"],
    )


# =========================
# 步骤 5：从结构表计算 CD 指标（对应原 4.5，算法修正版）
# =========================

def compute_cd_indices(cd_series: pd.DataFrame) -> pd.DataFrame:
    """根据 4.4 生成的结构表计算 cdindex / mcdindex / cd_fixed。

    计算逻辑（与原 4.5 思路一致，修正了边界情况）：
    - 对每一行（一个 focal_id），取两列 citer 列并合并去重：
      - "引用了关键节点的文献"（记为集合 C1）
      - "引用了前身文献的文献"（记为集合 C2）
    - 对于每个 citer：
      - 同时在 C1 和 C2 中：f=1, b=1
      - 仅在 C1 中：f=1, b=0
      - 仅在 C2 中：f=0, b=1
      - 两者都不在：f=0, b=0
      单个 citer 的得分：score = -2*b*f + f
    - cdindex = 所有 score 的平均值
    - mcdindex = |C1| * cdindex
    - cd_fixed = (cdindex + 1) / 2，将取值范围映射到 [0, 1]
    """
    cdindex: dict[str, float] = {}
    mcdindex: dict[str, float] = {}
    cd_fixed: dict[str, float] = {}

    for _, row in cd_series.iterrows():
        fid = row.get("focal_id", "")
        c1 = _safe_parse_list(row.get("引用了关键节点的文献"))
        c2 = _safe_parse_list(row.get("引用了前身文献的文献"))

        citer = sorted(set(c1 + c2))

        if not citer:
            cdindex[fid] = 0.0
            mcdindex[fid] = 0.0
            cd_fixed[fid] = 0.0
            continue

        scores: dict[str, float] = {}
        for item in citer:
            f = 1 if item in c1 else 0
            b = 1 if item in c2 else 0
            value = (-2) * b * f + f
            scores[item] = float(value)

        row_sum = sum(scores.values())
        row_num = len(scores)

        cd_val = row_sum / row_num
        cdindex[fid] = cd_val
        mcdindex[fid] = len(c1) * cd_val
        cd_fixed[fid] = (cd_val + 1.0) / 2.0

    rows: List[List[object]] = []
    for fid in cdindex.keys():
        rows.append([fid, cdindex[fid], mcdindex[fid], cd_fixed[fid]])

    return pd.DataFrame(rows, columns=["focal", "cdindex", "mcdindex", "cd_fixed"])


# =========================
# 步骤 6：构建图并运行加权优化 SPLC + 主路径（结合原 4.6 & 4.7）
# =========================

def build_graph_for_splc(edges: pd.DataFrame) -> nx.DiGraph:
    """根据补齐后的边表构建 NetworkX 有向图，并写入 pln_date 属性。"""
    data = edges.rename(columns={
        "citing": "Source",
        "cited": "Target",
        "year": "pln_date",
    })

    G = nx.from_pandas_edgelist(
        data,
        source="Source",
        target="Target",
        edge_attr="pln_date",
        create_using=nx.DiGraph(),
    )

    # 写入节点属性 pln_date（按引用者年份）
    nx.set_node_attributes(
        G,
        pd.Series(data["pln_date"].values, index=data["Source"]).to_dict(),
        "pln_date",
    )

    return G


def run_splc_and_main_path(
    G: nx.DiGraph,
    node_weight_df: pd.DataFrame,
) -> Tuple[nx.DiGraph, List[str]]:
    """在图上执行简化、去环、加权优化 SPLC 计算，并返回主路径。"""
    # 使用简化图来检测环，并在原图上移除对应边
    H = simplify(G)
    if H is None:
        return G, []

    edges_to_remove = remove_cycles(H)
    if edges_to_remove:
        G.remove_edges_from(edges_to_remove)

    syncs = get_syncs(G)

    # 计算加权优化 SPLC（使用 4.7 中的 calculate_splc_optimized_weighted）
    calculate_splc_optimized_weighted(G, syncs, node_weight_df)

    # 计算主路径（权重字段为 "SPLC"）
    path_nodes = main_path(G)
    return G, path_nodes


def visualize_main_path(
    G: nx.DiGraph,
    path_nodes: Iterable[str],
    out_path: Path,
) -> None:
    """将主路径在引文网络中高亮，可视化为 PNG。"""
    path_nodes = list(path_nodes)

    # 主路径对应的边集合
    main_path_edges = set()
    if len(path_nodes) >= 2:
        main_path_edges = set(zip(path_nodes[:-1], path_nodes[1:]))

    plt.figure(figsize=(10, 8))

    # 使用 spring_layout 进行节点布局
    pos = nx.spring_layout(G, k=0.8, seed=42)

    # 绘制全部节点
    nx.draw_networkx_nodes(
        G,
        pos,
        node_size=300,
        node_color="#A0CBE2",
    )

    # 绘制非主路径边
    other_edges = [e for e in G.edges() if e not in main_path_edges]
    nx.draw_networkx_edges(
        G,
        pos,
        edgelist=other_edges,
        edge_color="lightgray",
        arrows=True,
        arrowstyle="-|>",
        arrowsize=12,
        width=1.0,
    )

    # 绘制主路径边（加粗高亮红色）
    if main_path_edges:
        nx.draw_networkx_edges(
            G,
            pos,
            edgelist=list(main_path_edges),
            edge_color="red",
            arrows=True,
            arrowstyle="-|>",
            arrowsize=16,
            width=2.5,
        )

    # 主路径上的节点标签（显示 DOI）
    path_labels = {n: str(n) for n in G.nodes() if n in path_nodes}
    nx.draw_networkx_labels(G, pos, labels=path_labels, font_size=8)

    # 边上的 SPLC 权重标签（保留两位小数）
    edge_labels_raw = nx.get_edge_attributes(G, "SPLC")
    edge_labels = {e: f"{v:.2f}" for e, v in edge_labels_raw.items()}
    nx.draw_networkx_edge_labels(G, pos, edge_labels=edge_labels, font_size=6)

    plt.title("Citation Network with Highlighted Main Path (Weighted SPLC)", fontsize=14)
    plt.axis("off")
    plt.tight_layout()

    out_path = out_path.resolve()
    plt.savefig(out_path, dpi=300)
    plt.close()


# =========================
# 顶层封装：完整流水线入口
# =========================

def run_pipeline(
    focal_doi: str = DEFAULT_FOCAL_DOI,
    root: os.PathLike | str | None = None,
    save_intermediate: bool = True,
) -> None:
    """运行完整的 wSPLC 单节点加权主路径分析流程。

    参数
    ------
    focal_doi : str
        作为关键节点的 DOI（默认见 DEFAULT_FOCAL_DOI）。
    root : str | Path | None
        APS_re 根目录；为 None 时使用当前脚本所在目录。
    save_intermediate : bool
        是否将各步骤的中间结果保存为 CSV 文件。
    """
    root_path = _ensure_path(root)

    print("===== [1] 读取元数据与全量引文数据 =====")
    meta_path = root_path / "2.1_APS_meta.csv"
    pairs_path = root_path / "aps-dataset-citations-2022.csv"

    metadata = pd.read_csv(meta_path)
    pairs = pd.read_csv(pairs_path)

    print(f"元数据条数：{len(metadata)}，引文对条数：{len(pairs)}")

    print("\n===== [2] 构建 focal 一阶引文子网络（4.1） =====")
    ego_edges = build_focal_ego_edges(metadata, pairs, focal_doi)
    print(f"子网络边数：{len(ego_edges)}")

    if save_intermediate:
        out_41 = root_path / "5.1_wSPLC_1node_citation_year.csv"
        ego_edges.to_csv(out_41, index=False)
        print(f"已保存：{out_41}")

    print("\n===== [3] 在子网络内部补齐引用边（4.2） =====")
    internal_edges = build_internal_edges(pairs, ego_edges, metadata)
    print(f"补齐后边数：{len(internal_edges)}")

    if save_intermediate:
        out_42 = root_path / "5.2_wSPLC_1node_citation_sup.csv"
        internal_edges.to_csv(out_42, index=False)
        print(f"已保存：{out_42}")

    print("\n===== [4] 导出子网络节点元数据（4.3） =====")
    focal_meta = build_focal_meta(metadata, ego_edges)
    print(f"子网络节点数：{len(focal_meta)}")

    if save_intermediate:
        out_43 = root_path / "5.3_wSPLC_1node_CD_focalmeta.csv"
        focal_meta.to_csv(out_43, index=False)
        print(f"已保存：{out_43}")

    print("\n===== [5] 构建 CD 结构表（4.4） =====")
    cd_series = build_cd_series(focal_meta, pairs)
    print(f"CD 结构行数：{len(cd_series)}")

    if save_intermediate:
        out_44 = root_path / "5.4_wSPLC_1node_CD_series.csv"
        cd_series.to_csv(out_44, index=False)
        print(f"已保存：{out_44}")

    print("\n===== [6] 计算 CD 指标（4.5） =====")
    cd_df = compute_cd_indices(cd_series)
    print("部分 CD 结果预览：")
    print(cd_df.head())

    if save_intermediate:
        out_45 = root_path / "5.5_wSPLC_1node_CD_calculate.csv"
        cd_df.to_csv(out_45, index=False)
        print(f"已保存：{out_45}")

    print("\n===== [7] 构建图并计算加权优化 SPLC + 主路径（5.6 / 5.7） =====")
    G = build_graph_for_splc(internal_edges)
    print(f"图：{G.number_of_nodes()} 个节点，{G.number_of_edges()} 条边")

    G, path_nodes = run_splc_and_main_path(G, cd_df)
    if path_nodes:
        print("主路径节点序列：")
        print(" -> ".join(map(str, path_nodes)))
    else:
        print("<未找到主路径>")

    print("\n===== [8] 可视化主路径并保存 PNG =====")
    out_png = root_path / "5.7_wSPLC_1node_CD_cal&vi_optimized_weighted_pipeline.png"
    visualize_main_path(G, path_nodes, out_png)
    print(f"可视化已保存为：{out_png}")


if __name__ == "__main__":
    # 直接运行脚本时，使用默认 DOI 和路径执行完整流程
    run_pipeline()
