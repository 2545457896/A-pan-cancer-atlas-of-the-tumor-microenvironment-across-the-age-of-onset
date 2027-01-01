import argparse
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr

from plot_gsmap_endothelium import PAIR_PDF_NAME, endothelium_label, save_pair_figure


BASE = Path("/mnt/DATA/home/zqy1234560915/泛癌早癌/ST")
DEFAULT_SUMSTATS = Path.home() / "泛癌早癌/MR/Early_Onset_Pancancer.gsmap.sumstats.gz"
DEFAULT_CYTOSPACE = BASE / "CytoSPACE_atlas_NoTre_AgeKnown"
PHASES = ("prepare", "run", "plot")
MANIFEST_COLUMNS = ["dataset", "sample_id", "patient_id", "cancer", "age", "job",
                    "status", "h5ad", "spots", "genes", "coordinate_source",
                    "dropped_unnamed_columns", "merged_duplicate_columns", "error"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description="从 XYcellAtlas 拆分 EO 切片，逐切片运行 gsMap 1.73.7。")
    parser.add_argument("phase", choices=PHASES)
    parser.add_argument("--atlas", type=Path, default=BASE / "XYcellAtlas.csv")
    parser.add_argument("--raw-dir", type=Path, default=BASE / "raw data")
    parser.add_argument("--out", type=Path, default=BASE / "gsMap_EO")
    parser.add_argument("--untreated-only", action="store_true")
    parser.add_argument("--retry-failed", action="store_true", help="prepare 时只重试清单里的 PREP_FAILED")
    parser.add_argument("--counts-layer", default="X")
    parser.add_argument("--sumstats", type=Path, default=DEFAULT_SUMSTATS)
    parser.add_argument("--resource-dir", type=Path)
    parser.add_argument("--gwas-ancestry", choices=["EUR"])
    parser.add_argument("--trait", default="Early_Onset_Pancancer")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--slice-mean", type=Path)
    parser.add_argument("--run-dir", type=Path, help="plot 模式下含 gsmap_run_status.csv 的目录")
    parser.add_argument("--cytospace-dir", type=Path, action="append",
                        help="CytoSPACE 结果根目录，可提供多次，按指定顺序查找")
    parser.add_argument("--endo-obs-column",
                        help="prepare 时，从原始 H5AD 的 obs 读取已知的 0–1 内皮预测概率")
    parser.add_argument("--gwas-vmax", type=float,
                        help="设置所有热图共用的 -log10(P) 上限；默认使用各切片最大值")
    parser.add_argument("--y-direction", choices=("up", "down"), default="up",
                        help="up 与原版 gsMap 一致；down 用于 H&E 图像坐标")
    args = parser.parse_args(argv)
    if args.retry_failed and args.phase != "prepare":
        parser.error("--retry-failed 只适用于 prepare。")
    if args.gwas_vmax is not None and (not np.isfinite(args.gwas_vmax) or args.gwas_vmax <= 0):
        parser.error("--gwas-vmax 必须为有限正数。")
    if args.limit is not None and args.limit < 1:
        parser.error("--limit 必须为正整数。")
    if args.phase == "run":
        if not (args.resource_dir and args.gwas_ancestry):
            parser.error("run 要求 --resource-dir 和 --gwas-ancestry EUR。")
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.trait):
            parser.error("--trait 使用字母数字或 ._-，并以字母数字开头。")
        if args.workers < 1:
            parser.error("--workers 必须为正整数。")
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    return args


def eo_samples(path, untreated_only):
    atlas = pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    atlas.columns = atlas.columns.str.strip()
    required = {"Sample ID", "onset"}
    if untreated_only:
        required.add("Treatment")
    require(required.issubset(atlas.columns), f"atlas 缺少列：{required - set(atlas.columns)}")
    onset = atlas["onset"].str.strip().str.casefold()
    is_eo = onset.str.match(r"^(eoc?(?=$|[\W_])|early[\s_-]*onset\b|early$|早发)")
    selected = atlas.loc[is_eo].copy()
    if untreated_only:
        selected = selected.loc[selected["Treatment"].str.strip().eq("NoTre")]
    selected["Sample ID"] = selected["Sample ID"].str.strip()
    selected = selected.loc[selected["Sample ID"].ne("")]
    fields = {"patient_id": "Patient ID", "cancer": "Major disease", "age": "Age"}
    for key, column in fields.items():
        selected[key] = selected[column].str.strip() if column in selected else ""
    selected = selected[["Sample ID", *fields]].drop_duplicates()
    require(len(selected) > 0, "没有找到符合条件的 EO 样本。")
    require(not selected["Sample ID"].duplicated().any(), "同一个 EO Sample ID 存在冲突的癌种、患者或年龄。")
    all_ids = atlas["Sample ID"].str.strip()
    other_group = onset.str.match(r"^(loc?(?=$|[\W_])|late[\s_-]*onset\b|late$|晚发)")
    overlap = set(selected["Sample ID"]) & set(all_ids[other_group])
    require(not overlap, f"有样本同时被标成 EO 和 LO：{sorted(overlap)}")
    return selected.set_index("Sample ID").to_dict("index")


def files_to_scan(raw_dir):
    items = {p.name: p for p in sorted(raw_dir.glob("*.h5ad"))}
    for path in sorted(raw_dir.glob("*.h5ad.gz")):
        items.setdefault(path.name[:-3], path)
    require(items, f"目录中没有找到 H5AD：{raw_dir}")
    return sorted(items.items())


@contextmanager
def open_source(path, scratch):
    if path.name.endswith(".gz"):
        with TemporaryDirectory(dir=scratch, prefix=".unzip-") as tmp:
            unpacked = Path(tmp) / path.name[:-3]
            with gzip.open(path, "rb") as source, unpacked.open("wb") as target:
                shutil.copyfileobj(source, target)
            with open_source(unpacked, scratch) as reader:
                yield reader
    else:
        reader = ad.read_h5ad(path, backed="r")
        try:
            yield reader
        finally:
            reader.file.close()


def spatial_xy(reader, indices):
    candidates = []
    if "spatial" in reader.obsm:
        coords = np.asarray(reader.obsm["spatial"])
        if coords.ndim == 2 and coords.shape[1] >= 2:
            candidates.append(("obsm.spatial", coords[indices, :2]))
    obs = reader.obs.iloc[indices]
    if {"pxl_x", "pxl_y"}.issubset(obs.columns):
        values = obs[["pxl_x", "pxl_y"]].apply(pd.to_numeric, errors="coerce").to_numpy()
        candidates.append(("obs.pxl_x/pxl_y", values))
    for label, values in candidates:
        try:
            xy = np.asarray(values, dtype=np.float64)
        except (TypeError, ValueError):
            continue
        if np.isfinite(xy).all() and len(np.unique(xy, axis=0)) == len(xy):
            return label, xy
    raise ValueError("没有完整、有限且唯一的真实 spot 坐标。")


def read_probability(values):
    number = pd.to_numeric(values, errors="coerce")
    blank = values.isna() | values.astype(str).str.strip().str.lower().isin({"", ".", "na", "nan", "n/a"})
    require((number.notna() | blank).all(), "内皮概率含有非数值。")
    require(number.dropna().between(0, 1).all(), "内皮概率必须在 0–1 之间。")
    return number.astype(float)


def harmonize_gene_counts(counts, feature_names):
    names = pd.Index(feature_names).astype(str).str.strip()
    has_name = ~names.str.lower().isin({"", "-", ".", "na", "n/a", "nan", "none", "null", "<na>"})
    dropped = int((~has_name).sum())
    names = names[has_name]
    counts = counts[:, has_name]
    require(len(names) > 0, "没有可用的基因名。")
    require(np.mean(names.str.match(r"^ENSG[0-9]+")) < 0.5,
            "基因名以 Ensembl ID 为主，请先映射至 HGNC。")
    groups, genes = pd.factorize(names, sort=False)
    merged = int(len(names) - len(genes))
    if merged:
        mapping = sparse.csr_matrix(
            (np.ones(len(names), dtype=np.int64), (np.arange(len(names)), groups)),
            shape=(len(names), len(genes)),
        )
        counts = (counts.astype(np.int64, copy=False) @ mapping).tocsr()
    keep_genes = counts.getnnz(axis=0) > 0
    return counts[:, keep_genes], pd.Index(genes)[keep_genes], dropped, merged


def prepare_slice(reader, indices, sample_id, args, dest):
    if "in_tissue" in reader.obs:
        flags = reader.obs.iloc[indices]["in_tissue"].astype(str).str.strip().str.lower()
        indices = indices[flags.isin({"1", "1.0", "true"}).to_numpy()]
    require(len(indices) >= 30, "少于 30 个组织内 spots。")
    matrix = reader.X if args.counts_layer == "X" else reader.layers[args.counts_layer]
    counts = sparse.csr_matrix(matrix[indices, :], copy=True)
    counts.sum_duplicates()
    values = counts.data
    require(np.isfinite(values).all() and np.min(values, initial=0) >= 0 and
            np.allclose(values, np.rint(values), atol=1e-6, rtol=0) and
            np.max(values, initial=0) < np.iinfo(np.int32).max, "所选层不是有效的原始整数 counts。")
    counts.data = np.rint(values)
    counts = counts.astype(np.int32, copy=False)
    counts.eliminate_zeros()
    counts, genes, dropped, merged = harmonize_gene_counts(counts, reader.var_names)
    keep_spots = np.diff(counts.indptr) > 0
    indices = indices[keep_spots]
    counts = counts[keep_spots]
    require(len(indices) >= 30, "去除零表达 spots 后少于 30 个。")
    coordinate_source, xy = spatial_xy(reader, indices)

    require(len(genes) >= 500, "表达基因少于 500，需检查是否为全转录组。")
    spots = reader.obs_names[indices].astype(str).str.strip()
    require(spots.is_unique and (spots != "").all(), "同一切片的 spot ID 为空或重复。")
    obs = pd.DataFrame({"SampleID": sample_id, "gsmap_region": "Whole_slice"}, index=spots)
    endo_column = getattr(args, "endo_obs_column", None)
    if endo_column and endo_column in reader.obs:
        obs["endo_input_probability"] = read_probability(reader.obs.iloc[indices][endo_column]).to_numpy()
    obj = ad.AnnData(
        X=counts,
        obs=obs,
        var=pd.DataFrame(index=genes),
        obsm={"spatial": xy},
    )
    temp = dest.with_name(dest.stem + ".partial.h5ad")
    try:
        obj.write_h5ad(temp, compression="gzip")
        temp.replace(dest)
    finally:
        temp.unlink(missing_ok=True)
    return {"h5ad": str(dest), "spots": obj.n_obs, "genes": obj.n_vars,
            "coordinate_source": coordinate_source, "dropped_unnamed_columns": dropped,
            "merged_duplicate_columns": merged}


def write_manifest(rows, path, columns=None):
    temp = path.with_name(path.name + ".partial")
    frame = pd.DataFrame(rows, columns=columns)
    for column in ("spots", "genes", "scored_spots", "dropped_unnamed_columns", "merged_duplicate_columns"):
        if column in frame:
            frame[column] = pd.to_numeric(frame[column], errors="coerce").astype("Int64")
    frame.to_csv(temp, index=False)
    temp.replace(path)


def prepare(args):
    chosen = eo_samples(args.atlas, args.untreated_only)
    inbox = args.out / "eo_h5ad"
    inbox.mkdir(exist_ok=True)
    manifest = args.out / "eo_manifest.csv"
    prior, targets = [], None
    if getattr(args, "retry_failed", False):
        require(manifest.is_file(), "没有 eo_manifest.csv，请先运行一次常规 prepare。")
        prior = pd.read_csv(manifest, dtype=str, keep_default_na=False).to_dict("records")
        targets = {(row["dataset"], row["sample_id"]) for row in prior
                   if row["status"] == "PREP_FAILED" and row["sample_id"] in chosen}
        if not targets:
            print("清单没有符合当前筛选条件的 PREP_FAILED 切片。")
            return
        print("仅重试 PREP_FAILED 切片数：", len(targets))
    records, seen = [], set()
    target_datasets = {dataset for dataset, _ in targets} if targets is not None else None
    for dataset, path in files_to_scan(args.raw_dir):
        if target_datasets is not None and dataset not in target_datasets:
            continue
        try:
            with open_source(path, args.out) as reader:
                require("SampleID" in reader.obs, "H5AD 的 obs 缺少 SampleID。")
                sample_values = reader.obs["SampleID"].astype(str).str.strip()
                for sample_id in sorted(set(sample_values) & chosen.keys()):
                    if targets is not None and (dataset, sample_id) not in targets:
                        continue
                    seen.add(sample_id)
                    indices = np.flatnonzero(sample_values.eq(sample_id).to_numpy())
                    key = hashlib.sha256(f"{dataset}\n{sample_id}".encode()).hexdigest()[:12]
                    sample_slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", sample_id).strip("._")[:56]
                    job = f"{sample_slug or 'sample'}_{key}"
                    row = {"dataset": dataset, "sample_id": sample_id, "job": job, **chosen[sample_id]}
                    try:
                        row.update(prepare_slice(reader, indices, sample_id, args, inbox / f"{job}.h5ad"))
                        row["status"] = "READY"
                    except Exception as error:
                        row.update(status="PREP_FAILED", error=str(error))
                    records.append(row)
                    message = row.get("error", "") if row["status"] != "READY" else (
                        f"合并重复列 {row['merged_duplicate_columns']}；移除无名列 {row['dropped_unnamed_columns']}"
                    )
                    print(sample_id, row["status"], message, flush=True)
        except Exception as error:
            records.append({"dataset": dataset, "status": "READ_FAILED", "error": str(error)})
            print(dataset, "READ_FAILED", error, flush=True)
    if targets is None:
        records.extend({"sample_id": sample, **chosen[sample], "status": "NOT_FOUND"}
                       for sample in sorted(chosen.keys() - seen))
    else:
        attempts = {(row["dataset"], row["sample_id"]): row for row in records if row.get("sample_id")}
        dataset_errors = {row["dataset"]: row["error"] for row in records if row["status"] == "READ_FAILED"}
        updated = []
        for old in prior:
            key = (old["dataset"], old["sample_id"])
            if key in attempts:
                updated.append(attempts[key])
            elif key in targets:
                updated.append({**old, "error": dataset_errors.get(
                    key[0], "重试时未在原数据集中找到该切片。")})
            else:
                updated.append(old)
        records = updated
    write_manifest(records, manifest, MANIFEST_COLUMNS)
    print("EO 唯一样本数：", len(chosen), "；待运行切片数：", sum(row["status"] == "READY" for row in records))
    print("输入清单：", manifest)


def signature(path):
    path = path.resolve(strict=True)
    info = path.stat()
    return (str(path), info.st_size, info.st_mtime_ns)


def validate_sumstats(path):
    gwas = pd.read_csv(path, sep=r"\s+", compression="infer", usecols=["SNP", "Z", "N"])
    require(len(gwas) > 0 and gwas["SNP"].notna().all() and gwas["SNP"].is_unique,
            "sumstats 为空或 rsID 缺失、重复。")
    require(np.isfinite(gwas[["Z", "N"]].to_numpy(dtype=float)).all() and (gwas["N"] > 0).all(),
            "sumstats 中有非法 Z 或 N。")
    print(f"GWAS SNP 数：{len(gwas)}，未与 LD 参考匹配前的 mean chi-square：{np.mean(gwas['Z'] ** 2):.4f}")


def score_output(result, path, job_row):
    stats = pd.read_csv(result, dtype={"spot": str})
    require(len(stats) > 0 and {"spot", "beta", "se", "z", "p"}.issubset(stats.columns),
            f"结果为空或缺列：{result}")
    require(stats["spot"].notna().all() and stats["spot"].is_unique and
            np.isfinite(stats[["beta", "se", "z", "p"]].to_numpy(dtype=float)).all() and
            ((stats["p"] >= 0) & (stats["p"] <= 1) & (stats["se"] > 0)).all(), "gsMap 结果值无效。")
    reader = ad.read_h5ad(job_row["h5ad"], backed="r")
    try:
        require(stats["spot"].isin(reader.obs_names).all(), "结果中的 spot ID 与输入不一致。")
    finally:
        reader.file.close()
    stats.insert(0, "sample_id", job_row["sample_id"])
    stats.insert(0, "dataset", job_row["dataset"])
    stats["neg_log10_p"] = -np.log10(stats["p"].clip(lower=1e-300))
    temp = path.with_name(path.name + ".partial")
    stats.to_csv(temp, index=False, compression="gzip")
    temp.replace(path)
    return len(stats)


def cytospace_slug(value):
    shortened = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("._") or "item"
    return shortened[:95] + "_" + hashlib.sha1(value.encode()).hexdigest()[:8]


def is_endothelium(label):
    label = re.sub(r"[^a-z0-9]+", "_", str(label).strip().lower()).strip("_")
    return bool(re.search(r"(^|_)(endothelium|endothelial(?:_cells?)?)($|_)", label))


def cytospace_fraction(job, folders, spots, scored_spots):
    relative = Path("datasets") / cytospace_slug(job["dataset"].removesuffix(".h5ad")) / cytospace_slug(job["sample_id"])
    note = "未找到匹配切片的 CytoSPACE counts 或预先保存的内皮概率。"
    for root in folders:
        folder = root / relative
        counts_path = folder / "spot_celltype_counts.csv"
        if not counts_path.is_file():
            continue
        meta = json.loads((folder / "parameters.json").read_text(encoding="utf-8"))
        require(meta["Dataset"] == job["dataset"] and meta["SampleID"] == job["sample_id"],
                "CytoSPACE 的数据集或切片编号与 gsMap 不一致。")
        counts = pd.read_csv(counts_path, dtype={"SpotID": str}, keep_default_na=False)
        counts = counts.set_index("SpotID", verify_integrity=True).apply(pd.to_numeric, errors="raise")
        matrix = counts.to_numpy(dtype=float)
        require(np.isfinite(matrix).all() and (matrix >= 0).all(), "CytoSPACE counts 含无效数据。")
        total = counts.sum(axis=1)
        endo_cols = [label for label in counts.columns if is_endothelium(label)]
        if not endo_cols:
            cmd = meta.get("command", [])
            ref = Path(cmd[cmd.index("-ctp") + 1]) if "-ctp" in cmd else None
            if not ref or not ref.is_file():
                note = "CytoSPACE 表无内皮列，且无法核实参考中是否包含内皮细胞。"
                continue
            types = pd.read_csv(ref, sep="\t", dtype=str)["CellType"]
            if not types.map(is_endothelium).any():
                note = "CytoSPACE 参考不含内皮细胞类别。"
                continue
        endo = counts[endo_cols].sum(axis=1).div(total.where(total > 0))
        if endo.reindex(scored_spots).notna().any():
            return endo.reindex(spots), "CytoSPACE predicted fraction"
        note = "CytoSPACE 与 gsMap 没有共同的有效 spot。"
    return None, note


def paired_plot(job, args):
    score_file = Path(job["score_file"])
    reader = ad.read_h5ad(job["h5ad"], backed="r")
    try:
        spots = reader.obs_names.copy()
        xy = np.asarray(reader.obsm["spatial"], dtype=float).copy()
        require(spots.is_unique and xy.shape == (len(spots), 2) and np.isfinite(xy).all(),
                "绘图坐标或 spot ID 无效。")
        from_obs = reader.obs.get("endo_input_probability")
        if from_obs is not None:
            from_obs = read_probability(from_obs)
    finally:
        reader.file.close()
    scores = pd.read_csv(score_file, dtype={"spot": str}).set_index("spot", verify_integrity=True)
    require(scores.index.isin(spots).all(), "逐 spot 分数与切片的 spot ID 不一致。")
    folders = getattr(args, "cytospace_dir", None) or [DEFAULT_CYTOSPACE]
    data = pd.DataFrame(xy, index=spots, columns=["x", "y"]).rename_axis("spot")
    data = data.join(scores[["beta", "se", "z", "p", "neg_log10_p"]])
    if from_obs is not None and from_obs.reindex(scores.index).notna().any():
        endo, source = from_obs, "H5AD input probability"
    else:
        endo, source = cytospace_fraction(job, folders, data.index, scores.index)
    data["endothelium"] = endo if endo is not None else np.nan
    data["paired"] = data["endothelium"].notna() & data["neg_log10_p"].notna()
    both = data.loc[data["paired"], ["endothelium", "neg_log10_p"]]
    rho = np.nan
    if len(both) >= 3 and both.nunique().min() > 1:
        rho = float(spearmanr(both["endothelium"], both["neg_log10_p"])[0])
    path = score_file.parent / PAIR_PDF_NAME
    save_pair_figure(data, data["endothelium"], endothelium_label(source), job["sample_id"],
                     args.y_direction, path, args.gwas_vmax)
    table_path = score_file.parent / "endo_gwas_spots.csv.gz"
    temp = table_path.with_name(f".{table_path.name}.partial")
    data.to_csv(temp, index_label="spot", compression="gzip")
    temp.replace(table_path)
    return {
        "plot_status": "DONE" if len(both) else "NO_PAIRED_ENDO",
        "plot_error": "" if len(both) else source,
        "endo_source": source if endo is not None else "",
        "paired_spots": len(both),
        "spearman_rho": rho if np.isfinite(rho) else "",
        "pair_pdf": str(path),
        "pair_table": str(table_path),
    }


def update_plot(row, args):
    try:
        row.update(paired_plot(row, args))
    except Exception as error:
        row.update(plot_status="FAILED", plot_error=str(error), pair_pdf="", pair_table="",
                   paired_spots=0, spearman_rho="", endo_source="")
    print(row["sample_id"], row["plot_status"], row.get("plot_error", ""), flush=True)


def plot_existing(args):
    run_dir = args.run_dir
    if run_dir is None:
        candidates = sorted((args.out / "runs").glob("*/gsmap_run_status.csv"))
        require(len(candidates) == 1, "找不到唯一运行目录，请用 --run-dir 指定 gsMap 结果目录。")
        run_dir = candidates[0].parent
    status = run_dir / "gsmap_run_status.csv"
    rows = pd.read_csv(status, dtype=str, keep_default_na=False).to_dict("records")
    selected = [row for row in rows if row.get("score_file")]
    if args.limit is not None:
        selected = selected[:args.limit]
    require(selected, "状态表尚无可绘图的 gsMap 逐点分数。")
    for row in selected:
        update_plot(row, args)
    write_manifest(rows, status)
    print("逐切片绘图状态：", status)


def print_console_tail(path):
    try:
        with path.open("rb") as log:
            size = log.seek(0, os.SEEK_END)
            log.seek(max(0, size - 8192))
            lines = log.read().decode("utf-8", errors="replace").splitlines()
        if lines:
            print(f"--- {path}（最后 25 行）---", flush=True)
            print("\n".join(lines[-25:]), flush=True)
    except OSError as error:
        print(f"无法读取 {path}：{error}", flush=True)


def run(args):
    exe = shutil.which("gsmap")
    require(exe, "找不到 gsmap，请先激活 gsMap 1.73.7 环境。")
    help_text = subprocess.run([exe, "quick_mode", "--help"], check=True, text=True,
                               stdout=subprocess.PIPE).stdout
    require("--gsMap_resource_dir" in help_text and "--hdf5_path" in help_text,
            "脚本使用 gsMap 1.x 的 quick_mode，不能与 2.x CLI 混用。")
    version = subprocess.run([exe, "--version"], check=True, text=True, stdout=subprocess.PIPE).stdout.strip()
    require(re.search(r"\b1\.73\.7\b", version), f"当前 gsMap 版本不匹配：{version}")
    path = args.resource_dir.resolve(strict=True)
    resources = [path / "genome_annotation/gtf/gencode.v46lift37.basic.annotation.gtf",
                 path / "quick_mode/snp_gene_weight_matrix.h5ad",
                 path / "quick_mode/baseline", path / "quick_mode/SNP_gene_pair",
                 path / "LD_Reference_Panel/1000G_EUR_Phase3_plink", path / "LDSC_resource"]
    for resource in resources:
        require(resource.exists(), f"缺少 gsMap 1.x Quick Mode 参考资源：{resource}")
    validate_sumstats(args.sumstats)
    mean = signature(args.slice_mean) if args.slice_mean else None
    run_key = hashlib.sha256(json.dumps(
        [signature(args.sumstats), [signature(r) for r in resources], mean, version]
    ).encode()).hexdigest()[:10]
    workdir = args.out / "runs" / f"{args.trait}_{run_key}"
    workdir.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(args.out / "eo_manifest.csv", dtype=str, keep_default_na=False)
    ready = manifest.loc[manifest["status"].eq("READY")].to_dict("records")
    pending = manifest.loc[manifest["sample_id"].ne("") & manifest["status"].ne("READY"),
                           ["sample_id", "status", "error"]]
    if not pending.empty:
        print("以下切片的输入尚未准备好：", flush=True)
        print(pending.to_string(index=False), flush=True)
    if args.limit is not None:
        ready = ready[:args.limit]
    require(ready, "没有可跑的 EO 切片，请先运行 prepare 并检查清单。")
    print(f"本次处理 {len(ready)} 张切片。结果目录：{workdir}", flush=True)
    env = os.environ.copy()
    # Avoid inheriting Jupyter's inline backend in headless gsMap processes.
    env["MPLBACKEND"] = "Agg"
    for variable in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        env[variable] = "1"

    run_status = workdir / "gsmap_run_status.csv"
    statuses = {}
    if run_status.is_file():
        prior = pd.read_csv(run_status, dtype=str, keep_default_na=False)
        statuses = {record["job"]: record for record in prior.to_dict("records")}
    for index, row in enumerate(ready, start=1):
        print(f"[{index}/{len(ready)}] {row['sample_id']}", flush=True)
        job = row["job"]
        folder = workdir / job
        requires_resume_match = folder.exists()
        folder.mkdir(exist_ok=True)
        state = {**row, "gsmap_status": "FAILED", "score_file": "", "scored_spots": 0}
        result = folder / "spatial_ldsc" / f"{job}_{args.trait}.csv.gz"
        score = folder / "spot_scores.csv.gz"
        console = folder / "console.log"
        try:
            source = Path(row["h5ad"])
            source_sig = list(signature(source))
            request = folder / "input_signature.json"
            if request.is_file():
                require(json.loads(request.read_text(encoding="utf-8")) == source_sig,
                        "切片输入已改变。请用新的 --out 或 --trait 路径跑，避免混用旧中间结果。")
            else:
                require(not requires_resume_match or not any(folder.iterdir()),
                        "已有未知来源的任务文件，请使用新的输出位置。")
                request.write_text(json.dumps(source_sig, ensure_ascii=False), encoding="utf-8")
            if not result.is_file():
                shared = ["--workdir", str(workdir), "--sample_name", job]
                latent = folder / "find_latent_representations" / f"{job}_add_latent.h5ad"
                n_spots, n_genes = int(float(row["spots"])), int(float(row["genes"]))
                with console.open("a", encoding="utf-8") as log:
                    if not latent.is_file():
                        n_comps = min(300, n_spots - 1, n_genes - 1)
                        subprocess.run(
                            [exe, "run_find_latent_representations", *shared,
                             "--input_hdf5_path", str(source), "--data_layer", "X", "--n_comps", str(n_comps)],
                            check=True, stdout=log, stderr=subprocess.STDOUT, env=env,
                        )
                    cmd = [exe, "quick_mode", *shared, "--gsMap_resource_dir", str(path),
                           "--hdf5_path", str(source), "--data_layer", "X", "--annotation", "gsmap_region",
                           "--sumstats_file", str(args.sumstats.resolve()), "--trait_name", args.trait,
                           "--num_neighbour_spatial", str(min(101, n_spots)),
                           "--max_processes", str(args.workers)]
                    if mean:
                        cmd += ["--gM_slices", mean[0]]
                    completed = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env)
                    if completed.returncode:
                        state.update(gsmap_status="POSTPROCESS_FAILED", error=f"详见 {console}")
                        print_console_tail(console)
                        require(result.is_file(), f"gsMap 未输出逐点结果，请查看 {console}")
                    else:
                        state["gsmap_status"] = "DONE"
            else:
                state["gsmap_status"] = "REUSED"
            scored_spots = score_output(result, score, row)
            state.update(scored_spots=scored_spots, score_file=str(score))
            update_plot(state, args)
        except subprocess.CalledProcessError as error:
            stage = error.cmd[1]
            state.update(gsmap_status="FAILED",
                         error=f"{stage} 退出码 {error.returncode}；详细日志：{console}")
            print_console_tail(console)
        except Exception as error:
            state.update(gsmap_status="FAILED", error=str(error))
        statuses[job] = state
        print(row["sample_id"], state["gsmap_status"], state.get("error", ""), flush=True)
        write_manifest(list(statuses.values()), run_status)
    summary = pd.DataFrame(statuses[row["job"]] for row in ready)
    print("gsMap 状态：", summary["gsmap_status"].value_counts().to_dict(), flush=True)
    plotted = summary.get("plot_status", pd.Series(index=summary.index, dtype=object))
    print("并排图状态：", plotted.fillna("NOT_RUN").value_counts().to_dict(), flush=True)
    print("逐切片 gsMap 状态：", run_status)


def main(argv=None):
    settings = parse_args(argv)
    if settings.phase == "prepare":
        prepare(settings)
    elif settings.phase == "run":
        run(settings)
    else:
        plot_existing(settings)


if __name__ == "__main__":
    if not globals().get("__file__") or Path(sys.argv[0]).name in {"ipykernel_launcher.py", "ipykernel_launcher"}:
        print('脚本已载入。请在新单元格明确指定阶段，例如 main(["prepare"])。')
    else:
        main()
