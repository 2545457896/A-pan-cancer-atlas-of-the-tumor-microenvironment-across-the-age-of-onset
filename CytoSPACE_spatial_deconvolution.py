# 在 Jupyter Python 单元格运行，或上传服务器后用 %run 执行整个文件。
import os
import re
import gc
import gzip
import json
import shutil
import shlex
import hashlib
import traceback
import subprocess
from datetime import datetime
from pathlib import Path
import scanpy as sc
import numpy as np
import pandas as pd
from scipy import sparse, io
from scipy.spatial import cKDTree
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Patch
from matplotlib.collections import PatchCollection

# ======================== 配置 ========================
BASE = Path('/mnt/DATA/home/zqy1234560915/泛癌早癌/ST')
RAW_DIR = BASE / 'raw data'
ATLAS_FILE = BASE / 'XYcellAtlas.csv'
REF_DIR = BASE / 'CytoSPACE_reference_major/20261117_141628/scRNA_reference'
SC_MTX = REF_DIR / 'scRNA_expression.mtx'
SC_LABELS = REF_DIR / 'cell_type_labels.txt'
CYTO_PY = Path('/mnt/DATA/home/zqy1234560915/miniconda3/envs/cytospace_v1.1.0/bin/python')

# 固定目录支持断点续跑；不要再使用每次自动变化的时间戳目录。
OUT = BASE / 'CytoSPACE_atlas_NoTre_AgeKnown'
CACHE_DIR = BASE / 'CytoSPACE_h5ad_cache'
MEAN_CELLS_PER_SPOT = 5  # 平均细胞数假设，不是实测值。
N_PROCESSORS = 8        # 单个任务内部的进程数；数据集和样本按顺序执行。
SUBSPOTS = 5000
SEED = 123
MIN_SHARED_GENES = 500  # 自定义输入检查阈值。
MAKE_PDF = True
RESUME = True

# 绘图只保存 PDF。没有 H&E 或缩放无法核实时保留分析结果并记录错误。
DOT_FILL = 0.80
DOT_ALPHA = 0.90
PDF_DPI = 350
IMG_KEY = 'hires'
COORD_SOURCE = 'spatial'
LIBRARY_MAP = {}        # {完整SampleID: H5AD中真实library名称}
SCALE_OVERRIDE = {}     # 仅核实坐标后按SampleID指定缩放值。
COLORS = {
    'Malignant_epithelium': '#D55E00', 'Normal_epithelium': '#E69F00',
    'T_NK': '#0072B2', 'B_Plasma': '#56B4E9', 'Myeloid': '#009E73',
    'Endothelium': '#CC79A7', 'Stromal': '#8C6D31', 'Mast': '#6F51A3',
    'Mixed': '#808080', 'Unassigned': '#D9D9D9',
}
DISPLAY = {
    'Malignant_epithelium': 'Malignant epithelium', 'Normal_epithelium': 'Normal epithelium',
    'T_NK': 'T / NK', 'B_Plasma': 'B / Plasma', 'Myeloid': 'Myeloid',
    'Endothelium': 'Endothelium', 'Stromal': 'Stromal', 'Mast': 'Mast',
    'Mixed': 'Tied dominant types', 'Unassigned': 'Unassigned',
}

def require(condition, message):
    if not condition:
        raise ValueError(message)

def check_counts(matrix, name):
    matrix = sparse.csr_matrix(matrix, dtype=np.float64)
    matrix.sum_duplicates()
    for start in range(0, matrix.nnz, 1_000_000):
        values = matrix.data[start:start + 1_000_000]
        require(np.isfinite(values).all() and not (values < 0).any(), f'{name} 含缺失、无穷或负数。')
        require(np.allclose(values, np.rint(values), atol=1e-6, rtol=0),
                f'{name} 不是整数型 counts。请使用原始 counts，不要将归一化值四舍五入。')
    matrix.data = np.rint(matrix.data)  # 仅处理整数值的浮点表示误差。
    matrix = matrix.astype(np.int64)
    matrix.eliminate_zeros()
    return matrix

def run_logged(command, folder, env):
    print('\nCOMMAND:', shlex.join([str(v) for v in command]), flush=True)
    with (folder / 'console.log').open('w', encoding='utf-8') as log:
        process = subprocess.Popen(
            [str(v) for v in command], cwd=str(folder), env=env,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, encoding='utf-8', errors='replace', bufsize=1,
        )
        try:
            for line in process.stdout:
                print(line, end='', flush=True)
                log.write(line)
                log.flush()
            code = process.wait()
        except BaseException:
            process.terminate()
            try:
                process.wait(timeout=10)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
            raise
    if code:
        raise RuntimeError(f'CytoSPACE 退出码 {code}，请检查 {folder / "console.log"}')

def major_type(label):
    key = re.sub(r'[^a-z0-9_]+', '_', str(label).strip().lower().replace('+', 'plus'))
    key = re.sub(r'_+', '_', key).strip('_')
    if key in ('malignant_epithelium', 'cancer') or key.endswith('_malignant'):
        return 'Malignant_epithelium'
    if key in ('normal_epithelium', 'epithelium') or key.endswith('_epithelium'):
        return 'Normal_epithelium'
    if key in ('tnk', 't_nk') or re.search(r'_(cd8|cd82|cd4|tnk)$', key):
        return 'T_NK'
    if key in ('b_plasma', 'b_plasma_cells', 'b_cells', 'plasma', 'plasma_cells'):
        return 'B_Plasma'
    for suffix, name in [('myeloid', 'Myeloid'), ('endothelium', 'Endothelium'), ('stromal', 'Stromal')]:
        if key == suffix or key.endswith('_' + suffix):
            return name
    if key in ('mast', 'mast_cell', 'mast_cells'):
        return 'Mast'
    raise ValueError(f'尚未定义大类的标签：{label}，请补充 major_type()。')

def select_library(adata, sample_id):
    spatial = adata.uns.get('spatial', {})
    require(bool(spatial), 'H5AD 的 uns[spatial] 中没有 H&E 信息。')
    if sample_id in LIBRARY_MAP:
        lib = LIBRARY_MAP[sample_id]
        require(lib in spatial, f'LIBRARY_MAP 中的 {lib} 不存在。')
        return lib
    norm = lambda s: re.sub(r'[^a-z0-9]', '', str(s).lower())
    hits = [k for k in spatial if norm(k) == norm(sample_id)]
    if not hits:
        token = set(re.findall(r'(?<![a-z0-9])b\d+(?![a-z0-9])', sample_id.lower()))
        hits = [k for k in spatial if token & set(re.findall(
            r'(?<![a-z0-9])b\d+(?![a-z0-9])', str(k).lower()))]
    if len(hits) == 1:
        return hits[0]
    if len(spatial) == 1 and adata.obs['SampleID'].nunique() == 1:
        return next(iter(spatial))
    raise ValueError(f'{sample_id} 无法唯一匹配 H&E。候选：{list(spatial)}。请填写 LIBRARY_MAP。')

def require_matplotlib_panel_alignment(fig, axes, tolerance_pt=1.5):
    # 仅在内存检查面板几何，不额外生成 QA 文件。
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = np.asarray([ax.get_window_extent(renderer).bounds for ax in axes]) * 72 / fig.dpi
    require(np.max(np.abs(boxes[0, 1:] - boxes[1, 1:])) <= tolerance_pt,
            '左右面板没有等宽、等高、上下对齐，停止保存。')

def save_he_pdf(adata, obs, assigned, sample_id, pdf_path):
    require(assigned['SpotID'].isin(obs.index).all(), '预测结果与当前切片 spot ID 不匹配。')
    # 大类参考和细亚群参考均支持，先合并计数，再选每个 spot 的 dominant。
    assigned = assigned.copy()
    assigned['MajorCellType'] = assigned['CellType'].map(major_type)
    major_counts = pd.crosstab(assigned['SpotID'], assigned['MajorCellType']).reindex(
        index=obs.index, columns=list(COLORS)[:8], fill_value=0)
    n = major_counts.sum(axis=1)
    dominant = major_counts.idxmax(axis=1).astype(object)
    ties = major_counts.eq(major_counts.max(axis=1), axis=0).sum(axis=1) > 1
    dominant.loc[ties & n.gt(0)] = 'Mixed'
    dominant.loc[n.eq(0)] = 'Unassigned'

    lib = select_library(adata, sample_id)
    entry = adata.uns['spatial'][lib]
    images = entry.get('images', {})
    key = IMG_KEY if IMG_KEY in images else 'lowres'
    require(key in images, f'{lib} 没有可用 H&E 图像。')
    image = np.asarray(images[key])
    h, w = image.shape[:2]
    scale = SCALE_OVERRIDE.get(sample_id, entry.get('scalefactors', {}).get(f'tissue_{key}_scalef'))
    require(scale is not None and np.isfinite(float(scale)) and float(scale) > 0,
            f'{sample_id} 缺少有效 H&E 缩放系数。')
    if COORD_SOURCE == 'spatial':
        require('spatial' in adata.obsm, '缺少 obsm[spatial]，请核对坐标来源。')
        xy = np.asarray(adata.obsm['spatial'])[adata.obs_names.get_indexer(obs.index), :2]
    elif COORD_SOURCE == 'pixels':
        xy = obs[['pxl_x', 'pxl_y']].apply(pd.to_numeric, errors='raise').to_numpy()
    else:
        raise ValueError('COORD_SOURCE 应为 spatial 或 pixels。')
    xy = np.asarray(xy, dtype=float) * float(scale)
    require(np.isfinite(xy).all(), '绘图坐标包含缺失或无穷值。')
    inside = (xy[:, 0] >= -0.5) & (xy[:, 0] < w) & (xy[:, 1] >= -0.5) & (xy[:, 1] < h)
    require(inside.mean() >= 0.98,
            f'{sample_id} 只有 {inside.mean():.1%} spots 在图内，请检查 library、坐标和缩放，不要强行拉伸。')
    if not inside.all():
        print(f'注意：{(~inside).sum()} 个 spot 中心位于图外，PDF 会按图像边界裁切。')
    nearest = cKDTree(xy).query(xy, k=2)[0][:, 1]
    distances = nearest[np.isfinite(nearest) & (nearest > 0)]
    require(len(distances) > 0 and DOT_FILL > 0 and 0 <= DOT_ALPHA <= 1, '点间距或绘图参数无效。')
    radius = float(np.median(distances)) * DOT_FILL / 2

    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'],
                         'font.size': 10, 'pdf.fonttype': 42})
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.7))
    try:
        fig.subplots_adjust(left=0.015, right=0.985, bottom=0.14, top=0.91, wspace=0.025)
        for ax in axes:
            ax.imshow(image, origin='upper')
            ax.set_xlim(-0.5, w - 0.5)
            ax.set_ylim(h - 0.5, -0.5)
            ax.set_aspect('equal')
            ax.axis('off')
        axes[0].set_title('Original H&E', fontsize=12, pad=10)
        axes[1].set_title('CytoSPACE: dominant major type per spot', fontsize=12, pad=10)
        overlay = PatchCollection([Circle((x, y), radius) for x, y in xy],
            facecolors=[COLORS[t] for t in dominant], edgecolors='none', linewidths=0,
            alpha=DOT_ALPHA, rasterized=True)
        axes[1].add_collection(overlay)
        present = [k for k in COLORS if k in set(dominant)]
        fig.legend(handles=[Patch(facecolor=COLORS[k], label=DISPLAY[k]) for k in present],
                   loc='lower center', bbox_to_anchor=(0.5, 0.015), ncol=5, fontsize=9, frameon=False)
        fig.suptitle(sample_id, y=0.98, fontsize=13, fontweight='bold')
        require_matplotlib_panel_alignment(fig, axes)
        # 只保存这一张 PDF。H&E 不做颜色/对比度修改；PDF 中密集圆点按指定 DPI 栅格化。
        fig.savefig(pdf_path, format='pdf', dpi=PDF_DPI, bbox_inches='tight', facecolor='white')
    finally:
        plt.close(fig)
    print('PDF 已保存：', pdf_path, flush=True)


def stamp():
    return datetime.now().strftime('%Y%m%d_%H%M%S_%f')

def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False).encode()).hexdigest()

def slug(value):
    s = re.sub(r'[^A-Za-z0-9_.-]+', '_', str(value)).strip('._') or 'item'
    return s[:95] + '_' + hashlib.sha1(str(value).encode()).hexdigest()[:8]

def file_info(path):
    path = Path(path)
    s = path.stat()
    return {'path': str(path.resolve()), 'size': s.st_size, 'mtime_ns': s.st_mtime_ns}

def write_json(path, value):
    path = Path(path)
    temp = path.with_name(path.name + '.partial')
    temp.write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding='utf-8')
    temp.replace(path)

def discover_datasets(raw_dir):
    # 同一 basename.h5ad 与 basename.h5ad.gz 只计算一次，优先未压缩文件。
    found = {p.name: p for p in sorted(raw_dir.glob('*.h5ad'))}
    for p in sorted(raw_dir.glob('*.h5ad.gz')):
        found.setdefault(p.name[:-3], p)
    return sorted(found.items())

def filter_atlas(frame):
    frame = frame.copy()
    frame.columns = frame.columns.astype(str).str.strip().str.lstrip('\ufeff')
    require({'Treatment', 'Age', 'Sample ID'}.issubset(frame.columns),
            'XYcellAtlas.csv 必须包含 Treatment、Age、Sample ID。')
    for column in ['Treatment', 'Age', 'Sample ID']:
        frame[column] = frame[column].astype('string').str.strip()
    # R 的正确写法是 subset(atlas, Treatment == "NoTre" & Age != "-")。
    # NA/空年龄不作为有效年龄；不增加肿瘤状态或年龄数值范围筛选。
    mask = (frame['Treatment'].eq('NoTre') & frame['Age'].notna()
            & frame['Age'].ne('-') & frame['Age'].ne(''))
    selected = frame.loc[mask.fillna(False)].copy()
    require(selected['Sample ID'].notna().all() and selected['Sample ID'].ne('').all(),
            '筛选后的 atlas 存在空 Sample ID，请先修正。')
    require(len(selected) > 0, 'atlas 筛选后没有样本。')
    return selected

def materialize_h5ad(source, cache_dir):
    if source.name.endswith('.h5ad'):
        return source
    cache_dir.mkdir(parents=True, exist_ok=True)
    # 缓存名包含压缩源文件身份，避免误用同名旧缓存。
    token = digest(file_info(source))[:12]
    target = cache_dir / (token + '_' + source.name[:-3])
    if not target.is_file():
        temp = target.with_name(target.name + '.partial')
        print('解压:', source.name, flush=True)
        with gzip.open(source, 'rb') as src, temp.open('wb') as dst:
            shutil.copyfileobj(src, dst)
        temp.replace(target)
    return target

def spatial_coordinates(reader, obs):
    # 没有像素坐标时可以使用真实 spatial / array 坐标运行分析；不伪造坐标。
    choices = []
    if {'pxl_y', 'pxl_x'}.issubset(obs.columns):
        choices.append(('pixels', obs[['pxl_y', 'pxl_x']].apply(pd.to_numeric, errors='coerce').to_numpy()))
    if 'spatial' in reader.obsm:
        xy = np.asarray(reader.obsm['spatial'])[reader.obs_names.get_indexer(obs.index), :2]
        if xy.ndim == 2 and xy.shape[1] == 2:
            choices.append(('spatial', np.asarray(xy[:, [1, 0]], dtype=float)))
    if {'array_row', 'array_col'}.issubset(obs.columns):
        choices.append(('array', obs[['array_row', 'array_col']].apply(pd.to_numeric, errors='coerce').to_numpy()))
    for name, values in choices:
        if values.shape == (len(obs), 2) and np.isfinite(values).all() and np.unique(values, axis=0).shape[0] == len(obs):
            return pd.DataFrame(values, index=obs.index, columns=['row', 'col']).rename_axis('SpotID'), name
    raise ValueError('没有完整、有限且可区分各 spot 的真实空间坐标。NoLocation 数据需补充坐标后再运行。')

def prepare_sample(reader, sample_id, ref_genes, folder):
    sample_values = reader.obs['SampleID'].astype('string').str.strip()
    mask = sample_values.eq(sample_id).fillna(False).to_numpy(dtype=bool)
    if 'in_tissue' in reader.obs:
        mask &= reader.obs['in_tissue'].astype(str).str.strip().str.lower().isin(['1','1.0','true']).to_numpy()
    indices = np.flatnonzero(mask)
    require(len(indices) >= 2, '组织内 spots 少于 2。')
    obs = reader.obs.iloc[indices].copy()
    require(obs.index.is_unique, '当前样本 spot ID 重复，请先建立唯一 ID。')
    # 逐样本从 backed H5AD 读取矩阵，不一次载入全部数据集的 counts。
    counts = check_counts(reader.X[indices, :], '空间 X').T.tocsr()
    genes = pd.Index(reader.var_names).astype(str)
    require((genes.str.strip() != '').all(), '空间数据存在空基因名。')
    codes, names = pd.factorize(genes, sort=False)
    if len(names) < len(genes):
        group = sparse.csr_matrix((np.ones(len(genes), dtype=np.int64), (codes, np.arange(len(genes)))),
                                  shape=(len(names), len(genes)))
        counts = (group @ counts).tocsr()
    genes = pd.Index(names)
    shared = genes.isin(ref_genes)
    require(shared.sum() >= MIN_SHARED_GENES, f'共享基因不足：{shared.sum()}。请核对基因 ID。')
    genes, counts = genes[shared], counts[shared]
    keep_spots = np.asarray(counts.sum(axis=0)).ravel() > 0
    obs, counts = obs.iloc[np.flatnonzero(keep_spots)], counts[:, keep_spots]
    require(len(obs) >= 2, '共享基因非零的 spots 少于 2。')
    keep_genes = np.asarray(counts.sum(axis=1)).ravel() > 0
    genes, counts = genes[keep_genes], counts[keep_genes]
    require(len(genes) >= MIN_SHARED_GENES, '有表达共享基因不足。')
    coords, coord_source = spatial_coordinates(reader, obs)
    st_dir = folder / 'ST_input'
    st_dir.mkdir(parents=True, exist_ok=True)
    matrix_path = st_dir / 'ST_expression.mtx'
    coord_path = st_dir / 'Coordinates.txt'
    io.mmwrite(str(matrix_path), counts.tocoo(), field='integer')
    pd.Series(genes).to_csv(st_dir / 'genes.tsv', sep='\t', index=False, header=False)
    pd.Series(obs.index).to_csv(st_dir / 'cells.tsv', sep='\t', index=False, header=False)
    coords.to_csv(coord_path, sep='\t')
    obs.to_csv(folder / 'spot_metadata.csv', index_label='SpotID')
    return obs, matrix_path, coord_path, len(genes), coord_source

def validate_result(path, obs, ref_cells):
    data = pd.read_csv(path, dtype={'SpotID': str, 'OriginalCID': str})
    require(len(data) > 0 and {'SpotID','OriginalCID','UniqueCID','CellType'}.issubset(data.columns),
            '分配结果为空或缺少预期列。')
    require(data['SpotID'].isin(obs.index).all(), '结果 spot ID 与当前样本不一致。')
    require(data['OriginalCID'].isin(ref_cells).all(), '结果无法匹配参考细胞 ID。')
    return data

def check_environment():
    require(CYTO_PY.is_file(), f'找不到 CytoSPACE Python：{CYTO_PY}')
    env = os.environ.copy()
    env['PATH'] = str(CYTO_PY.parent) + os.pathsep + env.get('PATH', '')
    env['CONDA_PREFIX'] = str(CYTO_PY.parent.parent)
    env['PYTHONUNBUFFERED'] = '1'
    env['MPLBACKEND'] = 'Agg'
    for key in ['PYTHONPATH','R_HOME','R_LIBS','R_LIBS_USER','R_LIBS_SITE']:
        env.pop(key, None)
    for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
        env[key] = '1'
    check = subprocess.run([str(CYTO_PY), '-m', 'cytospace.cytospace', '-h'],
                           env=env, capture_output=True, text=True)
    require(check.returncode == 0, 'CytoSPACE 环境错误：'+check.stdout+check.stderr)
    rscript = CYTO_PY.parent / 'Rscript'
    require(rscript.is_file(), 'CytoSPACE 环境内缺少 Rscript。')
    check = subprocess.run([str(rscript), '-e',
        'suppressPackageStartupMessages(library(Seurat)); cat(as.character(packageVersion("Seurat")))'],
        env=env, capture_output=True, text=True)
    require(check.returncode == 0, 'R/Seurat 环境错误：'+check.stdout+check.stderr)
    print('比例估计 Seurat 版本：', check.stdout.strip())
    return env

def main():
    require(RAW_DIR.is_dir(), f'原始目录不存在：{RAW_DIR}')
    require(ATLAS_FILE.is_file(), f'找不到 atlas：{ATLAS_FILE}')
    for path in [SC_MTX, SC_LABELS, REF_DIR/'genes.tsv', REF_DIR/'cells.tsv']:
        require(path.is_file(), f'参考缺少：{path}')
    atlas = filter_atlas(pd.read_csv(ATLAS_FILE, dtype='string'))
    allowed = set(atlas['Sample ID'])
    datasets = discover_datasets(RAW_DIR)
    require(len(datasets) > 0, '没有找到 H5AD / H5AD.GZ。')
    OUT.mkdir(parents=True, exist_ok=True)
    atlas.to_csv(OUT/'atlas_filtered_NoTre_AgeKnown.csv', index=False)
    pd.DataFrame({'Dataset': [n for n,p in datasets], 'SourceFile': [str(p) for n,p in datasets]}).to_csv(
        OUT/'dataset_inventory.csv', index=False)
    print(f'去重后数据集：{len(datasets)}；atlas 合格唯一 Sample ID：{len(allowed)}')
    print('固定结果目录：', OUT)
    ref_genes = pd.Index(pd.read_csv(REF_DIR/'genes.tsv', sep='\t', header=None,
                                    dtype=str, keep_default_na=False).iloc[:,0])
    ref_cells = pd.Index(pd.read_csv(REF_DIR/'cells.tsv', sep='\t', header=None,
                                    dtype=str, keep_default_na=False).iloc[:,0])
    labels = pd.read_csv(SC_LABELS, sep='\t', dtype=str, keep_default_na=False)
    require(list(labels.columns) == ['CellID','CellType'], '参考标签表头应为 CellID、CellType。')
    require(ref_genes.is_unique and ref_cells.is_unique and not labels['CellID'].duplicated().any(), '参考基因/细胞 ID 重复。')
    require(set(ref_cells) == set(labels['CellID']) and labels['CellType'].str.strip().ne('').all(), '参考标签不完整。')
    require(io.mminfo(str(SC_MTX))[:2] == (len(ref_genes),len(ref_cells)), '参考矩阵维度与 TSV 不一致。')
    env = check_environment()
    analysis_config = {'reference_files': [file_info(p) for p in [SC_MTX, SC_LABELS, REF_DIR/'genes.tsv', REF_DIR/'cells.tsv']],
                       'python': str(CYTO_PY), 'mcn': MEAN_CELLS_PER_SPOT, 'nop': N_PROCESSORS,
                       'subspots': SUBSPOTS, 'seed': SEED, 'min_genes': MIN_SHARED_GENES}
    plot_config = {'dot': DOT_FILL, 'alpha': DOT_ALPHA, 'dpi': PDF_DPI, 'img': IMG_KEY,
                   'coords': COORD_SOURCE, 'libraries': LIBRARY_MAP, 'scale': SCALE_OVERRIDE, 'colors': COLORS}
    statuses, dataset_statuses, observed, observations = [], [], set(), []

    def checkpoint():
        pd.DataFrame(statuses, columns=['Dataset','SampleID','State','AnalysisState','PDFState',
            'Spots','Genes','AssignedFile','PDF','Error','PDFError']).to_csv(OUT/'batch_status.csv', index=False)
        pd.DataFrame(dataset_statuses, columns=['Dataset','State','TotalSamples','EligibleSamples','Error']).to_csv(
            OUT/'dataset_status.csv', index=False)
        pd.DataFrame({'Sample ID': sorted(allowed-observed)}).to_csv(OUT/'atlas_ids_not_observed.csv', index=False)
        pd.DataFrame(observations, columns=['Dataset','SampleID']).to_csv(OUT/'sample_dataset_matches.csv', index=False)

    for file_number, (dataset_name, source_file) in enumerate(datasets, 1):
        print(f'\n===== 数据集 {file_number}/{len(datasets)}：{dataset_name} =====', flush=True)
        reader = None
        try:
            h5ad = materialize_h5ad(source_file, CACHE_DIR)
            reader = sc.read_h5ad(h5ad, backed='r')
            require('SampleID' in reader.obs, 'H5AD obs 中没有 SampleID。')
            require(reader.obs_names.is_unique, '数据集中的 spot ID 不唯一。')
            sample_values = reader.obs['SampleID'].astype('string').str.strip()
            available = set(sample_values.dropna())
            selected = sorted(available & allowed)
            observed.update(selected)
            observations.extend({'Dataset':dataset_name, 'SampleID':sid} for sid in selected)
            dataset_statuses.append({'Dataset':dataset_name, 'State':'READ_OK',
                'TotalSamples':len(available), 'EligibleSamples':len(selected), 'Error':''})
            checkpoint()
            print('命中 atlas 的 SampleID：', selected)
            if not selected:
                print('无合格样本，跳过该数据集。')
                continue
            dataset_dir = OUT/'datasets'/slug(dataset_name.removesuffix('.h5ad'))
            for sample_number, sample_id in enumerate(selected, 1):
                folder = dataset_dir/slug(sample_id)
                folder.mkdir(parents=True, exist_ok=True)
                row = {'Dataset':dataset_name, 'SampleID':sample_id, 'State':'STARTED',
                       'AnalysisState':'', 'PDFState':'', 'Spots':0, 'Genes':0,
                       'AssignedFile':'', 'PDF':'', 'Error':'', 'PDFError':''}
                statuses.append(row)
                print(f'  样本 {sample_number}/{len(selected)}：{sample_id}', flush=True)
                try:
                    # 输入身份用于避免把不兼容的旧结果当作完成结果。
                    signature = digest({'source':file_info(source_file), 'sample':sample_id, 'analysis':analysis_config})
                    marker_path = folder/'analysis_done.json'
                    requested_path = folder/'analysis_requested.json'
                    if requested_path.is_file():
                        old = json.loads(requested_path.read_text(encoding='utf8'))
                        require(old['signature'] == signature,
                            '原始数据或分析参数/参考已改变，请更换 OUT 保存新分析，避免误用旧结果。')
                    write_json(requested_path, {'signature':signature, 'config':analysis_config})

                    if RESUME and marker_path.is_file():
                        done = json.loads(marker_path.read_text(encoding='utf8'))
                        require(done['signature'] == signature, '已完成结果的签名不一致，请更换 OUT。')
                        result_file = Path(done['assigned_file'])
                        obs = pd.read_csv(folder/'spot_metadata.csv', index_col=0)
                        obs.index = obs.index.astype(str)
                        # 复用前仍要求这些 spots 属于当前合格样本。
                        current_ids = reader.obs_names[sample_values.eq(sample_id).fillna(False).to_numpy(dtype=bool)]
                        require(obs.index.isin(current_ids).all(), '旧结果 spot 不属于当前 SampleID。')
                        assigned = validate_result(result_file, obs, ref_cells)
                        genes_n = done['genes']
                        row['AnalysisState'] = 'REUSED'
                    else:
                        obs, matrix_path, coord_path, genes_n, coord_source = prepare_sample(reader, sample_id, ref_genes, folder)
                        results = folder/'cytospace_results'
                        if results.exists() and any(results.iterdir()):
                            results = folder/('cytospace_results_retry_'+stamp())
                        command = [CYTO_PY, '-u', '-m', 'cytospace.cytospace', '-sp', SC_MTX, '-ctp', SC_LABELS,
                                   '-stp', matrix_path, '-cp', coord_path, '-o', results,
                                   '-mcn',str(MEAN_CELLS_PER_SPOT),'-sm','lap_CSPR','-sss',
                                   '-nosss',str(SUBSPOTS),'-nop',str(N_PROCESSORS),'-se',str(SEED),'-p']
                        write_json(folder/'parameters.json', {'Dataset':dataset_name,'SampleID':sample_id,
                            'CoordinateSource':coord_source,'command':[str(x) for x in command]})
                        run_logged(command, folder, env)
                        result_file = results/'assigned_locations.csv'
                        assigned = validate_result(result_file, obs, ref_cells)
                        write_json(marker_path, {'signature':signature,'assigned_file':str(result_file.resolve()),
                                                'spots':len(obs),'genes':genes_n})
                        row['AnalysisState'] = 'DONE'
                    row.update(Spots=len(obs), Genes=genes_n, AssignedFile=str(result_file))
                    counts = pd.crosstab(assigned['SpotID'],assigned['CellType']).reindex(obs.index,fill_value=0)
                    counts.to_csv(folder/'spot_celltype_counts.csv',index_label='SpotID')
                    counts.div(counts.sum(axis=1).replace(0,np.nan),axis=0).fillna(0).to_csv(
                        folder/'spot_celltype_fractions.csv',index_label='SpotID')
                    if MAKE_PDF:
                        pdf = folder/(slug(sample_id)+'_HE_major.pdf')
                        pdf_marker = folder/'pdf_done.json'
                        psign = digest({'analysis':signature,'plot':plot_config})
                        try:
                            old_pdf = json.loads(pdf_marker.read_text(encoding='utf8')) if pdf_marker.is_file() else {}
                            if RESUME and pdf.is_file() and pdf.stat().st_size > 0 and old_pdf.get('signature') == psign:
                                row['PDFState'] = 'REUSED'
                            else:
                                save_he_pdf(reader, obs, assigned, sample_id, pdf)
                                write_json(pdf_marker, {'signature':psign,'pdf':str(pdf.resolve())})
                                row['PDFState'] = 'DONE'
                            row['PDF'] = str(pdf)
                        except Exception as error:
                            row['PDFState'] = 'FAILED'
                            row['PDFError'] = str(error)
                            print('H&E PDF 失败，保留分析结果：', error, flush=True)
                    else:
                        row['PDFState'] = 'DISABLED'
                    row['State'] = 'ANALYSIS_OK_PDF_FAILED' if row['PDFState']=='FAILED' else 'DONE'
                except Exception as error:
                    row['State'] = 'FAILED'
                    row['AnalysisState'] = row['AnalysisState'] or 'FAILED'
                    row['Error'] = str(error)
                    print('该样本失败，继续后续样本：', error, flush=True)
                    (folder/'failure_traceback.txt').write_text(traceback.format_exc(),encoding='utf8')
                finally:
                    checkpoint()
                    # 不在内存累计所有样本分配表；结果路径已记录在 batch_status.csv。
                    for variable in ['assigned','counts','obs']:
                        if variable in locals():
                            if variable=='assigned': assigned=None
                            elif variable=='counts': counts=None
                            else: obs=None
                    gc.collect()
        except Exception as error:
            print('数据集读取失败，继续下一个：', error, flush=True)
            dataset_statuses.append({'Dataset':dataset_name,'State':'READ_FAILED','Error':str(error)})
        finally:
            if reader is not None:
                reader.file.close()
            reader = None
            gc.collect()
            checkpoint()

    status = pd.DataFrame(statuses)
    print('\n批处理结束，结果目录：', OUT)
    print('数据集状态：', OUT/'dataset_status.csv')
    print('逐样本状态：', OUT/'batch_status.csv')
    print('未在成功读取的 H5AD metadata 中观察到的合格 ID：', len(allowed-observed))
    if len(status):
        print(status['State'].value_counts())
    print('DONE 表示当前样本分析及所启用的 PDF 均完成；失败样本的具体原因见状态表。')

if __name__ == '__main__':
    main()
