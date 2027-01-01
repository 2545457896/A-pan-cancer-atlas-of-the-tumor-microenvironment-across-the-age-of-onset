#!/usr/bin/env python3
"""CELLEX + CELLECT-style stratified LD score regression for EOC.
Run with Python 3 (numpy, pandas, scanpy, cellex, matplotlib).
LDSC itself runs under a separately supplied compatible Python interpreter.
Coordinates: GRCh37, autosomes, gene coordinates 1-based inclusive.
Run python CELLECT_LDSC.py --help for options.
"""
import argparse
import gzip
import os
import re
import shlex
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

GROUPS = {"B/plasma cells": "B_Plasma", "endothelium": "Endothelium",
          "epithelium": "Epithelium", "mast": "Mast", "myeloid": "Myeloid",
          "stromal": "Stromal", "T/NK cell": "TNK"}
COLORS = dict(zip(GROUPS.values(), ["#807AB8", "#E89432", "#C73E3C",
                                   "#FFDA85", "#789FAE", "#0076B5", "#E8B7AC"]))
CONTROL = "All_Genes"


def parse():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--stage", choices=["all", "prepare", "ldscore", "regression", "plot"], default="all")
    p.add_argument("--h5ad", type=Path)
    p.add_argument("--esmu", type=Path, help="Existing CELLEX ESmu TSV, first column gene symbol")
    p.add_argument("--celltype", default="celltype.full")
    p.add_argument("--counts-layer", default="X", help="Raw count matrix: X or name of layer")
    p.add_argument("--gene-coordinates", type=Path, help="Gene coordinates TSV; default columns 6,2,3,4 (symbol,chr,start,end)")
    p.add_argument("--coord-columns", default="6,2,3,4", help="1-based symbol,chr,start,end column indices; header is allowed")
    p.add_argument("--gwas", type=Path, help="Original GRCh37 PLINK additive GWAS")
    p.add_argument("--sumstats", type=Path, help="Alternatively use pre-munged LDSC file")
    p.add_argument("--ldsc-dir", type=Path)
    p.add_argument("--ldsc-python")
    p.add_argument("--bfile-prefix", help="Chromosome-specific PLINK prefix, e.g. /ref/1000G.EUR.QC.")
    p.add_argument("--baseline-prefix", help="BaselineLD prefix, ending in period")
    p.add_argument("--weights-prefix")
    p.add_argument("--frq-prefix")
    p.add_argument("--hm3", type=Path, help="w_hm3.snplist with SNP A1 A2 header")
    p.add_argument("--window-kb", type=int, default=100)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--max-cells-per-type", type=int, default=0, help="0 = all cells")
    p.add_argument("--seed", type=int, default=123)
    return p.parse_args()


def require(x, message):
    if not x:
        raise ValueError(message)


def run(cmd, log):
    cmd = [str(x) for x in cmd]
    print(shlex.join(cmd), flush=True)
    with open(log, "w") as f:
        subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=True,
                       env={**os.environ, "MPLBACKEND": "Agg", "OMP_NUM_THREADS": "1",
                            "OPENBLAS_NUM_THREADS": "1"})


def ldsc(a, script, args, log):
    require(a.ldsc_python and a.ldsc_dir, "Supply --ldsc-python and --ldsc-dir")
    run([a.ldsc_python, a.ldsc_dir / script] + args, log)


def prepare(a):
    o = a.out
    if a.esmu:
        es = pd.read_csv(a.esmu, sep="\t", index_col=0)
    else:
        import scanpy as sc
        if "float" not in np.__dict__:
            np.float = float  # compatibility with older CELLEX
        import cellex
        ad = sc.read_h5ad(a.h5ad)
        require(ad.var_names.is_unique, "Gene symbols must be unique")
        labels = ad.obs[a.celltype].map(GROUPS)
        idx = np.flatnonzero(labels.notna())
        if a.max_cells_per_type:
            rng = np.random.default_rng(a.seed)
            idx = np.concatenate([rng.choice(np.flatnonzero(labels == ct),
                min(a.max_cells_per_type, int((labels == ct).sum())), replace=False)
                for ct in GROUPS.values()])
        ad = ad[idx].copy()
        labels = labels.iloc[idx]
        require(set(labels) == set(GROUPS.values()), "One or more cell types missing")
        x = ad.X if a.counts_layer == "X" else ad.layers[a.counts_layer]
        from scipy import sparse
        # CELLEX requires genes x cells as a pandas DataFrame; densification may need substantial RAM.
        v = x.data if sparse.issparse(x) else np.asarray(x)
        require(np.isfinite(v).all() and (v >= 0).all() and np.allclose(v, np.rint(v)),
                "Expected nonnegative integer raw counts")
        if sparse.issparse(x):
            x = x.toarray()
        data = pd.DataFrame(np.asarray(x, dtype=np.float32).T,
                            index=ad.var_names, columns=ad.obs_names)
        metadata = pd.DataFrame({"cell_type": labels.astype(str).to_numpy()}, index=ad.obs_names)
        metadata["cell_type"] = metadata["cell_type"].astype("category")
        model = cellex.ESObject(data=data, annotation=metadata, verbose=True)
        model.compute(verbose=True)
        es = model.results["esmu"]
        print(labels.value_counts())
    es = es.rename(columns=GROUPS)
    es.index = es.index.astype(str)
    require(es.index.is_unique and set(GROUPS.values()).issubset(es.columns), "Invalid ESmu table")
    es = es[list(GROUPS.values())].apply(pd.to_numeric, errors="raise").dropna()
    require(len(es)>0 and np.isfinite(es.to_numpy()).all() and ((es>=0)&(es<=1)).all().all(),
            "ESmu must be finite in [0,1]")
    es.to_csv(o / "ESmu.tsv", sep="\t")
    require(a.gene_coordinates, "Supply --gene-coordinates")
    g = pd.read_csv(a.gene_coordinates, sep=r"\s+", header=None, dtype=str)
    indices = [int(i)-1 for i in a.coord_columns.split(",")]
    require(len(indices)==4 and min(indices)>=0 and max(indices)<g.shape[1], "Check --coord-columns against coordinate file")
    g = g.iloc[:, indices].copy()
    g.columns = ["symbol", "chr", "start", "end"]
    g["chr"] = pd.to_numeric(g.chr.str.replace("^chr", "", regex=True), errors="coerce")
    g["start"] = pd.to_numeric(g.start, errors="coerce")
    g["end"] = pd.to_numeric(g.end, errors="coerce")
    g = g[g.chr.between(1,22) & g.start.notna() & g.end.notna() & (g.start >= 1) & (g.end >= g.start)]
    g = g.merge(es, left_on="symbol", right_index=True, how="inner")
    require(len(g)>0, "No matching gene symbols; check --coord-columns against coordinate file")
    print("Matched unique genes:", g.symbol.nunique())
    g.to_csv(o / "matched_genes.tsv", sep="\t", index=False)
    if a.sumstats:
        return
    require(a.gwas and a.hm3, "Supply --gwas and --hm3 or --sumstats")
    cols = ["ID", "A1", "OMITTED", "OBS_CT", "Z_STAT", "P", "TEST"]
    d = pd.read_csv(a.gwas, usecols=cols, low_memory=False)
    d = d[d.TEST.eq("ADD")].rename(columns={"ID":"SNP","OMITTED":"A2","OBS_CT":"N","Z_STAT":"Z"})
    for c in ["N","Z","P"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[d.SNP.astype(str).str.fullmatch(r"rs\d+") & d.A1.isin(list("ACGT")) &
          d.A2.isin(list("ACGT")) & d.A1.ne(d.A2) & d.P.gt(0) & d.P.le(1) &
          d.N.gt(0) & np.isfinite(d.Z) & np.isfinite(d.N)]
    d = d[~d.SNP.duplicated(keep=False)]
    d[["SNP","A1","A2","N","Z","P"]].to_csv(o/"GWAS_input.tsv.gz", sep="\t", index=False)
    ldsc(a, "munge_sumstats.py", ["--sumstats", o/"GWAS_input.tsv.gz",
         "--merge-alleles", a.hm3, "--signed-sumstats", "Z,0", "--N-col", "N",
         "--snp","SNP","--a1","A1","--a2","A2","--p","P","--out",o/"GWAS"],
         o/"munge.log")


def ldscore(a):
    o = a.out
    require(a.bfile_prefix and a.hm3, "Supply --bfile-prefix and --hm3")
    g = pd.read_csv(o/"matched_genes.tsv", sep="\t")
    hm = pd.read_csv(a.hm3, sep=r"\s+", usecols=["SNP"])
    hm.SNP.to_csv(o/"HapMap3_SNPs.txt", header=False, index=False)
    names = list(GROUPS.values()) + [CONTROL]
    for ct in names:
        (o/"LDscores"/ct).mkdir(parents=True, exist_ok=True)
    def chromosome(ch):
        pref = a.bfile_prefix + str(ch)
        b = pd.read_csv(pref+".bim", sep=r"\s+", header=None,
                        names=["CHR","SNP","CM","BP","A1","A2"])
        require(b.BP.is_monotonic_increasing and b.SNP.is_unique, "Unsorted/duplicate BIM: "+pref)
        bp = b.BP.to_numpy()
        anno = np.zeros((len(b),len(names)), dtype=np.float32)
        for row in g[g.chr.eq(ch)].itertuples(index=False):
            l = np.searchsorted(bp, max(1,int(row.start)-a.window_kb*1000), side="left")
            r = np.searchsorted(bp, int(row.end)+a.window_kb*1000, side="right")
            if r > l:
                vals = np.array([getattr(row, ct) for ct in names[:-1]] + [1.0])
                np.maximum(anno[l:r], vals, out=anno[l:r])
        for i, ct in enumerate(names):
            base = o/"LDscores"/ct/f"{ct}.{ch}"
            table = b[["CHR","BP","SNP","CM"]].copy()
            table[ct] = anno[:,i]
            table.to_csv(str(base)+".annot.gz", sep="\t", index=False, float_format="%.8g")
            ldsc(a,"ldsc.py",["--l2","--bfile",pref,"--ld-wind-cm","1",
                 "--annot",str(base)+".annot.gz","--print-snps",o/"HapMap3_SNPs.txt",
                 "--out",base],str(base)+".console.log")
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        list(pool.map(chromosome, range(1,23)))


def regression(a):
    o = a.out
    require(a.baseline_prefix and a.weights_prefix and a.frq_prefix,
            "Supply baseline, weights and frequency prefixes")
    sumstats = a.sumstats or o/"GWAS.sumstats.gz"
    require(Path(sumstats).is_file(), "Missing munged GWAS")
    (o/"Heritability").mkdir(exist_ok=True)
    ctl = o/"LDscores"/CONTROL/(CONTROL+".")
    for ct in GROUPS.values():
        target = o/"LDscores"/ct/(ct+".")
        prefix = o/"Heritability"/ct
        ldsc(a,"ldsc.py",["--h2",sumstats,"--ref-ld-chr",f"{target},{ctl},{a.baseline_prefix}",
             "--w-ld-chr",a.weights_prefix,"--frqfile-chr",a.frq_prefix,
             "--overlap-annot","--print-coefficients","--out",prefix],
             str(prefix)+".console.log")


def plot(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from math import erfc, sqrt
    rows = []
    for ct in GROUPS.values():
        d = pd.read_csv(a.out/"Heritability"/(ct+".results"),sep=r"\s+")
        row = d[d.Category.isin([ct+"L2_0","L2_0",ct+"L2"])]
        require(len(row)==1, "Cannot uniquely identify target annotation: "+ct)
        r = row.iloc[0]
        beta,se = float(r["Coefficient"]),float(r["Coefficient_std_error"])
        z = beta/se if se>0 else np.nan
        rows.append({"Celltype":ct,"Beta":beta,"SE":se,"Z":z,
                     "P_one_sided":0.5*erfc(z/sqrt(2)),
                     "Prop_h2":r["Prop._h2"],"Prop_h2_SE":r["Prop._h2_std_error"],
                     "Enrichment":r["Enrichment"],"Enrichment_SE":r["Enrichment_std_error"],
                     "Enrichment_P":r["Enrichment_p"]})
    d = pd.DataFrame(rows).sort_values("P_one_sided")
    p = d.P_one_sided.to_numpy()
    d["FDR"] = np.minimum(1,np.minimum.accumulate((p*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    d.to_csv(a.out/"CELLECT_LDSC_results.tsv",sep="\t",index=False)
    print(d.to_string(index=False))
    fig,axes = plt.subplots(1,4,figsize=(15,4.5),sharey=True)
    y = np.arange(len(d))
    for ax,val,err,title,xlabel,zero in zip(axes,
            [d.Z,d.Beta*1e9,d.Prop_h2*100,d.Enrichment],
            [None,d.SE*1e9*1.96,d.Prop_h2_SE*100*1.96,d.Enrichment_SE*1.96],
            ["Cell-type association","Regression coefficient","Heritability proportion","Heritability enrichment"],
            ["Z-score","Beta (×10⁻⁹)","Heritability proportion (%)","Enrichment"],[0,0,0,1]):
        ax.barh(y,val,color=[COLORS[c] for c in d.Celltype],height=.62,xerr=err,
                error_kw={"capsize":3,"elinewidth":1})
        ax.axvline(zero,color="black",linestyle="--",linewidth=0.8)
        ax.set_title(title,fontweight="bold",fontsize=11)
        ax.set_xlabel(xlabel)
        ax.spines[["top","right"]].set_visible(False)
    axes[0].set_yticks(y,d.Celltype)
    axes[0].invert_yaxis()
    fig.tight_layout()
    fig.savefig(a.out/"CELLECT_LDSC_summary.pdf",bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    a = parse()
    a.out.mkdir(parents=True, exist_ok=True)
    for stage,fn in [("prepare",prepare),("ldscore",ldscore),("regression",regression),("plot",plot)]:
        if a.stage in ("all",stage):
            print("=== "+stage+" ===",flush=True)
            fn(a)
