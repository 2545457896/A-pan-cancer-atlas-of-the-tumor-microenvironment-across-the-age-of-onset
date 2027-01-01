"""Sample-level cNMF and iterative meta-program identification. See README.md."""
from pathlib import Path
from collections import Counter
import argparse
import ast
import json
import re
import tempfile
import platform
from importlib.metadata import version, PackageNotFoundError

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

RANKS = list(range(4, 10))
MIN_OVERLAP = 10
MIN_OTHER = 6  # Excludes the founder.
POOL = 'final_robust_meta_programs_pool.csv'


def clean(ids):
    return ids.astype(str).str.strip().str.replace('[.-]', '_', regex=True)


def factorize(root, out):
    """Run one sample at a time in isolated temporary directories."""
    import scanpy as sc
    from cnmf import cNMF
    x = sc.read_mtx(str(root / 'epithelium_counts.mtx')).T
    x.X = x.X.tocsr()
    x.var_names = (root / 'genes.txt').read_text().splitlines()
    x.obs_names = (root / 'barcodes.txt').read_text().splitlines()
    meta = pd.read_csv(root / 'metadata.csv', dtype=str, keep_default_na=False)
    ids = meta.set_index('barcode', verify_integrity=True).orig_ident.reindex(x.obs_names)
    if not x.var_names.is_unique or not x.obs_names.is_unique or ids.isna().any() or ids.str.strip().eq('').any():
        raise ValueError('Check gene names, barcodes and sample identifiers.')
    key = clean(ids)
    if key.nunique() != ids.nunique():
        raise ValueError('Sample IDs collide after normalization.')
    folder = out / 'programs'
    folder.mkdir()
    sizes = key.value_counts().sort_index()
    sizes.rename('Cells').to_csv(out / 'sample_sizes.csv')
    for name in sizes.index[sizes >= 100]:
        if Path(name).name != name or '/' in name or chr(92) in name:
            raise ValueError('Invalid sample filename')
        print('cNMF:', name, flush=True)
        records = []
        with tempfile.TemporaryDirectory(dir=out.resolve()) as tmp:
            path = Path(tmp) / 'input.h5ad'
            x[key.to_numpy() == name].copy().write_h5ad(path)
            model = cNMF(output_dir=tmp, name=name)
            model.prepare(counts_fn=str(path), components=RANKS, n_iter=30,
                          seed=14, num_highvar_genes=3000)
            model.factorize(worker_i=0, total_workers=1)
            model.combine()
            for k in RANKS:
                model.consensus(k=k, density_threshold=0.10, show_clustering=False)
                files = list((Path(tmp) / name).glob(f'*.gene_spectra_score.k_{k}.dt_*.txt'))
                if len(files) != 1:
                    raise ValueError(f'Check spectra files for {name}, K={k}')
                scores = pd.read_csv(files[0], sep='\t', index_col=0)
                if len(scores) != k:
                    raise ValueError('Unexpected number of components')
                for i, row in scores.iterrows():
                    records.append(dict(Sample=name, K=k, Program_ID=f'{name}_K{k}_P{i}',
                                        Top_50_Genes=row.dropna().nlargest(50).index.tolist()))
        (folder / f'{name}_all_39_programs.json').write_text(json.dumps(records))
    return folder


def robust(folder, out):
    """Reproduce the three filters without building a dense raw-program matrix."""
    rows = []
    for path in sorted(folder.glob('*_all_39_programs.json')):
        rows.extend(json.loads(path.read_text()))
    if not rows:
        raise ValueError('No program JSON files found')
    raw = pd.DataFrame(rows)
    raw['K'] = raw.K.astype(int)
    if not raw.Program_ID.is_unique or any(len(set(g)) != 50 or len(g)!=50 for g in raw.Top_50_Genes):
        raise ValueError('Check program IDs and gene lists')
    genes = [set(g) for g in raw.Top_50_Genes]
    keep = []
    for _, block in raw.groupby('Sample'):
        ranks = block.K.to_dict()
        for i in block.index:
            if any(ranks[i]!=ranks[j] and len(genes[i] & genes[j])>=10 for j in block.index):
                keep.append(i)
    if not keep:
        raise ValueError('No within-sample matches')
    d = raw.loc[keep].reset_index(drop=True)
    symbols = {v:i for i,v in enumerate(sorted(set.union(*(genes[i] for i in keep))))}
    mat = csr_matrix((np.ones(50*len(d), dtype=np.int32),
                      (np.repeat(np.arange(len(d)),50),
                       [symbols[g] for i in keep for g in genes[i]])))
    ids = d.Sample.to_numpy()
    maxima = []
    for start in range(0,len(d),128):
        sl = slice(start,start+128)
        counts = (mat[sl] @ mat.T).toarray()
        counts[ids[sl,None] == ids[None,:]] = 0
        maxima.extend(counts.max(axis=1))
    d['max_inter_overlap'] = maxima
    recurrent = d[d.max_inter_overlap >= 10]
    chosen = []
    for _, block in recurrent.groupby('Sample'):
        seen = []
        for i in block.sort_values('max_inter_overlap',ascending=False,kind='quicksort').index:
            current = genes[keep[i]]
            if all(len(current & other)<10 for other in seen):
                chosen.append(i)
                seen.append(current)
    print('Raw, stable, recurrent, nonredundant:',len(raw),len(d),len(recurrent),len(chosen))
    if not chosen:
        raise ValueError('No recurrent programs')
    d.loc[chosen].to_csv(out / POOL,index=False)
    return out / POOL


def cluster(pool, book, out):
    """Cluster independently of the reference workbook."""

    d = pd.read_csv(pool, dtype=str, keep_default_na=False)
    assert d.Program_ID.is_unique and d.Sample.ne('').all()
    genes = [ast.literal_eval(x) for x in d.Top_50_Genes]
    assert all(len(s)==len(set(s))==50 for s in genes)
    # Sorted integer IDs make ties reproducible by gene symbol.
    names = sorted(set().union(*genes))
    idx = {g:i for i,g in enumerate(names)}
    A = np.array([[idx[g] for g in s] for s in genes])
    n = len(d)
    X = csr_matrix((np.ones(A.size,dtype=np.int32),
                    (np.repeat(np.arange(n),50),A.ravel())),shape=(n,len(names)))
    M = (X @ X.T).toarray()
    np.fill_diagonal(M,0)
    neighbors = M >= MIN_OVERLAP
    alive = np.ones(n,bool)
    label = np.zeros(n,int)
    clusters = []
    while alive.any():
        degree = neighbors[:,alive].sum(axis=1)*alive
        f = int(degree.argmax())  # ties: original CSV order
        if degree[f] < MIN_OTHER:
            break
        members = [f]
        alive[f] = False
        freq = Counter(A[f])
        sim = M[f]
        while alive.any():
            j = int((sim*alive).argmax())
            if sim[j] < MIN_OVERLAP:
                break
            members.append(j)
            alive[j] = False
            freq.update(A[j])
            top = sorted(freq,key=lambda x:(-freq[x],x))[:50]
            mask = np.zeros(len(names),np.int32)
            mask[top] = 1
            sim = mask[A].sum(axis=1)
        k = len(clusters)+1
        label[members] = k
        clusters.append(dict(Cluster=k,Founder=d.Program_ID.iloc[f],
                             Support=int(degree[f]),Programs=len(members),
                             Samples=d.Sample.iloc[members].nunique(),
                             Genes=[names[i] for i in top]))
    if not clusters:
        raise ValueError('No eligible founder')
    assert sum(c['Programs'] for c in clusters)==int((label>0).sum())
    pd.DataFrame(clusters).to_csv(out / 'candidates.csv', index=False)
    d['Cluster'] = label
    d[['Program_ID','Sample','K','Cluster']].to_csv(out / 'cluster_members.csv', index=False)
    if book is None:
        return None
    # Excel is used only after clustering, for exact set matching and annotation.
    refs = {}
    for sheet,keep in [('Cancer MPs',True),('Residual MPs',False)]:
        frame = pd.read_excel(book,sheet_name=sheet,nrows=50)
        for col in frame:
            mp = re.match(r'MP\d+',col).group()
            gs = set(frame[col].dropna().str.strip())
            assert len(gs)==50 and mp not in refs
            refs[mp]=(gs,keep,col.strip())
    for c in clusters:
        overlap = {mp:len(set(c['Genes']) & v[0]) for mp,v in refs.items()}
        best = max(overlap,key=overlap.get)
        exact = overlap[best]==50 and list(overlap.values()).count(50)==1
        c.update(Best=best,Overlap=overlap[best],MP=best if exact else None,
                 Retained=refs[best][1] if exact else None,
                 Name=refs[best][2] if exact else None)
    audit=pd.DataFrame(clusters)
    audit.to_csv(out / 'MP_audit.csv',index=False)
    print(audit[['Cluster','Best','Overlap','Programs','Samples','Retained']].to_string(index=False))
    if set(audit.MP)!=set(refs) or not audit.MP.is_unique:
        raise ValueError('Exact one-to-one validation failed. Check MP_audit.csv before using assignments.')
    d['Cluster']=label
    m=d[['Program_ID','Sample','K','Cluster']].merge(audit[['Cluster','MP','Retained']],on='Cluster',how='left',validate='many_to_one')
    m.to_csv(out / 'Program_to_MP.csv',index=False)
    s=m.loc[m.Retained.eq(True),['MP','Sample']].drop_duplicates().copy()
    s['UCEC']=s.Sample.isin(['GSM'+str(i) for i in range(5276933,5276939)])
    s.to_csv(out / 'MP19_samples.csv',index=False)
    print('Assigned:',sum(label>0),'Unassigned:',sum(label==0),'Retained programs:',m.Retained.eq(True).sum())
    return s


def composition(samples, path, out):
    import openpyxl
    from matplotlib import pyplot as plt
    from matplotlib.ticker import PercentFormatter
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sheet = wb.active
    sheet.reset_dimensions()
    rows = iter(sheet.values)
    columns = next(rows)
    meta = pd.DataFrame(rows,columns=columns)[['orig.ident','cancertype_new']].drop_duplicates()
    wb.close()
    meta['Sample'] = clean(meta['orig.ident'])
    meta.loc[meta.Sample.isin(samples.loc[samples.UCEC,'Sample']),'cancertype_new']='UCEC'
    data = samples.merge(meta,how='left',validate='many_to_one')
    bad = data.cancertype_new.fillna('').str.strip().eq('')
    if bad.any():
        raise ValueError('Missing cancer annotation: '+str(data.loc[bad,'Sample'].unique()))
    counts = pd.crosstab(data.MP,data.cancertype_new)
    counts = counts.reindex(index=sorted(counts.index,key=lambda x:int(x[2:])),
                            columns=sorted(meta.cancertype_new.dropna().unique()),fill_value=0)
    fractions = counts.div(counts.sum(axis=1),axis=0)
    assert counts.values.sum()==len(samples) and np.allclose(fractions.sum(axis=1),1)
    with pd.ExcelWriter(out / 'MP_composition.xlsx',engine='openpyxl') as writer:
        for title,frame in [('Proportions',fractions),('Counts',counts),('Samples',data)]:
            frame.to_excel(writer,sheet_name=title,index=title!='Samples')
            ws=writer.sheets[title]
            ws.freeze_panes='B2'
            ws.auto_filter.ref=ws.dimensions
            for col in ws.columns:
                ws.column_dimensions[col[0].column_letter].width=max(13,len(str(col[0].value))+3,42 if title=='Samples' and col[0].value in ('orig.ident','Sample') else 0)
                if title=='Proportions' and col[0].column>1:
                    for cell in col[1:]:
                        cell.number_format='0.00%'
    palette = dict(zip('BLCA BRCA CESC CRC ESCA GBM HCC HNSCC MESO NSCLC PAAD PRAD RCC SKCM STAD TGCT THCA UCEC'.split(),
                       'C53E3E E77778 A62C2B 8073AC 006D9C 9275C2 EBC4AC D96691 A6A6A6 707D86 578FA0 CCCCCC EBC655 729DAB 4085AB E79D36 F1A65B 48A58A'.split()))
    plt.rcParams['pdf.fonttype']=42
    fig,ax=plt.subplots(figsize=(7.4,3.8))
    bottom=np.zeros(len(counts))
    for i,cancer in enumerate(reversed(fractions.columns)):
        color='#'+palette[cancer] if cancer in palette else plt.cm.tab20(i%20)
        ax.bar(counts.index,fractions[cancer],bottom=bottom,color=color,edgecolor='black',linewidth=.5,label=cancer)
        bottom+=fractions[cancer].to_numpy()
    ax.set(ylim=(0,1),yticks=np.arange(0,1.01,.25))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_ylabel('Proportion of samples',weight='bold')
    ax.set_title('Cancer type composition of meta-programs',weight='bold',fontsize=11)
    ax.tick_params(axis='x',rotation=60,labelsize=8)
    handles,labels=ax.get_legend_handles_labels()
    ax.legend(handles[::-1],labels[::-1],loc='center left',bbox_to_anchor=(1,0.5),fontsize=8,frameon=False,labelspacing=.2)
    fig.tight_layout()
    fig.savefig(out / 'MP_composition.pdf')
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--start',choices=['counts','json','pool'],default='pool')
    parser.add_argument('--input',type=Path,default=Path('.'))
    parser.add_argument('--out',type=Path,default=Path('MP_results'))
    parser.add_argument('--reference',type=Path,help='Workbook with Cancer MPs and Residual MPs')
    parser.add_argument('--samples',type=Path,help='Sample annotation workbook')
    args=parser.parse_args()
    if args.samples and not args.reference:
        parser.error('--samples requires --reference')
    out=args.out
    out.mkdir(parents=True,exist_ok=False)
    versions={'python':platform.python_version()}
    for module in ['cnmf','scanpy','numpy','pandas','scipy','openpyxl','matplotlib']:
        try:
            versions[module]=version(module)
        except PackageNotFoundError:
            pass
    (out/'versions.json').write_text(json.dumps(versions,indent=2))
    source=args.input
    if args.start=='counts':
        source=factorize(source,out)
    pool=source / POOL if args.start=='pool' else robust(source,out)
    samples=cluster(pool,args.reference,out)
    if args.samples:
        composition(samples,args.samples,out)


if __name__=='__main__':
    main()
