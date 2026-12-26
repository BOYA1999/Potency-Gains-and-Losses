"""Optional rebuild of compact inputs from the filtered project archives.
Independent of run.py. Requires source registries and PyArrow.
"""
from pathlib import Path
from zipfile import ZipFile
import argparse
import hashlib
import json
import pandas as pd
from functools import lru_cache
from rdkit import Chem

def read(path, **opts):
    return pd.read_csv(path, low_memory=False, float_precision="round_trip", **opts)

@lru_cache(None)
def cap(ctx):
    return Chem.MolToSmiles(Chem.MolFromSmiles(ctx.replace("*", "[H]")))

def source_screen(data,registry,ref,m,fc):
    # Regroup only after removing repeated edit representations of one activity.
    with ZipFile(data/'source/Supporting_Data_R8.zip') as z:
        docs=read(z.open('baseline/results/cross_target_sources.csv'))
    assert docs.doc_id.is_unique
    ids=set(ref.loc[ref.panel=='ChEMBL_later','set_id'])|set(fc.set_id)
    keys=['doc_id','assay_id','target_chembl_id','endpoint']
    selected=m.loc[m.set_id.isin(ids), keys].drop_duplicates()
    fields=keys+['activity_ids','pactivity']
    reg=pd.read_parquet(registry,columns=fields,filters=[('assay_id','in',selected.assay_id.unique().tolist())])
    reg=reg.merge(selected,on=keys,validate='m:1').drop_duplicates()
    assert not reg.duplicated(keys+['activity_ids']).any()
    assert not reg.activity_ids.isna().any()
    counts=reg.groupby(keys,as_index=False).agg(n_activity=('pactivity','size'),n_values=('pactivity','nunique'),
            mode_count=('pactivity',lambda x:x.value_counts().max()))
    result=counts.merge(docs,on='doc_id',validate='m:1')
    assert len(result)==len(selected)
    return result

def build(data,registry,patents,normalization,out):
    out.mkdir(exist_ok=True,parents=True)
    src = data/'03_data_interaction/R9'
    nested = data/'source/Supporting_Data_R8.zip'
    files=[]
    def keep(name,d,source):
        path=out/(name+'.csv')
        d.to_csv(path,index=False,lineterminator='\n')
        files.append(dict(file=path.name,rows=len(d),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),origin=source))
    def arc(name):
        with ZipFile(nested) as z:
            return read(z.open(name))

    ref=read(src/'reference.csv')
    keep('reference',ref,'R9/reference.csv')
    other=read(src/'transfer/transfer_sites.csv').query("panel=='Mammal_B'")
    rodent=read(src/'sites.csv').query("panel=='Rodent_B' and block!=84")
    keep('mammal',other[['panel','doc','block','H_parent','target','endpoint','context','H','F','Cl','assay','H_ids','F_ids','Cl_ids']],'R9/transfer/transfer_sites.csv')
    keep('rodent',rodent[['panel','doc','block','H_parent','target','endpoint','context','H','F','Cl','assay','H_activities','F_activities','Cl_activities']],'R9/sites.csv')
    keep('score_contrasts',read(data/'model10/score_contrasts.csv'),'model10/score_contrasts.csv')

    m=arc('baseline/results/measured_sets.csv')
    past=m.loc[m.publication_year.le(2020)].drop_duplicates('set_id')
    keep('historical',past[['set_id','target_chembl_id','scaffold']],'R8 archive / baseline/results/measured_sets.csv')
    ch=ref.query("panel!='Patents_R8'")
    pat=ref.query("panel=='Patents_R8'")
    fc=m[m.heldout & m.atom.isin(['F','Cl'])]
    fc=fc[fc.set_id.duplicated(False)]
    keep('source_screen',source_screen(data,registry,ref,m,fc),'R8 archive / baseline/results/cross_target_sources.csv and registry.parquet')
    subsets=(m.set_id.isin(ch.set_id) & m.atom.isin(['F','Cl','C'])) | m.index.isin(fc.index)
    keep('chembl_sets',m.loc[subsets,['set_id','target_chembl_id','doc_id','assay_id','context','endpoint','atom','pactivity','heldout','scaffold','activity_ids']],'R8 archive / baseline/results/measured_sets.csv')
    h=arc('baseline/paper/review/checks/hydrogen_matches.csv')
    keep('hydrogen',h.loc[h.set_id.isin(fc.set_id),['set_id','H_activity_ids']],'R8 archive / baseline/paper/review/checks/hydrogen_matches.csv')
    pm=arc('R8/tables/measurements.csv')
    keep('patent_sets',pm.loc[pm.set_id.isin(pat.set_id) & pm.atom.isin(['F','Cl','C','H']),['set_id','atom','pactivity','rsids','entry']],'R8 archive / R8/tables/measurements.csv')

    # Include matched historical H identifiers to support the provenance of the baseline.
    tr=arc('baseline/R7/tables/site_triads.csv')
    tr=tr[tr.cohort.isin(['historical','test']) & tr.set_id.isin(ch.set_id)]
    keep('chembl_assays',tr[['set_id','cohort','measurement','H_activity_ids']],'R8 archive / baseline/R7/tables/site_triads.csv')
    ts=arc('R8/tables/patent_pos_resolution_triads.csv')
    extra=['assay','organism','accession','sequence']
    ts=ts.loc[ts.set_id.isin(pat.set_id),['set_id']+extra]
    keep('patent_assays',ts,'R8 archive / R8/tables/patent_pos_resolution_triads.csv')

    wide=pd.read_parquet(registry,columns=['target_chembl_id','publication_year'])
    keep('wide_targets',wide.loc[wide.publication_year.le(2020),['target_chembl_id']].drop_duplicates(),'registry.parquet')
    keys=['doc','target','endpoint','assay']
    ch=ch[ch.panel.eq('ChEMBL_later')].merge(tr[['set_id','measurement']],on='set_id',validate='1:1').rename(columns={'measurement':'assay'})
    reg=pd.read_parquet(registry,columns=['doc_id','assay_id','target_chembl_id','endpoint','atom','context','pactivity','activity_ids'],filters=[('atom','in',['F','Cl']),('assay_id','in',list(ch.assay.astype(int).unique()))])
    reg=reg.rename(columns={'doc_id':'doc','assay_id':'assay','target_chembl_id':'target'})
    ch[keys]=ch[keys].astype(str)
    reg[keys]=reg[keys].astype(str)
    reg=reg.merge(ch[keys].drop_duplicates(),on=keys,validate='m:1')
    reg['H_parent']=reg.context.map(cap)
    reg=reg.merge(ch[keys+['H_parent']].drop_duplicates(),on=keys+['H_parent'],validate='m:1')
    keep('chembl_registry',reg.drop(columns='H_parent'),'registry.parquet')

    pk=keys+extra[1:]
    pa=pat.merge(ts,on='set_id',validate='1:1')
    df=pd.read_parquet(patents)
    df=df.merge(pa[pk].drop_duplicates(),on=pk,validate='m:1')
    norm=read(normalization,sep='\t',keep_default_na=False)
    df=df.merge(norm,on='smiles',validate='m:1').query('quality==1').copy()
    # Retain every usable replicate with an F or Cl edit on a study parent.
    parents=set(pa.H_parent)
    edits=df.edits.drop_duplicates().tolist()
    allowed={e for e in edits if any(a in ('F','Cl') and cap(c) in parents for c,a in json.loads(e))}
    df=df.loc[df.edits.isin(allowed)]
    keep('patent_registry',df[pk+['parent','edits','value','rsid','entry']],'patents.parquet and normalization.tsv')
    pd.DataFrame(files).to_csv(out/'inputs_manifest.csv',index=False,lineterminator='\n')
    print('Wrote',len(files),'source extracts.')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for flag in ['data','registry','patents','normalization','out']:
        ap.add_argument('--'+flag,type=Path,required=True)
    build(**vars(ap.parse_args()))
