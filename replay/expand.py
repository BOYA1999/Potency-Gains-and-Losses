"""Evaluate expanded menus of measured F positions and missing chloride outcomes."""
from check import KEY,R,EPS,cap,choose,components,decision,decision_summary,csv,save,stats
import numpy as np
import pandas as pd
import json

def build():
    ref=csv(R/'reference.csv')
    ref[KEY]=ref[KEY].astype(str)
    identity=['doc','target','endpoint','assay']
    a=csv(R/'chembl_assays.csv')
    a=a[a.cohort.eq('test')][['set_id','measurement']].rename(columns={'measurement':'assay'})
    ch=ref[ref.panel.eq('ChEMBL_later')].merge(a,on='set_id',validate='1:1')
    assert len(ch)==467
    pat=csv(R/'patent_assays.csv')
    extra=['assay','organism','accession','sequence']
    pa=ref[ref.panel.eq('Patents_human')].merge(pat[['set_id']+extra],on='set_id',validate='1:1')
    assert len(pa)==234
    reg=csv(R/'chembl_registry.csv',dtype={'activity_ids':str})
    reg[identity]=reg[identity].astype(str)
    ch[identity]=ch[identity].astype(str)
    reg=reg.merge(ch[identity].drop_duplicates(),on=identity,validate='m:1')
    reg['source_id']=reg.activity_ids
    reg['H_parent']=reg.context.map(cap)
    pk=identity+extra[1:]
    df=csv(R/'patent_registry.csv',dtype={'rsid':str,'value':str},keep_default_na=False)
    df=df.merge(pa[pk].drop_duplicates(),on=pk,validate='m:1')
    df['pa']=9-np.log10(df.value.astype(float))
    pp=[]
    for key,g in df.groupby(pk+['parent'],sort=False):
        if g.pa.max()-g.pa.min()>.30: continue
        for ctx,atom in json.loads(g.edits.iloc[0]):
            if atom not in ('F','Cl'): continue
            pp.append(dict(zip(pk,key[:-1]),H_parent=cap(ctx),context=ctx,atom=atom,pactivity=g.pa.median(),source_id='|'.join(g.rsid)))
    both=[]
    for data,refx,fields in [(reg,ch,identity),(pd.DataFrame(pp),pa,pk)]:
        idx=fields+['H_parent']
        matched=refx[['panel','block']+idx].drop_duplicates()
        assert matched.block.is_unique
        full=data.merge(matched,on=idx,validate='m:1')
        full=full.pivot(index=KEY+['context'],columns='atom',values=['pactivity','source_id'])
        full.columns=[k if which=='pactivity' else k+'_ids' for which,k in full.columns]
        full=full.reset_index()
        for col in ['F','Cl']: full[col]=pd.to_numeric(full[col])
        test=refx.merge(full,on=KEY+['context'],suffixes=('','_found'),validate='1:1')
        assert len(test)==len(refx)
        for k in ['F','Cl']: assert np.allclose(test[k],test[k+'_found'],rtol=0,atol=1e-7)
        full=full.merge(refx[KEY+['context']].assign(in_paired_set=True),on=KEY+['context'],how='left',validate='1:1')
        full['in_paired_set']=full.in_paired_set.eq(True)
        both.append(full)
    return pd.concat(both,ignore_index=True)
def limits(f,cut):
    """Fixed observed F menus. No assumption on the Cl binary outcome where missing.
    For y in {0,1}, difference = sum_i (chosen_i-1/n) y_i. Vary unknowns to
    attain the two endpoints separately. No sampling model for missingness.
    """
    q=f[f.F.notna()].copy()
    q['best']=q.groupby(KEY).F.transform('max')
    q['leader']=(q.F-q.best).abs()<=EPS
    assert q.groupby(KEY).leader.sum().eq(1).all()
    q['n']=q.groupby(KEY).F.transform('size')
    q['missing']=q.Cl.isna()
    q['hidden_leader']=q.leader & q.missing
    q['weight']=q.leader.astype(float)-1/q.n
    effect=q.Cl-q[['H','best']].max(axis=1)
    for name,event,sign in [('gain',effect>=cut-EPS,1),('protection',effect<=-cut+EPS,-1)]:
        w=q.weight*sign
        q[name+'_lower']=np.where(q.missing,w.clip(upper=0),w*event)
        q[name+'_upper']=np.where(q.missing,w.clip(lower=0),w*event)
        q[name+'_observed']=q.leader & ~q.missing & event
    d=q.groupby(KEY,as_index=False)[['missing','hidden_leader','gain_lower','gain_upper','protection_lower','protection_upper','gain_observed','protection_observed']].sum()
    if cut==.30: save(d,'bounds_by_series')
    out=[]
    for p,g in d.groupby('panel'):
        b=g[g.missing.eq(0)]
        assert np.allclose(b.gain_upper,b.gain_lower) and np.allclose(b.protection_upper,b.protection_lower)
        row=dict(panel=p,cut=cut,series=len(g),missing_series=int(g.missing.gt(0).sum()),unobserved_Cl=int(g.missing.sum()),
                 unknown_leader=int(g.hidden_leader.sum()),observed_gains=int(g.gain_observed.sum()),observed_losses=int(g.protection_observed.sum()))
        row.update(stats(g,['gain_lower','gain_upper','protection_lower','protection_upper']))
        out.append(row)
    return pd.DataFrame(out)
def analyze():
    full=build()
    v=choose(components())
    keys=v[v.panel.isin(full.panel)].copy()
    f=full.merge(keys[KEY+['selected','H','best_F']].drop_duplicates(),on=KEY,validate='m:1')
    save(f,'expanded_sites')
    save(pd.concat([limits(f,c) for c in [.30,.50,1.0]],ignore_index=True),'bounds_summary')
    q=f.groupby(KEY,as_index=False).agg(full_best_F=('F','max'),nF=('F','count'),nCl=('Cl','count'),full_best_Cl=('Cl','max'))
    f=f.merge(q,on=KEY,validate='m:1')
    top=f[(f.F-f.full_best_F).abs()<=EPS].copy()
    top['leader_missing']=top.Cl.isna()
    q=q.merge(top.groupby(KEY,as_index=False).agg(missing=('leader_missing','max'),tied_n=('F','count')),on=KEY,validate='1:1')
    x=keys.merge(q,on=KEY,validate='m:1')
    x['full_start']=x[['full_best_F','H']].max(axis=1)
    x['raised']=x.full_start>x[['best_F','H']].max(axis=1)+EPS
    x['extra_F']=x.nF>x.options
    x['extra_Cl']=x.nCl>x.options
    x['same_unique_leader']=(x.full_best_F-x.best_F<=EPS)&x.tied_n.eq(1)
    x['full_opportunity']=x.full_best_Cl>=x.full_start+.30-EPS
    save(x[x.sel],'expanded_by_series')
    rows=[]
    for p,h in x.groupby('panel'):
        b=h[h.sel]
        for name,g in [('paired_choice_full_benchmark',h),('same_unique_leader',h[h.same_unique_leader])]:
            t=decision(g,g.full_start,.30)
            rows.append(dict(panel=p,question=name,original_N=len(b),more_F=int(b.extra_F.sum()),more_Cl=int(b.extra_Cl.sum()),
                             raised_start=int(b.raised.sum()),higher_F=int((b.full_best_F>b.best_F+EPS).sum()),
                             top_tie=int(b.tied_n.gt(1).sum()),missing_Cl_at_unique_top=int((b.missing & b.tied_n.eq(1)).sum()),
                             **decision_summary(t)))
    save(pd.DataFrame(rows),'expanded_summary')
if __name__=='__main__':
    analyze()
