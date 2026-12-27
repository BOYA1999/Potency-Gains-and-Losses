"""Exploratory decision, ranking and methyl analyses from extracted measurements."""
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
R=ROOT/'inputs'
EPS, SEED, DRAWS = 1e-9, 636910, 5000
KEY = ['panel','doc','block']
def csv(p, **kw):
    return pd.read_csv(p,low_memory=False,float_precision='round_trip',**kw)
def save(x,name):
    x.to_csv(OUT/(name+'.csv'),lineterminator='\r\n',index=False,float_format='%.12g',encoding='utf-8-sig')
def components():
    frames = [csv(R/name) for name in ['reference.csv','mammal.csv','rodent.csv']]
    s = pd.concat([g[KEY+['H_parent','target','endpoint','context','H','F','Cl']] for g in frames],ignore_index=True)
    s[KEY] = s[KEY].astype(str)
    assert not s.duplicated(KEY+['context']).any()
    return s
def stats(g,columns):
    """Paired whole-document resampling, each series carries equal weight."""
    assert not g.duplicated(KEY).any() and not g[columns].isna().any().any()
    t = g[columns].astype(float).assign(count=1).groupby(g.doc.astype(str),sort=True).sum().to_numpy()
    n = len(t)
    r = dict(series=len(g),docs=n)
    if 'pairs' in g: r['pairs']=int(g.pairs.sum())
    if 'target' in g: r['targets']=g.target.nunique()
    for col,value in g[columns].mean().items(): r[col]=value
    if n>=3:
        rng=np.random.default_rng(SEED)
        v=[]
        for i in range(0,DRAWS,200):
            draw=t[rng.integers(n,size=(min(200,DRAWS-i),n))].sum(axis=1)
            v.append(draw[:,:-1]/draw[:,[-1]])
        for col,ci in zip(columns,np.quantile(np.concatenate(v),[.025,.975],axis=0).T):
            r[col+'_lo'],r[col+'_hi']=ci
    return r
def pairs(s):
    q=s.merge(s,on=KEY,suffixes=('','_other'))
    q=q[(q.F-q.F_other)>=.30-EPS].copy()
    q['dCl']=q.Cl-q.Cl_other
    q['score']=np.select([q.dCl>EPS,q.dCl< -EPS],[1.,0.],default=.5)
    q['pairs']=1
    return q
def collapse(q,cols):
    return q.groupby(KEY,as_index=False).agg({**{c:'mean' for c in cols},'pairs':'sum','target':'first'})
@lru_cache(None)
def cap(c):
    assert c.count('*')==1
    return Chem.MolToSmiles(Chem.MolFromSmiles(c.replace('*','[H]')))
@lru_cache(None)
def flat(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s),isomericSmiles=False)
@lru_cache(None)
def core(s):
    return MurckoScaffoldSmiles(smiles=flat(s),includeChirality=False)
@lru_cache(None)
def crowd(c):
    mol=Chem.MolFromSmiles(c)
    site=next(a for a in mol.GetAtoms() if a.GetAtomicNum()==0).GetNeighbors()[0]
    return sum(a.IsInRing() and a.GetDegree()>=3 for a in site.GetNeighbors() if a.GetAtomicNum()!=0)
def choose(s):
    rows=[]
    for ids,g in s.groupby(KEY,sort=False):
        if g.H.isna().any(): continue
        assert g.H.nunique()==1 and len(g)>=2
        f=g.F.to_numpy()
        order=np.argsort(-f)
        i=order[0]
        gap=f[i]-f[order[1]]
        if gap<=EPS: continue
        wins=(g.Cl.to_numpy()>=max(f[i],g.H.iloc[0])+.30-EPS).astype(float)
        # Preserve numerical precision of the original 12-significant-digit decision table.
        rows.append(dict(zip(KEY,ids),selected=g.context.iloc[i],best_F=float('%.12g'%f[i]),
                         options=len(g),chosen=wins[i],uniform=float('%.12g'%wins.mean()),margin=float('%.12g'%gap)))
    a=pd.DataFrame(rows)
    assert not a.duplicated(KEY).any()
    v=s.merge(a[KEY+['selected','best_F','options','chosen','uniform','margin']],on=KEY,validate='m:1')
    assert v.groupby(KEY).size().eq(v.groupby(KEY).options.first()).all()
    v['sel']=v.context.eq(v.selected)
    assert v.sel.sum()==len(a) and v.groupby(KEY).sel.sum().eq(1).all()
    assert np.allclose(v.loc[v.sel,'F'],v.loc[v.sel,'best_F'])
    assert np.allclose(v.groupby(KEY).F.max(),v.groupby(KEY).best_F.first())
    return v
def decision(v,base,cut):
    g=v.copy()
    g['g']=g.Cl-base
    g['loss']=(g.g<=-cut+EPS).astype(float)
    g['gain']=(g.g>=cut-EPS).astype(float)
    g['shortfall']=(-g.g).clip(lower=0)
    g['surplus']=g.g.clip(lower=0)
    cols=['loss','gain','g','shortfall','surplus']
    d=g[g.sel].set_index(KEY)[cols+['target','chosen','uniform','margin']].join(g.groupby(KEY)[cols].mean().add_prefix('random_')).reset_index()
    d['risk_reduction']=d.random_loss-d.loss
    d['success_increase']=d.gain-d.random_gain
    d['mean_advantage']=d.g-d.random_g
    d['avoided_shortfall']=d.random_shortfall-d.shortfall
    d['added_surplus']=d.surplus-d.random_surplus
    d['risk_minus_success']=d.risk_reduction-d.success_increase
    assert np.allclose(d.mean_advantage,d.avoided_shortfall+d.added_surplus)
    return d
def decision_summary(d):
    cols=['risk_reduction','success_increase','mean_advantage','avoided_shortfall','added_surplus','risk_minus_success']
    mix=(d.random_loss>0)&(d.random_loss<1)
    return dict(**stats(d,cols),losses=int(d.loss.sum()),expected_loss=d.random_loss.sum(),
                gains=int(d.gain.sum()),expected_gain=d.random_gain.sum(),
                mixed_loss=int(mix.sum()),avoided_in_mixed=int((mix & d.loss.eq(0)).sum()),
                all_lose=int(d.random_loss.eq(1).sum()))
def downside(v):
    rows=[]
    for base,x in [('best_H_F',v[['H','best_F']].max(axis=1)),('H_only',v.H)]:
        for cut in [.3,.5,1.]:
            d=decision(v,x,cut)
            if base=='best_H_F' and cut==.3:
                assert np.allclose(d.chosen,d.gain) and np.allclose(d.uniform,d.random_gain)
                save(d,'decision_by_series')
            for name,g in d.groupby('panel'):
                rows.append(dict(panel=name,benchmark=base,cut=cut,**decision_summary(g)))
    save(pd.DataFrame(rows),'decision_summary')
def chemistry(raw):
    ref=csv(R/'reference.csv')
    pm=csv(R/'patent_sets.csv')
    rows=[]
    for panel,g in ref.groupby('panel'):
        x=pm if panel=='Patents_human' else raw
        wide=x[x.atom.isin(['F','Cl','C'])].pivot(index='set_id',columns='atom',values='pactivity')
        idx=wide.loc[g.set_id]
        for a in ['F','Cl']: assert np.allclose(g[a],idx[a],rtol=0,atol=1e-7)
        g=g.copy()
        g['Me']=idx.C.to_numpy()
        rows.append(g)
    ref=pd.concat(rows,ignore_index=True)
    ref[KEY]=ref[KEY].astype(str)
    q=pairs(ref.dropna(subset=['Me']))
    q['dMe']=q.Me-q.Me_other
    q['scoreMe']=np.select([q.dMe>EPS,q.dMe< -EPS],[1.,0.],default=.5)
    q['diff']=q.score-q.scoreMe
    q['Me_predicts_Cl']=np.where(q.dMe>0,q.score,1-q.score)
    q['scan_diff']=q.score-q.Me_predicts_Cl
    save(q[KEY+['set_id','set_id_other','F','F_other','Cl','Cl_other','Me','Me_other','score','scoreMe']],'methyl_pairs')
    result=[]
    for tag,part,cols in [('F_to_Cl_vs_F_to_Me',q,['score','scoreMe','diff']),
                           ('F_vs_Me_to_Cl_both_gaps',q[q.dMe.abs()>=.30-EPS],['score','Me_predicts_Cl','scan_diff'])]:
        for p,g in collapse(part,cols).groupby('panel'):
            result.append(dict(panel=p,question=tag,**stats(g,cols)))
    save(pd.DataFrame(result),'methyl_summary')
def robustness(s):
    ref=s[s.panel=='ChEMBL_early']
    old_t=set(ref.target)
    old_core=set(ref.H_parent.map(core))
    q=pairs(s)
    d=collapse(q,['score','dCl']).merge(s.drop_duplicates(KEY)[KEY+['H_parent']],on=KEY,validate='1:1')
    past=csv(R/'historical.csv')
    assert past.set_id.nunique()==28901
    d['new_target']=~d.target.isin(set(past.target_chembl_id))
    d['new_core']=~d.H_parent.map(core).isin(set(past.scaffold))
    d['both_new_vs_complete']=~d.target.isin(old_t)&~d.H_parent.map(core).isin(old_core)
    not_ch=~d.panel.str.startswith('ChEMBL')
    for col in ['new_target','new_core','both_new_vs_complete']:
        d[col]=d[col].astype('boolean').mask(not_ch)
    first=q.context.map(crowd)
    second=q.context_other.map(crowd)
    local=np.select([first<second,first>second],[q.score,1-q.score],default=.5)
    q['over_topology']=q.score-local
    q['strict_win']=(q.dCl>EPS).astype(float)
    check=q.groupby(KEY,as_index=False).agg(over_topology=('over_topology','mean'),wins=('strict_win','sum'))
    d=d.merge(check,on=KEY,validate='1:1')
    out=[]
    for p,g in d.groupby('panel'):
        out.append(dict(panel=p,analysis='series',**stats(g,['score','dCl'])))
        # Switch both weights and resampling units to target, using the documented target label.
        t=g.groupby('target',as_index=False)[['score','dCl']].mean()
        t=t.assign(panel=p,doc=t.target,block=t.target)
        k=stats(t,['score','dCl'])
        k.update(series=len(g),docs=g.doc.nunique(),targets=len(t),pairs=g.pairs.sum())
        out.append(dict(panel=p,analysis='target_weight_and_bootstrap',**k))
        if p=='ChEMBL_later':
            for tag,mask in [('new_core',g.new_core),('new_target',g.new_target),('both_new',g.new_core & g.new_target),('both_new_vs_complete',g.both_new_vs_complete)]:
                out.append(dict(panel=p,analysis=tag,**stats(g[mask],['score','dCl','over_topology'])))
            strict=g[g.new_core & g.new_target]
            winners=choose(s)
            winners=winners.merge(strict[KEY],on=KEY,validate='m:1')
            winners['topCl']=(winners.groupby(KEY).Cl.transform('max')-winners.Cl).abs()<=EPS
            winners['unique_top']=winners.topCl & winners.groupby(KEY).topCl.transform('sum').eq(1)
            winners['gain']=winners.Cl-winners[['H','best_F']].max(axis=1)
            winners['best_gain']=winners.groupby(KEY).gain.transform('max')
            save(winners[winners.sel],'strict_joint')
    save(d,'rank_by_series')
    save(pd.DataFrame(out),'rank_sensitivity')
def no_H(s,raw):
    later=raw[raw.heldout & raw.atom.isin(['F','Cl'])]
    h=csv(R/'hydrogen.csv')
    a=later.pivot(index='set_id',columns='atom',values='pactivity').dropna()
    meta=later.drop_duplicates('set_id').set_index('set_id')[['doc_id','assay_id','target_chembl_id','context','endpoint']]
    a=a.join(meta).rename(columns={'doc_id':'doc','target_chembl_id':'target'}).reset_index()
    a['H_parent']=a.context.map(cap)
    a['block']=a.groupby(['doc','assay_id','target','endpoint','H_parent']).ngroup()
    a=a[a.block.duplicated(False)].copy()
    a['hasH']=a.set_id.isin(h.set_id)
    assert a.groupby('block').hasH.nunique().max()==1
    assert set(a[a.hasH].set_id)==set(csv(R/'reference.csv').query("panel=='ChEMBL_later'").set_id)
    a['panel']='later_no_eligible_H'
    a[KEY]=a[KEY].astype(str)
    a=a[~a.hasH].copy()
    old=s[s.panel.isin(['ChEMBL_early','ChEMBL_later'])]
    old_members=set(old.H_parent.map(flat))
    overlap=a.H_parent.map(flat).isin(old_members)
    for atom in ['F','Cl']:
        old_members.update(old.context.map(lambda c:flat(c.replace('*',atom))))
    for atom in ['F','Cl','[H]']:
        overlap |= a.context.map(lambda c:flat(c.replace('*',atom))).isin(old_members)
    overlap |= a.context.map(flat).isin(set(old.context.map(flat)))
    a['shared_member_or_template']=overlap.groupby(a.block).transform('max')
    a['shared_doc']=a.doc.isin(old.doc)
    result=[]
    for name,x in [('all',a),('disjoint_doc',a[~a.shared_doc]),('disjoint_doc_and_graph',a[~a.shared_doc & ~a.shared_member_or_template])]:
        g=collapse(pairs(x),['score','dCl'])
        result.append(dict(subset=name,before_gap=x.block.nunique(),**stats(g,['score','dCl'])))
    save(a,'no_H_sites')
    save(pd.DataFrame(result),'no_H_summary')
def main():
    sites=components()
    raw=csv(R/'chembl_sets.csv')
    downside(choose(sites))
    chemistry(raw)
    robustness(sites)
    no_H(sites,raw)

