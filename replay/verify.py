"""Internal consistency checks. Enumerate every binary pattern per series."""
from itertools import product
from check import KEY,OUT,R,EPS,stats,save,csv,core
import pandas as pd
import numpy as np

def main():
    strict=csv(OUT/'strict_joint.csv',dtype={'doc':str})
    expanded=csv(OUT/'expanded_by_series.csv',dtype={'doc':str})
    joint=strict.merge(expanded[KEY+['raised','full_start','same_unique_leader']],on=KEY,validate='1:1')
    assert len(joint)==len(strict)
    joint['expanded_gain_original_choice']=joint.Cl-joint.full_start
    save(joint,'strict_joint_checked')
    x=csv(OUT/'expanded_sites.csv')
    p=csv(OUT/'bounds_by_series.csv').set_index(KEY)
    n=0
    for key,g in x[x.F.notna()].groupby(KEY):
        w=p.loc[key]
        start=max(g.H.iloc[0],g.F.max())
        y=g.Cl.to_numpy()-start
        idx=np.argmax(g.F.to_numpy())
        for name,sign in [('gain',1),('protection',-1)]:
            t=(sign*y>=.30-EPS).astype(float)
            vals=[]
            for flags in product([0.,1.],repeat=int(np.isnan(y).sum())):
                t[np.isnan(y)]=flags
                vals.append((t[idx]-t.mean())*sign)
            assert abs(min(vals)-w[name+'_lower'])<1e-8 and abs(max(vals)-w[name+'_upper'])<1e-8
        n+=1
    assert n==284
    ref=csv(R/'reference.csv').query('panel=="ChEMBL_later"')
    c=csv(R/'chembl_sets.csv').drop_duplicates('set_id')
    assert (ref.H_parent.map(core).values==c.set_index('set_id').loc[ref.set_id,'scaffold'].values).all()
    k=csv(OUT/'rank_by_series.csv')
    k=k[k.panel.eq('ChEMBL_later')].copy()
    early=csv(R/'wide_targets.csv')
    t=k[~k.target.isin(early.target_chembl_id)]
    assert t.new_core.eq(True).all()
    save(pd.DataFrame([dict(prior_targets=early.target_chembl_id.nunique(),**stats(t,['score','dCl']))]),'wide_target_filter')
    base=csv(OUT/'decision_by_series.csv')
    assert base.groupby('panel').gain.sum().to_dict()=={'ChEMBL_early':149,'ChEMBL_later':35,'Patents_human':12,'Rodent_B':6,'Mammal_B':0}
    assert base.groupby('panel').size().to_dict()=={'ChEMBL_early':894,'ChEMBL_later':182,'Patents_human':102,'Rodent_B':40,'Mammal_B':22}
    assert len(k)==104 and k.pairs.sum()==149 and round(k.score.mean()*100,1)==74.2
    print('Series counts, 467 scaffolds and the bounds for all 284 series checked.')
if __name__=='__main__':
    main()
