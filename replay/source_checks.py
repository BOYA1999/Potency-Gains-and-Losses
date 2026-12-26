"""Source restrictions for Table S19, including a registry-level numerical check."""
import check as c
import pandas as pd
import numpy as np

def run():
    def later(name):
        d=c.csv(c.OUT/(name+'.csv'),dtype={'doc':str,'block':str})
        return d[d.panel.eq('ChEMBL_later')].copy()

    source=c.csv(c.R/'source_screen.csv',dtype={'doc_id':str})
    source=source.rename(columns={'doc_id':'doc','target_chembl_id':'target'})
    assert source.doc_type.isin(['PATENT','PUBLICATION']).all()
    assert source[source.doc.eq('134615')].doc_type.eq('PATENT').all()
    source['rich']=(source.n_values>=10)&(source.mode_count*5<source.n_activity)
    assay_keys=['doc','assay_id','target','endpoint']
    a=c.csv(c.R/'chembl_assays.csv').rename(columns={'measurement':'assay_id'})
    ref=c.csv(c.R/'reference.csv',dtype={'doc':str,'block':str})
    ch=ref[ref.panel.eq('ChEMBL_later')].merge(a[['set_id','assay_id']],on='set_id',validate='1:1')
    nh=c.csv(c.OUT/'no_H_sites.csv',dtype={'doc':str,'block':str})
    nh=nh[~nh.shared_doc & ~nh.shared_member_or_template]
    frame=pd.concat([ch,nh],ignore_index=True)
    src=frame[c.KEY+assay_keys[1:]].drop_duplicates().merge(
        source[assay_keys+['rich','doc_type']],on=assay_keys,how='left',validate='m:1')
    assert not src.duplicated(c.KEY).any() and src.doc_type.notna().all()
    d=later('decision_by_series')
    r=later('rank_by_series')
    b=later('bounds_by_series')
    h=c.collapse(c.pairs(nh),['score','dCl'])
    m=later('methyl_pairs')
    m['pairs']=1
    m['diff']=m.score-m.scoreMe
    m['me_cl']=np.where(m.Me>m.Me_other,m.score,1-m.score)
    m['scan_diff']=m.score-m.me_cl
    rows=[]
    for label,mask in [('all',src.doc.notna()),('omit_134615',src.doc.ne('134615')),
                       ('publication',src.doc_type.eq('PUBLICATION')),('resolution',src.rich)]:
        row={'filter':label}
        def take(g):
            return g.merge(src.loc[mask,c.KEY],on=c.KEY,validate='m:1')
        def add(prefix,values):
            row.update({prefix+'_'+name:value for name,value in values.items()})
        for prefix,x in [('rank',r),('new',r[r.new_core & r.new_target]),('noH',h)]:
            add(prefix,c.stats(take(x),['score','dCl']))
        add('choice',c.decision_summary(take(d)))
        sub=take(b)
        add('bounds',c.stats(sub,['gain_lower','gain_upper','protection_lower','protection_upper']))
        add('bounds',sub[['missing','hidden_leader','gain_observed','protection_observed']].sum().to_dict())
        row['bounds_series_missing']=int(sub.missing.gt(0).sum())
        for prefix,x,cols in [('methyl',m,['score','scoreMe','diff']),
               ('both_scans',m[(m.Me-m.Me_other).abs()>=.30-c.EPS],['score','me_cl','scan_diff'])]:
            t=take(x).groupby(c.KEY,as_index=False).agg({**{col:'mean' for col in cols},'pairs':'sum'})
            add(prefix,c.stats(t,cols))
        rows.append(row)
    s=pd.DataFrame(rows)
    assert s.rank_series.tolist()[:3]==[104,103,80] and s.choice_series.tolist()[:3]==[182,181,137]
    assert (s.iloc[2].new_series,s.iloc[2].noH_series,s.iloc[2].methyl_series)==(7,26,30)
    c.save(s,'S19_source_sensitivity')

if __name__=='__main__':
    run()
