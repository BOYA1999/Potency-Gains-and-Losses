"""Exploratory cross-source comparison of fixed logistic models.
Both predictors observe the same fluoro gap. A second predictor also sees
an equal-weight vote across the six archived sequence-score contrasts.
"""
from check import R,KEY,EPS,csv,stats,save
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

def fit(tr,te,cols):
    a=tr[cols].to_numpy()
    b=te[cols].to_numpy()
    w=1/tr.groupby(KEY).block.transform('size').to_numpy()
    y=tr.score.to_numpy()
    # Weighted mean logistic loss + .01/2 times the squared coefficients.
    # Oriented comparisons. No centering or intercept preserves reversibility.
    scale=np.sqrt(np.average(a*a,axis=0,weights=w))
    a=a/scale
    def fun(theta):
        z=a@theta
        value=np.average(np.logaddexp(0,z)-y*z,weights=w)+.005*(theta@theta)
        grad=a.T@(w*(expit(z)-y))/w.sum()+.01*theta
        return value,grad
    fit=minimize(fun,np.zeros(len(cols)),method='BFGS',jac=True,tol=1e-8)
    assert fit.success or np.linalg.norm(fit.jac)<1e-6
    return expit(b@(fit.x/scale)),fit.x/scale
def run():
    x=csv(R/'score_contrasts.csv',dtype={'doc':str,'block':str})
    mods=[c for c in x if c.endswith(('_branch','_lead'))]
    assert len(mods)==6
    q=x.merge(x,on=KEY,suffixes=('','_other'))
    q['gap']=q.F-q.F_other
    q=q[q.gap>=.30-EPS].copy()
    q['score']=np.select([(q.Cl-q.Cl_other)>EPS,(q.Cl-q.Cl_other)<-EPS],[1.,0.],default=.5)
    q['vote']=np.sign(q[mods].to_numpy()-q[[k+'_other' for k in mods]].to_numpy()).mean(axis=1)
    assert q.groupby('panel').size().to_dict()=={'ChEMBL_later':149,'Patents_human':70}
    out=[]
    logs=[]
    for panel,test in q.groupby('panel'):
        tr=q[q.panel.ne(panel)]
        te=test.copy()
        te['p_F'],co=fit(tr,te,['gap'])
        te['p_F_vote'],cv=fit(tr,te,['gap','vote'])
        assert (te.p_F>.5).all()
        te['aug_score']=np.where(te.p_F_vote>.5,te.score,np.where(te.p_F_vote<.5,1-te.score,.5))
        te['rank_diff']=te.aug_score-te.score
        te['brier_F']=(te.p_F-te.score)**2
        te['brier_F_vote']=(te.p_F_vote-te.score)**2
        te['brier_improvement']=te.brier_F-te.brier_F_vote
        cols=['score','aug_score','rank_diff','brier_F','brier_F_vote','brier_improvement']
        b=te.groupby(KEY,as_index=False)[cols].mean()
        out.append(dict(train=tr.panel.iloc[0],test=panel,pairs=len(te),changed=int((te.p_F_vote<.5).sum()),
                        F_coef=co[0],aug_F_coef=cv[0],vote_coef=cv[1],**stats(b,cols)))
        logs.append(te[KEY+['set_id','set_id_other','gap','vote','p_F','p_F_vote']+cols])
    save(pd.DataFrame(out),'score_summary')
    save(pd.concat(logs),'score_predictions')
if __name__=='__main__':
    run()
