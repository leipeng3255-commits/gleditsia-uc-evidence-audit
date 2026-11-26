from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
INPUT=ROOT/'inputs/clinical'
OUT=ROOT/'results'
def std(x):
    return (x-x.mean(axis=0))/x.std(axis=0,ddof=1)
def logistic(X,y,weights=None):
    w=np.ones(len(y)) if weights is None else weights
    b=np.zeros(X.shape[1])
    for _ in range(80):
        p=1/(1+np.exp(-np.clip(X@b,-50,50)))
        info=X.T@((w*p*(1-p))[:,None]*X)
        step=np.linalg.solve(info,X.T@(w*(y-p)))
        b+=step
        if np.max(abs(step))<1e-10:
            ll=float(w@(y*(X@b)-np.logaddexp(0,X@b)))
            return b,np.linalg.inv(info),ll
    raise ArithmeticError('Logistic fit failed')
class Dataset:
    def __init__(self):
        self.g=pd.read_csv(INPUT/'frozen_205_gene_groups.csv').sort_values('gene').set_index('gene')
        self.p=pd.read_csv(INPUT/'clinical_score_samples.csv').set_index('gsm')
        self.strict=self.g.group.eq('strict_84').to_numpy()
        self.mask=self.p[['active','Mayo_score','anti_tnf','healing']].notna().all(axis=1)
        patients=self.p.loc[self.mask]
        self.y=patients.healing.to_numpy()
        n_baseline,n_outcome,n_events=len(self.p),len(patients),int(self.y.sum())
        n_total_genes,n_strict,n_non_strict=len(self.g),int(self.strict.sum()),int((~self.strict).sum())
        assert n_baseline==550 and n_outcome==542 and n_events==83
        assert n_total_genes==205 and n_strict==84 and n_non_strict==121
        assert self.g.index.is_unique and self.p.index.is_unique and self.p.participant_index.is_unique
        raw=pd.read_csv(INPUT/'candidate_gene_expression.csv.gz',index_col=0).loc[self.g.index,self.p.index].T
        z=std(raw.to_numpy())
        assert np.allclose(z,pd.read_csv(INPUT/'candidate_z_expression.csv.gz',index_col=0).loc[self.g.index,self.p.index].T,atol=1e-10)
        self.expr=z*self.g.direction.to_numpy()
        assert np.max(abs(self.score(np.ones(len(self.g),dtype=bool))-self.p.score.to_numpy()))<1e-10
        self.cov=np.column_stack([np.ones(n_outcome),patients[['active','Mayo_score','anti_tnf']].to_numpy()])
    def score(self,mask):return std(self.expr[:,mask].mean(axis=1))
    def design(self,score):return np.column_stack([self.cov,score[self.mask]])
def gate():
    d=Dataset(); a,b=d.score(d.strict),d.score(~d.strict)
    ba=logistic(d.design(a),d.y)[0][-1];bb=logistic(d.design(b),d.y)[0][-1]
    obs=dict(OR84=np.exp(ba),OR121=np.exp(bb),delta=ba-bb,r=np.corrcoef(a[d.mask],b[d.mask])[0,1])
    target=dict(OR84=.540,OR121=.561,delta=-.038,r=.938)
    diff={k:abs(v-target[k]) for k,v in obs.items()}
    status=bool(max(diff.values())<=.002)
    (OUT/'phase0_gate.json').write_text(json.dumps(dict(pass_gate=status,measured=obs,target=target,absolute_differences=diff,tolerance=.002,denominators=[550,542,83,205,84,121],input_hashes={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in INPUT.iterdir() if f.is_file() and not f.name.startswith('.')},notes='Treatment arm = frozen pooled active vs placebo coding. Supplied Mayo timing follows original submitted model and is not independently verified.'),indent=2))
    if not status:raise SystemExit('BASELINE FAILED: see phase0_gate.json')
    return d
if __name__=='__main__':gate()
