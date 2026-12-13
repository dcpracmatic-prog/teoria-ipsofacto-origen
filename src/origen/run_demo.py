from __future__ import annotations
import argparse,json
from pathlib import Path
import numpy as np
from .action import Params,action,gradient,finite_difference_gradient

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--output',default='results/demo.json'); ap.add_argument('--seed',type=int,default=7); ap.add_argument('--n',type=int,default=32)
    a=ap.parse_args(); rng=np.random.default_rng(a.seed)
    x=0.05*rng.normal(size=(4,a.n)); p=Params()
    g=gradient(x,p); gn=finite_difference_gradient(x,p)
    report={'model':'dimensionless exploratory lattice action','seed':a.seed,'n':a.n,'action':action(x,p),'max_gradient_fd_error':float(np.max(np.abs(g-gn))),'gradient_l2_error':float(np.linalg.norm(g-gn)),'status':'software consistency check only; not physical validation'}
    path=Path(a.output); path.parent.mkdir(parents=True,exist_ok=True); path.write_text(json.dumps(report,indent=2)+'\n'); print(json.dumps(report,indent=2))
if __name__=='__main__': main()
