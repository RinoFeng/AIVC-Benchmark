from common import *
import torch
sys.path.insert(0,'/data/zyfeng/State/git_clone/state/src')
from state.tx.models.state_transition import StateTransitionPerturbationModel
torch.set_num_threads(8);torch.set_float32_matmul_precision('high')
def model(cfg):
    m=StateTransitionPerturbationModel(**cfg)
    # Native no-decoder path applies ReLU. SE coordinates are signed.
    m.relu=torch.nn.Identity()
    log("signed latent output: native ReLU replaced with Identity; no gene decoder")
    return m.to('cuda')

def groups(o):return {k:v.index.to_numpy() for k,v in o.groupby(['donor','cell_type','cytokine'],sort=True)}
def batch(x,cts,perts,cl,pl):
    b,n,d=x.shape
    return {'ctrl_cell_emb':torch.tensor(x.reshape(-1,d),device='cuda'),'pert_emb':torch.eye(len(pl),device='cuda')[torch.tensor([pl.index(p) for p in perts],device='cuda')].repeat_interleave(n,0),'batch':torch.tensor([cl.index(c) for c in cts],device='cuda').repeat_interleave(n)}

def scores(t,p):
    nt=np.linalg.norm(t);np_=np.linalg.norm(p)
    return dict(cosine=float(t@p/nt/np_) if nt>0 and np_>1e-12 else np.nan,distance_gain=float(1-np.linalg.norm(t-p)/nt) if nt>0 else np.nan,effect_norm=float(np_))

