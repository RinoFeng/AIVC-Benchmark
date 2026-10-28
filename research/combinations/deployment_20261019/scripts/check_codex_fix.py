"""Validate a private forward-only fix; upstream source remains unchanged."""
import os
os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
import sys,json
import numpy as np
import torch
O=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(O.parent/'models/CODEX'))
from codex.CODEX_reconstruction import CODEXReconstruction
class SafeCODEX(CODEXReconstruction):
    def forward(self, input, treatment):
        embedding=self.encoder(input)
        latent=input.new_zeros((len(input),self.latent_rep_dim))
        for t in range(self.num_treatments):
            mask=(treatment==t+1).any(dim=1)
            if mask.any():
                latent[mask]+=self.T_rep[t](embedding[mask])
        out=self.decoder(latent)
        n=input.shape[1]
        return torch.cat([out[:,:n],torch.nn.functional.softplus(out[:,n:])+1e-3],dim=1)
if __name__=='__main__':
    torch.set_num_threads(2)
    z=np.load(O/'results/pbmc_engineering_input.npz')
    x=torch.tensor(z['normalized'][:2]); t=torch.tensor([[1.,2.],[1.,2.]])
    m=SafeCODEX(512,[1024,512,256],num_treatments=2,dropout=.2)
    m.load_state_dict(torch.load(O/'results/CODEX_engineering_state.pt',map_location='cpu',weights_only=True));m.eval()
    with torch.no_grad():
        a=m(x[:1],t[:1]);b=m(x[:1].repeat(2,1),t)[:1]
        tests={'singleton_batch_invariant':torch.allclose(a,b,atol=1e-5),'AB_BA_equal':torch.allclose(m(x,t),m(x,t.flip(1)),atol=1e-5),'finite':torch.isfinite(a).all().item()}
    assert all(tests.values()),tests
    m.train();optim=torch.optim.Adam(m.parameters(),lr=.001);before=next(m.parameters()).detach().clone()
    out=m(x,t);loss=torch.nn.functional.gaussian_nll_loss(out[:,:512],x,out[:,512:]);optim.zero_grad();loss.backward();optim.step()
    tests['optimizer_changes_parameters']=not torch.equal(before,next(m.parameters()).detach())
    assert all(tests.values())
    result={'status':'forward_fix_regression_passed','checks':tests,'scope':'private forward only; inherited weighted/predict_numpy APIs NOT approved; formal training must restart with corrected forward'}
    (O/'results/CODEX_private_fix.json').write_text(json.dumps(result,indent=2));print(result)
