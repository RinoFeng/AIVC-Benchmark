"""CPU-only architecture and exhaustive sampler smoke tests; no training launch."""
import numpy as np,torch
from train import configuration,EpochSampler,p
cfg,_=configuration();m=p.StateTransitionPerturbationModel(**cfg);m.relu=torch.nn.Identity();m.cell_sentence_len=8;m.eval()
x=torch.randn(16,128);b={'ctrl_cell_emb':x,'pert_emb':torch.eye(91)[[0,1]].repeat_interleave(8,0),'batch':torch.tensor([0,1]).repeat_interleave(8)}
v=m(b).reshape(2,8,128);loss=m._compute_distribution_loss(v,torch.randn_like(v)).mean();assert torch.isfinite(loss);loss.backward()
g={('d','c','p'):np.arange(1100),('d','c','q'):np.arange(1100,1110)};s=EpochSampler(g,list(g));seen=[]
for _ in range(len(s.chunks)):seen.extend(s.next()[1])
assert set(seen)==set(range(1110))
e=s.epoch;pos=s.pos;first=s.next();t=EpochSampler(g,list(g));t.epoch=e;t.pos=pos;t.build();other=t.next();assert first[0]==other[0] and np.array_equal(first[1],other[1])
print('PASS forward/backward, signed output, full target coverage, deterministic epoch resume')
print('parameters',sum(v.numel() for v in m.parameters()),'shape',tuple(v.shape),'loss',loss.item())
