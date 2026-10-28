"""SYNTHETIC engineering-only full-shape GPU test, not a biological pilot."""
import time,json,copy
import numpy as np,torch
import pilot_core as p
from state_train import configuration
from state_common import TYPES
cfg,_=configuration();m=p.model(copy.deepcopy(cfg));opt=m.configure_optimizers();m.train();start=time.time();micro=8;pl=[str(i) for i in range(91)];rng=np.random.default_rng(42)
opt.zero_grad(set_to_none=True)
for _ in range(4):
 x=rng.standard_normal((micro,512,128)).astype('float32');b=p.batch(x,[TYPES[i] for i in range(micro)],pl[:micro],TYPES,pl);t=torch.randn(micro,512,128,device='cuda')
 with torch.autocast('cuda',dtype=torch.bfloat16):v=m(b).reshape(micro,512,128)
 loss=m._compute_distribution_loss(v.float(),t).mean();assert torch.isfinite(loss);(loss/4).backward()
grad=torch.nn.utils.clip_grad_norm_(m.parameters(),10);assert torch.isfinite(grad);opt.step();torch.cuda.synchronize()
result={'test':'synthetic engineering ONLY','parameters':sum(x.numel() for x in m.parameters()),'set_size':512,'types':len(TYPES),'microbatch':8,'effective_batch':32,'seconds':time.time()-start,'peak_allocated_GiB':torch.cuda.max_memory_allocated()/2**30,'loss_finite':True,'gradient_finite':True}
print(json.dumps(result,indent=2));open('checks/state_fullshape.json','w').write(json.dumps(result,indent=2))
