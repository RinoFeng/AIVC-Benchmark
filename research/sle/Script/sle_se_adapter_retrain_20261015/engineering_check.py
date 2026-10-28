"""Small real-input engineering test only; not a scientific pilot."""
from common import *
import h5py,torch,copy
from state_train import configuration
import pilot_core as p

def main():
 torch.manual_seed(42);cfg,_=configuration();m=p.model(copy.deepcopy(cfg));o=pd.read_csv(R/'parse_metadata.tsv.gz',sep='\t');ct='CD4 Naive'
 ids=np.flatnonzero(o.donor.eq('Donor2')&o.cell_type.eq(ct)&o.cytokine.eq('PBS'))[:512];assert len(ids)==512
 with h5py.File(PARSE) as f:x=f['obsm/X_state'][ids,:]
 so=pd.read_csv(R/'sle_metadata.tsv.gz',sep='\t',dtype={'cohort':str});sx=np.load(OLD/'sle_all_healthy_x_state.npy',mmap_mode='r');ii=so.index[so.cell_type.eq(ct)&so.reference_eligible][:64]
 adapted=transform(sx[ii],np.repeat(ct,len(ii)));assert np.array_equal(adapted[:,2048:],sx[ii,2048:])
 cl=sorted(o.cell_type.unique());pl=sorted(o.cytokine.unique());inp=np.repeat(x[None],8,axis=0);target=torch.tensor(inp,device='cuda');m.cell_sentence_len=512
 opt=m.configure_optimizers();opt.zero_grad(set_to_none=True)
 for j in range(4):
  with torch.autocast('cuda',dtype=torch.bfloat16):v=m(p.batch(inp,[ct]*8,['PBS']*8,cl,pl)).reshape(8,512,2058)
  loss=m._compute_distribution_loss(v.float(),target).mean();assert torch.isfinite(loss);(loss/4).backward()
 grad=torch.nn.utils.clip_grad_norm_(m.parameters(),10);assert torch.isfinite(grad);opt.step()
 js(R/'checks/ENGINEERING_PASS.json',{'real_input_cells':512,'micro_batch':8,'effective_batch':32,'parameters':sum(t.numel() for t in m.parameters()),'output_dim':2058,'loss':loss.item(),'peak_gpu_GiB':torch.cuda.max_memory_allocated()/2**30,'scientific_result':False,'adapter_dataset_dims_preserved':True,'contract_sha256':sha(R/'contract.json')});log('ENGINEERING PASS: real native SE, 8x512 sets x4 accumulation')
if __name__=='__main__':main()
