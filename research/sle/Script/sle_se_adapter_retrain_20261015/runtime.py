from state_common import *
from pilot_core import model,batch,groups,scores
import torch

def load():
 c=torch.load(ROOT/'best.pt',map_location='cpu',weights_only=False);m=model(c['config']);m.load_state_dict(c['state_dict']);m.eval();return m,c,np.zeros(2058,dtype='float32'),np.ones(2058,dtype='float32')
def data():return load_data()
