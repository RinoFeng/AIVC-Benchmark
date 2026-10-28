"""Engineering regression: test >2**31/>2**32 offsets without allocating large data."""
import numpy as np
from prepare import global_indptr,validate_committed
for offset in [0,2**31-10,2**31-1,2**31,2**32-10,2**32,10_000_000_000]:
 for dtype in [np.int32,np.int64]:
  local=np.array([0,4,16,1024],dtype=dtype);actual=global_indptr(local,offset)
  assert actual.dtype==np.int64 and np.array_equal(actual,[offset+4,offset+16,offset+1024])
class Sized:
 def __init__(self,n):self.n=n
 def __len__(self):return self.n
validate_committed({'data':Sized(2**31+4),'indices':Sized(2**31+4),'indptr':np.array([0,2**31-2,2**31+4],dtype=np.int64)},2,2**31+4)
try:validate_committed({'data':Sized(2**31+4),'indices':Sized(2**31+4),'indptr':np.array([0,2**31-2,-2**31+4],dtype=np.int64)},2,2**31+4)
except AssertionError:pass
else:raise AssertionError('Corrupt pointer must be rejected')
print('PASS int64 global offsets, 2**31 and 2**32 boundaries, corrupt-pointer rejection')
