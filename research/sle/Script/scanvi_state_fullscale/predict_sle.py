"""Optional exploratory SLE ranking; preserves earlier 256-control-per-donor/type contract."""
from common import *
import pilot_core as p
from predict_parse import infer
assert (ROOT/'TRAIN_COMPLETE.json').exists()
assert (ROOT/'PARSE_TEST_COMPLETE.json').exists(), 'Review internal test first'
for name in ['sle_latent.npy','sle_metadata.tsv.gz']:
    dest=ROOT/name;src=BASE/'scanvi_state_pilot_20261008'/name
    if not dest.exists():dest.symlink_to(src)
p.R=ROOT;p.data=load_data;p.infer=infer
p.predict()
