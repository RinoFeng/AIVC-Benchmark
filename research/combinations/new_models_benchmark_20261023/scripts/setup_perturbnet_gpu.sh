#!/usr/bin/env bash
set -euo pipefail
D=/data/zyfeng/CellFlow/combination_resources_20261012/acquisition_20261022/deployment_20261023
E="$D/envs/perturbnet_gpu310"
export UV_CACHE_DIR=/data/zyfeng/.cache/uv
if [[ ! -x "$E/bin/python" ]]; then
  /home/ziyao_feng/.local/bin/uv venv --python "$D/envs/perturbnet310/bin/python" "$E"
fi
# Reuse immutable CPU deployment dependencies; GPU torch/vision take precedence locally.
printf '%s\n' "$D/envs/perturbnet310/lib/python3.10/site-packages" > "$E/lib/python3.10/site-packages/legacy_dependencies.pth"
/home/ziyao_feng/.local/bin/uv pip install --python "$E/bin/python" --index-url https://pypi.org/simple 'torch==2.5.1' 'torchvision==0.20.1' 'numpy==1.26.4'
CUDA_VISIBLE_DEVICES=${GPU:-0} "$E/bin/python" -u - <<'PY'
import torch
from scvi.core.modules import VAE
from perturbnet.net2net.modules.flow.flatflow import ConditionalFlatCouplingFlow
assert torch.cuda.is_available()
x=torch.ones((4,2000),device='cuda')
m=VAE(2000).cuda()
a,b,_=m(x,torch.ones((4,1),device='cuda')*8,torch.ones((4,1),device='cuda'))
(a+b).mean().backward()
print('GPU_VAE_BACKWARD_OK',torch.__version__,torch.cuda.get_device_name(),flush=True)
PY
