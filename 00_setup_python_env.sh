#!/usr/bin/env bash
# =============================================================================
# 00_setup_python_env.sh
# Python environment for the hPSC melanocyte reference workflow, driven from R
# via reticulate (01_integration_scANVI.Rmd, 02_trajectory_scFates_moscot.Rmd).
#
# Run once from a terminal on rumi:  bash 00_setup_python_env.sh
# =============================================================================
set -eo pipefail   # (no -u: conda's own activate scripts reference unset variables)

ENV_NAME="mel_ref"

# 1. Check the GPU and the CUDA driver version (top right of the nvidia-smi table).
#    torch wheels for CUDA 12.x run on any driver that reports CUDA >= 12.1.
if command -v nvidia-smi &> /dev/null; then
  nvidia-smi
else
  echo "nvidia-smi not found: no visible GPU on this node, torch will be installed for CPU."
fi

# 2. Create the env (mamba is faster if you have it; plain conda works too)
CONDA_CMD=$(command -v mamba || command -v conda)
$CONDA_CMD create -y -n "$ENV_NAME" python=3.11
# shellcheck disable=SC1091
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_NAME"

# 3. PyTorch: GPU build if a GPU is visible, otherwise CPU.
#    If your driver only supports CUDA 11.8, change cu121 to cu118.
if command -v nvidia-smi &> /dev/null; then
  pip install torch --index-url https://download.pytorch.org/whl/cu121
else
  pip install torch --index-url https://download.pytorch.org/whl/cpu
fi

# 4. Analysis stack
#    - scvi-tools : scVI / scANVI (integration) and later scArches query mapping
#    - scanpy + scikit-misc : preprocessing, seurat_v3 HVG flavour
#    - harmonypy : Harmony comparison arm (same settings as the manuscript S2-S4 analysis)
#    - scFates + fa2-modified : principal tree / pseudotime, ForceAtlas2 layout
#    - moscot : temporal optimal transport across the real collection days
#      (installs JAX on CPU, which is plenty for OT between single timepoints)
#    - cnmf : consensus NMF gene programs (notebook 02a)
#    - pynndescent 0.5.13 : 0.7 returns a sparse type scanpy 1.11 can't read (breaks sc.pp.neighbors)
pip install scvi-tools scanpy scikit-misc harmonypy scFates fa2-modified moscot cnmf "pynndescent==0.5.13" \
            scikit-learn pandas matplotlib seaborn ipykernel

# 5. Sanity check
python - <<'EOF'
import torch, scvi, scanpy, scFates, moscot
print("torch", torch.__version__, "| CUDA available:", torch.cuda.is_available())
print("scvi-tools", scvi.__version__, "| scanpy", scanpy.__version__)
print("scFates", scFates.__version__, "| moscot", moscot.__version__)
EOF

echo
echo "Done. Python for reticulate: $(which python)"
echo "Put this path in PY_ENV at the top of the Rmd files if use_condaenv() can't find '$ENV_NAME'."
