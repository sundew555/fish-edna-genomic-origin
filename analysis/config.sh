# 审稿重分析_2612 的共用配置。只有下面几行是绝对路径（大数据所在盘），可用环境变量覆盖。
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJ_DIR="$(dirname "$SCRIPT_DIR")"
DATA_ROOT="${DATA_ROOT:-$HOME/work/edna_revision_2612}"          # 参考基因组、索引、clean reads、BAM
CC60_DIR="${CC60_DIR:-}"
ZF_DIR="${ZF_DIR:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
activate_env() { source "$HOME/miniconda3/etc/profile.d/conda.sh"; conda activate "${CONDA_ENV:-edna_remap}"; }
