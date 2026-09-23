#!/bin/bash

py_scenic_script="$1"
# app_path="$2"

# # 1. 切换到shiny路径
# echo "当前工作路径: $(pwd)"
# cd $2
# echo "当前工作路径: $(pwd)"

expression_matrix_path="$2"
scenic_database_path="$3"
species="$4"
num_workers="$5"
output_dir="$6"

# 校验pySCENIC脚本是否存在
if [ ! -f "$py_scenic_script" ]; then
    echo "错误：pySCENIC脚本路径不存在: $py_scenic_script"
    exit 1
fi

# 校验num_workers是否为正整数（Shell参数传递中$2对应第二个传入参数）
if ! [[ "$num_workers" =~ ^[1-9][0-9]*$ ]]; then
    echo "错误：num_workers必须为正整数，当前传入值为: $num_workers"
    exit 2
fi

# 校验output_dir是否存在，不存在则自动创建（目录操作相关逻辑参考路径处理规则）
if [ ! -d "$output_dir" ]; then
    echo "输出目录 $output_dir 不存在，正在自动创建..."
    mkdir -p "$output_dir"
    if [ $? -ne 0 ]; then
        echo "错误：创建输出目录 $output_dir 失败，请检查权限"
        exit 3
    fi
fi

# ==================== 环境激活 ====================
# 加载conda初始化脚本，适配不同安装路径的conda环境
if [ -f ~/miniconda3/etc/profile.d/conda.sh ]; then
    source ~/miniconda3/etc/profile.d/conda.sh
elif [ -f ~/anaconda3/etc/profile.d/conda.sh ]; then
    source ~/anaconda3/etc/profile.d/conda.sh
elif [ -f /root/.local/share/miniconda3/etc/profile.d/conda.sh ]; then
    source /root/.local/share/miniconda3/etc/profile.d/conda.sh
else
    echo "警告：未找到conda初始化脚本，可能导致依赖包无法正确加载"
fi

# 激活base环境（pySCENIC安装在该环境中）
conda activate base
if [ $? -ne 0 ]; then
    echo "错误：激活conda base环境失败，请检查conda安装是否正确"
    exit 4
fi

# ==================== 运行pySCENIC程序 ====================
echo "当前运行参数："
echo "pySCENIC脚本路径: $py_scenic_script | 物种: $species | 核心数: $num_workers | 输出目录: $output_dir"
echo "开始后台运行pySCENIC程序..."

# nohup后台运行，日志输出到指定output_dir下的nohup.out，同时重定向标准错误到标准输出
python3 "$py_scenic_script" \
  --expression_matrix_path="$expression_matrix_path" \
  --matrix_row_is_cell="False" \
  --scenic_database_path="$scenic_database_path" \
  --species="$species" \
  --num_workers="$num_workers" \
  --method_grn="grnboost2" \
  --add_file_prefix="scProtocol" \
  --output_dir="$output_dir"

echo "成功运行程序。"