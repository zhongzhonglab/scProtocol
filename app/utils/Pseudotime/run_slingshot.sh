#!/bin/bash

RunSlingshot_script="$1"
# app_path="$2"

# # 1. 切换到shiny路径
echo "当前工作路径: $(pwd)"

seurat_object_path="$2"
group_by="$3"
start_cluster="$4"
reduction="$5"
output_dir="$6"

# 检查Slingshot脚本是否存在
if [ ! -f "$RunSlingshot_script" ]; then
    echo "错误：Slingshot脚本路径不存在: $RunSlingshot_script"
    exit 1
fi



# 检查output_dir是否存在，不存在则自动创建（目录操作相关逻辑参考路径处理规则）
if [ ! -d "$output_dir" ]; then
    echo "输出目录 $output_dir 不存在，正在自动创建..."
    mkdir -p "$output_dir"
    if [ $? -ne 0 ]; then
        echo "错误：创建输出目录 $output_dir 失败，请检查权限"
        exit 3
    fi
fi

# ==================== 环境激活 ====================
# 加载conda初始化脚本，适配不同安装路径的conda环境[3](@ref)
# if [ -f ~/miniconda3/etc/profile.d/conda.sh ]; then
#     source ~/miniconda3/etc/profile.d/conda.sh
# elif [ -f ~/anaconda3/etc/profile.d/conda.sh ]; then
#     source ~/anaconda3/etc/profile.d/conda.sh
# elif [ -f /root/.local/share/miniconda3/etc/profile.d/conda.sh ]; then
#     source /root/.local/share/miniconda3/etc/profile.d/conda.sh
# else
#     echo "警告：未找到conda初始化脚本，可能导致依赖包无法正确加载"
# fi

# # 激活base环境（pySCENIC安装在该环境中）
# conda activate seuratextend
# if [ $? -ne 0 ]; then
#     echo "错误：激活conda base环境失败，请检查conda安装是否正确"
#     exit 4
# fi

# ==================== 运行SeuratExtend RunSlingshot程序 ====================
echo "开始后台运行Slingshot..."

# nohup后台运行，日志输出到指定output_dir下的nohup.out，同时重定向标准错误到标准输出
echo Rscript "$RunSlingshot_script" "$seurat_object_path" "$group_by" "$start_cluster" "$reduction" "$output_dir"
Rscript "$RunSlingshot_script" "$seurat_object_path" "$group_by" "$start_cluster" "$reduction" "$output_dir"

echo "成功运行程序。"