### pySCENIC ###
# docker run -it --rm -v /home2/huangjl/:/home/huangjl -w /home/huangjl/data/2017Li_human-germline-cells/ aertslab/pyscenic_scanpy:0.12.1_1.9.1 python3 pySCENIC.py

import os, sys
import loompy as lp
import numpy as np
import scanpy as sc
import argparse
parser = argparse.ArgumentParser()

parser.add_argument('--expression_matrix_path', type=str, help="")
parser.add_argument('--matrix_row_is_cell', type=str, default="True", help="")
parser.add_argument('--scenic_database_path', type=str, default="/home/data/t190503/data/database/SCENIC/", help="")
parser.add_argument('--species', type=str, default="human", help="")
parser.add_argument('--num_workers', type=int, default=2, help="")
parser.add_argument('--method_grn', type=str, default="grnboost2", help="")
parser.add_argument('--add_file_prefix', type=str, help="")
parser.add_argument('--output_dir', type=str, default="./", help="Path to the folder where all analysis results will be saved")
# parser.add_argument('--output_result_file', type=str, default="scenic_result.loom", help="")
args = parser.parse_args()

# nohup python3 ~/huangjl/Projects/MouseTestis/scripts/SCENIC/pySCENIC_argv.py \
#   --expression_matrix_path="/home/data/t190503/huangjl/Projects/MouseTestis/outputs/allSample/SCENIC/Leydig_counts.csv" \
#   --matrix_row_is_cell="False" \
#   --scenic_database_path="/home/data/t190503/data/database/SCENIC/" \
#   --species="mouse" \
#   --num_workers=20 \
#   --method_grn="grnboost2" \
#   --add_file_prefix="xxx" \
#   --output_dir="/home/output/scenic_results/" > nohup.out &
############################################ Input ##############################################

expression_matrix_path = args.expression_matrix_path
scenic_database_path = args.scenic_database_path
species = args.species
add_file_prefix = args.add_file_prefix

# grn inference
num_workers = args.num_workers
method_grn = args.method_grn


#################################### SCENIC Database ##################################
if species == "human" or species == "Human":
    tfs_txt_file = os.path.join(scenic_database_path, "allTFs_hg38.txt")
    motifs_tbl_file = os.path.join(scenic_database_path, "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl")
    regulatory_feature_database_fname = os.path.join(scenic_database_path, "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather")
elif species == "mouse" or species == "Mouse":
    tfs_txt_file = os.path.join(scenic_database_path, "allTFs_mm.txt")
    motifs_tbl_file = os.path.join(scenic_database_path, "motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl")
    regulatory_feature_database_fname = os.path.join(scenic_database_path, "mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather")


print(args.matrix_row_is_cell)
print(args.expression_matrix_path)
print(args.scenic_database_path)
print(args.species)

##################################################################
###### Step 1: Transfer expression data (.csv) to loom file ######
##################################################################
print("Running step 1: Transfering expresson data to loom file...")

expression_matrix_file_name, _ = os.path.splitext(os.path.basename(expression_matrix_path))
expression_matrix_loom_file = os.path.join(args.output_dir, expression_matrix_file_name + ".loom")
x = sc.read_csv(expression_matrix_path)
if args.matrix_row_is_cell == "False":
    x = x.T # x is an anndata object with n_obs x n_vars. Must to transpose x results to cell x gene !!!
row_attrs = {"Gene": np.array(x.var_names),}
col_attrs = {"CellID": np.array(x.obs_names)}
lp.create(expression_matrix_loom_file, x.X.transpose(), row_attrs, col_attrs)


##################################################################
######################## Step 2: GRN inference ###################
##################################################################
print("Running step 2: Inferencing GRN...")
output_grn = os.path.join(args.output_dir, f"{add_file_prefix}_grn_adj_result.csv")

cmd = """
/root/.local/share/miniconda3/bin/pyscenic grn --num_workers {0} \
  --sparse \
  --method {1} \
  --output {2} \
  {3} \
  {4}
""".format(num_workers, \
    method_grn, \
    output_grn, \
    expression_matrix_loom_file, \
    tfs_txt_file)

os.system(cmd)


##################################################################
######################### Step 3: RcisTarget #####################
##################################################################
print("Running step 3: RcisTarget...")
output_cisTarget = os.path.join(args.output_dir, f"{add_file_prefix}_regulons_result.csv")

cmd = """
/root/.local/share/miniconda3/bin/pyscenic ctx --num_workers {0} \
  --output {1} \
  --expression_mtx_fname {2} \
  --all_modules \
  --mask_dropouts \
  --mode "dask_multiprocessing" \
  --min_genes 10 \
  --annotations_fname {3} \
  {4} \
  {5}
""".format(num_workers, \
    output_cisTarget, \
    expression_matrix_loom_file, \
    motifs_tbl_file, \
    output_grn, \
    regulatory_feature_database_fname)

os.system(cmd)



##################################################################
########################### Step 4: AUCell #######################
##################################################################
print("Running step 4: Calculating activity of regulons by AUCell...")

output_result_file = os.path.join(args.output_dir, f"{add_file_prefix}_scenic_result.loom")

cmd = """
/root/.local/share/miniconda3/bin/pyscenic aucell --num_workers {0} \
  --output {1} \
  {2} \
  {3}
""".format(num_workers, \
    output_result_file, \
    expression_matrix_loom_file, \
    output_cisTarget)

os.system(cmd)


print("Finished!")