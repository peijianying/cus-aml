#!/bin/bash
source /home/shpc_100809/miniconda3/etc/profile.d/conda.sh
conda activate R43
LIB=/home/shpc_100809/miniconda3/envs/R43/lib/R/library
/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla -e "
.libPaths('$LIB')
options(repos = c(CRAN = 'https://mirrors.tuna.tsinghua.edu.cn/CRAN/'))
install.packages(c('MASS','nlme','lattice','survival','MatrixModels','quantreg','MCMCpack','irlba','RANN'), lib='$LIB', Ncpus=4)
cat('\n==== BATCH3 DONE ====\n')
"
