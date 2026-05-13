#!/bin/bash
source /home/shpc_100809/miniconda3/etc/profile.d/conda.sh
conda activate R43
echo "PATH = $PATH"
echo "which cc/cxx:"
which x86_64-conda-linux-gnu-cc x86_64-conda-linux-gnu-c++
LIB=/home/shpc_100809/miniconda3/envs/R43/lib/R/library
/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla -e "
options(repos = c(CRAN = 'https://mirrors.tuna.tsinghua.edu.cn/CRAN/'))
LIB <- '$LIB'
install.packages(c('Matrix','dlm','MCMCpack','dplyr','purrr','tidyr','reshape2','data.table','patchwork','Rtsne'), lib=LIB, Ncpus=4)
cat('\n==== BATCH1 DONE ====\n')
"
