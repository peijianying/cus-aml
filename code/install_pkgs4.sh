#!/bin/bash
source /home/shpc_100809/miniconda3/etc/profile.d/conda.sh
conda activate R43
LIB=/home/shpc_100809/miniconda3/envs/R43/lib/R/library
/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla -e "
.libPaths('$LIB')
options(repos = c(CRAN = 'https://mirrors.tuna.tsinghua.edu.cn/CRAN/'))
# install MASS 7.3-60 compatible with R 4.3
install.packages('https://cran.r-project.org/src/contrib/Archive/MASS/MASS_7.3-60.tar.gz', repos=NULL, type='source', lib='$LIB')
install.packages(c('MatrixModels','quantreg','irlba','MCMCpack'), lib='$LIB', Ncpus=4)
cat('\n==== BATCH4 DONE ====\n')
"
