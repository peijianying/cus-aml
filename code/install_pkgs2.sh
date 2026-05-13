#!/bin/bash
source /home/shpc_100809/miniconda3/etc/profile.d/conda.sh
conda activate R43
LIB=/home/shpc_100809/miniconda3/envs/R43/lib/R/library
/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla -e "
.libPaths('$LIB')
options(repos = c(CRAN = 'https://mirrors.tuna.tsinghua.edu.cn/CRAN/'))
LIB <- '$LIB'
# Matrix older version compatible with R 4.3
install.packages('https://cran.r-project.org/src/contrib/Archive/Matrix/Matrix_1.6-5.tar.gz', repos=NULL, type='source', lib=LIB)
# Then dependents
install.packages(c('MatrixModels','survival','quantreg','MCMCpack','xgboost','pROC','uwot','SeuratObject','Seurat'), lib=LIB, Ncpus=4)
cat('\n==== BATCH2 DONE ====\n')
"
