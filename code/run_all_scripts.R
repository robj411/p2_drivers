
# directories

for (d in c("temp_results",
            "impact_model/store/outputs",
            "impact_model/store/differences")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# get costs and deliveries

setwd('costing_model')
source('costing_script.R')
rmarkdown::render('README.Rmd', 'bookdown::github_document2')
rmarkdown::render('README.Rmd', 'bookdown::pdf_document2', clean=F)
setwd('..')

# run matlab impact model
setwd('impact_model')
require(matlabr)
matlabr::run_matlab_script('impact_script.m')
setwd('..')

# aggregate impacts to pandemics
source('aggregation_script.R')

# build results markdown
require(rmarkdown)
rm(params)
rmarkdown::render('outputs.Rmd', 'bookdown::pdf_document2', params=list(lbfile ='data/vaccine_delivery.xlsx'), clean=F)

