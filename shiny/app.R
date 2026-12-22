library(shiny)
# Standalone deployment directory: no parent project or private data required.
for(f in c('preprocessing','validation','model_cox','model_rsf','model_deepsurv','prediction_engine','mod_individual','mod_batch')) source(file.path('R',paste0(f,'.R')),local=TRUE)
b <- load_bundle()
for(p in names(b$packages)) if(as.character(packageVersion(p))!=b$packages[[p]]) warning('Model package version differs: ',p)
ui <- navbarPage('Breast Cancer Progression Prediction',id='page',
  header=tagList(tags$head(tags$link(rel='stylesheet',href='styles.css')),div(class='demo-banner','Research demonstration — independently simulated synthetic training data. Not for clinical use. Do not enter real patient information.')),
  tabPanel('Individual prediction',individual_ui('individual',b)),
  tabPanel('Batch prediction',batch_ui('batch')),
  tabPanel('About',div(class='panel-box',h3('Prediction problem'),p('Fixed day-99 landmark following treatment initiation; predictions refer to documented progression after the landmark at 183, 365 and 730 days.'),h3('Models'),p('Cox proportional hazards, random survival forest and a neural Cox (DeepSurv-type) model. Saved preprocessing is applied without refitting.'),h3('Limitations'),p('Synthetic-data demonstration only. No clinical validity or treatment recommendation is established. Death is not assumed to be a progression event. Predictions are conditional on the landmark cohort and cannot be used at other prediction times.'),p('Input ranges reflect the synthetic development data, not clinical reference ranges. Missing values use the fitted preprocessing; rare categories may map to the reference category.'),p(paste('Bundle version:',b$version)))))
server <- function(input,output,session) {individual_server('individual',b);batch_server('batch',b)}
shinyApp(ui,server)
