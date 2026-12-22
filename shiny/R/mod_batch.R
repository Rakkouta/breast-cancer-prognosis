batch_ui <- function(id) {
  ns <- NS(id)
  div(class='panel-box',h3('Batch prediction'),p('One row per fictional patient. Use the exact template column names and numeric category codes. Do not upload real patient information.'),
    downloadButton(ns('template'),'Download Excel template'),downloadButton(ns('dictionary'),'Download input dictionary'),
    selectInput(ns('model'),'Prediction model',setNames(names(model_labels),model_labels)),fileInput(ns('file'),'Upload completed Excel template',accept='.xlsx'),
    actionButton(ns('go'),'Calculate predictions',class='btn-primary'),textOutput(ns('status')),tableOutput(ns('preview')),downloadButton(ns('download'),'Download results (.xlsx)'))
}
batch_server <- function(id,b) moduleServer(id,function(input,output,session) {
  result <- reactiveVal(NULL); status <- reactiveVal('No file processed.')
  output$template <- downloadHandler(filename=function() 'prediction_template.xlsx',content=function(file){d <- as.data.frame(setNames(rep(list(NA_character_),nrow(b$spec)),b$spec$variable));writexl::write_xlsx(d,file)})
  output$dictionary <- downloadHandler(filename=function() 'input_dictionary.xlsx',content=function(file){d <- b$spec;d$label <- unname(field_labels[d$variable]);d$supported <- vapply(d$variable,function(v){l <- b$limits[[v]];if(l$type=='categorical') paste(l$levels,collapse=', ') else paste(l$min,l$max,sep=' to ')},character(1));d$codes <- vapply(d$variable,function(v) paste(names(category_labels[[v]]),category_labels[[v]],sep=' = ',collapse='; '),character(1));writexl::write_xlsx(d,file)})
  observeEvent(list(input$file,input$model),{result(NULL);status('Calculate to process the current file.')},ignoreInit=TRUE)
  observeEvent(input$go,{
    result(NULL)
    tryCatch({req(input$file);if(tolower(tools::file_ext(input$file$name))!='xlsx') stop('Use an .xlsx file.')
      d <- as.data.frame(readxl::read_excel(input$file$datapath,col_types='text',.name_repair='minimal',n_max=1001))
      if(nrow(d)>1000) stop('Maximum 1,000 rows per upload.')
      d <- validate_inputs(d,b$spec,b$limits);p <- app_predict(b,input$model,d)
      result(data.frame(row=seq_len(nrow(d)),model=input$model,missing_predictors=rowSums(is.na(d)),risk_6m=p$risk[,1],risk_12m=p$risk[,2],risk_24m=p$risk[,3],survival_6m=p$survival[,1],survival_12m=p$survival[,2],survival_24m=p$survival[,3]))
      status(paste(nrow(d),'rows processed. Probabilities are on a 0–1 scale.'))
    },error=function(e) status(if(is.null(input$file)) 'Upload a template first.' else conditionMessage(e)))
  })
  output$preview <- renderTable({r <- result();req(r);head(r,10)},digits=4)
  output$download <- downloadHandler(filename=function() 'batch_predictions.xlsx',content=function(file){r <- result();req(r);writexl::write_xlsx(r,file)})
})
