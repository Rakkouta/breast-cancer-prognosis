field_labels <- c(AGEGROUP='Age group',MENOSTAT='Menopausal status',HISTGRAD='Histological grade',metastatic_sites='Number of metastatic sites',days_since_initial_staging='Days since initial staging at baseline',ECOG_ECOG_latest='Latest ECOG score',ECOG_ECOG_change='ECOG change from baseline',VS_BMI_latest='Latest BMI (kg/m²)',VS_WEIGHT_change='Weight change (kg)',QS1_SCORE1_latest='Global health score',QS1_SCORE2_latest='Functional score',QS1_SCORE3_latest='Symptom burden score',PriorMED_record_count='Prior systemic treatment records',PriorMED_PTMEDREAS_1='Progression-related discontinuation records',SAECOUNT='Serious adverse event count',CTCCOUNT='Severe adverse event count',MHCOUNT='Medical history count')
category_labels <- list(AGEGROUP=c('1'='Under 50','2'='50–59','3'='60–69','4'='70–79','5'='80 or older'),MENOSTAT=c('1'='Pre/perimenopausal','2'='Postmenopausal'),HISTGRAD=c('1'='Grade 1','2'='Grade 2','3'='Grade 3','4'='Grade 4','99'='Unknown code (99)'))
individual_ui <- function(id,b) {
  ns <- NS(id)
  fields <- lapply(b$spec$variable,function(v) {
    l <- b$limits[[v]]
    if(l$type=='categorical') {
      labels <- unname(category_labels[[v]][l$levels]); labels[is.na(labels)] <- l$levels[is.na(labels)]
      selectInput(ns(v),field_labels[[v]],choices=c('Not available'='',setNames(l$levels,labels)),selected='')
    } else textInput(ns(v),field_labels[[v]],value='',placeholder=paste('Range:',signif(l$min,4),'to',signif(l$max,4)))
  })
  fluidRow(column(5,div(class='panel-box',selectInput(ns('model'),'Prediction model',setNames(names(model_labels),model_labels)),
    actionButton(ns('example'),'Load fictional example'),actionButton(ns('clear'),'Clear'),
    h4('Patient and disease'),fields[1:5],h4('Clinical measurements'),fields[6:9],h4('Patient-reported outcomes'),fields[10:12],h4('Treatment and medical history'),fields[13:17],
    helpText('Blank values use the saved model preprocessing. Use information available by day 99 only.'),actionButton(ns('go'),'Calculate prediction',class='btn-primary'))),
    column(7,div(class='panel-box',h3('Individual prediction'),textOutput(ns('status')),uiOutput(ns('risks')),plotOutput(ns('curve'),height='350px'),
    helpText('Probability of remaining free of documented progression; not overall survival. No individual uncertainty interval is estimated.'),downloadButton(ns('download'),'Download prediction CSV'))))
}
individual_server <- function(id,b) moduleServer(id,function(input,output,session) {
  result <- reactiveVal(NULL); status <- reactiveVal('Enter patient characteristics and calculate.')
  observeEvent(input$example,{for(v in b$spec$variable) {
    l <- b$limits[[v]]; val <- as.character(l$example)
    if(l$type=='categorical') updateSelectInput(session,v,selected=val) else updateTextInput(session,v,value=val)
  }})
  observeEvent(input$clear,{for(v in b$spec$variable) if(b$limits[[v]]$type=='categorical') updateSelectInput(session,v,selected='') else updateTextInput(session,v,value='')})
  observeEvent(lapply(c('model',b$spec$variable),function(v) input[[v]]),{result(NULL);status('Inputs changed. Calculate to update predictions.')},ignoreInit=TRUE)
  observeEvent(input$go,{
    result(NULL)
    tryCatch({d <- as.data.frame(setNames(lapply(b$spec$variable,function(v) input[[v]]),b$spec$variable),stringsAsFactors=FALSE)
      d <- validate_inputs(d,b$spec,b$limits); p <- app_predict(b,input$model,d,curve_days)
      result(list(key=input$model,table=data.frame(day=curve_days,risk=as.numeric(p$risk),survival=as.numeric(p$survival))))
      status(paste(model_labels[[input$model]],'—',sum(is.na(d)),'missing predictors handled by saved preprocessing.'))
    },error=function(e) status(conditionMessage(e)))
  })
  output$status <- renderText(status())
  output$risks <- renderUI({r <- result();req(r); x <- r$table$risk[match(fixed_days,r$table$day)]; fluidRow(lapply(seq_along(x),function(i) column(4,div(class='risk-tile',span(c('6 months','12 months','24 months')[i]),h2(sprintf('%.1f%%',100*x[i]))))))})
  output$curve <- renderPlot({r <- result();req(r);ggplot2::ggplot(r$table,ggplot2::aes(day/365.25*12,survival))+ggplot2::geom_step(colour='#23678a',linewidth=1)+ggplot2::scale_y_continuous(limits=c(0,1),labels=function(x) paste0(100*x,'%'))+ggplot2::labs(x='Months after day-99 landmark',y='Progression-free probability')+ggplot2::theme_minimal(base_size=13)})
  output$download <- downloadHandler(filename=function() 'individual_prediction.csv',content=function(file){r <- result();req(r);write.csv(cbind(model=r$key,r$table),file,row.names=FALSE)})
})
