# QA round 6 (2026-12-12, collaborator bug hunt), Translation page items
qa6_dir <- function() {
  dir<-tempfile('qa6');dir.create(dir)
  ids<-paste0('g',1:6);ctx<-paste0('c',1:4)
  TE<-matrix(seq_len(24)/3,6,4,dimnames=list(ids,ctx))
  saveRDS(list(),file.path(dir,'atlas.rds')) # legacy marker for the species index
  saveRDS(list(version=1L,species='Homo sapiens',genes=6,contexts=4,source_experiments=character()),file.path(dir,'dataset.rds'))
  saveRDS(list(version=1L,species='Homo sapiens',TE=TE,RNA=TE,genes=data.frame(gene_id=ids,symbol=ids),source_experiments=character(),
    TE_definition='x',pooling='x',source_run='run'),file.path(dir,'atlas_core.rds'))
  units<-data.frame(biosample_id=paste0('b',1:13),
    condition=c('WT','WT','infect','infect','infect','WT','WT','WT','1-cell','cardio','cardio','cardio','cardio'),
    study=c(rep('A',5),rep('B',3),'P1',rep('P2',4)),context=c(rep('HeLa',5),rep('HEK',3),'embryo',rep('cm',4)),
    matched_R2=c(.5,.6,.7,.8,.9,.5,.5,.5,.9,.9,.9,.9,.9))
  saveRDS(list(units=units,definition='x'),file.path(dir,'pair_metadata.rds'))
  rm(list=ls(.translation_cache),envir=.translation_cache)
  dir
}
qa6_server <- function(code) {
  dir<-qa6_dir();on.exit(unlink(dir,recursive=TRUE),add=TRUE)
  shiny::testServer(translation_server,args=list(browser_options=c(translation_data_dir=dir),gate=FALSE),{
    session$flushReact();session$setInputs(species='Homo sapiens',mode='What changed?',pair_qc=TRUE,pair_r2_min=.188,include_unscored=FALSE,
      all_units=TRUE,descriptive=TRUE,replication=FALSE,paired=FALSE,n_neighbours=30)
    session$setInputs(study='A',cohort_context='__all__',reference='WT',comparison='infect')
    eval(code)
  })
}

test_that('QA6-01: an invalid R² cutoff shows a message and the cohort recovers on a valid value',{
  expect_null(translation_r2_cutoff_problem(.188));expect_null(translation_r2_cutoff_problem(1))
  expect_match(translation_r2_cutoff_problem(1.2),'between 0 and 1',fixed=TRUE)
  expect_match(translation_r2_cutoff_problem(NA),'blank',fixed=TRUE);expect_match(translation_r2_cutoff_problem(-1),'between',fixed=TRUE)
  expect_null(translation_r2_cutoff_problem(5,enabled=FALSE))
  qa6_server(quote({
    expect_match(output$unit_count$html,'5 eligible of 5',fixed=TRUE)
    session$setInputs(pair_r2_min=1.2)  # stop() in a reactive read by observers ended the session here
    expect_error(output$unit_count,'between 0 and 1')
    expect_match(output$fit_gate$html,'Minimum R',fixed=TRUE)
    session$setInputs(pair_r2_min=NA);expect_error(output$unit_count,'blank')
    session$setInputs(pair_r2_min=1);expect_match(output$unit_count$html,'0 eligible of 5',fixed=TRUE)
    session$setInputs(pair_r2_min=.65);expect_match(output$unit_count$html,'3 eligible of 5',fixed=TRUE)
  }))
})

test_that('QA6-02: review confirmations do not carry over to another study or contrast',{
  qa6_server(quote({
    gate<-function(output)tryCatch(output$fit_gate$html,error=function(e)conditionMessage(e))
    session$setInputs(descriptive=FALSE,replication=TRUE)
    expect_false(isTRUE(grepl('Run disabled|Inference disabled',gate(output))))
    session$setInputs(study='B')  # the client keeps the ticked box; the server must not
    session$setInputs(study='A',reference='WT',comparison='infect')
    expect_match(gate(output),'confirm that independent biological replicates were reviewed',fixed=TRUE)
    session$setInputs(replication=FALSE);session$setInputs(replication=TRUE)
    expect_false(isTRUE(grepl('Inference disabled',gate(output))))
    session$setInputs(all_units=FALSE,units=c('b1','b2','b3','b4'))  # the contrast's profiles changed (b5 out)
    expect_match(gate(output),'reviewed',fixed=TRUE)
  }))
  k1<-translation_review_key('h','A','__all__','WT','KO',data.frame(biosample_id=c('a','b'),condition=c('WT','KO')))
  expect_false(identical(k1,translation_review_key('h','B','__all__','WT','KO',data.frame(biosample_id=c('a','b'),condition=c('WT','KO')))))
})

test_that('QA6-03: completely confounded arms cannot be submitted for inference; descriptive stays',{
  u<-data.frame(biosample_id=paste0('b',1:5),condition=c('1-cell','cardio','cardio','cardio','cardio'),
    study=c('P1','P2','P2','P2','P2'),context=c('embryo','cm','cm','cm','cm'))
  r<-translation_inference_ready(u,'1-cell','cardio',reviewed=TRUE)
  expect_false(r$ok);expect_match(r$reason,'completely confounded',fixed=TRUE)
  u2<-data.frame(biosample_id=paste0('b',1:4),condition=c('WT','WT','KO','KO'),study='s',context='HeLa')
  expect_true(translation_inference_ready(u2,'WT','KO',reviewed=TRUE)$ok)
  expect_match(translation_inference_ready(u2,'WT','KO',reviewed=FALSE)$reason,'reviewed',fixed=TRUE)
  qa6_server(quote({
    session$setInputs(study='__all__',cohort_context='__all__',reference='1-cell',comparison='cardio')
    session$setInputs(descriptive=TRUE);expect_false(isTRUE(grepl('disabled',output$fit_gate$html)))
    session$setInputs(descriptive=FALSE,replication=TRUE)
    expect_match(output$fit_gate$html,'completely confounded',fixed=TRUE)
  }))
})

test_that('QA6-04: the contrast count is n(reference) + n(comparison)',{
  u<-data.frame(biosample_id=paste0('b',1:8),condition=c('ref','comp','comp','comp','comp','x','x','y'))
  t<-translation_contrast_count_text(u,'ref','comp')
  expect_match(t,'5 matched profiles selected for this contrast (reference ref: 1, comparison comp: 4)',fixed=TRUE)
  expect_match(t,'3 other eligible profiles in other conditions are not in this contrast',fixed=TRUE)
})

test_that('QA6-05: pooled scope with missing conditions gives numeric before/after counts',{
  u<-data.frame(condition=c('a','a','b',NA),matched_R2=c(.5,.1,.5,.5))
  x<-translation_qc_arm_counts(u,translation_filter_pair_qc(u))
  expect_false(grepl('NA',x,fixed=TRUE));expect_identical(x,'Per condition before → after QC: a 2 → 1; b 1 → 1.')
})

test_that('QA6-10: a study change does not report the old, absent arm',{
  u<-data.frame(biosample_id=paste0('b',1:3),condition='WT')
  r<-translation_fit_ready(u,'WT','infect',available=u$condition)
  expect_false(r$ok);expect_match(r$reason,'only one condition (WT)',fixed=TRUE);expect_false(grepl('infect',r$reason,fixed=TRUE))
  u2<-data.frame(biosample_id=paste0('b',1:3),condition=c('WT','KO','KO'))
  r<-translation_fit_ready(u2,'WT','ICM',available=u2$condition);expect_false(grepl('ICM',r$reason,fixed=TRUE))
  qa6_server(quote({
    session$setInputs(study='B')  # only WT; the client may keep comparison = infect
    expect_match(output$fit_gate$html,'only one condition (WT)',fixed=TRUE)
    expect_false(grepl('infect',output$fit_gate$html,fixed=TRUE))
  }))
})

test_that('QA6-11: neighbour count field is clamped to what is shown',{
  expect_identical(translation_neighbour_count(4),5L);expect_identical(translation_neighbour_count(200),100L)
  expect_identical(translation_neighbour_count(NA),30L);expect_identical(translation_neighbour_count(12),12L)
  expect_match(paste(deparse(body(translation_data_server)),collapse=' '),"updateNumericInput(session, \"n_neighbours\"",fixed=TRUE)
})

test_that('QA6-12: the three-context requirement is announced once (table), chart and network stay silent',{
  qa6_server(quote({
    session$setInputs(mode='Which genes move together?',gene='g1',contexts='c1')
    expect_error(output$neighbours,'three')
    msgs<-vapply(c('profiles','network'),function(o)tryCatch({output[[o]];''},error=function(e)conditionMessage(e)),character(1))
    expect_false(any(grepl('three',msgs)))
  }))
})

test_that('QA6-14: descriptive results show no NA interval and no empty inferential columns',{
  z<-data.frame(gene_id='g',deltaTE=1.234,SE=NA_real_,pvalue=NA_real_,FDR=NA_real_,CI_low=NA_real_,CI_high=NA_real_)
  t<-translation_effect_text(z,TRUE);expect_false(grepl('NA',t,fixed=TRUE));expect_match(t,'no interval',fixed=TRUE)
  expect_identical(names(translation_display_table(z,TRUE)),c('gene_id','deltaTE'))
  expect_identical(names(translation_display_table(data.table::as.data.table(z),TRUE)),c('gene_id','deltaTE'))
  expect_identical(translation_display_table(z,FALSE),z)
  z2<-transform(z,SE=.1,CI_low=1,CI_high=1.4,FDR=.01);expect_match(translation_effect_text(z2,FALSE),'95% interval: 1 to 1.4',fixed=TRUE)
})

test_that('QA6 lead D: a negative or blank |ΔTE| filter is treated as 0',{
  expect_identical(translation_effect_cutoff(-1),0);expect_identical(translation_effect_cutoff(NA),0)
  expect_identical(translation_effect_cutoff(.5),.5)
  expect_match(paste(deparse(body(translation_data_server)),collapse=' '),'translation_effect_cutoff(input$effect)',fixed=TRUE)
})
