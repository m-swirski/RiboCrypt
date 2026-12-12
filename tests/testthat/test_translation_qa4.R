# QA round 4 (2026-12-12), Translation page items
qa4_units <- function() data.frame(biosample_id=paste0('b',1:7),condition=rep(c('WT','KO'),c(4,3)),
  context=c('HeLa','HeLa','HEK293','HEK293','HeLa','HeLa','HeLa'),study=c('s1','s1','s1','s1','s1','s1','s2'),
  matched_R2=c(.5,.6,.3,NA,.4,.2,.9))

test_that('QA4-11: Run is disabled when an arm is empty and says which filter removed the pairs',{
  u<-qa4_units();none<-translation_filter_pair_qc(u,minimum=1)
  expect_false(translation_fit_ready(none,character(),character())$ok)
  expect_match(translation_fit_ready(none,character(),character())$reason,'0 profiles',fixed=TRUE)
  r<-translation_fit_ready(u[u$condition=='WT',],'WT','KO');expect_false(r$ok);expect_match(r$reason,'comparison arm has 0',fixed=TRUE)
  expect_true(translation_fit_ready(u,'WT','KO')$ok)
  expect_false(translation_fit_ready(u,'WT','WT')$ok)
  msg<-translation_qc_explain(u,none,minimum=1)
  expect_match(msg,'0 eligible of 7 profiles',fixed=TRUE)
  expect_match(msg,'Minimum R² = 1 removed 6 pairs',fixed=TRUE)
  expect_match(msg,'1 pair without a QC score excluded',fixed=TRUE)
  expect_match(translation_qc_explain(u,u,enabled=FALSE),'pair QC off',fixed=TRUE)
})

test_that('QA4-11: the export is not a live link before a current fit',{
  off<-as.character(translation_download_control('te-download',FALSE))
  expect_false(grepl('shiny-download-link',off,fixed=TRUE));expect_match(off,'disabled',fixed=TRUE)
  expect_match(as.character(translation_download_control('te-download',TRUE)),'shiny-download-link',fixed=TRUE)
  html<-as.character(translation_body_ui('te'))
  expect_false(grepl('id="te-download"',html,fixed=TRUE));expect_match(html,'te-download_ui',fixed=TRUE)
})

test_that('QA4-12: the three scopes are named in the UI and on a result',{
  html<-as.character(translation_body_ui('te'))
  for(lab in c('Global Tracks selection','Differential study/contrast','Reference atlas'))expect_match(html,lab,fixed=TRUE)
  expect_match(as.character(translation_scope_note('atlas')),'Scope: Reference atlas',fixed=TRUE)
  r<-list(units=qa4_units(),reference='WT',comparison='KO')
  expect_identical(translation_result_scope(r),'study s1, s2; KO vs WT; 2 contexts; 7 profiles')
  expect_match(paste(deparse(body(translation_data_server)),collapse=' '),'translation_result_scope(r)',fixed=TRUE)
})

test_that('QA4-13: n per arm x context and a warning for a context or batch in one arm',{
  b<-translation_context_balance(qa4_units(),'WT','KO')
  expect_identical(b$table$context,c('HEK293','HeLa'));expect_identical(b$table$reference,c(2L,2L));expect_identical(b$table$comparison,c(0L,3L))
  expect_true(any(grepl('Context "HEK293" occurs only in the reference arm WT',b$warnings,fixed=TRUE)))
  expect_true(any(grepl('Study (batch) "s2" occurs only in the comparison arm KO',b$warnings,fixed=TRUE)))
  u<-qa4_units();u$context<-'HeLa';u$study<-'s1'
  expect_length(translation_context_balance(u,'WT','KO')$warnings,0L)
  expect_match(as.character(translation_balance_ui(b)),'alert-warning',fixed=TRUE)
  expect_null(translation_balance_ui(translation_context_balance(u[0,],'WT','KO')))
})

test_that('QA4-15: R² help says QC not identity, with before/after arm counts',{
  html<-as.character(translation_body_ui('te'))
  expect_match(html,'R² is a QC statistic',fixed=TRUE);expect_match(html,'not proof that both came from the same biological material',fixed=TRUE)
  u<-qa4_units();expect_identical(translation_qc_arm_counts(u,translation_filter_pair_qc(u,minimum=.45)),'Per condition before → after QC: KO 3 → 1; WT 4 → 2.')
})

test_that('QA4-16: results are comparison minus reference; descriptive mode hides FDR',{
  r<-list(reference='WT',comparison='KO',descriptive=TRUE)
  expect_match(translation_direction_label(r),'KO minus WT (comparison minus reference',fixed=TRUE)
  expect_match(translation_direction_label(r),'FDR and significance do not apply',fixed=TRUE)
  expect_false(grepl('do not apply',translation_direction_label(modifyList(r,list(descriptive=FALSE))),fixed=TRUE))
  expect_identical(translation_fdr_text(c(NA,.01),TRUE),rep('not applicable (descriptive)',2))
  expect_identical(translation_fdr_text(.0123456,FALSE),'0.0123')
  html<-as.character(translation_body_ui('te'))
  expect_match(html,'data-display-if="!input.descriptive"',fixed=TRUE);expect_match(html,'display filter only',fixed=TRUE)
})

test_that('QA4-19: GO empty state names the evidence tier and the next action, disclaimer kept',{
  m<-translation_go_empty_message(FALSE)
  expect_match(m,'No rows passed this evidence tier',fixed=TRUE);expect_match(m,'not evidence that the gene has no function',fixed=TRUE)
  expect_match(m,'Include broader exploratory GO candidates',fixed=TRUE)
  expect_match(translation_go_empty_message(TRUE),'including exploratory',fixed=TRUE)
  expect_match(translation_go_empty_message(FALSE,'GO:1'),'clear the pathway',fixed=TRUE)
  expect_match(as.character(translation_body_ui('te')),'neither probabilities|not probabilities or candidate-level significance')
  expect_false(grepl('No candidate rows for this gene',paste(deparse(body(translation_data_server)),collapse=' '),fixed=TRUE))
})
