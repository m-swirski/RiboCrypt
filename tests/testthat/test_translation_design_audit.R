# R5-14: Translation design audit (warnings only)
audit_units <- function() data.frame(condition=rep(c('WT','KO'),c(5,3)),
  context=c('HeLa','HeLa','HeLa','HEK293','HEK293','HeLa','HeLa','HEK293'),
  study=c('s1','s1','s2','s2','s2','s1','s2','s2'),stringsAsFactors=FALSE)

test_that('R5-14: balanced design gives arms, summary and no audit warnings',{
  b<-translation_context_balance(audit_units(),'WT','KO')
  expect_identical(b$arms$n,c(5L,3L));expect_identical(b$arms$n_studies,c(2L,2L))
  expect_length(b$audit_warnings,0L);expect_length(b$warnings,0L)
  expect_identical(b$summary,'Design audit: 2 arms, 5 vs 3 profiles, 2 studies, 2 contexts; 0 warnings.')
  expect_identical(b$notes,'Context "HEK293" has 1 profile in the comparison arm KO.')
  html<-as.character(translation_balance_ui(b))
  expect_match(html,'Design audit: 2 arms',fixed=TRUE);expect_match(html,'Note:',fixed=TRUE);expect_false(grepl('alert-warning',html,fixed=TRUE))
})

test_that('R5-14: singleton arm, unbalanced arms and complete study confounding warn',{
  u<-data.frame(condition=c('WT','WT','WT','KO'),context='HeLa',study=c('s1','s1','s1','s2'))
  b<-translation_context_balance(u,'WT','KO')
  expect_true(any(grepl('comparison arm KO has 1 profile: no within-arm replication',b$audit_warnings,fixed=TRUE)))
  expect_true(any(grepl('reference arm WT comes from 1 study',b$audit_warnings,fixed=TRUE)))
  expect_true(any(grepl('Unbalanced arms: 3 vs 1',b$audit_warnings,fixed=TRUE)))
  expect_true(any(grepl('completely confounded',b$audit_warnings,fixed=TRUE)))
  expect_true(any(grepl('Study (batch) "s1" occurs only in the reference arm WT',b$warnings,fixed=TRUE)))
  expect_match(b$summary,'3 vs 1 profiles, 2 studies, 1 context; 6 warnings.',fixed=TRUE)
  expect_match(as.character(translation_balance_ui(b)),'alert-warning',fixed=TRUE)
})

test_that('R5-14: partial confounding is not complete; missing study column is tolerated',{
  u<-audit_units();u$study[u$condition=='KO']<-'s2'
  b<-translation_context_balance(u,'WT','KO')
  expect_false(any(grepl('completely confounded',b$audit_warnings,fixed=TRUE)))
  expect_true(any(grepl('comparison arm KO comes from 1 study',b$audit_warnings,fixed=TRUE)))
  u$study<-NULL;b<-translation_context_balance(u,'WT','KO')
  expect_identical(b$arms$n_studies,c(0L,0L));expect_length(b$audit_warnings,0L)
  expect_null(translation_balance_ui(translation_context_balance(u[0,],'WT','KO')))
})
