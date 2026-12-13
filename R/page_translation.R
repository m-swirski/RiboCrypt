# Private feature (experimental_features.R): the tab is public, its content is not. The page body
# is rendered by the server only for unlocked sessions; locked sessions get a short notice and no
# data is read, rendered or downloadable (translation_server()).
translation_ui <- function(id) {
  ns<-shiny::NS(id)
  # QA round 2, item 12: the nav item says it is a collaborator page before a guest opens it
  shiny::tabPanel('Translation (custom access)',value='Translation',icon=shiny::icon('diagram-project'),
    shiny::uiOutput(ns('gate')))
}

translation_body_ui <- function(id) {
  ns<-shiny::NS(id);lab<-translation_tab_ids();q<-translation_tab_questions()
  shiny::tagList(
    shiny::tags$style('.translation-unit-picker .selectize-input, .translation-context-picker .selectize-input {max-height:160px; overflow-y:auto;} .translation-unit-picker .selectize-dropdown-content {max-height:220px;} .translation-overview-cards {display:flex;flex-wrap:wrap;gap:12px;margin:12px 0;} .translation-overview-card {padding:12px 18px;border:1px solid #ddd;border-radius:6px;min-width:150px;} .translation-overview-card strong {display:block;font-size:25px;}'),
    shiny::sidebarLayout(shiny::sidebarPanel(
      shiny::selectInput(ns('species'),'Species',choices=NULL),
      shiny::uiOutput(ns('status')),
      shiny::conditionalPanel(condition="input.mode !== 'atlas' && input.mode !== 'about'",ns=ns,shiny::selectizeInput(ns('gene'),'Gene',choices=NULL)),
      shiny::conditionalPanel(condition="input.mode === 'contrasts'",ns=ns,
      shiny::tags$hr(),
      translation_scope_note('study'),
      shiny::selectInput(ns('study'),'Study for differential analysis',choices=NULL),
      shiny::selectInput(ns('cohort_context'),'Cell/tissue context for differential analysis',choices=NULL),
      shiny::checkboxInput(ns('pair_qc'),'Filter pairs by RNA–Ribo correlation QC',TRUE),
      shiny::conditionalPanel(condition='input.pair_qc',ns=ns,
        shiny::numericInput(ns('pair_r2_min'),'Minimum matched RNA–Ribo R² (CLR counts)',value=.188,min=0,max=1,step=.01),
        shiny::helpText(class='translation-r2-help',style='font-size:12px;','R² is a QC statistic: how well the RNA and Ribo profiles of a pair agree across genes (CLR counts). ',
          'It flags pairs that disagree; a high R² is not proof that both came from the same biological material. ',
          'The default 0.188 is the cutoff of the saved reference atlas (Species overview histogram).'),
        shiny::checkboxInput(ns('include_unscored'),'Include pairs without a QC score',FALSE)),
      shiny::checkboxInput(ns('all_units'),'Use all eligible matched biosamples',TRUE),
      shiny::uiOutput(ns('unit_count')),
      shiny::conditionalPanel(condition='!input.all_units',ns=ns,
        shiny::div(class='translation-unit-picker',shiny::selectizeInput(ns('units'),'Matched biosamples (keep biological replicates)',choices=NULL,multiple=TRUE,options=list(plugins=list('remove_button'),maxOptions=100)))),
      shiny::selectInput(ns('reference'),'Reference (Group 1)',choices=NULL),
      shiny::selectInput(ns('comparison'),'Comparison (Group 2)',choices=NULL),
      shiny::fileInput(ns('mapping'),'Reviewed Run → biosample mapping (CSV)',accept='.csv'),
      shiny::checkboxInput(ns('descriptive'),'Descriptive effects only',TRUE),
      shiny::checkboxInput(ns('replication'),'Independent biological replicates reviewed',FALSE),
      shiny::checkboxInput(ns('paired'),'RNA/Ribo originate from the same biological material',FALSE),
      shiny::actionButton(ns('fit'),'Show precomputed contrast'),shiny::uiOutput(ns('fit_gate')),
      shiny::uiOutput(ns('precomputed_list')),
      shiny::tags$hr(),
      shiny::conditionalPanel(condition='!input.descriptive',ns=ns,shiny::sliderInput(ns('fdr'),'Adjusted FDR',min=0,max=0.2,value=.05,step=.005)),
      shiny::conditionalPanel(condition='input.descriptive',ns=ns,shiny::helpText(style='font-size:12px;','Descriptive mode: no test is run, so FDR and significance do not apply; only the |ΔTE| display filter below is used.')),
      shiny::numericInput(ns('effect'),'Minimum |ΔTE| (log₂; display filter only)',value=.5,min=0,step=.1),
      shiny::uiOutput(ns('download_ui'))),
      shiny::conditionalPanel(condition="input.mode !== 'atlas' && input.mode !== 'about'",ns=ns,shiny::tags$details(shiny::tags$summary('Atlas settings (Reference atlas)'),
        shiny::div(class='translation-context-picker',shiny::selectizeInput(ns('contexts'),'Atlas contexts',choices=NULL,multiple=TRUE)),
        shiny::numericInput(ns('n_neighbours'),'Neighbours to display',value=30,min=5,max=100),
        shiny::checkboxInput(ns('broad'),'Include broader exploratory GO candidates',FALSE))),
      width=3),
    shiny::mainPanel(shiny::tabsetPanel(id=ns('mode'),
      # Stable ids (value=): the server compares ids, labels may change (translation_tab_ids()).
      # Order and default (step 10): Gene first and selected; Contrasts keeps its sidebar controls.
      shiny::tabPanel(lab[['gene']],value='gene',icon=shiny::icon('dna'),translation_tab_question(q[['gene']]),translation_scope_note('atlas','full saved atlas, all contexts'),
        shiny::uiOutput(ns('gene_view'))),
      shiny::tabPanel(lab[['functions']],value='functions',icon=shiny::icon('lightbulb'),translation_tab_question(q[['functions']]),translation_scope_note('atlas','full saved atlas, all contexts'),
        shiny::p('Candidate ranks are hypotheses, not probabilities or candidate-level significance. Negative coordination can support a regulatory relationship.'),
        # Sub-views (DESIGN 2.3, step 7): one view at a time; hidden outputs stay suspended (no work).
        shinyWidgets::radioGroupButtons(ns('fn_view'),NULL,choices=stats::setNames(names(translation_functions_views()),translation_functions_views()),selected='term',size='sm'),
        shiny::conditionalPanel(condition="input.fn_view !== 'all_novel' && input.fn_view !== 'benchmark'",ns=ns,
          shiny::selectizeInput(ns('pathway'),'Term (optional; sorted by novel predictions; empty = selected gene)',choices=NULL,width='100%'),
          shiny::uiOutput(ns('functions_controls')),
          rc_table_output(ns('candidates')),
          shiny::uiOutput(ns('members_frame'))),
        shiny::conditionalPanel(condition="input.fn_view === 'all_novel'",ns=ns,translation_all_novel_ui(ns)),
        shiny::conditionalPanel(condition="input.fn_view === 'benchmark'",ns=ns,
          shiny::p(class='text-muted',style='font-size:12px;','Held-out (leave-one-gene-out) AUROC of each scored term with TE and with RNA profiles; points above the diagonal are better predicted by translation than by RNA co-expression. Select a point to open the term in By term.'),
          plotly::plotlyOutput(ns('term_performance'),height='440px'))),
      shiny::tabPanel(lab[['partners']],value='partners',icon=shiny::icon('circle-nodes'),translation_tab_question(q[['partners']]),shiny::uiOutput(ns('atlas_note')),
        plotly::plotlyOutput(ns('profiles'),height='350px'),
        plotly::plotlyOutput(ns('network'),height='420px'),rc_table_output(ns('neighbours'))),
      shiny::tabPanel(lab[['contrasts']],value='contrasts',icon=shiny::icon('code-compare'),translation_tab_question(q[['contrasts']]),
        shiny::uiOutput(ns('match_summary')),rc_table_output(ns('pairs')),
        shiny::uiOutput(ns('fit_status')),plotly::plotlyOutput(ns('differential'),height='480px'),
        shiny::uiOutput(ns('selected_effect')),plotly::plotlyOutput(ns('replicates'),height='300px'),
        rc_table_output(ns('differential_table'))),
      shiny::tabPanel(lab[['atlas']],value='atlas',icon=shiny::icon('earth-americas'),translation_tab_question(q[['atlas']]),translation_scope_note('atlas'),shiny::uiOutput(ns('overview_summary')),
        shiny::fluidRow(shiny::column(6,plotly::plotlyOutput(ns('overview_qc'),height='340px')),shiny::column(6,plotly::plotlyOutput(ns('overview_coverage'),height='340px'))),
        rc_table_output(ns('overview_exclusions')),
        shiny::p(style='margin-top:12px;',shiny::icon('circle-info'),' ',shiny::actionLink(ns('to_about'),'Methods, GO snapshot and release details: About tab'))),
      shiny::tabPanel(lab[['about']],value='about',icon=shiny::icon('circle-info'),translation_tab_question(q[['about']]),
        shiny::uiOutput(ns('about'))),
      selected='gene'),width=9)))
}

# All novel sub-view (DESIGN 2.3 view 2): genome-wide gene x term table, filtered and paged server-side.
translation_all_novel_ui <- function(ns) {
  t<-translation_function_tiers()[1:4,]
  shiny::tagList(
    shiny::p(class='text-muted',style='font-size:12px;','Every stored prediction whose gene is not annotated to the term in the GO snapshot, over all scored terms. Select a row to open the gene in the Gene tab.',
      'Report = an agent review of the prediction (click the verdict to read it); TE co-variation is a hypothesis generator, and the TE-specific and Robust tiers are not yet validated by later GO annotation.'),
    translation_report_css(),
    shiny::div(style='margin-bottom:6px;',
      shiny::actionButton(ns('an_preset_robust'),'Robust tier',class='btn-default btn-xs'),
      shiny::actionButton(ns('an_preset_unannotated'),'Unannotated genes with a prediction',class='btn-default btn-xs')),
    shiny::fluidRow(
      shiny::column(3,shiny::selectInput(ns('an_tier'),'Evidence tier',choices=stats::setNames(t$tier,paste(t$label,'and better')),selected='primary')),
      shiny::column(3,shiny::selectInput(ns('an_max_q'),'q (random-set null) at most',choices=c(Any='any','0.05'='0.05','0.01'='0.01','0.001'='0.001'),selected='any')),
      shiny::column(3,shiny::checkboxInput(ns('an_unannotated'),'GO-unannotated genes only',FALSE),
        shiny::checkboxInput(ns('an_strict'),'Strict novel (no broader or similar term annotated)',FALSE)),
      shiny::column(3,shiny::checkboxInput(ns('an_collapse'),'Collapse similar terms (best row per gene)',TRUE),
        shiny::checkboxInput(ns('an_moderate'),'Also show moderately predictable terms (held-out TE AUROC 0.7-0.8)',FALSE))),
    shiny::div(style='display:flex;gap:12px;align-items:center;',shiny::uiOutput(ns('all_novel_summary')),
      shiny::downloadButton(ns('all_novel_download'),'CSV',class='btn-xs')),
    rc_table_output(ns('all_novel')))
}

.translation_cache <- new.env(parent=emptyenv())
translation_cached_read <- function(path) {
  if (!file.exists(path)) stop('Translation data file not found: ',basename(path))
  info<-file.info(path);key<-paste(normalizePath(path),info$size,as.numeric(info$mtime),sep='|')
  if (!exists(key,.translation_cache,inherits=FALSE)) assign(key,readRDS(path),.translation_cache)
  get(key,.translation_cache,inherits=FALSE)
}

# Private feature: locked sessions get the notice only; the data server (every output, download
# and file read) starts once, after the session unlocked 'translation'. gate = FALSE only for the
# standalone local app (ribocrypt_translation_app()).
translation_server <- function(id, browser_options=NULL, all_experiments=NULL, gate=TRUE) {
  shiny::moduleServer(id,function(input,output,session) {
    enabled<-shiny::reactive(!isTRUE(gate)||experimental_feature_enabled(session,'translation'))
    output$gate<-shiny::renderUI(if(enabled()) translation_body_ui(id) else rc_locked_page_ui())
    # Rendered while hidden too: the unlock happens on Home, so without this the body (and its Species select)
    # reached the page only on the first visit, after the data server's species update had been sent to a
    # select that did not exist yet (empty Species, blank page; full test 2026-12-02).
    shiny::outputOptions(output,'gate',suspendWhenHidden=FALSE)
    started<-FALSE
    shiny::observe({
      if(started||!enabled())return()
      started<<-TRUE
      # after the body is on the page, so input updates reach its controls
      session$onFlushed(function() shiny::withReactiveDomain(session, shiny::isolate(
        translation_data_server(input,output,session,browser_options,all_experiments,gate))),once=TRUE)
    })
  })
}

translation_data_server <- function(input, output, session, browser_options=NULL, all_experiments=NULL, gate=TRUE) {
    if(isTRUE(gate)&&!experimental_feature_enabled(session,'translation'))return(invisible(NULL))
    directory<-translation_data_dir(browser_options)
    reports_dir<-translation_reports_dir(browser_options)
    # Resolve a moving `current` alias once per session, before any lazy reads.
    if(dir.exists(directory))directory<-normalizePath(directory,mustWork=TRUE)
    index<-if(file.exists(file.path(directory,'datasets.csv'))) as.data.frame(data.table::fread(file.path(directory,'datasets.csv'))) else
      if(file.exists(file.path(directory,'atlas.rds')))data.frame(species=translation_cached_read(file.path(directory,if(file.exists(file.path(directory,'dataset.rds')))'dataset.rds' else 'atlas.rds'))$species,directory=directory) else data.frame(species=character(),directory=character())
    if(anyDuplicated(index$species))stop('Translation dataset species identifiers must be unique.')
    if(nrow(index))index$directory<-normalizePath(path.expand(index$directory),mustWork=TRUE)
    shiny::updateSelectInput(session,'species',choices=index$species)
    base<-shiny::reactive({shiny::req(input$species);p<-index$directory[match(input$species,index$species)];shiny::req(length(p)==1L);p})
    bundle<-shiny::reactive({
      rc_access_check()
      b<-translation_cached_read(file.path(base(),if(file.exists(file.path(base(),'atlas_core.rds')))'atlas_core.rds' else 'atlas.rds'))
      if(!identical(b$version,1L))stop('Unsupported Translation dataset version.')
      # Curated atlas summaries must not bypass an access-controlled catalog.
      if(!is.null(rc_access_context())) {
        allowed<-all_experiments$name
        if(!all(b$source_experiments %in% allowed))stop('This atlas includes experiments outside your authorized catalog. Configure an atlas built for that catalog.')
      }
      b
    })
    header<-shiny::reactive({shiny::req(input$species);p<-file.path(base(),'dataset.rds');if(file.exists(p))translation_cached_read(p) else {b<-bundle();list(species=b$species,genes=nrow(b$TE),contexts=ncol(b$TE),source_experiments=b$source_experiments)}})
    check_scope<-function(x){rc_access_check();if(!is.null(rc_access_context())&&!all(x$source_experiments%in%all_experiments$name))stop('This summary includes experiments outside your authorized catalog.')}
    qc_metadata<-shiny::reactive({check_scope(header());p<-file.path(base(),'pair_metadata.rds');if(file.exists(p))translation_cached_read(p) else NULL})
    go_bundle<-shiny::reactive({check_scope(header());p<-file.path(base(),'atlas_go.rds');if(file.exists(p))translation_cached_read(p) else bundle()})
    overview<-shiny::reactive({check_scope(header());p<-file.path(base(),'overview.rds');shiny::validate(shiny::need(file.exists(p),'Prepare overview display sidecars for this release.'));x<-translation_cached_read(p);check_scope(x);x})
    store<-shiny::reactive({bundle();translation_cached_read(file.path(base(),'counts.rds'))})
    mapping<-shiny::reactive({
      p<-if(is.null(input$mapping))file.path(base(),'run_map.csv') else input$mapping$datapath
      as.data.frame(data.table::fread(p,colClasses='character',na.strings=c('','NA')))
    })
    custom_pairs_path<-translation_option(browser_options, 'translation_pairs_file')
    custom_pairs<-!is.null(custom_pairs_path)&&length(custom_pairs_path)&&nzchar(custom_pairs_path)
    pairs<-shiny::reactive({
      bundle()
      if(custom_pairs) {
        if(!is.null(input$mapping))stop('This cohort uses translation_pairs_file. Rebuild that object with your reviewed Run mapping to change pairing.')
        p<-translation_cached_read(path.expand(custom_pairs_path))
        if(!identical(p$species,bundle()$species))stop('Supplied differential cohort and atlas species differ.')
        if(!identical(dimnames(p$Ribo),dimnames(p$RNA)))stop('Supplied paired count identities differ.')
        if(!is.null(rc_access_context()))stop('Custom paired files require an explicitly scoped application; they are disabled in access-controlled sessions.')
        translation_attach_pair_qc(p,qc_metadata())
      } else translation_attach_pair_qc(translation_pair_store(store(),mapping()),qc_metadata())
    })
    # Tab id of the current mode; old label strings are accepted as aliases (translation_mode_id()).
    mode<-shiny::reactive(translation_mode_id(input$mode))
    gene_choices<-shiny::reactive({b<-bundle();labels<-ifelse(is.na(b$genes$symbol)|!nzchar(b$genes$symbol),b$genes$gene_id,paste0(b$genes$symbol,' · ',b$genes$gene_id))
      stats::setNames(b$genes$gene_id,labels)})
    # Term picker: with function products, scored terms sorted by novel predictions (Primary and better).
    term_choices<-shiny::reactive({fn<-functions()
      if(!is.null(fn))return(c('Selected gene'='',translation_term_choices(fn)))
      terms<-go_bundle()$terms;c('Selected gene'='',stats::setNames(terms$GO_ID,paste(terms$GO_name,terms$GO_ID)))})
    # Server-side selectize: a value is shown only if its option is sent with it, so choices go along.
    select_gene<-function(g){shiny::updateSelectizeInput(session,'gene',choices=gene_choices(),selected=g,server=TRUE)}
    fn_view<-shiny::reactive({v<-input$fn_view;if(is.null(v)||!v%in%names(translation_functions_views()))'term' else v})
    gene_initialized<-shiny::reactiveVal(NULL);go_initialized<-shiny::reactiveVal(NULL)
    shiny::observeEvent(list(input$species,input$mode),{
      shiny::req(input$mode,input$species)
      if(mode()%in%c('atlas','about'))return()
      if(!identical(gene_initialized(),base())) {
        b<-bundle()
        shiny::updateSelectizeInput(session,'gene',choices=gene_choices(),selected=if('ATF4'%in%b$genes$symbol)b$genes$gene_id[match('ATF4',b$genes$symbol)] else b$genes$gene_id[1],server=TRUE)
        ctx<-colnames(b$TE);shiny::updateSelectizeInput(session,'contexts',choices=ctx,selected=ctx,server=TRUE)
        gene_initialized(base())
      }
      if(mode()=='functions'&&!identical(go_initialized(),base())) {
        shiny::updateSelectizeInput(session,'pathway',choices=term_choices(),server=TRUE);go_initialized(base())
      }
    })
    pair_metadata<-shiny::reactive({
      shiny::req(mode()=='contrasts')
      if(custom_pairs||!is.null(input$mapping)||is.null(qc_metadata()))return(pairs()$units)
      qc_metadata()$units
    })
    shiny::observeEvent(pair_metadata(),{
      u<-pair_metadata();studies<-sort(unique(u$study[!is.na(u$study)&nzchar(u$study)]))
      has_contrast<-vapply(studies,function(s)length(unique(u$condition[u$study==s & !is.na(u$condition)]))>1L,logical(1))
      shiny::updateSelectInput(session,'study',choices=c('All studies'='__all__',stats::setNames(studies,studies)),selected=if(any(has_contrast))studies[which(has_contrast)[1]] else studies[1])
    })
    study_units<-shiny::reactive({shiny::req(input$study);u<-pair_metadata();if(input$study!='__all__')u<-u[!is.na(u$study)&u$study==input$study,,drop=FALSE];if(!'context'%in%names(u))u$context<-'Unspecified';u})
    preselect<-shiny::reactiveValues(context=NULL,reference=NULL,comparison=NULL)  # from Gene card D
    shiny::observeEvent(study_units(),{u<-study_units();cs<-sort(unique(u$context));cs<-cs[!is.na(cs)&nzchar(cs)]
      sel<-if(!is.null(preselect$context)&&preselect$context%in%c('__all__',cs))preselect$context else if(length(cs)==1L)cs else '__all__'
      shiny::updateSelectInput(session,'cohort_context',choices=c('All contexts'='__all__',stats::setNames(cs,cs)),selected=sel)})
    context_units<-shiny::reactive({u<-study_units();if(!is.null(input$cohort_context)&&input$cohort_context!='__all__')u<-u[!is.na(u$context)&u$context==input$cohort_context,,drop=FALSE];u})
    # QA6-01: an invalid or blank cutoff is a validation message, never an error inside an observer
    # (stop() there ended the session: edits were accepted but nothing recomputed again)
    r2_problem<-shiny::reactive(translation_r2_cutoff_problem(input$pair_r2_min,enabled=isTRUE(input$pair_qc)))
    eligible_units<-shiny::reactive({p<-r2_problem();shiny::validate(shiny::need(is.null(p),p))
      translation_filter_pair_qc(context_units(),minimum=if(is.null(input$pair_r2_min)).188 else input$pair_r2_min,enabled=isTRUE(input$pair_qc),include_unscored=isTRUE(input$include_unscored))})
    shiny::observeEvent(list(eligible_units(),input$all_units),{
      u<-eligible_units();if(isTRUE(input$all_units))return()
      selected<-shiny::isolate(input$units);selected<-intersect(selected,u$biosample_id)
      shiny::updateSelectizeInput(session,'units',choices=stats::setNames(u$biosample_id,paste(u$biosample_id,u$condition,u$context,sep=' · ')),selected=selected,server=TRUE)
    })
    selected_units<-shiny::reactive({u<-eligible_units();if(isTRUE(input$all_units))return(u);shiny::req(input$units);u[u$biosample_id %in% input$units,,drop=FALSE]})
    # QA4-11: say which filter removed the pairs
    output$unit_count<-shiny::renderUI({u<-eligible_units();shiny::p(translation_qc_explain(context_units(),u,minimum=input$pair_r2_min,enabled=isTRUE(input$pair_qc),include_unscored=isTRUE(input$include_unscored)),' Biological replicates stay separate.',
      shiny::br(),translation_qc_arm_counts(context_units(),u))})
    # QA4-11: Run only when both arms have selected profiles; export only for a current fit
    # QA6-02: review confirmations are bound to the exact cohort/contrast they were given for
    review_key<-shiny::reactive({u<-tryCatch(selected_units(),error=function(e)data.frame());
      translation_review_key(input$species,input$study,input$cohort_context,input$reference,input$comparison,u,input$mapping$name)})
    reviewed_for<-shiny::reactiveValues(replication=NULL,paired=NULL)
    shiny::observeEvent(input$replication,reviewed_for$replication<-if(isTRUE(input$replication))shiny::isolate(review_key()) else NULL)
    shiny::observeEvent(input$paired,reviewed_for$paired<-if(isTRUE(input$paired))shiny::isolate(review_key()) else NULL)
    shiny::observeEvent(review_key(),{k<-review_key()
      if(!is.null(reviewed_for$replication)&&!identical(reviewed_for$replication,k)){reviewed_for$replication<-NULL;shiny::updateCheckboxInput(session,'replication',value=FALSE)}
      if(!is.null(reviewed_for$paired)&&!identical(reviewed_for$paired,k)){reviewed_for$paired<-NULL;shiny::updateCheckboxInput(session,'paired',value=FALSE)}
    },ignoreInit=TRUE)
    review_current<-shiny::reactive(list(replication=isTRUE(input$replication)&&identical(reviewed_for$replication,review_key()),
                                         paired=isTRUE(input$paired)&&identical(reviewed_for$paired,review_key())))
    fit_ready<-shiny::reactive({
      p<-if(isTRUE(input$pair_qc))translation_r2_cutoff_problem(input$pair_r2_min) else NULL
      if(!is.null(p))return(list(ok=FALSE,reason=paste('Run disabled:',p)))
      u<-tryCatch(selected_units(),error=function(e)data.frame())
      av<-tryCatch(eligible_units()$condition,error=function(e)NULL)
      r<-translation_fit_ready(u,input$reference,input$comparison,available=av)
      if(!isTRUE(r$ok)||isTRUE(input$descriptive))return(r)
      translation_inference_ready(u,input$reference,input$comparison,review_current()$replication)
    })
    shiny::observe(shiny::updateActionButton(session,'fit',disabled=!isTRUE(fit_ready()$ok)))
    output$fit_gate<-shiny::renderUI({r<-fit_ready();if(!isTRUE(r$ok))shiny::p(class='text-warning',r$reason)})
    shiny::observeEvent(eligible_units(),{
      cs<-sort(unique(eligible_units()$condition));cs<-cs[!is.na(cs)&nzchar(cs)]
      if(!length(cs)){shiny::updateSelectInput(session,'reference',choices=character(),selected=character());shiny::updateSelectInput(session,'comparison',choices=character(),selected=character());return()}
      ref<-if('WT'%in%cs)'WT' else cs[1];cmp<-head(setdiff(cs,ref),1)
      if(!is.null(preselect$reference)&&all(c(preselect$reference,preselect$comparison)%in%cs)){ref<-preselect$reference;cmp<-preselect$comparison
        preselect$context<-NULL;preselect$reference<-NULL;preselect$comparison<-NULL}
      shiny::updateSelectInput(session,'reference',choices=cs,selected=ref)
      shiny::updateSelectInput(session,'comparison',choices=cs,selected=cmp)
    })
    output$status<-shiny::renderUI({
      if(!nrow(index))return(shiny::p('No Translation dataset configured. Set translation_data_dir or RIBOCRYPT_TRANSLATION_DIR.'))
      b<-header();check_scope(b);shiny::p(paste(b$genes,'genes ·',b$contexts,'contexts'),shiny::br(),paste('Species:',b$species))
    })
    output$overview_summary<-shiny::renderUI({
      shiny::req(mode()=='atlas');x<-overview();labels<-c(curated_pairs='Curated assay pairs',count_ready_pairs='Pairs with counts',atlas_pairs='Atlas pairs',contexts='Contexts',studies='Atlas studies')
      cards<-lapply(names(labels),function(key)shiny::div(class='translation-overview-card',shiny::strong(format(x$counts[[key]],big.mark=',')),labels[[key]]))
      shiny::tagList(shiny::h4(paste(x$species,'matched RNA/Ribo data')),shiny::div(class='translation-overview-cards',cards),
        shiny::p('Curated correspondence is metadata-supported; exact biological material is not established for every pair. Counts-ready pairs pass additional pairing, CDS and context-support gates before atlas inclusion.'),
        shiny::p(paste('Reference atlas:',x$counts[['atlas_pairs']],'pairs; minimum CLR-count R²',x$reference_cutoff,'. Differential QC filters narrow this available cohort; they do not rebuild the saved GO reference.')))
    })
    # About tab: release facts, pipeline and tier calibration; the full method text (Methods card) is
    # collapsed below it. Facts, GO version and calibration are shown once, in the About panel.
    output$about<-shiny::renderUI({
      shiny::req(mode()=='about');h<-header();check_scope(h)
      rel<-translation_read_json(file.path(base(),'release.json'))
      man<-translation_read_json(file.path(base(),'function_manifest.json'))
      ov<-file.path(base(),'overview.rds');counts<-if(file.exists(ov)){x<-translation_cached_read(ov);check_scope(x);x$counts} else NULL
      go<-rel$go_snapshot %||% man$go_snapshot
      facts<-translation_about_facts(rel,man,h,counts,base(),translation_go_source_date(go))
      translation_about_ui(facts,translation_tier_calibration(base()),man$tier_counts,shiny::uiOutput(session$ns('methods_card')))
    })
    output$methods_card<-shiny::renderUI({
      shiny::req(mode()=='about');check_scope(header())
      translation_methods_card(NULL,NULL,open=FALSE,footer=FALSE,title='Full method text')
    })
    shiny::observeEvent(input$to_about,shiny::updateTabsetPanel(session,'mode',selected='about'))
    output$overview_qc<-plotly::renderPlotly({
      shiny::req(mode()=='atlas');x<-overview();z<-x$pairs;z<-z[is.finite(z$matched_R2),];z$cohort<-ifelse(z$included_in_primary,'In reference atlas','Outside reference atlas')
      plotly::plot_ly(z,x=~matched_R2,color=~cohort,type='histogram',nbinsx=35) |>
        plotly::layout(barmode='overlay',xaxis=list(title='Matched RNA–Ribo R² (CLR counts)'),yaxis=list(title='Pairs'),shapes=list(list(type='line',x0=x$reference_cutoff,x1=x$reference_cutoff,y0=0,y1=1,yref='paper',line=list(dash='dash',color='gray'))))
    })
    output$overview_coverage<-plotly::renderPlotly({
      shiny::req(mode()=='atlas');x<-overview();z<-head(x$contexts[order(-x$contexts$n_pairs),],12)
      plotly::plot_ly(z,x=~n_pairs,y=~profile_context,type='bar',orientation='h',text=~paste(n_studies,'studies')) |>
        plotly::layout(xaxis=list(title='Atlas pairs'),yaxis=list(title='Top contexts',autorange='reversed'),margin=list(l=140))
    })
    output$overview_exclusions<-rc_render_table(rc_table({shiny::req(mode()=='atlas');overview()$exclusions},page_length=6L))
    output$match_summary<-shiny::renderUI({
      u<-selected_units();shiny::p(translation_contrast_count_text(u,input$reference,input$comparison),shiny::br(),
        if(custom_pairs)'This cohort comes from your paired-count object. Confirm independent biological replication and material identity before inference.' else 'The supplied atlas mapping is metadata-supported; shared biological material has not been established. Confirm replication and material identity before inferential paired analysis.',
        translation_balance_ui(translation_context_balance(u,input$reference,input$comparison)))
    })
    output$pairs<-rc_render_table({u<-selected_units();rc_table(u,page_length=5L)})
    active_key<-shiny::reactiveVal(NULL)
    result<-shiny::reactiveVal(NULL);fit_message<-shiny::reactiveVal('Select a study and a precomputed contrast (listed in the sidebar), then press Show precomputed contrast.')
    selected_gene<-shiny::reactiveVal(NULL)
    # Precomputed only (Håkon 2026-12-12): the server never fits a model live. A contrast is shown
    # when the release holds its result (fit_cache/<key>.rds, listed in descriptive_precompute_audit.csv);
    # any other request gets a 'not precomputed in this release' note. Nothing is written to the release.
    output$precomputed_list<-shiny::renderUI({
      shiny::req(mode()=='contrasts');rc_access_check()
      translation_precomputed_list_ui(translation_precomputed_contrasts(base(),input$study,input$cohort_context))
    })
    shiny::observeEvent(input$fit,{
      rc_access_check();result(NULL)
      tryCatch({
        u<-selected_units();u<-u[u$condition %in% c(input$reference,input$comparison),,drop=FALSE]
        ready<-translation_fit_ready(u,input$reference,input$comparison);if(!isTRUE(ready$ok))stop(ready$reason)
        if(!isTRUE(input$descriptive)){inf<-translation_inference_ready(u,input$reference,input$comparison,review_current()$replication);if(!isTRUE(inf$ok))stop(inf$reason)}
        if(!isTRUE(input$descriptive)&&(!isTRUE(input$replication)||any(table(factor(u$condition,levels=c(input$reference,input$comparison)))<2L)))stop('Confirm at least two independent biological units per condition before inference.')
        if(!isTRUE(input$descriptive) && length(unique(u$context))>1L)stop('Select a single biological context before differential inference.')
        cacheable<-!custom_pairs&&is.null(input$mapping)&&is.null(rc_access_context())
        if(!cacheable)stop(translation_not_precomputed_text(custom=TRUE))
        p<-pairs()
        payload<-list(Ribo=p$Ribo[,u$biosample_id,drop=FALSE],RNA=p$RNA[,u$biosample_id,drop=FALSE],units=u,
                      reference=input$reference,comparison=input$comparison,descriptive=input$descriptive,cacheable=cacheable,
                      reviewed_replication=review_current()$replication,paired=review_current()$paired,batch=if(length(unique(u$study))>1L)'study' else NULL,genes=p$genes,count_region=p$count_region)
        payload$source_key<-digest::digest(list(payload,source=bundle()$source_run,reference=p$reference,engine=translation_fit_engine()),algo='sha256')
        active_key(payload$source_key);selected_gene(NULL)
        ans<-translation_precomputed_result(base(),payload$source_key)
        if(is.null(ans))stop(translation_not_precomputed_text())
        result(ans);fit_message('Loaded precomputed contrast.')
      },error=function(e)fit_message(conditionMessage(e)))
    })
    # Any change of cohort or contrast settings invalidates the shown fit (QA4-11: no stale export)
    shiny::observeEvent(list(input$species,input$mapping,input$pair_qc,input$pair_r2_min,input$include_unscored,input$study,input$cohort_context,
                             input$all_units,input$units,input$reference,input$comparison,input$descriptive,input$replication,input$paired),{active_key(NULL);result(NULL)},ignoreInit=TRUE)
    output$download_ui<-shiny::renderUI(translation_download_control(session$ns('download'),!is.null(result())))
    output$fit_status<-shiny::renderUI({r<-result();shiny::tagList(if(!is.null(r))translation_scope_note('study',translation_result_scope(r)),if(!is.null(r))shiny::p(shiny::strong(translation_direction_label(r))),shiny::p(fit_message()))})
    filtered<-shiny::reactive({
      rc_access_check();r<-result();shiny::req(r);z<-r$table;eff<-translation_effect_cutoff(input$effect)
      z$Evidence<-if(r$descriptive)ifelse(abs(z$deltaTE)>=eff,'Effect filter passed','Below effect filter') else
        ifelse(!is.na(z$FDR)&z$FDR<=input$fdr&abs(z$deltaTE)>=eff,'Differential TE','Other / insufficient evidence')
      z
    })
    output$differential<-plotly::renderPlotly({
      z<-filtered();r<-result();p<-plotly::plot_ly(z,x=~RNA_log2FC,y=~Ribo_log2FC,key=~gene_id,type='scattergl',mode='markers',color=~Evidence,
        text=~paste(symbol,gene_id,'ΔTE:',signif(deltaTE,3),'FDR:',translation_fdr_text(FDR,r$descriptive)),hoverinfo='text',source=session$ns('dte'))
      plotly::event_register(plotly::layout(p,xaxis=list(title=paste0('RNA log₂ fold change (',r$comparison,' / ',r$reference,')')),
        yaxis=list(title=paste0('Ribo log₂ fold change (',r$comparison,' / ',r$reference,')')),
        shapes=list(list(type='line',xref='x',yref='y',x0=-15,y0=-15,x1=15,y1=15,line=list(dash='dash',color='gray')))),'plotly_click')
    })
    click_event<-shiny::reactive({shiny::req(result());plotly::event_data('plotly_click',source=session$ns('dte'))})
    shiny::observeEvent(click_event(),{e<-click_event();if(!is.null(e$key))selected_gene(e$key[1])})
    output$differential_table<-rc_render_table(rc_table(translation_display_table(filtered(),result()$descriptive),selection='single',page_length=10L))
    shiny::observeEvent(input$differential_table_rows_selected,{i<-input$differential_table_rows_selected;if(length(i))selected_gene(filtered()$gene_id[i[1]])})
    current_gene<-shiny::reactive({if(!is.null(selected_gene()) && mode()=='contrasts')selected_gene() else input$gene})
    output$selected_effect<-shiny::renderUI({
      r<-result();g<-current_gene();shiny::req(r,g);z<-r$table[r$table$gene_id==g,,drop=FALSE];shiny::req(nrow(z)==1)
      # Use a validated study-specific experiment when it is available.
      u<-r$units;exp<-if('ribo_experiment'%in%names(u))u$ribo_experiment[1] else ''
      link<-if(nzchar(exp))make_rc_url(gene_id=g,exp=exp,host=getHostFromURL(session),plot_on_start=TRUE) else NULL
      shiny::tagList(shiny::strong(paste(z$symbol,g)),shiny::p(translation_effect_text(z,r$descriptive)),
        shiny::p(r$normalization,paste('Regions:',r$regions)),if(!is.null(link))shiny::a('Open footprints in RiboCrypt',href=link,target='_blank'))
    })
    output$replicates<-plotly::renderPlotly({
      r<-result();g<-current_gene();shiny::req(r,g,g%in%rownames(r$normalized_RNA));u<-r$units
      z<-data.frame(biosample_id=rep(u$biosample_id,2),condition=rep(u$condition,2),assay=rep(c('RNA','Ribo'),each=nrow(u)),
        value=log2(c(r$normalized_RNA[g,],r$normalized_Ribo[g,])+.5))
      plotly::plot_ly(z,x=~condition,y=~value,color=~assay,text=~biosample_id,type='scatter',mode='markers') |>
        plotly::layout(yaxis=list(title='Assay-normalized abundance, log₂(count + 0.5)'))
    })
    output$download<-shiny::downloadHandler(filename=function()'differential_TE.csv',content=function(file){rc_access_check(capability='download');if(is.null(result()))stop('Run a differential fit for the current settings first.');data.table::fwrite(filtered(),file)})
    # QA6-11: the field shows the number of neighbours actually displayed (5-100)
    shiny::observeEvent(input$n_neighbours,{n<-translation_neighbour_count(input$n_neighbours);if(!identical(as.numeric(input$n_neighbours),as.numeric(n)))shiny::updateNumericInput(session,'n_neighbours',value=n)},ignoreNULL=FALSE,ignoreInit=TRUE)
    # QA6-12: one scoped empty state (the table); the chart and network stay empty silently
    neighbours_try<-shiny::reactive({shiny::req(mode()=='partners');rc_access_check();shiny::req(input$gene,input$contexts)
      tryCatch(list(rows=translation_neighbours(bundle(),input$gene,input$contexts,translation_neighbour_count(input$n_neighbours)),message=NULL),error=function(e)list(rows=NULL,message=conditionMessage(e)))})
    neighbours<-shiny::reactive({x<-neighbours_try();shiny::req(is.null(x$message));x$rows})
    output$atlas_note<-shiny::renderUI({shiny::req(mode()=='partners');b<-bundle();shiny::tagList(translation_scope_note('atlas',paste(length(input$contexts),'selected contexts')),shiny::p('Explore coordinated and opposing translation patterns across cell types and tissues. Neighbours reflect the selected contexts; GO predictions use the full reference atlas.'),shiny::tags$details(shiny::tags$summary('Method and data source'),shiny::p(translation_te_method_text()),shiny::p(translation_neighbour_method_text()),shiny::p(paste0('Pooling: ',b$pooling),shiny::br(),paste('Source release:',basename(b$source_run))),shiny::p(translation_method_reference())))})
    output$neighbours<-rc_render_table({x<-neighbours_try();shiny::validate(shiny::need(is.null(x$message),x$message));rc_table(x$rows,page_length=10L)})
    output$profiles<-plotly::renderPlotly({
      shiny::req(mode()=='partners');b<-bundle();n<-neighbours();ids<-c(input$gene,head(n$gene_id,5));x<-b$TE[ids,input$contexts,drop=FALSE]
      x<-x-rowMeans(x)
      z<-data.frame(gene_id=rep(rownames(x),ncol(x)),context=rep(colnames(x),each=nrow(x)),value=as.vector(x))
      z$gene<-b$genes$symbol[match(z$gene_id,b$genes$gene_id)];missing<-is.na(z$gene)|!nzchar(z$gene);z$gene[missing]<-z$gene_id[missing]
      plotly::plot_ly(z,x=~context,y=~value,color=~gene,type='scatter',mode='lines+markers') |>
        plotly::layout(yaxis=list(title='Compositional TE, centered per gene'),xaxis=list(title='Context',tickangle=-45))
    })
    output$network<-plotly::renderPlotly({
      n<-neighbours();shiny::req(nrow(n)>0);angles<-seq(0,2*pi,length.out=nrow(n)+1)[-1]
      x<-cos(angles);y<-sin(angles)
      edges<-data.frame(x=as.vector(rbind(0,x,NA)),y=as.vector(rbind(0,y,NA)))
      p<-plotly::plot_ly(edges,x=~x,y=~y,type='scatter',mode='lines',hoverinfo='skip',line=list(color='lightgray'),showlegend=FALSE)
      nodes<-data.frame(x=c(0,x),y=c(0,y),label=c(input$gene,ifelse(is.na(n$symbol),n$gene_id,n$symbol)),rho=c(1,n$TE_rho),gene_id=c(input$gene,n$gene_id))
      plotly::add_trace(p,data=nodes,x=~x,y=~y,type='scatter',mode='markers',inherit=FALSE,color=~rho,colors=c('#3b6fb6','#f6f6f6','#d84a3a'),text=~paste(label,'signed TE rho:',signif(rho,3)),hoverinfo='text',showlegend=FALSE) |>
        plotly::layout(xaxis=list(visible=FALSE),yaxis=list(visible=FALSE,scaleanchor='x'))
    })
    # Function products of schema v1 (NULL on older releases: the old view stays).
    functions<-shiny::reactive({check_scope(header());translation_functions_read(base())})
    fn_filters<-shiny::reactive(list(novel_only=if(is.null(input$fn_novel_only))TRUE else isTRUE(input$fn_novel_only),
      strict=isTRUE(input$fn_strict),min_tier=if(is.null(input$fn_tier)||!nzchar(input$fn_tier))'primary' else input$fn_tier,
      include_moderate=isTRUE(input$fn_moderate),unannotated_only=isTRUE(input$fn_unannotated)))
    output$functions_controls<-shiny::renderUI({
      shiny::req(mode()=='functions');fn<-functions()
      if(is.null(fn))return(shiny::div(class='alert alert-info',translation_functions_needs_release_note()))
      t<-translation_function_tiers()[1:4,];f<-shiny::isolate(fn_filters())
      shiny::tagList(shiny::fluidRow(
        shiny::column(3,shiny::checkboxInput(session$ns('fn_novel_only'),'Novel only (not in the GO snapshot)',f$novel_only)),
        shiny::column(3,shiny::checkboxInput(session$ns('fn_strict'),'Strict novel (no broader or similar term annotated)',f$strict)),
        shiny::column(4,shiny::selectInput(session$ns('fn_tier'),'Evidence tier',choices=stats::setNames(t$tier,paste(t$label,'and better')),selected=f$min_tier)),
        shiny::column(6,shiny::checkboxInput(session$ns('fn_moderate'),'Also show moderately predictable terms (held-out TE AUROC 0.7-0.8)',f$include_moderate)),
        shiny::column(4,shiny::conditionalPanel(condition="input.pathway && input.pathway !== ''",ns=session$ns,
          shiny::checkboxInput(session$ns('fn_unannotated'),'GO-unannotated genes only',f$unannotated_only))),
        shiny::column(2,shiny::downloadButton(session$ns('functions_download'),'CSV'))),
        shiny::tags$details(shiny::tags$summary(paste('Evidence tiers; GO snapshot:',if(is.null(fn$manifest$go_snapshot))'unknown' else fn$manifest$go_snapshot)),
          shiny::tags$ul(lapply(seq_len(nrow(translation_function_tiers())),function(i){x<-translation_function_tiers()[i,];shiny::tags$li(shiny::strong(x$label),': ',x$definition)})),
          shiny::p('Novel = the gene-term pair is absent from this GO snapshot, not unknown to the literature. Ranks are not probabilities.')))
    })
    candidates<-shiny::reactive({
      shiny::req(mode()=='functions');rc_access_check();fn<-functions()
      if(!is.null(fn)) {
        f<-fn_filters()
        if(!is.null(input$pathway)&&nzchar(input$pathway))return(translation_term_candidates(fn,input$pathway,f$novel_only,f$strict,f$min_tier,unannotated_only=f$unannotated_only))
        shiny::req(input$gene);return(translation_gene_functions(fn,input$gene,f$novel_only,f$strict,f$min_tier,include_moderate=f$include_moderate))
      }
      b<-go_bundle();z<-if(isTRUE(input$broad))b$candidates else b$retained
      if(!is.null(input$pathway)&&nzchar(input$pathway))z<-z[z$GO_ID==input$pathway,] else {shiny::req(input$gene);z<-z[z$gene_id==input$gene,]}
      z
    })
    candidates_table<-shiny::reactive({
      z<-candidates();fn<-functions()
      if(!is.null(fn))return(translation_functions_display(z,fn))
      z<-as.data.frame(z);cols<-intersect(c('symbol','gene_id','GO_name','GO_ID','TE_rank','TE_percentile','RNA_percentile','term_TE_AUROC','term_RNA_AUROC','TE_mean_abs_rho','all_models_pass'),names(z));z[,cols,drop=FALSE]
    })
    output$candidates<-rc_render_table({z<-candidates_table();fn<-functions()
      empty<-if(is.null(fn))translation_go_empty_message(input$broad,input$pathway) else {f<-fn_filters();translation_functions_empty_message(f$min_tier,f$novel_only,f$strict)}
      shiny::validate(shiny::need(nrow(z)>0,empty));rc_table(z,selection='single',page_length=10L)})
    output$functions_download<-shiny::downloadHandler(filename=function()'translation_function_suggestions.csv',content=function(file){
      rc_access_check(capability='download');fn<-functions();if(is.null(fn))stop(translation_functions_needs_release_note())
      f<-fn_filters();translation_functions_write_csv(candidates_table(),fn,c(list(gene=if(nzchar(input$pathway%||%''))'' else input$gene,term=input$pathway%||%''),f),file)})
    shiny::observeEvent(input$candidates_rows_selected,{i<-input$candidates_rows_selected;if(length(i)){g<-candidates()$gene_id[i[1]];select_gene(g)}})
    # ---- All novel sub-view: stored rows only, filtered in R, paged server-side (rc_render_table).
    an_filters<-shiny::reactive(list(min_tier=if(is.null(input$an_tier)||!nzchar(input$an_tier))'primary' else input$an_tier,
      max_q=if(is.null(input$an_max_q)||identical(input$an_max_q,'any'))NA_real_ else as.numeric(input$an_max_q),
      strict=isTRUE(input$an_strict),unannotated_only=isTRUE(input$an_unannotated),
      collapse=if(is.null(input$an_collapse))TRUE else isTRUE(input$an_collapse),include_moderate=isTRUE(input$an_moderate)))
    all_novel<-shiny::reactive({
      shiny::req(mode()=='functions',fn_view()=='all_novel');rc_access_check();fn<-functions()
      shiny::validate(shiny::need(!is.null(fn),translation_functions_needs_release_note()))
      f<-an_filters()
      translation_all_novel(fn,f$min_tier,f$strict,f$unannotated_only,f$include_moderate,f$max_q,f$collapse)
    })
    output$all_novel_summary<-shiny::renderUI({z<-all_novel();shiny::span(class='translation-all-novel-summary',translation_all_novel_summary(z,an_filters()$min_tier))})
    output$all_novel<-rc_render_table({z<-all_novel();f<-an_filters()
      shiny::validate(shiny::need(nrow(z)>0,translation_functions_empty_message(f$min_tier,TRUE,f$strict)))
      d<-translation_all_novel_display(z,functions(),reports=translation_reports_read(reports_dir),report_input=session$ns('report_open'))
      rc_table(d,selection='single',page_length=15L,escape=setdiff(names(d),c('Gene GO annotation','Report')))})
    # Report modal: the key comes from the client, so it is only looked up in the (gated) reports table.
    shiny::observeEvent(input$report_open,{rc_access_check();k<-input$report_open
      shiny::req(is.character(k),length(k)==1L,nchar(k)<=200L)
      r<-translation_reports_read(reports_dir);shiny::req(!is.null(r))
      r<-r[r$report_key==k&r$verdict%in%translation_report_verdicts()];shiny::req(nrow(r)==1L)
      shiny::showModal(translation_report_modal(r))})
    shiny::observeEvent(input$all_novel_rows_selected,{i<-input$all_novel_rows_selected;z<-all_novel();shiny::req(length(i)==1L,i<=nrow(z))
      select_gene(z$gene_id[i]);shiny::updateTabsetPanel(session,'mode',selected='gene')})
    shiny::observeEvent(input$an_preset_robust,{shiny::updateSelectInput(session,'an_tier',selected='robust');shiny::updateCheckboxInput(session,'an_unannotated',value=FALSE)})
    shiny::observeEvent(input$an_preset_unannotated,{shiny::updateSelectInput(session,'an_tier',selected='primary');shiny::updateCheckboxInput(session,'an_unannotated',value=TRUE)})
    output$all_novel_download<-shiny::downloadHandler(filename=function()'translation_all_novel_predictions.csv',content=function(file){
      rc_access_check(capability='download');fn<-functions();if(is.null(fn))stop(translation_functions_needs_release_note())
      f<-an_filters();z<-translation_all_novel(fn,f$min_tier,f$strict,f$unannotated_only,f$include_moderate,f$max_q,f$collapse)
      translation_functions_write_csv(translation_all_novel_display(z,fn,html=FALSE,reports=translation_reports_read(reports_dir)),fn,c(list(view='all_novel'),f),file)})
    # ---- Term benchmark sub-view: stored term AUROCs; a click opens the term in By term.
    output$term_performance<-plotly::renderPlotly({shiny::req(mode()=='functions',fn_view()=='benchmark');fn<-functions()
      p<-if(!is.null(fn)) {z<-translation_term_benchmark(fn)
        plotly::plot_ly(z,x=~RNA_AUROC,y=~TE_AUROC,color=~family,colors=c(Predictable='#2f6db3',Moderate='#9aa5b1'),customdata=~GO_ID,
          text=~paste0(GO_name,' (',GO_ID,')<br>members: ',n_members,'<br>novel predictions (Primary+): ',n_novel),hoverinfo='text',type='scattergl',mode='markers')
      } else {z<-go_bundle()$terms;plotly::plot_ly(z,x=~RNA_AUROC,y=~TE_AUROC,customdata=~GO_ID,text=~paste(GO_name,GO_ID,'members:',n_genes),type='scattergl',mode='markers')}
      p<-plotly::layout(p,xaxis=list(title='RNA leave-one-gene-out AUROC'),yaxis=list(title='TE leave-one-gene-out AUROC'),shapes=list(list(type='line',x0=0,y0=0,x1=1,y1=1,line=list(dash='dash',color='gray'))))
      htmlwidgets::onRender(p,sprintf("function(el){el.on('plotly_click',function(d){var p=d&&d.points&&d.points[0];if(p&&p.customdata&&window.Shiny)Shiny.setInputValue('%s',String(p.customdata),{priority:'event'});});}",session$ns('benchmark_term')))})
    shiny::observeEvent(input$benchmark_term,{g<-input$benchmark_term;shiny::req(length(g)==1L,g%in%term_choices())
      shiny::updateSelectizeInput(session,'pathway',choices=term_choices(),selected=g,server=TRUE)
      shinyWidgets::updateRadioGroupButtons(session,'fn_view',selected='term')})
    members_term<-shiny::reactive({
      term<-input$pathway
      if(is.null(term)||!nzchar(term)){z<-candidates();shiny::req(nrow(z)>0);term<-z$GO_ID[1]}
      term
    })
    term_members<-shiny::reactive({shiny::req(mode()=='functions');fn<-functions();shiny::req(!is.null(fn));translation_term_members(fn,members_term())})
    output$members_frame<-shiny::renderUI({
      shiny::req(mode()=='functions')
      if(is.null(functions()))return(rc_table_output(session$ns('members')))
      m<-term_members()
      shiny::tags$details(class='translation-known-members',shiny::tags$summary(translation_term_members_summary(m)),rc_table_output(session$ns('members')))
    })
    output$members<-rc_render_table({
      shiny::req(mode()=='functions')
      if(!is.null(functions()))return(rc_table(translation_term_members_display(term_members()),page_length=10L))
      b<-go_bundle();term<-members_term()
      m<-b$memberships[b$memberships$GO_ID==term,];m$status<-'Known GO member';rc_table(m,page_length=10L)
    })
    # ---- Gene tab (DESIGN 2.2): stored products + rho of the gene against a few rows of the stored matrices.
    gene_in_atlas<-shiny::reactive({shiny::req(mode()=='gene',input$gene);rc_access_check();input$gene%in%rownames(bundle()$TE)})
    gene_filters<-shiny::reactive(list(novel_only=if(is.null(input$gene_fn_novel_only))TRUE else isTRUE(input$gene_fn_novel_only),
      strict=isTRUE(input$gene_fn_strict),min_tier=if(is.null(input$gene_fn_tier)||!nzchar(input$gene_fn_tier))'primary' else input$gene_fn_tier,
      include_moderate=isTRUE(input$gene_fn_moderate)))
    gene_has_products<-shiny::reactive({shiny::req(mode()=='gene');!is.null(functions())})
    output$gene_view<-shiny::renderUI({
      shiny::req(mode()=='gene');ns<-session$ns
      if(!gene_in_atlas())return(shiny::div(class='alert alert-info translation-gene-outside',
        translation_gene_outside_atlas_message(input$gene,nrow(bundle()$TE))))
      card_b<-shiny::tagList(shiny::h4('Co-moving partners'),
        shiny::p(class='text-muted',style='font-size:12px;','Top 10 coordinated and top 5 opposing genes by TE_rho over all atlas contexts; RNA_rho is the same score on RNA profiles.'),
        rc_table_output(ns('gene_partners')))
      if(!gene_has_products())return(shiny::tagList(shiny::div(class='alert alert-info translation-gene-needs-release',translation_gene_needs_release_note()),card_b))
      t<-translation_function_tiers()[1:4,];f<-shiny::isolate(gene_filters())
      shiny::tagList(shiny::uiOutput(ns('gene_header')),shiny::uiOutput(ns('gene_tiles')),
        shiny::h4('Predicted functions'),
        shiny::fluidRow(
          shiny::column(3,shiny::checkboxInput(ns('gene_fn_novel_only'),'Novel only (not in the GO snapshot)',f$novel_only)),
          shiny::column(4,shiny::checkboxInput(ns('gene_fn_strict'),'Strict novel (no broader or similar term annotated)',f$strict)),
          shiny::column(5,shiny::selectInput(ns('gene_fn_tier'),'Evidence tier',choices=stats::setNames(t$tier,paste(t$label,'and better')),selected=f$min_tier)),
          shiny::column(12,shiny::checkboxInput(ns('gene_fn_moderate'),'Also show moderately predictable terms (held-out TE AUROC 0.7-0.8)',f$include_moderate))),
        rc_table_output(ns('gene_functions')),shiny::uiOutput(ns('gene_term_detail_frame')),
        card_b,
        shiny::h4('Translation across contexts'),shiny::uiOutput(ns('gene_contexts_text')),
        plotly::plotlyOutput(ns('gene_contexts'),height='360px'),
        shiny::uiOutput(ns('gene_contrasts_frame')))
    })
    gene_tiles<-shiny::reactive({shiny::req(gene_in_atlas(),gene_has_products());f<-gene_filters()
      translation_gene_tiles(functions(),input$gene,f$min_tier,f$strict,f$include_moderate)})
    output$gene_header<-shiny::renderUI({
      shiny::req(gene_in_atlas());b<-bundle();g<-input$gene;sym<-b$genes$symbol[match(g,b$genes$gene_id)]
      x<-gene_tiles();badge<-if(is.null(x))'' else x$badge
      link<-if(identical(b$species,'Homo sapiens'))tryCatch(make_rc_url(gene_id=g,host=getHostFromURL(session),plot_on_start=TRUE),error=function(e)NULL) else NULL
      shiny::div(class='translation-gene-header',shiny::h3(style='margin-bottom:2px;',if(is.na(sym)||!nzchar(sym))g else sym,
          shiny::tags$small(g,if(!is.null(x)&&!is.na(x$transcript_id))paste0(' · ',x$transcript_id))),
        if(nzchar(badge))shiny::span(class='label label-default translation-gene-badge',badge),
        if(!is.null(link))shiny::a(class='btn btn-default btn-xs',style='margin-left:8px;',href=link,target='_blank','Open in Tracks'))
    })
    output$gene_tiles<-shiny::renderUI({
      x<-gene_tiles();shiny::req(!is.null(x))
      tile<-function(value,label,detail=NULL)shiny::div(class='translation-overview-card',shiny::strong(value),label,if(!is.null(detail))shiny::div(class='text-muted',style='font-size:12px;',detail))
      shiny::div(class='translation-overview-cards translation-gene-tiles',
        tile(x$novel,'Novel predicted functions',paste(x$tier,'tier and better')),
        tile(x$known,'Known functions recovered','member terms with held-out percentile >= 0.99'),
        tile(x$te_sd,'TE variability (SD across contexts)',paste0('percentile ',x$te_sd_percentile,' among genes; TE/RNA SD ratio ',x$te_rna_ratio)),
        tile(x$partner,'Strongest partner',paste('rho',x$partner_rho)))
    })
    gene_fn_rows<-shiny::reactive({shiny::req(gene_in_atlas(),gene_has_products());f<-gene_filters()
      translation_gene_functions(functions(),input$gene,f$novel_only,f$strict,f$min_tier,include_moderate=f$include_moderate)})
    output$gene_functions<-rc_render_table({z<-gene_fn_rows();f<-gene_filters()
      shiny::validate(shiny::need(nrow(z)>0,translation_functions_empty_message(f$min_tier,f$novel_only,f$strict)))
      d<-translation_functions_display(z,functions());d$Gene<-NULL;d$gene_id<-NULL
      rc_table(d,selection='single',page_length=10L)})
    gene_detail<-shiny::reactive({
      i<-input$gene_functions_rows_selected;z<-gene_fn_rows();shiny::req(length(i)==1L,i<=nrow(z))
      list(GO_ID=z$GO_ID[i],rows=translation_gene_term_detail(bundle(),functions(),input$gene,z$GO_ID[i]))})
    output$gene_term_detail_frame<-shiny::renderUI({
      x<-gene_detail();fn<-functions();nm<-fn$terms$GO_name[match(x$GO_ID,fn$terms$GO_ID)]
      shiny::tagList(shiny::h5(paste0('Members of ',nm,' (',x$GO_ID,') with the strongest TE rho to this gene')),
        shiny::p(class='text-muted',style='font-size:12px;','Signed rho over all atlas contexts (TE and RNA profiles); held-out percentile: the member removed from the term and scored like a candidate.'),
        rc_table_output(session$ns('gene_term_detail')))
    })
    output$gene_term_detail<-rc_render_table(rc_table(gene_detail()$rows,page_length=10L))
    gene_partners<-shiny::reactive({shiny::req(gene_in_atlas());translation_gene_partners(bundle(),input$gene)})
    output$gene_partners<-rc_render_table(rc_table(gene_partners(),page_length=15L))
    gene_contexts<-shiny::reactive({shiny::req(gene_in_atlas(),gene_has_products());translation_gene_contexts(bundle(),input$gene)})
    output$gene_contexts_text<-shiny::renderUI(shiny::p(translation_gene_contexts_text(gene_contexts())))
    output$gene_contexts<-plotly::renderPlotly({
      z<-gene_contexts();z$context<-factor(z$context,levels=z$context)
      plotly::plot_ly(z,x=~context,y=~TE,type='scatter',mode='markers',name='TE',text=~paste(context,'TE',signif(TE,3),'RNA',signif(RNA,3)),hoverinfo='text') |>
        plotly::add_trace(y=~RNA,name='RNA') |>
        plotly::layout(xaxis=list(title='Context (sorted by TE)',tickangle=-45),yaxis=list(title='Centred per gene (CLR scale)'))
    })
    # Card D: largest precomputed translational changes (gene_contrasts.fst, release fn2+); row click opens
    # the contrast in the Contrasts tab with study/context/arms preselected (stored result, no fit).
    gene_contrasts<-shiny::reactive({shiny::req(gene_in_atlas());translation_gene_contrasts(base(),input$gene)})
    output$gene_contrasts_frame<-shiny::renderUI({
      z<-gene_contrasts();if(is.null(z))return(NULL)
      shiny::tagList(shiny::h4('Largest translational changes'),
        shiny::p(class='text-muted',style='font-size:12px;','Precomputed contrasts with the largest |deltaTE| for this gene: descriptive log ratios, no test; many contrasts have one profile per arm. Select a row to open the contrast.'),
        if(!nrow(z))shiny::p('No precomputed contrast measures this gene.') else rc_table_output(session$ns('gene_contrasts')))
    })
    output$gene_contrasts<-rc_render_table({z<-gene_contrasts();shiny::req(nrow(z)>0);rc_table(translation_gene_contrasts_display(z),selection='single',page_length=10L)})
    shiny::observeEvent(input$gene_contrasts_rows_selected,{
      i<-input$gene_contrasts_rows_selected;z<-gene_contrasts();shiny::req(length(i)==1L,i<=nrow(z));r<-z[i,]
      preselect$context<-r$context;preselect$reference<-r$reference;preselect$comparison<-r$comparison
      shiny::updateSelectInput(session,'study',selected=r$study);shiny::updateSelectInput(session,'cohort_context',selected=r$context)
      shiny::updateSelectInput(session,'reference',selected=r$reference);shiny::updateSelectInput(session,'comparison',selected=r$comparison)
      shiny::updateTabsetPanel(session,'mode',selected='contrasts')
    })
    invisible(list(base=base,all_novel=all_novel,term_choices=term_choices,fn_view=fn_view,gene_contrasts=gene_contrasts,preselect=preselect,functions=functions,candidates=candidates,candidates_table=candidates_table,term_members=term_members,
                   mode=mode,gene_tiles=gene_tiles,gene_fn_rows=gene_fn_rows,gene_detail=gene_detail,gene_partners=gene_partners,gene_contexts=gene_contexts))
}

#' Preview the Translation analysis page
#' @param data_dir Directory produced by prepare_translation_atlas.R, or a
#'   directory containing datasets.csv (species,directory) for multiple releases.
#' @param options Shiny application options.
#' @param paired_counts_file Optional RDS from ribocrypt_translation_pairs for
#'   differential analysis of custom Run-resolved collections of the same species.
#' @return A Shiny application; no public server is modified.
#' @export
ribocrypt_translation_app <- function(data_dir=Sys.getenv('RIBOCRYPT_TRANSLATION_DIR'),options=list(), paired_counts_file=NULL) {
  shiny::shinyApp(shiny::fluidPage(shiny::titlePanel('RiboCrypt · Translation'),
    shiny::tabsetPanel(translation_ui('translation'))),
    function(input,output,session){translation_server('translation',c(translation_data_dir=data_dir,translation_pairs_file=if(is.null(paired_counts_file))'' else paired_counts_file),gate=FALSE)},options=options)
}

# QA4-11: profiles per arm of the selected contrast
translation_arm_counts <- function(units, reference, comparison) {
  cond<-if(nrow(units)&&'condition'%in%names(units))units$condition else character()
  one<-function(x)if(length(x)==1L&&!is.na(x)&&nzchar(x))sum(cond%in%x) else 0L
  c(reference=one(reference),comparison=one(comparison))
}

# QA4-11: can a fit be requested? list(ok, reason)
# QA6-10: `available` = conditions of the eligible cohort; an arm outside it is a stale selection
# (e.g. after a study change) and is not named as if it existed.
translation_fit_ready <- function(units, reference, comparison, available=NULL) {
  if(!is.null(available)) {
    available<-sort(unique(available[!is.na(available)&nzchar(available)]))
    if(length(available)==1L)return(list(ok=FALSE,reason=sprintf('Run disabled: this study/context has only one condition (%s); no contrast is possible.',available)))
    if(length(available)>1L&&(!all(c(reference,comparison)%in%available)||length(reference)!=1L||length(comparison)!=1L))
      return(list(ok=FALSE,reason=sprintf('Run disabled: select reference and comparison from the conditions of this cohort (%s).',paste(available,collapse=', '))))
  }
  if(length(reference)!=1L||length(comparison)!=1L||is.na(reference)||is.na(comparison)||!nzchar(reference)||!nzchar(comparison)||identical(reference,comparison)) {
    if(!nrow(units))return(list(ok=FALSE,reason='Run disabled: 0 profiles selected; relax the pair filters above.'))
    return(list(ok=FALSE,reason='Run disabled: select distinct reference and comparison conditions.'))
  }
  n<-translation_arm_counts(units,reference,comparison)
  if(any(n==0L))return(list(ok=FALSE,reason=sprintf('Run disabled: %s has 0 selected profiles (reference %s: %d, comparison %s: %d).',
    if(n[['reference']]==0L)'the reference arm' else 'the comparison arm',reference,n[['reference']],comparison,n[['comparison']])))
  list(ok=TRUE,reason='')
}

# QA4-11: which pair filter removed profiles
translation_qc_explain <- function(before, after, minimum=.188, enabled=TRUE, include_unscored=FALSE) {
  head<-sprintf('%d eligible of %d profiles',nrow(after),nrow(before))
  if(!isTRUE(enabled)||!nrow(before))return(paste0(head,if(!isTRUE(enabled))' (pair QC off).' else '.'))
  if(is.null(minimum)||!length(minimum))minimum<-.188
  score<-if('matched_R2'%in%names(before))before$matched_R2 else rep(NA_real_,nrow(before))
  low<-sum(is.finite(score)&score<minimum);unscored<-if(isTRUE(include_unscored))0L else sum(!is.finite(score))
  why<-c(if(low)sprintf('Minimum R\u00b2 = %s removed %d pair%s',format(minimum),low,if(low==1L)'' else 's'),
         if(unscored)sprintf('%d pair%s without a QC score excluded (Include pairs without a QC score is off)',unscored,if(unscored==1L)'' else 's'))
  paste0(head,if(length(why))paste0(': ',paste(why,collapse='; ')) else '','.')
}

# QA4-11: the export is a live link only for a fit of the current settings
translation_download_control <- function(id, current) {
  if(isTRUE(current))return(shiny::downloadButton(id,'Download differential results'))
  shiny::tags$button(type='button',class='btn btn-default disabled',disabled=NA,title='Run a differential fit for the current settings first.',
    shiny::icon('download'),'Download differential results (run a fit first)')
}

# QA4-12: the page uses three different cohorts; name the one each control/result uses.
# The Global Tracks selection (app header) never applies here.
translation_scopes <- function() c(global='Global Tracks selection',study='Differential study/contrast',atlas='Reference atlas')
translation_scope_note <- function(scope=c('study','atlas'), detail=NULL) {
  scope<-match.arg(scope);lab<-translation_scopes()[[scope]]
  text<-if(scope=='study')'counts of the study and contrast chosen below; ' else 'the saved species reference atlas; '
  shiny::p(class='translation-scope text-muted',style='margin:4px 0;font-size:12px;',shiny::strong(paste0('Scope: ',lab)),
    if(length(detail)&&nzchar(detail))paste0(' (',detail,')'),'. Uses ',text,'the ',translation_scopes()[['global']],' in the app header does not apply on this page.')
}
translation_result_scope <- function(r) {
  u<-r$units;st<-if(!is.null(u$study))unique(u$study[!is.na(u$study)]) else character()
  ctx<-if(!is.null(u$context))unique(u$context[!is.na(u$context)]) else character()
  paste0('study ',if(length(st))paste(st,collapse=', ') else 'unknown','; ',r$comparison,' vs ',r$reference,'; ',
    if(length(ctx)==1L)paste('context',ctx) else paste(length(ctx),'contexts'),'; ',nrow(u),' profiles')
}

# QA4-13: n per arm x context before a fit, and a warning (only) when a context or batch
# occurs in one arm: then arm and context/batch are confounded. Model behaviour is unchanged.
translation_context_balance <- function(units, reference, comparison) {
  empty<-list(table=data.frame(context=character(),reference=integer(),comparison=integer()),warnings=character())
  if(!nrow(units)||length(reference)!=1L||length(comparison)!=1L||is.na(reference)||is.na(comparison)||identical(reference,comparison))return(empty)
  u<-units[units$condition%in%c(reference,comparison),,drop=FALSE];if(!nrow(u))return(empty)
  ctx<-if('context'%in%names(u))ifelse(is.na(u$context)|!nzchar(u$context),'Unspecified',u$context) else rep('Unspecified',nrow(u))
  lv<-sort(unique(ctx));tab<-data.frame(context=lv,reference=vapply(lv,function(x)sum(ctx==x&u$condition==reference),integer(1)),
    comparison=vapply(lv,function(x)sum(ctx==x&u$condition==comparison),integer(1)),row.names=NULL)
  one_arm<-function(v,what){
    v<-ifelse(is.na(v)|!nzchar(v),'Unspecified',v);lv<-unique(v);if(length(lv)<2L)return(character())
    only<-lv[vapply(lv,function(x)length(unique(u$condition[v==x]))<2L,logical(1))]
    vapply(only,function(x)sprintf('%s "%s" occurs only in %s: arm and %s are confounded.',what,x,
      if(all(u$condition[v==x]==reference))paste('the reference arm',reference) else paste('the comparison arm',comparison),tolower(what)),character(1),USE.NAMES=FALSE)
  }
  bcol<-intersect(c('batch','study'),names(u))[1]
  b<-list(table=tab,warnings=c(one_arm(ctx,'Context'),if(!is.na(bcol))one_arm(u[[bcol]],if(bcol=='batch')'Batch' else 'Study (batch)')))
  translation_design_audit(b,u,ctx,reference,comparison)
}
# R5-14: design audit of arms x context / study, warnings only (no blocking). Adds arms, audit_warnings,
# notes and summary to a translation_context_balance() result; its table and warnings are unchanged.
translation_design_audit <- function(b, u, ctx, reference, comparison) {
  scol<-intersect(c('study','batch'),names(u))[1]
  st<-if(is.na(scol))rep(NA_character_,nrow(u)) else ifelse(is.na(u[[scol]])|!nzchar(as.character(u[[scol]])),NA_character_,as.character(u[[scol]]))
  arm_lab<-c(reference=reference,comparison=comparison)
  arms<-data.frame(arm=names(arm_lab),condition=unname(arm_lab),
    n=vapply(arm_lab,function(a)sum(u$condition==a),integer(1),USE.NAMES=FALSE),
    n_studies=vapply(arm_lab,function(a)length(unique(st[u$condition==a&!is.na(st)])),integer(1),USE.NAMES=FALSE),row.names=NULL)
  w<-character()
  for(i in seq_len(nrow(arms))){
    a<-arms[i,];if(a$n==0L)next
    if(a$n==1L)w<-c(w,sprintf('%s arm %s has 1 profile: no within-arm replication.',a$arm,a$condition))
    else if(!is.na(scol)&&a$n_studies==1L)w<-c(w,sprintf('%s arm %s comes from 1 study: replication within one study only.',a$arm,a$condition))
  }
  if(all(arms$n>0L)&&max(arms$n)/min(arms$n)>=3)
    w<-c(w,sprintf('Unbalanced arms: %d vs %d profiles (ratio %.1f).',arms$n[1],arms$n[2],max(arms$n)/min(arms$n)))
  sl<-unique(st[!is.na(st)])
  if(length(sl)>=2L&&all(vapply(sl,function(x)length(unique(u$condition[st%in%x]))<2L,logical(1))))
    w<-c(w,'Every study contributes to only one arm: arm and study are completely confounded.')
  cells<-rbind(data.frame(context=b$table$context,arm='reference',n=b$table$reference),data.frame(context=b$table$context,arm='comparison',n=b$table$comparison))
  one<-cells[cells$n==1L,,drop=FALSE]
  notes<-if(nrow(one))sprintf('Context "%s" has 1 profile in the %s arm %s.',one$context,one$arm,arm_lab[one$arm]) else character()
  nw<-length(b$warnings)+length(w)
  b$arms<-arms;b$audit_warnings<-w;b$notes<-notes
  b$summary<-sprintf('Design audit: 2 arms, %d vs %d profiles, %d %s, %d %s; %d %s.',arms$n[1],arms$n[2],
    length(sl),if(length(sl)==1L)'study' else 'studies',nrow(b$table),if(nrow(b$table)==1L)'context' else 'contexts',nw,if(nw==1L)'warning' else 'warnings')
  b
}
translation_balance_ui <- function(b) {
  if(!nrow(b$table))return(NULL)
  rows<-lapply(seq_len(nrow(b$table)),function(i)shiny::tags$tr(shiny::tags$td(b$table$context[i]),shiny::tags$td(b$table$reference[i]),shiny::tags$td(b$table$comparison[i])))
  shiny::div(class='translation-balance',if(length(b$summary))shiny::div(class='translation-audit-summary',style='font-size:12px;margin-top:6px;',shiny::strong(b$summary)),
    shiny::tags$table(class='table table-condensed',style='width:auto;font-size:12px;margin:6px 0;',
    shiny::tags$thead(shiny::tags$tr(shiny::tags$th('Context'),shiny::tags$th('n reference'),shiny::tags$th('n comparison'))),shiny::tags$tbody(rows)),
    if(length(c(b$warnings,b$audit_warnings)))shiny::div(class='alert alert-warning',style='padding:6px 10px;font-size:12px;',lapply(c(b$warnings,b$audit_warnings),shiny::div)),
    if(length(b$notes))shiny::div(class='translation-audit-notes text-muted',style='font-size:12px;',lapply(paste('Note:',b$notes),shiny::div)))
}

# QA4-15: profiles per condition before -> after pair QC
translation_qc_arm_counts <- function(before, after) {
  cond<-function(x)if(nrow(x)&&'condition'%in%names(x))x$condition else character()
  lv<-sort(unique(cond(before)));lv<-lv[!is.na(lv)&nzchar(lv)];if(!length(lv))return('Per condition before \u2192 after QC: none.')
  # QA6-05: %in% (not ==) so profiles without a condition (pooled All studies scope) do not turn every count into NA
  paste0('Per condition before \u2192 after QC: ',paste(vapply(lv,function(x)sprintf('%s %d \u2192 %d',x,sum(cond(before)%in%x),sum(cond(after)%in%x)),character(1)),collapse='; '),'.')
}

# QA4-16: one direction for every effect: comparison minus reference (log2)
translation_direction_label <- function(r) sprintf('Effects are %s minus %s (comparison minus reference, log\u2082): RNA, Ribo and \u0394TE > 0 mean higher in %s than in %s.%s',
  r$comparison,r$reference,r$comparison,r$reference,if(isTRUE(r$descriptive))' Descriptive mode: FDR and significance do not apply.' else '')
translation_fdr_text <- function(fdr, descriptive) if(isTRUE(descriptive))rep('not applicable (descriptive)',length(fdr)) else as.character(signif(fdr,3))

# QA4-19: an empty GO view means no row passed this evidence tier, not that the gene has no function
translation_go_empty_message <- function(broad=FALSE, pathway=NULL) {
  next_step<-if(length(pathway)&&nzchar(pathway))'Next: choose another pathway, or clear the pathway (Selected gene) to return to the gene.' else
    if(isTRUE(broad))'Next: choose a pathway to see its known members, or pick another gene.' else
    "Next: tick 'Include broader exploratory GO candidates' (Atlas settings) or choose a pathway."
  paste(if(isTRUE(broad))'No rows passed this evidence tier (including exploratory candidates).' else 'No rows passed this evidence tier.',
    'This is not evidence that the gene has no function.',next_step)
}

# QA6-01: NULL when the R² cutoff is usable, else the message shown instead of the cohort
translation_r2_cutoff_problem <- function(x, enabled=TRUE) {
  if(!isTRUE(enabled)||is.null(x))return(NULL)
  x<-suppressWarnings(as.numeric(x))
  if(length(x)!=1L||is.na(x))return('Enter a minimum R² between 0 and 1 (blank is not a cutoff).')
  if(!is.finite(x)||x<0||x>1)return(sprintf('Minimum R² must be between 0 and 1; %s is outside that range.',format(x)))
  NULL
}

# QA6-02: identity of the cohort/contrast a review confirmation applies to
translation_review_key <- function(species, study, context, reference, comparison, units, mapping=NULL) {
  ids<-if(is.data.frame(units)&&nrow(units)&&all(c('biosample_id','condition')%in%names(units)))
    sort(units$biosample_id[units$condition%in%c(reference,comparison)]) else character()
  paste(c(species,study,context,reference,comparison,mapping,'|',ids),collapse='\r')
}

# QA6-03: inferential fits need a design the model can estimate and a review of THIS cohort.
# Mirrors the backend guards (translation_fit / observeEvent(input$fit)); descriptive mode is not gated here.
translation_inference_ready <- function(units, reference, comparison, reviewed=FALSE) {
  u<-units[units$condition%in%c(reference,comparison),,drop=FALSE]
  n<-translation_arm_counts(u,reference,comparison)
  ctx<-if('context'%in%names(u))unique(ifelse(is.na(u$context)|!nzchar(u$context),'Unspecified',u$context)) else 'Unspecified'
  st<-if('study'%in%names(u))u$study else rep(NA_character_,nrow(u))
  sl<-unique(st[!is.na(st)&nzchar(st)])
  confounded<-length(sl)>=2L&&all(vapply(sl,function(x)length(unique(u$condition[st%in%x]))<2L,logical(1)))
  if(confounded)return(list(ok=FALSE,reason=sprintf('Inference disabled: arm and study are completely confounded (no study has both %s and %s), so the effect is not estimable. Descriptive effects remain available.',reference,comparison)))
  if(length(ctx)>1L)return(list(ok=FALSE,reason=sprintf('Inference disabled: the arms span %d contexts; select a single biological context. Descriptive effects remain available.',length(ctx))))
  if(any(n<2L))return(list(ok=FALSE,reason=sprintf('Inference disabled: needs at least two independent biological units per arm (reference %s: %d, comparison %s: %d).',reference,n[['reference']],comparison,n[['comparison']])))
  if(!isTRUE(reviewed))return(list(ok=FALSE,reason='Inference disabled: confirm that independent biological replicates were reviewed for this study and contrast.'))
  list(ok=TRUE,reason='')
}

# QA6-04: the contrast uses only the two arms; other eligible profiles are named as excluded
translation_contrast_count_text <- function(units, reference, comparison) {
  n<-translation_arm_counts(units,reference,comparison);other<-nrow(units)-sum(n)
  paste0(sprintf('%d matched profiles selected for this contrast (reference %s: %d, comparison %s: %d).',sum(n),
    if(length(reference)==1L&&!is.na(reference))reference else '-',n[['reference']],if(length(comparison)==1L&&!is.na(comparison))comparison else '-',n[['comparison']]),
    if(other>0L)sprintf(' %d other eligible profile%s in other conditions %s not in this contrast.',other,if(other==1L)'' else 's',if(other==1L)'is' else 'are') else '',
    ' Counts load only when a fit is requested.')
}

# QA6-11: neighbours shown (5-100); invalid input falls back to the default 30
translation_neighbour_count <- function(x) {
  x<-suppressWarnings(as.integer(round(as.numeric(x))))
  if(length(x)!=1L||is.na(x))return(30L)
  max(5L,min(100L,x))
}

# QA6-14: descriptive results have no interval or FDR; say so instead of 'NA to NA'
translation_effect_text <- function(z, descriptive) {
  d<-paste('ΔTE:',signif(z$deltaTE,3))
  if(isTRUE(descriptive)||!is.finite(z$CI_low)||!is.finite(z$CI_high))
    return(paste(d,if(isTRUE(descriptive))'(descriptive: no interval, p-value or FDR)' else '95% interval: not available','FDR:',translation_fdr_text(z$FDR,descriptive)))
  paste(d,'95% interval:',signif(z$CI_low,3),'to',signif(z$CI_high,3),'FDR:',translation_fdr_text(z$FDR,descriptive))
}
translation_display_table <- function(z, descriptive) {
  if(!isTRUE(descriptive))return(z)
  drop<-intersect(c('SE','pvalue','FDR','CI_low','CI_high'),names(z))
  drop<-drop[vapply(drop,function(x)all(is.na(z[[x]])),logical(1))]
  keep<-setdiff(names(z),drop)
  if(data.table::is.data.table(z))z[,keep,with=FALSE] else z[,keep,drop=FALSE]
}

# QA6 lead D: |ΔTE| is a magnitude; a negative or blank filter means no filter (0), never NA evidence
translation_effect_cutoff <- function(x) {x<-suppressWarnings(as.numeric(x));if(length(x)!=1L||!is.finite(x)||x<0)0 else x}

# ---- Precomputed-only contrasts and page frame (redesign steps 10 and Contrasts, 2026-12-12)
translation_tab_question <- function(x) shiny::h4(class='translation-tab-question text-muted',style='margin-top:8px;',x)

translation_not_precomputed_text <- function(custom=FALSE) {
  if(isTRUE(custom))return('Not precomputed in this release: contrasts from an uploaded mapping or a custom paired-count object are not computed on this server; only the precomputed contrasts listed in the sidebar can be shown.')
  'Not precomputed in this release: this study, context, arm and option combination has no stored result, and the server does not run new fits. Choose one of the precomputed contrasts listed in the sidebar (all eligible pairs, descriptive effects).'
}

# Rows of descriptive_precompute_audit.csv whose cached result exists; optionally one study / context.
translation_precomputed_contrasts <- function(directory, study=NULL, context=NULL) {
  empty<-data.frame(study=character(),context=character(),reference=character(),comparison=character(),units=integer(),cache_key=character())
  if(is.null(directory)||length(directory)!=1L||is.na(directory))return(empty)
  f<-file.path(directory,'descriptive_precompute_audit.csv');if(!file.exists(f))return(empty)
  a<-as.data.frame(data.table::fread(f,colClasses=list(character=c('study','context','reference','comparison','cache_key'))))
  if(!nrow(a)||!all(names(empty)%in%names(a)))return(empty)
  if('status'%in%names(a))a<-a[a$status%in%'cached_descriptive',,drop=FALSE]
  a<-a[file.exists(file.path(directory,'fit_cache',paste0(a$cache_key,'.rds'))),,drop=FALSE]
  if(length(study)==1L&&!is.na(study)&&nzchar(study))a<-a[a$study==study,,drop=FALSE]
  if(length(context)==1L&&!is.na(context)&&nzchar(context))a<-a[a$context==context,,drop=FALSE]
  rownames(a)<-NULL;a[,names(empty),drop=FALSE]
}

# A stored result for a cache key, or NULL; never fits.
translation_precomputed_result <- function(directory, key) {
  if(is.null(directory)||length(key)!=1L||is.na(key)||!grepl('^[0-9a-f]{16,128}$',key))return(NULL)
  f<-file.path(directory,'fit_cache',paste0(key,'.rds'))
  if(!file.exists(f))return(NULL)
  readRDS(f)
}

translation_precomputed_list_ui <- function(x) {
  if(!nrow(x))return(shiny::helpText(style='font-size:12px;','No precomputed contrast for this study/context in this release.'))
  ctx<-ifelse(x$context=='__all__','all contexts',x$context)
  shiny::helpText(style='font-size:12px;',shiny::strong('Precomputed contrasts (all eligible pairs, descriptive):'),
    shiny::tags$ul(style='padding-left:16px;margin:2px 0;',lapply(seq_len(nrow(x)),function(i)shiny::tags$li(sprintf('%s vs %s (%s; %d profiles)',x$comparison[i],x$reference[i],ctx[i],as.integer(x$units[i]))))))
}

# Methods card of the Atlas tab: app-side algorithm descriptions only.
translation_methods_card <- function(release=NULL, calibration=NULL, open=TRUE, footer=TRUE, title='Methods') {
  go<-if(is.list(release)&&!is.null(release$go_snapshot))paste(unlist(release$go_snapshot),collapse=' ') else 'not recorded in this release'
  key<-if(is.list(release)&&!is.null(release$build_key))as.character(release$build_key)[1] else if(is.list(release)&&!is.null(release$release))as.character(release$release)[1] else NULL
  shiny::tags$details(open=if(isTRUE(open))NA,class='translation-methods-card',style='margin-top:12px;',shiny::tags$summary(shiny::strong(title)),
    shiny::p(shiny::strong('Translational efficiency (TE). '),translation_te_method_text()),
    shiny::p(shiny::strong('Partners. '),translation_neighbour_method_text()),
    shiny::p(shiny::strong('Function suggestions. '),'For each Gene Ontology term with at least a minimal number of measured members, every gene is scored by its mean absolute TE correlation to the term members (degree normalised) and ranked among non-members; known members get a held-out percentile (leave-one-member-out). Only terms whose members are recovered with held-out AUROC > 0.8 are scored. Evidence tiers: Primary = top 1% of the term and coherent with the members; TE-specific = Primary and not suggested by RNA; Robust = TE-specific and passing all alternative TE definitions. Ranks are hypotheses, not probabilities.'),
    shiny::p(shiny::strong('Random-set statistic. '),'z compares the gene\'s summed correlation weight to the term members with the exact mean and variance for the same number of genes drawn without replacement from all other genes; p is one-sided normal and q is Benjamini-Hochberg over all non-member gene-term pairs of the scored terms. Pairs are dependent, so q ranks rather than certifies.'),
    shiny::p(shiny::strong('Contrasts. '),'Precomputed descriptive log ratios (Ribo, RNA and their difference) per study and context arm pair; no replication statistics, often one profile per arm. The server does not run new fits.'),
    if(!is.null(calibration)&&nrow(calibration))shiny::tagList(shiny::p(shiny::strong('Tier calibration. '),'Predictions made with older GO labels and checked against the current snapshot (share later annotated; baseline = random gene-term pairs).'),
      shiny::tags$table(class='table table-condensed',style='font-size:12px;width:auto;',shiny::tags$tr(lapply(c('Tier','Predictions','Later annotated','Rate','Fold over baseline'),shiny::tags$th)),
        lapply(seq_len(nrow(calibration)),function(i){r<-calibration[i,];shiny::tags$tr(shiny::tags$td(c(robust='Robust',te_specific='TE-specific',primary='Primary',te_top_1_percent='TE top 1% (any)',rna_top_1_percent='RNA top 1% (comparison)')[[r$tier]] %||% r$tier),
          shiny::tags$td(if(is.na(r$n_predictions_old_labels))'not calibrated' else format(r$n_predictions_old_labels,big.mark=',')),shiny::tags$td(if(is.na(r$n_later_annotated))'' else r$n_later_annotated),
          shiny::tags$td(if(is.na(r$hit_rate))'' else sprintf('%.2f%%',100*r$hit_rate)),shiny::tags$td(if(is.na(r$fold_over_baseline))'' else sprintf('%.1f',r$fold_over_baseline)))}))),
    if(isTRUE(footer))shiny::p(class='text-muted',style='font-size:12px;',paste0('GO snapshot: ',go,if(!is.null(key))paste0(' · release: ',key) else '')))
}
