runs <- paste0("SRR", 1:10)

test_that("groups are added with unique names, palette colours and clean runs", {
  st <- rc_selgroups_empty()
  expect_identical(rc_selgroups_add(st, character()), st)                      # nothing selected: no group
  st <- rc_selgroups_add(st, c("SRR1", "SRR2", "SRR2", NA, ""), "kidney")
  st <- rc_selgroups_add(st, c("SRR3", "SRR4"), "kidney")
  st <- rc_selgroups_add(st, "SRR5")
  expect_identical(rc_selgroups_names(st), c("kidney", "kidney (2)", "Group 3"))
  expect_identical(rc_selgroups_ids(st), c("g1", "g2", "g3"))
  expect_identical(st$groups[[1]]$runs, c("SRR1", "SRR2"))
  expect_identical(vapply(st$groups, function(g) g$colour, ""), rc_selgroups_palette()[1:3])
  expect_identical(rc_selgroups_add(st, "SRR9", colour = "#ABCDEF")$groups[[4]]$colour, "#abcdef")
})

test_that("rename, recolour and remove only touch the addressed group; stale ids are ignored", {
  st <- rc_selgroups_add(rc_selgroups_add(rc_selgroups_empty(), c("SRR1", "SRR2"), "a"), "SRR3", "b")
  expect_identical(rc_selgroups_names(rc_selgroups_rename(st, "g2", " liver ")), c("a", "liver"))
  expect_identical(rc_selgroups_names(rc_selgroups_rename(st, "g2", "a")), c("a", "a (2)"))   # no duplicate names
  expect_identical(rc_selgroups_names(rc_selgroups_rename(st, "g1", "a")), c("a", "b"))       # own name is fine
  expect_identical(rc_selgroups_rename(st, "g2", ""), st)
  expect_identical(rc_selgroups_rename(st, "g9", "x"), st)
  expect_identical(rc_selgroups_recolour(st, "g1", "#112233")$groups[[1]]$colour, "#112233")
  expect_identical(rc_selgroups_recolour(st, "g1", "red"), st)
  gone <- rc_selgroups_remove(st, "g1")
  expect_identical(rc_selgroups_ids(gone), "g2")
  expect_identical(rc_selgroups_remove(gone, "g1"), gone)
  # ids are never reused: a late message for a removed group cannot hit a new one
  expect_identical(rc_selgroups_ids(rc_selgroups_add(gone, "SRR7")), c("g2", "g3"))
  cleared <- rc_selgroups_clear(st)
  expect_length(cleared$groups, 0L)
  expect_identical(rc_selgroups_ids(rc_selgroups_add(cleared, "SRR7")), "g3")
})

test_that("set operations with a selection: union, intersect, exclude; an empty result leaves the group", {
  st <- rc_selgroups_add(rc_selgroups_empty(), c("SRR1", "SRR2", "SRR3"), "a")
  expect_identical(rc_selgroups_update(st, "g1", c("SRR3", "SRR4"), "union")$groups[[1]]$runs, paste0("SRR", 1:4))
  expect_identical(rc_selgroups_update(st, "g1", c("SRR3", "SRR4"), "intersect")$groups[[1]]$runs, "SRR3")
  expect_identical(rc_selgroups_update(st, "g1", c("SRR3", "SRR4"), "exclude")$groups[[1]]$runs, c("SRR1", "SRR2"))
  expect_identical(rc_selgroups_update(st, "g1", "SRR9", "replace")$groups[[1]]$runs, "SRR9")
  none <- rc_selgroups_update(st, "g1", "SRR9", "intersect")
  expect_true(attr(none, "unchanged")); expect_identical(none$groups, st$groups)
  expect_true(attr(rc_selgroups_update(st, "g1", c("SRR1", "SRR2", "SRR3"), "exclude"), "unchanged"))
  expect_true(attr(rc_selgroups_update(st, "g1", "SRR1", "union"), "unchanged"))
  expect_true(attr(rc_selgroups_update(st, "g7", "SRR1", "union"), "unchanged"))
})

test_that("set operations between groups make a new group", {
  st <- rc_selgroups_empty()
  st <- rc_selgroups_add(st, paste0("SRR", 1:4), "a"); st <- rc_selgroups_add(st, paste0("SRR", 3:6), "b")
  st <- rc_selgroups_add(st, c("SRR4", "SRR9"), "c")
  expect_identical(rc_selgroups_combine_runs(st, c("g1", "g2"), "union"), paste0("SRR", 1:6))
  expect_identical(rc_selgroups_combine_runs(st, c("g1", "g2", "g3"), "intersect"), "SRR4")
  expect_identical(rc_selgroups_combine_runs(st, c("g2", "g1"), "exclude"), c("SRR5", "SRR6"))   # first minus the others
  u <- rc_selgroups_combine(st, c("g1", "g2"), "intersect")
  expect_identical(rc_selgroups_names(u), c("a", "b", "c", "a & b"))
  expect_identical(u$groups[[4]]$runs, c("SRR3", "SRR4"))
  r <- rc_selgroups_combine(st, c("g1", "g2"), "union", name = "ab", keep = FALSE)
  expect_identical(rc_selgroups_names(r), c("c", "ab"))
  expect_true(attr(rc_selgroups_combine(st, "g1", "union"), "unchanged"))                   # needs two groups
  st2 <- rc_selgroups_add(rc_selgroups_add(rc_selgroups_empty(), "SRR1", "x"), "SRR2", "y")
  expect_true(attr(rc_selgroups_combine(st2, c("g1", "g2"), "intersect"), "unchanged"))     # empty result
})

test_that("the subset of the groups is disjoint: a shared library counts for the smallest group", {
  st <- rc_selgroups_empty()
  expect_null(rc_selgroups_to_subset(st, "Homo sapiens"))
  st <- rc_selgroups_add(st, paste0("SRR", 1:6), "big", source = "umap")
  st <- rc_selgroups_add(st, c("SRR1", "SRR2"), "small", source = "umap")
  expect_identical(rc_selgroups_n_shared(st), 2L)
  a <- rc_selgroups_assignment(st)
  expect_identical(a$g1, paste0("SRR", 3:6)); expect_identical(a$g2, c("SRR1", "SRR2"))
  x <- rc_selgroups_to_subset(st, "Homo sapiens")
  expect_true(is_rc_subset(x))
  expect_identical(rc_subset_group_names(x), c("big", "small"))
  expect_identical(x$groups$big, paste0("SRR", 3:6))
  expect_identical(x$source, "umap"); expect_identical(x$label, "Selection groups")
  expect_false(anyDuplicated(rc_subset_runs(x)) > 0)
  # a group fully inside a smaller-or-equal one disappears from the subset, not from the list
  st3 <- rc_selgroups_add(rc_selgroups_add(rc_selgroups_empty(), c("SRR1", "SRR2"), "a"), c("SRR1", "SRR2"), "b")
  expect_identical(rc_subset_group_names(rc_selgroups_to_subset(st3, "Homo sapiens")), "a")
  one <- rc_selgroups_to_subset(rc_selgroups_add(rc_selgroups_empty(), "SRR1", "only", source = "table"), "Homo sapiens")
  expect_identical(one$label, "only"); expect_identical(one$source, "manual")
  tab <- rc_selgroups_table(st, data.frame(Run = runs, BioProject = rep(c("P1", "P2"), 5)))
  expect_identical(tab$libraries, c(6L, 2L)); expect_identical(tab$counted, c(4L, 2L)); expect_identical(tab$studies, c(2L, 2L))
})

test_that("appended imports never repeat a colour; own colours and grey Other kept", {
  st <- rc_selgroups_add(rc_selgroups_empty(), runs[1:2], "Lasso 1")
  split <- rc_subset(list(chx = runs[3:4], Other = runs[5]), "Homo sapiens", source = "metadata")
  st <- rc_selgroups_from_subset(split, st, append = TRUE)
  st <- rc_selgroups_from_subset(rc_subset(list(`All libraries` = runs), "Homo sapiens", source = "metadata"), st, append = TRUE)
  cols <- vapply(st$groups, function(g) g$colour, character(1))
  expect_identical(cols[[3]], "#bbbbbb")
  expect_false(anyDuplicated(cols) > 0)
  own <- rc_subset(list(a = runs[6]), "Homo sapiens", colours = c(a = "#123456"))
  expect_identical(rc_selgroups_from_subset(own, st, append = TRUE)$groups[[5]]$colour, "#123456")
})

test_that("an imported subset is passed on unchanged until the groups are edited", {
  x <- rc_subset_from_metadata(data.frame(Run = runs, INHIBITOR = rep(c("chx", "harr"), 5)), "Homo sapiens",
                               split = "INHIBITOR", label = "Metadata subset")
  st <- rc_selgroups_from_subset(x)
  expect_identical(rc_selgroups_names(st), rc_subset_group_names(x))
  no_colours <- function(s) { s$colours <- NULL; s }
  same <- rc_selgroups_to_subset(st, "Homo sapiens")
  expect_identical(no_colours(same), no_colours(x))                           # same hash, source and recipe
  # with the colours shown on Select: a subset without own colours takes free Select colours (D2: no repeats
  # when groups are appended, e.g. "All libraries" next to a metadata split)
  expect_identical(same$colours, c(chx = "#2a78d6", harr = "#eb6834"))
  recoloured <- rc_selgroups_to_subset(rc_selgroups_recolour(st, "g1", "#000000"), "Homo sapiens")
  expect_identical(no_colours(recoloured), no_colours(x))                     # a recolour keeps the subset ...
  expect_identical(rc_subset_group_colours(recoloured), c(chx = "#000000", harr = "#eb6834"))  # ... and passes the colour on
  edited <- rc_selgroups_to_subset(rc_selgroups_rename(st, "g1", "cycloheximide"), "Homo sapiens")
  expect_false(identical(edited$hash, x$hash))
  expect_identical(rc_subset_group_names(edited)[1], "cycloheximide")
  # append keeps the existing groups and forgets the origin
  st2 <- rc_selgroups_from_subset(x, rc_selgroups_add(rc_selgroups_empty(), "SRR1", "mine"), append = TRUE)
  expect_identical(rc_selgroups_names(st2), c("mine", "chx", "harr"))
  expect_null(st2$origin)
  # replace: a second import drops the first one
  y <- rc_subset(list(only = c("SRR9", "SRR10")), "Homo sapiens", source = "cluster")
  expect_identical(no_colours(rc_selgroups_to_subset(rc_selgroups_from_subset(y, st), "Homo sapiens")), y)
})

test_that("a collection switch drops unknown runs and emptied groups", {
  st <- rc_selgroups_add(rc_selgroups_add(rc_selgroups_empty(), c("SRR1", "SRR2"), "a"), c("SRR3"), "b")
  r <- rc_selgroups_restrict(st, c("SRR2", "ERR1"))
  expect_identical(rc_selgroups_names(r), "a"); expect_identical(r$groups[[1]]$runs, "SRR2")
  expect_length(rc_selgroups_restrict(st, "ERR1")$groups, 0L)
  expect_null(rc_selgroups_to_subset(rc_selgroups_restrict(st, "ERR1"), "Mus musculus"))
  expect_identical(rc_selgroups_restrict(st, runs), st)
})

test_that("the renderer gets 0-based indices of the disjoint assignment", {
  st <- rc_selgroups_add(rc_selgroups_add(rc_selgroups_empty(), c("SRR1", "SRR2", "SRR3"), "a"), c("SRR3", "SRR99"), "b")
  cl <- rc_selgroups_client(st, runs)
  expect_identical(unlist(cl[[1]]$idx), c(0L, 1L)); expect_identical(unlist(cl[[2]]$idx), 2L)   # SRR99 is not on the map
  expect_identical(cl[[2]]$color, rc_selgroups_palette()[2]); expect_identical(cl[[1]]$name, "a")
  expect_identical(rc_selgroups_client(rc_selgroups_empty(), runs), list())
})

groups_server <- function(expr, known = runs, selection = shiny::reactiveVal(NULL), shown = new.env()) {
  shiny::testServer(rc_selgroups_server, args = list(
    known_runs = shiny::reactive(known_rv()), organism = shiny::reactive("Homo sapiens"),
    selection = selection, metadata = shiny::reactive(data.frame(Run = runs, BioProject = "P1")),
    select_runs = function(r) shown$runs <- r), expr = expr, env = parent.frame())
}

test_that("module: selection -> group -> subset; clear, reselect and edits leave no stale state", {
  sel <- shiny::reactiveVal(NULL); known_rv <- shiny::reactiveVal(runs); shown <- new.env()
  shiny::testServer(rc_selgroups_server, args = list(known_runs = shiny::reactive(known_rv()),
      organism = shiny::reactive("Homo sapiens"), selection = shiny::reactive(sel()),
      metadata = shiny::reactive(data.frame(Run = runs, BioProject = rep(c("P1", "P2"), 5))),
      select_runs = function(r) shown$runs <- r, after_add = function() shown$added <- (shown$added %||% 0L) + 1L,
      suggest = function() list(name = "Lasso 1", description = "Drawn on the UMAP", source = "umap")), {
    r <- session$getReturned()
    expect_null(r$subset()); expect_identical(r$target_runs(), runs)
    expect_match(output$current, "Nothing highlighted")
    session$setInputs(add = 1)                                   # nothing selected: no group
    expect_length(r$state()$groups, 0L)
    sel(c("SRR1", "SRR2", "SRR3")); session$flushReact()
    expect_match(output$current, "3 libraries highlighted")
    expect_identical(r$target_runs(), c("SRR1", "SRR2", "SRR3"))   # level chooser counts the selection ...
    expect_null(r$subset())                                        # ... but the shared subset waits for a group
    session$setInputs(new_name = "first", add = 2)
    expect_identical(rc_subset_runs(r$subset()), c("SRR1", "SRR2", "SRR3"))
    expect_identical(shown$added, 1L)                               # the page clears the highlight after "New group"
    expect_identical(r$state()$groups[[1]]$description, "Drawn on the UMAP")
    expect_identical(r$subset()$label, "first")
    sel(NULL); session$flushReact()                                 # clearing the selection keeps the group
    expect_identical(rc_subset_runs(r$subset()), c("SRR1", "SRR2", "SRR3"))
    sel(c("SRR3", "SRR4")); session$flushReact()                    # reselect, second group
    session$setInputs(new_name = "second", add = 3)
    expect_identical(rc_subset_group_names(r$subset()), c("first", "second"))
    expect_identical(r$subset()$groups$first, c("SRR1", "SRR2"))    # SRR3 counts for the smaller group
    session$setInputs(action = list(op = "exclude", id = "g2", nonce = 1))
    expect_identical(r$state()$groups[[2]]$runs, c("SRR3", "SRR4")) # excluding everything is refused
    sel("SRR3"); session$flushReact()
    session$setInputs(action = list(op = "exclude", id = "g2", nonce = 2))
    expect_identical(r$subset()$groups$second, "SRR4")
    expect_identical(r$subset()$groups$first, c("SRR1", "SRR2", "SRR3"))
    session$setInputs(action = list(op = "rename", id = "g1", value = "kidney", nonce = 3))
    session$setInputs(action = list(op = "recolour", id = "g1", value = "#123456", nonce = 4))
    expect_identical(rc_subset_group_names(r$subset()), c("kidney", "second"))
    expect_identical(r$state()$groups[[1]]$colour, "#123456")
    session$setInputs(action = list(op = "select", id = "g1", nonce = 5))
    expect_identical(shown$runs, c("SRR1", "SRR2", "SRR3"))
    session$setInputs(combine_ids = c("g1", "g2"), combine_op = "union", combine_replace = TRUE, combine_go = 1)
    expect_identical(rc_subset_group_names(r$subset()), "kidney + second")
    session$setInputs(action = list(op = "remove", id = "g1", nonce = 6))   # stale button of a merged group
    expect_length(r$state()$groups, 1L)
    session$setInputs(action = list(op = "remove", id = "g3", nonce = 7))
    expect_null(r$subset()); expect_identical(r$target_runs(), "SRR3")
    session$setInputs(clear = 1); sel(NULL); session$flushReact()
    expect_identical(r$target_runs(), runs)
  })
})

test_that("module: collection switch, import from a level and commit of a bare selection", {
  sel <- shiny::reactiveVal(NULL); known_rv <- shiny::reactiveVal(runs)
  shiny::testServer(rc_selgroups_server, args = list(known_runs = shiny::reactive(known_rv()),
      organism = shiny::reactive("Homo sapiens"), selection = shiny::reactive(sel())), {
    r <- session$getReturned()
    x <- rc_subset(list(a = c("SRR1", "SRR2"), b = c("SRR3", "ERR9")), "Homo sapiens", source = "cluster", label = "Clusters")
    expect_true(r$import(x)); session$flushReact()
    expect_identical(r$subset()$source, "cluster")
    expect_identical(r$subset()$groups$b, "SRR3")                 # runs outside the collection are dropped
    sel("SRR5"); session$flushReact()
    expect_false(r$commit_selection())                            # groups exist: the selection is not added silently
    expect_length(r$state()$groups, 2L)
    expect_false(r$import(rc_subset(list(z = "ERR1"), "Homo sapiens")))   # nothing of it is in this collection
    known_rv(c("SRR1", "ERR5")); session$flushReact()             # other collection
    expect_identical(rc_selgroups_names(r$state()), "a"); expect_identical(rc_subset_runs(r$subset()), "SRR1")
    known_rv("ERR5"); session$flushReact()
    expect_null(r$subset())
    known_rv(runs); sel(c("SRR7", "SRR8")); session$flushReact()
    expect_true(r$commit_selection()); session$flushReact()       # level button with a bare selection
    expect_identical(rc_subset_runs(r$subset()), c("SRR7", "SRR8"))
  })
})

test_that("subset builder with groups: sources replace or extend the groups; levels read the groups' subset", {
  meta <- data.table::data.table(Run = runs, INHIBITOR = rep(c("chx", "harr"), 5), BioProject = rep(c("P1", "P2"), each = 5))
  sel <- shiny::reactiveVal(NULL); back <- shiny::reactiveVal(NULL); groups <- NULL
  host <- function(input, output, session) {
    groups <<- rc_selgroups_server("groups", shiny::reactive(runs), shiny::reactive("Homo sapiens"), shiny::reactive(sel()))
    rc_subset_builder_server("b", shiny::reactive(meta), shiny::reactive("Homo sapiens"),
                             subset_in = shiny::reactive(back()), groups = groups)
  }
  shiny::testServer(host, {
    b <- session$getReturned()
    expect_null(b$subset())
    session$setInputs(`b-filter_column` = "", `b-split` = "INHIBITOR", `b-classes` = "raw", `b-min_libs` = 1, `b-label` = "")
    session$setInputs(`b-use_metadata` = 1)
    expect_identical(rc_subset_group_names(b$subset()), c("chx", "harr"))
    expect_identical(b$subset()$label, "By INHIBITOR")                 # named after the recipe
    expect_identical(b$subset()$source, "metadata")
    expect_identical(rc_selgroups_names(groups$state()), c("chx", "harr"))
    sel(c("SRR1", "SRR2")); session$flushReact(); groups$add(sel(), "mine"); session$flushReact()
    expect_identical(rc_subset_group_names(b$subset()), c("chx", "harr", "mine"))
    expect_identical(b$subset()$groups$chx, c("SRR3", "SRR5", "SRR7", "SRR9"))
    session$setInputs(`b-add_metadata` = 1)                        # append: existing groups stay
    expect_length(groups$state()$groups, 5L)
    session$setInputs(`b-paste` = "SRR9,x\nSRR10,y", `b-use_paste` = 1)     # replace
    expect_identical(b$subset()$groups, list(x = "SRR9", y = "SRR10"))
    session$setInputs(`b-filter_column` = "INHIBITOR", `b-filter_values` = "harr", `b-split` = "none", `b-use_metadata` = 2)
    expect_identical(rc_subset_group_names(b$subset()), "harr")        # T12: filter value = group name
    session$setInputs(`b-filter_values` = c("harr", "chx"), `b-use_metadata` = 3)
    expect_identical(rc_subset_group_names(b$subset()), "INHIBITOR: harr, chx")
    session$setInputs(`b-quick_inhibitor` = 1, `b-level_qc` = 1)
    expect_identical(b$level()$level, "qc")
    back(rc_subset(list(lasso = c("SRR4", "SRR5")), "Homo sapiens", source = "umap", label = "Global lasso"))
    session$flushReact()                                            # subset sent back from a level
    expect_identical(b$subset()$label, "Global lasso"); expect_identical(rc_selgroups_names(groups$state()), "lasso")
    session$setInputs(`b-clear` = 1)
    expect_null(b$subset()); expect_length(groups$state()$groups, 0L)
    sel(c("SRR6", "SRR7")); session$flushReact()
    session$setInputs(`b-level_single` = 1)                         # bare selection + level button = one group
    expect_identical(b$level()$level, "single_locus")
    expect_identical(rc_subset_runs(b$subset()), c("SRR6", "SRR7"))
    # share-link round trip of the groups' subset
    q <- rc_subset_to_json(b$subset()); again <- rc_subset_from_json(q, runs)
    expect_identical(again$groups, b$subset()$groups)
  })
})

test_that("recipe names and group descriptions", {
  expect_identical(rc_selection_recipe_name(list(filters = list(TISSUE = "liver"))), "liver")
  expect_identical(rc_selection_recipe_name(list(filters = list(TISSUE = c("liver", "kidney")))), "TISSUE: liver, kidney")
  expect_identical(rc_selection_recipe_name(list(filters = list(TISSUE = letters[1:5]))), "TISSUE: a, b, c +2")
  expect_identical(rc_selection_recipe_name(list(filters = list(TISSUE = "liver"), split = "INHIBITOR")), "liver by INHIBITOR")
  expect_identical(rc_selection_recipe_name(list(filters = list(), split = "INHIBITOR")), "By INHIBITOR")
  expect_identical(rc_selection_recipe_name(list(filters = list())), "All libraries")
  st <- rc_selgroups_add(rc_selgroups_empty(), c("SRR1", "SRR2"), "a")
  expect_match(st$groups[[1]]$description, "Picked on the UMAP \\(2 libraries when made\\)")
  st <- rc_selgroups_add(st, c("SRR2", "SRR3"), "b", description = "Tissue = liver")
  st <- rc_selgroups_combine(st, c("g1", "g2"), "exclude")
  expect_identical(st$groups[[3]]$description, "a without: b")
  x <- rc_selgroups_to_subset(st, "Homo sapiens")
  expect_identical(x$recipe$group_descriptions$b, "Tissue = liver")       # context bar chip tooltip
  m <- rc_context_model(NULL, x)
  expect_identical(m$groups$description[m$groups$name == "b"], "Tissue = liver")
  back <- rc_selgroups_from_subset(x)
  expect_identical(back$groups[[2]]$description, "Tissue = liver")
  meta <- rc_subset_from_metadata(data.frame(Run = runs, TISSUE = "liver"), "Homo sapiens", filters = list(TISSUE = "liver"), label = "liver")
  expect_match(rc_selgroups_from_subset(meta)$groups[[1]]$description, "TISSUE = liver")
})

test_that("default group names: legend category, numbered lassos, table filter", {
  none <- list(global = "", columns = c("", ""))
  st <- rc_selgroups_empty()
  ev <- list(idx = list(0, 1, 2), source = "legend", label = "kidney", column = "Tissue")
  h <- observatory_selection_hint(ev, c("a", "b", "c"), none, st)
  expect_identical(h$name, "kidney"); expect_identical(h$description, "Tissue = kidney"); expect_identical(h$source, "metadata")
  expect_identical(observatory_selection_hint(list(idx = list(0, 1), source = "lasso"), c("a", "b"), none, st)$name, "Lasso 1")
  st <- rc_selgroups_add(st, "a", "Lasso 1")
  expect_identical(observatory_selection_hint(list(idx = list(0, 1), source = "lasso"), c("a", "b"), none, st)$name, "Lasso 2")
  # a box-drawn group is "Box k", numbered on its own (D2)
  expect_identical(observatory_selection_hint(list(idx = list(0, 1), source = "box"), c("a", "b"), none, st)$name, "Box 1")
  st_box <- rc_selgroups_add(st, "b", "Box 1")
  expect_identical(observatory_selection_hint(list(idx = list(0, 1), source = "box"), c("a", "b"), none, st_box)$name, "Box 2")
  # a stale legend event (the highlight was changed by "Show" of a group) is not used
  expect_identical(observatory_selection_hint(ev, c("a", "b"), none, st)$name, "Lasso 2")
  tab <- observatory_selection_hint(NULL, NULL, list(global = "", columns = c("hek293", "")), st)
  expect_identical(tab$name, "hek293"); expect_identical(tab$source, "table"); expect_match(tab$description, "Table filter: hek293")
  both <- observatory_selection_hint(ev, c("a", "b", "c"), list(global = "chx", columns = ""), st)
  expect_identical(both$name, "kidney, chx"); expect_identical(both$source, "manual")
  expect_null(observatory_selection_hint(NULL, NULL, none, st)$name)
})
