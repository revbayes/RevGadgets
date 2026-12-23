context("tests the plotAncStatesPie function")
# note - this test does NOT compare the layers elements of the plot objects.
test_that("plots pies of ancestral states", {
  # get files
  tree_file <-
    system.file("extdata",
                "dec/small_dec.tre",
                package = "RevGadgets")
  plot_file <-
    system.file("extdata",
                "graphs/plotAncStatesPie_df.rds",
                package = "RevGadgets")

  # make a new plot
  # labels that correspond to each region/ possible combination of regions
  labs <- c(
    "1" = "K",
    "2" = "O",
    "3" = "M",
    "4" = "H",
    "5" = "KO",
    "6" = "KM",
    "7" = "OM",
    "8" = "KH",
    "9" = "OH",
    "10" = "MH",
    "11" = "KOM",
    "12" = "KOH",
    "13" = "KMH",
    "14" = "OMH",
    "15" = "KOMH"
  )
  dec_example  <- processAncStates(tree_file , state_labels = labs)
  # Use the state_labels in the returned tidytree object to define color palette
  # These state_labels may be a subset of the labels you provided
  # (not all possible regions may be sampled in the dataset)
  colors <-
    colorRampPalette(colFun(12))(length(dec_example@state_labels))
  names(colors) <- dec_example@state_labels
  # create plot
  plot_new <-
    plotAncStatesPie(
      t = dec_example,
      pie_colors = colors,
      tip_labels_size = 2,
      cladogenetic = TRUE,
      tip_labels_offset = 0.01,
      timeline = F,
      node_pie_size = .5,
      tip_pie_size = .3
    ) +
    ggplot2::scale_x_continuous(limits = c(-0.5, 1)) +
    ggplot2::theme(legend.position = c(0.1, 0.75))

  # read original plot object
  plot_orig <- readRDS(plot_file)

  tmp <- tempdir()
  pdf(paste0(tmp,"/Rplots.pdf"))

  # test for errors in plot_new
  expect_error(print(plot_new), NA)

  dev.off()

  # compare plot data objects
  expect_equal(
    as.data.frame(plot_new$data),
    as.data.frame(plot_orig),
    ignore_attr = TRUE
  )

})

test_that("cladogenetic plotAncStatesPie does not overlay a shoulder pie on the root", {
  # Minimal cladogenetic tree mimicking RevBayes output where the root has no
  # parent branch and therefore start_state_* = NA and start_state_*_pp = 0.
  tree_str <- paste0(
    "#NEXUS\n",
    "Begin trees;\n",
    "tree TREE1 = [&R]",
    "((A[&index=1,posterior=1.0,end_state_1=0,end_state_2=NA,end_state_3=NA,",
    "end_state_1_pp=1.0,end_state_2_pp=0.0,end_state_3_pp=0.0,end_state_other_pp=0.0,",
    "start_state_1=0,start_state_2=1,start_state_3=2,",
    "start_state_1_pp=0.7,start_state_2_pp=0.2,start_state_3_pp=0.1,start_state_other_pp=0.0]:1.0,",
    "B[&index=2,posterior=1.0,end_state_1=1,end_state_2=NA,end_state_3=NA,",
    "end_state_1_pp=1.0,end_state_2_pp=0.0,end_state_3_pp=0.0,end_state_other_pp=0.0,",
    "start_state_1=1,start_state_2=0,start_state_3=2,",
    "start_state_1_pp=0.6,start_state_2_pp=0.3,start_state_3_pp=0.1,start_state_other_pp=0.0]:1.0)",
    "[&index=4,posterior=1.0,end_state_1=2,end_state_2=0,end_state_3=1,",
    "end_state_1_pp=0.5,end_state_2_pp=0.3,end_state_3_pp=0.2,end_state_other_pp=0.0,",
    "start_state_1=0,start_state_2=1,start_state_3=2,",
    "start_state_1_pp=0.5,start_state_2_pp=0.3,start_state_3_pp=0.2,start_state_other_pp=0.0]:1.0,",
    "C[&index=3,posterior=1.0,end_state_1=2,end_state_2=NA,end_state_3=NA,",
    "end_state_1_pp=1.0,end_state_2_pp=0.0,end_state_3_pp=0.0,end_state_other_pp=0.0,",
    "start_state_1=2,start_state_2=0,start_state_3=1,",
    "start_state_1_pp=0.8,start_state_2_pp=0.1,start_state_3_pp=0.1,start_state_other_pp=0.0]:2.0)",
    "[&index=5,posterior=1.0,end_state_1=2,end_state_2=1,end_state_3=0,",
    "end_state_1_pp=0.6,end_state_2_pp=0.25,end_state_3_pp=0.15,end_state_other_pp=0.0,",
    "start_state_1=NA,start_state_2=NA,start_state_3=NA,",
    "start_state_1_pp=0.0,start_state_2_pp=0.0,start_state_3_pp=0.0,start_state_other_pp=0.0]:0.5;\n",
    "End;\n"
  )

  tf <- tempfile(fileext = ".tre")
  on.exit(unlink(tf), add = TRUE)
  writeLines(tree_str, tf)

  states <- processAncStates(
    tf,
    state_labels = c("0" = "Old", "1" = "Young", "2" = "Both")
  )
  pie <- plotAncStatesPie(
    t = states,
    cladogenetic = TRUE,
    pie_colors = c("Old" = "#FF0000", "Young" = "#00FF00", "Both" = "#0000FF")
  )

  is_geom_plot <- vapply(
    pie$layers,
    function(l) inherits(l$geom, "GeomPlot"),
    logical(1)
  )
  expect_equal(sum(is_geom_plot), 1L)

  pie_layer <- pie$layers[[which(is_geom_plot)]]
  root_node <- length(states@phylo$tip.label) + 1L

  # Root should have only its node pie (no spurious shoulder pie overlaid)
  expect_equal(sum(pie_layer$data$node == root_node), 1L)

  # Total pies: 2 internal nodes + 4 non-root shoulders + 3 tips = 9
  expect_equal(nrow(pie_layer$data), 9L)

  tmp <- tempdir()
  pdf(file.path(tmp, "Rplots_root_test.pdf"))
  on.exit(dev.off(), add = TRUE)
  expect_error(print(pie), NA)
})
