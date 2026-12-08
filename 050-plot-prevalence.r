# NHIS 2019–2025: trend figures from the outputs of scripts 030 and 040.
# Rscript 050-plot-prevalence.r
# Optionally: Rscript 050-plot-prevalence.r product.csv polyuse.csv output_dir
# In R: source("050-plot-prevalence.r"); plots <- run_prevalence_plots()
# Default: six figures for the total population, each as PDF and PNG (300 dpi).
# Optional breakdowns: run_prevalence_plots(groupings=c("total","sex","age","sex_age"))
# No re-estimation of prevalence; the only source is the ready-made CSV tables.
# Required packages: install.packages(c("data.table", "ggplot2"))

for (pkg in c("data.table", "ggplot2")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Package missing: ", pkg)
}

plot_series <- function() {
    list(
        products = c(cigarettes = "Cigarettes", ecigarettes = "E-cigarettes",
                     cigars = "Cigars", smokeless = "Smokeless products",
                     pipes_hookah = "Pipes / hookah"),
        polyuse_counts = c(single_use = "Single use (1 category)",
                          dual_use = "Dual use (2 categories)",
                          triple_use = "Triple use (3 categories)",
                          poly_use = "Poly use (2–3 categories)"),
        polyuse_patterns = c(pattern_smoked_ecigarettes = "Smoked + e-cigarettes",
                            pattern_smoked_smokeless = "Smoked + smokeless",
                            pattern_ecigarettes_smokeless = "E-cigarettes + smokeless",
                            pattern_all_three = "All three categories")
    )
}

read_plot_input <- function(path, id_column) {
    d <- data.table::fread(path, na.strings = "NA")
    required <- c("year", id_column, "indicator", "grouping", "sex", "age_group",
                  "prevalence_pct", "ci95_lower_pct", "ci95_upper_pct", "status", "small_cell")
    missing <- setdiff(required, names(d))
    if (length(missing)) stop(path, ": missing columns: ", paste(missing, collapse = ", "))
    if (anyDuplicated(d[, c("year", id_column, "indicator", "grouping", "sex", "age_group"),
                        with = FALSE])) stop(path, ": powielone estymaty")
    if (any(!is.na(d$prevalence_pct) &
            (!is.finite(d$prevalence_pct) | d$prevalence_pct < 0 | d$prevalence_pct > 100)))
        stop(path, ": invalid percentages")
    if (any(d$status == "ok" & (is.na(d$ci95_lower_pct) | is.na(d$ci95_upper_pct) |
        d$ci95_lower_pct > d$prevalence_pct | d$ci95_upper_pct < d$prevalence_pct)))
        stop(path, ": invalid confidence intervals")
    d
}

make_prevalence_plot <- function(d, family, indicator, grouping, labels,
                                 mark_small_cells = TRUE) {
    # Series colours are identical in the current and daily figures.
    colours <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#5B5B5B")
    palette <- stats::setNames(colours[seq_along(labels)], names(labels))
    d <- data.table::copy(d)
    grouping_name <- grouping
    d[, series := factor(series, levels = names(labels))]
    d[, panel := if (grouping_name == "total") "All adults" else if (grouping_name == "sex")
        ifelse(sex == "male", "Men", "Women") else if (grouping_name == "age")
        paste0(age_group, " years") else paste(ifelse(sex == "male", "Men", "Women"), age_group, sep = ", ")]
    panel_order <- unique(d[order(match(sex, c("all", "male", "female")),
                                  match(age_group, c("all", "18-24", "25-44", "45-64", "65+"))), panel])
    d[, panel := factor(panel, levels = panel_order)]
    title <- if (family == "products") {
        paste("Prevalence of", indicator, "use by product")
    } else if (family == "polyuse_counts") {
        paste("Prevalence of", indicator, "use by number of categories")
    } else paste("Prevalence of", indicator, "poly use by combination")
    subtitle <- "NHIS 2019–2025 · US adults aged 18+ · Weighted estimates and 95% confidence intervals"
    # Measurement change from 2024; separator placed halfway between survey years.
    caption <- if (family == "products") c(
        "From 2024, smokeless products explicitly include nicotine pouches; pipes / hookah were not assessed."
    ) else c(
        "Categories: smoked tobacco, e-cigarettes and smokeless products. From 2024, pipes / hookah were not assessed",
        "and nicotine pouches were explicitly included in smokeless products. Denominator: adults with complete category status."
    )
    if (family == "polyuse_counts") caption <- c(caption,
        "Poly use includes dual and triple use; these three series overlap.")
    if (family == "polyuse_patterns") caption <- c(caption,
        "Combinations are exclusive: each pair excludes the third category.")
    if (family != "products" && indicator == "daily") caption <- c(caption,
        "Daily poly use requires daily use of at least two categories; occasional use of other categories is not counted here.")
    if (mark_small_cells && any(d$small_cell, na.rm = TRUE)) caption <- c(caption,
        "Open circles: small cells (n < 50, users < 10 or non-users < 10); exploratory flag, not an NCHS suppression rule.")
    if (any(d$status != "ok")) caption <- c(caption,
        "Points without confidence intervals: logit CI unavailable (see source-table status).")
    d[, point_type := ifelse(mark_small_cells & small_cell, "small", "regular")]
    p <- ggplot2::ggplot(d, ggplot2::aes(x = year, y = prevalence_pct,
                                      colour = series, fill = series, group = series)) +
        ggplot2::geom_vline(xintercept = 2023.5, colour = "grey60", linewidth = 0.45,
                            linetype = "dashed") +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = ci95_lower_pct, ymax = ci95_upper_pct),
                             alpha = 0.10, colour = NA, show.legend = FALSE, na.rm = TRUE) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = ci95_lower_pct, ymax = ci95_upper_pct),
                               width = 0.10, linewidth = 0.35, show.legend = FALSE, na.rm = TRUE) +
        ggplot2::geom_line(linewidth = 0.8, na.rm = TRUE) +
        ggplot2::geom_point(ggplot2::aes(shape = point_type), size = 2.3, stroke = 0.8, na.rm = TRUE) +
        ggplot2::scale_shape_manual(values = c(regular = 16, small = 1), guide = "none") +
        ggplot2::scale_colour_manual(values = palette, breaks = names(labels), labels = unname(labels), drop = FALSE) +
        ggplot2::scale_fill_manual(values = palette, breaks = names(labels), labels = unname(labels), drop = FALSE) +
        ggplot2::scale_x_continuous(breaks = 2019:2025, limits = c(2018.8, 2025.2),
                                    expand = ggplot2::expansion(mult = 0)) +
        ggplot2::scale_y_continuous(limits = c(0, NA),
                                    expand = ggplot2::expansion(mult = c(0, 0.08)),
                                    labels = function(x) paste0(format(x, trim = TRUE), "%")) +
        ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = "Prevalence (%)",
                      colour = NULL, fill = NULL, caption = paste(caption, collapse = "\n")) +
        ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2, byrow = TRUE)) +
        ggplot2::theme_minimal(base_size = 11, base_family = "sans") +
        ggplot2::theme(
            panel.grid.minor = ggplot2::element_blank(),
            panel.grid.major.x = ggplot2::element_blank(),
            panel.grid.major.y = ggplot2::element_line(colour = "grey90", linewidth = 0.35),
            axis.text = ggplot2::element_text(colour = "grey25"),
            plot.title = ggplot2::element_text(size = 17, face = "bold", margin = ggplot2::margin(b = 6)),
            plot.subtitle = ggplot2::element_text(size = 10, colour = "grey35", margin = ggplot2::margin(b = 14)),
            plot.caption = ggplot2::element_text(size = 8, colour = "grey35", hjust = 0,
                                                 lineheight = 1.2, margin = ggplot2::margin(t = 12)),
            legend.position = "bottom", legend.text = ggplot2::element_text(size = 10),
            legend.key.width = grid::unit(1.3, "cm"),
            plot.margin = ggplot2::margin(16, 20, 14, 14),
            strip.text = ggplot2::element_text(face = "bold", margin = ggplot2::margin(b = 8)))
    if (grouping != "total") p <- p + ggplot2::facet_wrap(~panel, ncol = 2)
    p
}

run_prevalence_plots <- function(
    product_file = "results/product-prevalence/nhis-product-prevalence-2019-2025.csv",
    polyuse_file = "results/polyuse-prevalence/nhis-polyuse-prevalence-2019-2025.csv",
    output_dir = "results/figures", groupings = "total", mark_small_cells = TRUE) {
    if (any(!groupings %in% c("total", "sex", "age", "sex_age"))) stop("Unknown grouping")
    products <- read_plot_input(product_file, "product")
    polyuse <- read_plot_input(polyuse_file, "outcome")
    data.table::setnames(products, "product", "series")
    data.table::setnames(polyuse, "outcome", "series")
    specs <- plot_series()
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    plots <- list()
    manifest <- list()
    for (family in names(specs)) for (indicator_value in c("current", "daily"))
        for (grouping_value in unique(groupings)) {
            labels <- specs[[family]]
            input <- if (family == "products") products else polyuse
            d <- input[indicator == indicator_value & grouping == grouping_value & series %in% names(labels)]
            if (!nrow(d)) stop("No data: ", family, "/", indicator_value, "/", grouping_value)
            missing <- setdiff(names(labels), unique(d$series))
            if (length(missing)) stop("Missing series: ", paste(missing, collapse = ", "))
            data.table::setorder(d, series, sex, age_group, year)
            p <- make_prevalence_plot(d, family, indicator_value, grouping_value, labels, mark_small_cells)
            name <- paste("nhis", family, indicator_value, grouping_value, sep = "-")
            plots[[name]] <- p
            height <- switch(grouping_value, total = 7.6, sex = 8.1, age = 10.1, sex_age = 14.0)
            # PDF via cairo: correct embedding of Unicode characters in captions.
            if (!capabilities("cairo")) stop("PDF export requires cairo support in R")
            ggplot2::ggsave(file.path(output_dir, paste0(name, ".pdf")), p,
                            device = grDevices::cairo_pdf, width = 11, height = height, bg = "white")
            ggplot2::ggsave(file.path(output_dir, paste0(name, ".png")), p,
                            width = 11, height = height, dpi = 300, bg = "white")
            manifest[[name]] <- data.table::data.table(figure = name, family = family,
                indicator = indicator_value, grouping = grouping_value,
                n_estimates = nrow(d), n_small_cells = sum(d$small_cell),
                n_missing_ci = sum(is.na(d$ci95_lower_pct) | is.na(d$ci95_upper_pct)))
            message("Saved ", name, ": PNG and PDF")
        }
    data.table::fwrite(data.table::rbindlist(manifest), file.path(output_dir, "figure-index.csv"))
    capture.output(sessionInfo(), file = file.path(output_dir, "session-info.txt"))
    invisible(plots)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    nhis_prevalence_plots <- run_prevalence_plots(
        product_file = if (length(args) >= 1L) args[1] else
            "results/product-prevalence/nhis-product-prevalence-2019-2025.csv",
        polyuse_file = if (length(args) >= 2L) args[2] else
            "results/polyuse-prevalence/nhis-polyuse-prevalence-2019-2025.csv",
        output_dir = if (length(args) >= 3L) args[3] else "results/figures")
}
