# NHIS 2014–2025: concurrent use of three categories, adults 18+.
# Rscript 070-polyuse-prevalence_2014-2025.r [historical.RData] [recent.RData] [output_dir]
# In R: source("070-polyuse-prevalence_2014-2025.r"); run_extended_polyuse()
# Run from the project directory. Requires scripts 030, 040 and 060 and data.table/survey.
# Results are independent of earlier analyses; input files remain unchanged.

extended_smoking_products <- function(year) {
    if (year == 2014) c("cigarettes", "other_smoked") else
        c("cigarettes", "cigars", if (year <= 2023) "pipes_hookah")
}

extended_smoking_definition <- function(year) {
    if (year == 2014) "cigarettes_other_smoked_combined" else
        if (year <= 2023) "cigarettes_cigars_pipes_hookah" else "cigarettes_cigars_only"
}

prepare_extended_polyuse <- function(d, year, poly) {
    category_columns <- character()
    for (i in c("daily", "current")) {
        columns <- paste(extended_smoking_products(year), i, sep = "_")
        if (!all(columns %in% names(d))) stop("Missing smoked tobacco components: ", year)
        d[[paste0("smoked_", i)]] <- poly$union_binary(d[columns])
        category_columns <- c(category_columns, paste(c("smoked", "ecigarettes", "smokeless"), i, sep = "_"))
    }
    # Common denominator for daily/current and all patterns within a year/domain.
    complete <- complete.cases(d[category_columns])
    d$polyuse_complete <- complete
    for (i in c("daily", "current")) {
        x <- as.matrix(d[paste(c("smoked", "ecigarettes", "smokeless"), i, sep = "_")])
        x[!complete, ] <- NA_real_
        n <- rowSums(x)
        pattern <- as.numeric(x %*% c(1, 2, 4))
        d[[paste0("category_count_", i)]] <- n
        d[[paste0("pattern_code_", i)]] <- pattern
        outcomes <- list(no_use = n == 0, any_use = n >= 1, single_use = n == 1,
            dual_use = n == 2, triple_use = n == 3, poly_use = n >= 2,
            pattern_none = pattern == 0, pattern_smoked_only = pattern == 1,
            pattern_ecigarettes_only = pattern == 2, pattern_smokeless_only = pattern == 4,
            pattern_smoked_ecigarettes = pattern == 3, pattern_smoked_smokeless = pattern == 5,
            pattern_ecigarettes_smokeless = pattern == 6, pattern_all_three = pattern == 7)
        for (o in names(outcomes)) d[[paste(o, i, sep = "_")]] <- as.numeric(outcomes[[o]])
    }
    stopifnot(all(d$category_count_daily <= d$category_count_current, na.rm = TRUE))
    d
}

estimate_extended_polyuse <- function(d, year, h, poly, include_sex_age, variant) {
    definitions <- poly$polyuse_definitions()
    # The design keeps all respondents but only the required columns.
    columns <- c("WTFA_A", "PSTRAT", "PPSU", "sex", "age_group", "polyuse_complete",
        as.vector(outer(definitions$outcome, c("daily", "current"), paste, sep = "_")))
    d <- d[columns]
    design <- survey::svydesign(ids = ~PPSU, strata = ~PSTRAT, weights = ~WTFA_A,
                                nest = TRUE, data = d)
    rows <- list()
    for (g in h$make_domains(d, include_sex_age)) for (o in definitions$outcome)
        for (i in c("daily", "current")) {
            row <- h$estimate_cell(design, d, g, o, i, year)
            data.table::setnames(row, "product", "outcome")
            row[, `:=`(table = definitions$table[match(o, definitions$outcome)],
                smokeless_definition = if (year <= 2023) "without_explicit_nicotine_pouches" else
                    "includes_nicotine_pouches",
                smoking_definition = extended_smoking_definition(year),
                denominator = "all_adults_with_complete_three_category_status",
                variant = variant,
                current_definition = if (variant == "include_rarely_2014")
                    "includes_rarely_for_other_smoked_and_smokeless" else "every_day_or_some_days",
                survey_period = if (year < 2019) "pre_redesign" else "post_redesign")]
            rows[[length(rows) + 1L]] <- row
        }
    result <- data.table::rbindlist(rows)
    poly$validate_polyuse_results(result)
    denominators <- result[, .(n_denominators = data.table::uniqueN(n_valid),
        n_weighted_denominators = data.table::uniqueN(weighted_denominator)),
        by = .(year, grouping, sex, age_group)]
    stopifnot(all(denominators$n_denominators == 1L), all(denominators$n_weighted_denominators == 1L))
    list(result = result, design_df = survey::degf(design))
}

run_extended_polyuse <- function(historical_file = "data/nhis0418.RData",
    recent_file = "data/nhis1925.RData", output_dir = "results/polyuse-prevalence-2014-2025",
    years = 2014:2025, include_sex_age = TRUE,
    product_file = "060-product-prevalence_2014-2025.r",
    helper_file = "030-product-prevalence.r", polyuse_file = "040-polyuse-prevalence.r") {
    if (!length(years) || anyNA(years) || any(!years %in% 2014:2025) || anyDuplicated(years))
        stop("years must contain unique years 2014–2025")
    ext <- new.env(parent = globalenv()); sys.source(product_file, envir = ext)
    h <- ext$load_extended_helpers(helper_file)
    poly <- ext$load_extended_helpers(polyuse_file)
    old <- options(survey.lonely.psu = "fail", survey.adjust.domain.lonely = FALSE)
    on.exit(options(old))
    historical <- new.env(); recent <- new.env()
    load(historical_file, historical); load(recent_file, recent)
    results <- sensitivity <- availability <- list()
    for (year in years) {
        message("NHIS poly use ", year)
        object <- sprintf("d%02d", year %% 100)
        input <- if (year <= 2018) historical else recent
        if (!exists(object, input, inherits = FALSE)) stop("Object not found: ", object)
        prepared <- if (year <= 2018) ext$prepare_historical(input[[object]], year, h,
            cancer = if (year == 2015) input[["d15c"]] else NULL) else
            h$prepare_year(ext$normalize_nhis(input[[object]]), year)
        base <- prepared$data
        main_complete <- NULL
        for (variant in c("main", if (year == 2014) "include_rarely_2014")) {
            d <- base
            if (variant == "include_rarely_2014") for (p in c("other_smoked", "smokeless")) {
                v <- ext$historical_product_map(year)[[p]]
                d[[paste0(p, "_current")]] <- ext$recode_rarely_2014(
                    d[[v[1]]], d[[v[2]]], h, include_rarely = TRUE)$current
            }
            d <- prepare_extended_polyuse(d, year, poly)
            if (variant == "main") main_complete <- d$polyuse_complete else
                stopifnot(identical(main_complete, d$polyuse_complete))
            fit <- estimate_extended_polyuse(d, year, h, poly, include_sex_age, variant)
            if (variant == "main") results[[length(results) + 1L]] <- fit$result else
                sensitivity[[length(sensitivity) + 1L]] <- fit$result
            availability[[length(availability) + 1L]] <- data.table::data.table(
                year, variant, n_records = nrow(d), n_complete = sum(d$polyuse_complete),
                n_incomplete = sum(!d$polyuse_complete),
                weighted_complete_pct = 100 * weighted.mean(d$polyuse_complete, d$WTFA_A),
                n_unknown_sex = sum(is.na(d$sex)), n_unknown_age = sum(is.na(d$age_group)),
                n_strata = length(unique(d$PSTRAT)), design_df = fit$design_df,
                source_file = if (year <= 2018) historical_file else recent_file,
                source_object = if (year == 2015) "d15+d15c" else object,
                smoking_definition = extended_smoking_definition(year))
        }
    }
    result <- data.table::rbindlist(results)
    sens <- if (length(sensitivity)) data.table::rbindlist(sensitivity) else result[0]
    poly$validate_polyuse_results(result)
    if (nrow(sens)) poly$validate_polyuse_results(sens)
    display <- data.table::copy(result)
    display[, prevalence_ci95 := ifelse(is.na(ci95_lower_pct), sprintf("%.2f (NA)", prevalence_pct),
        sprintf("%.2f (%.2f–%.2f)", prevalence_pct, ci95_lower_pct, ci95_upper_pct))]
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(result, file.path(output_dir, "nhis-polyuse-prevalence-2014-2025.csv"), na = "NA")
    data.table::fwrite(display, file.path(output_dir, "nhis-polyuse-prevalence-formatted.csv"), na = "NA")
    data.table::fwrite(sens, file.path(output_dir, "nhis-polyuse-2014-rarely-sensitivity.csv"), na = "NA")
    data.table::fwrite(data.table::rbindlist(availability), file.path(output_dir, "nhis-polyuse-input-status.csv"))
    data.table::fwrite(poly$polyuse_definitions(), file.path(output_dir, "nhis-polyuse-definitions.csv"))
    writeLines(c(
        "NHIS 2014–2025, adults 18+. Categories: smoked tobacco, e-cigarettes, smokeless products.",
        "2014: smoked = cigarettes OR the combined other_smoked category. Cigars and pipes not separated.",
        "2015–2023: smoked = cigarettes OR cigars OR pipes/hookah.",
        "2024–2025: smoked = cigarettes OR cigars; the absence of pipe questions does not mean non-use.",
        "From 2024 the smokeless definition explicitly includes nicotine pouches.",
        "Poly use = >=2 categories; dual = 2; triple = 3. Cigarettes and cigars are one category.",
        "Daily: category used every day. Current: every day or on some days.",
        "Daily poly use requires >=2 categories daily. Single daily does not exclude other categories on some days.",
        "Concurrent use refers to the same period, not the same session.",
        "Cigarettes: the >=100 lifetime cigarettes threshold is kept.",
        "2014: rarely code=0 in the main current for other_smoked and smokeless; it is not missing data.",
        "A separate sensitivity analysis counts rarely as current for these two products; e-cigarettes unchanged.",
        "Sensitivity covers daily/current and all patterns; daily and the common denominator remain the same.",
        "2014 has a different measurement; the sensitivity variant does not remove this difference.",
        "2015: d15+d15c linked by SRVY_YR/HHX/FMX/FPX, with checks of weight and design consistency.",
        "2019: questionnaire and weighting change; mark the methodological break when presenting trends.",
        "OR: 1,NA -> 1; 0,NA -> NA; 0,0 -> 0. Lack of measurement is not recoded to zero.",
        "Denominator: all adults with known status of the three categories for both daily and current.",
        "The denominator is common to all patterns and both frequencies within a year/domain.",
        "These are not percentages among users only. Unknown statuses excluded from the denominator.",
        "Full sample design before subsetting domains and valid responses; nest=TRUE, Taylor SE.",
        "Weights WTFA_SA up to 2018, WTFA_A from 2019; STRAT_P/PSU_P in 2014–2015, PSTRAT/PPSU from 2016.",
        "95% CI logit-t with domain df. p=0/1: no logit CI, explicit status. small_cell is not an NCHS rule.",
        "Each year separately; not age-standardised. Domains: total, sex, age and optionally sex × age.",
        "Age: 18–24, 25–44, 45–64, 65+; unknown sex/age excludes only from the relevant domains.",
        "No/single/dual/triple and the eight exclusive patterns sum to 100% in each domain.",
        paste("Years in this run:", paste(years, collapse = ", "))
    ), file.path(output_dir, "analysis-notes.txt"))
    capture.output(sessionInfo(), file = file.path(output_dir, "session-info.txt"))
    message("Saved ", nrow(result), " estimates and ", nrow(sens), " sensitivity estimates to: ", output_dir)
    print(result[grouping == "total" & outcome == "poly_use",
        .(year, indicator, prevalence_pct, ci95_lower_pct, ci95_upper_pct, n_valid, n_missing)])
    invisible(result)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    nhis_extended_polyuse <- run_extended_polyuse(
        historical_file = if (length(args) >= 1L) args[1] else "data/nhis0418.RData",
        recent_file = if (length(args) >= 2L) args[2] else "data/nhis1925.RData",
        output_dir = if (length(args) >= 3L) args[3] else "results/polyuse-prevalence-2014-2025")
}
