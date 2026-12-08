# NHIS 2019–2025: concurrent use of three product categories, adults 18+.
# Rscript 040-polyuse-prevalence.r [input.RData] [output_dir]
# By default run from the project directory. Requires 030-product-prevalence.r.
# In R: source("040-polyuse-prevalence.r"); result <- run_polyuse_prevalence()
# Does not modify the source data, the previous script or its results.

# Functions from the previous analysis are loaded into a separate environment;
# sys.source does not run the previous script's CLI section. A different path
# can be given via helper_file.
load_polyuse_helpers <- function(helper_file) {
    if (!file.exists(helper_file)) stop("Helper script not found: ", helper_file)
    helpers <- new.env(parent = globalenv())
    sys.source(helper_file, envir = helpers)
    helpers
}

# Logical OR that preserves missing-data information:
# 1,NA -> 1; 0,NA -> NA; 0,0 -> 0. Missing values are not recoded as non-use.
union_binary <- function(x) {
    x <- as.matrix(x)
    if (any(!is.na(x) & !x %in% 0:1)) stop("OR requires values 0/1/NA")
    positive <- rowSums(x == 1, na.rm = TRUE) > 0
    known <- rowSums(is.na(x)) == 0
    ifelse(positive, 1, ifelse(known, 0, NA_real_))
}

polyuse_definitions <- function() {
    data.table::data.table(
        outcome = c("no_use", "any_use", "single_use", "dual_use", "triple_use", "poly_use",
                    "pattern_none", "pattern_smoked_only", "pattern_ecigarettes_only",
                    "pattern_smokeless_only", "pattern_smoked_ecigarettes",
                    "pattern_smoked_smokeless", "pattern_ecigarettes_smokeless", "pattern_all_three"),
        table = c(rep("category_count", 6), rep("exclusive_pattern", 8)),
        definition = c(
            "0 categories", "At least 1 category", "Exactly 1 category",
            "Exactly 2 categories", "Exactly 3 categories", "At least 2 categories",
            "No category", "Smoked tobacco only", "E-cigarettes only",
            "Smokeless products only", "Smoked tobacco + e-cigarettes, without smokeless",
            "Smoked tobacco + smokeless, without e-cigarettes",
            "E-cigarettes + smokeless, without smoked tobacco", "All three categories"))
}

prepare_polyuse <- function(d, year) {
    smoking_products <- c("cigarettes", "cigars", if (year <= 2023) "pipes_hookah")
    category_columns <- character()
    for (indicator in c("daily", "current")) {
        columns <- paste(smoking_products, indicator, sep = "_")
        d[[paste0("smoked_", indicator)]] <- union_binary(d[columns])
        category_columns <- c(category_columns, paste(c("smoked", "ecigarettes", "smokeless"),
                                                       indicator, sep = "_"))
    }
    # One common denominator for both frequencies and all poly-use outcomes.
    # Known status of all three categories is required for both daily and current.
    # Not every smoked-tobacco component must be known, as long as the OR is known.
    complete <- complete.cases(d[category_columns])
    d$polyuse_complete <- complete
    for (indicator in c("daily", "current")) {
        columns <- paste(c("smoked", "ecigarettes", "smokeless"), indicator, sep = "_")
        categories <- as.matrix(d[columns])
        categories[!complete, ] <- NA_real_
        n <- rowSums(categories)
        # Bits 1=smoked, 2=ecigarettes, 4=smokeless -> eight mutually exclusive patterns.
        pattern <- as.numeric(categories %*% c(1, 2, 4))
        d[[paste0("category_count_", indicator)]] <- n
        d[[paste0("pattern_code_", indicator)]] <- pattern
        outcomes <- list(no_use = n == 0, any_use = n >= 1, single_use = n == 1,
                         dual_use = n == 2, triple_use = n == 3, poly_use = n >= 2,
                         pattern_none = pattern == 0, pattern_smoked_only = pattern == 1,
                         pattern_ecigarettes_only = pattern == 2,
                         pattern_smokeless_only = pattern == 4,
                         pattern_smoked_ecigarettes = pattern == 3,
                         pattern_smoked_smokeless = pattern == 5,
                         pattern_ecigarettes_smokeless = pattern == 6,
                         pattern_all_three = pattern == 7)
        for (name in names(outcomes)) d[[paste(name, indicator, sep = "_")]] <-
            as.numeric(outcomes[[name]])
    }
    stopifnot(all(d$category_count_daily <= d$category_count_current, na.rm = TRUE))
    d
}

validate_polyuse_results <- function(result) {
    keys <- c("year", "indicator", "grouping", "sex", "age_group")
    counts <- data.table::dcast(result[table == "category_count"],
        year + indicator + grouping + sex + age_group ~ outcome, value.var = "prevalence_pct")
    near <- function(x, y) all(abs(x - y) < 1e-7, na.rm = TRUE)
    stopifnot(near(counts$no_use + counts$single_use + counts$dual_use + counts$triple_use, 100),
              near(counts$poly_use, counts$dual_use + counts$triple_use),
              near(counts$any_use, 100 - counts$no_use))
    patterns <- result[table == "exclusive_pattern", .(total = sum(prevalence_pct)), by = keys]
    stopifnot(near(patterns$total, 100), !anyDuplicated(result[, c(keys, "outcome"), with = FALSE]),
              all(result$n_group == result$n_valid + result$n_missing),
              all(result$n_users <= result$n_valid),
              all(result[status == "ok", ci95_lower_pct <= prevalence_pct &
                         prevalence_pct <= ci95_upper_pct & ci95_lower_pct >= 0 &
                         ci95_upper_pct <= 100]))
    invisible(TRUE)
}

run_polyuse_prevalence <- function(input_file = "data/nhis1925.RData",
                                  output_dir = "results/polyuse-prevalence",
                                  years = 2019:2025, include_sex_age = TRUE,
                                  helper_file = "030-product-prevalence.r") {
    helpers <- load_polyuse_helpers(helper_file)
    old <- options(survey.lonely.psu = "fail", survey.adjust.domain.lonely = FALSE)
    on.exit(options(old))
    input <- new.env(parent = emptyenv())
    load(input_file, envir = input)
    definitions <- polyuse_definitions()
    results <- availability <- list()
    for (year in years) {
        message("NHIS poly use ", year)
        object <- paste0("d", substr(year, 3, 4))
        if (!exists(object, envir = input, inherits = FALSE)) stop("Object not found: ", object)
        d <- prepare_polyuse(helpers$prepare_year(input[[object]], year)$data, year)
        design <- survey::svydesign(ids = ~PPSU, strata = ~PSTRAT,
                                    weights = ~WTFA_A, nest = TRUE, data = d)
        domains <- helpers$make_domains(d, include_sex_age)
        for (outcome in definitions$outcome) for (group in domains)
            for (indicator in c("daily", "current")) {
                row <- helpers$estimate_cell(design, d, group, outcome, indicator, year)
                data.table::setnames(row, "product", "outcome")
                row[, `:=`(table = definitions$table[match(outcome, definitions$outcome)],
                    smokeless_definition = if (year <= 2023)
                        "without_explicit_nicotine_pouches" else "includes_nicotine_pouches",
                    smoking_definition = if (year <= 2023)
                        "cigarettes_cigars_pipes_hookah" else "cigarettes_cigars_only",
                    denominator = "all_adults_with_complete_three_category_status")]
                results[[length(results) + 1L]] <- row
            }
        availability[[as.character(year)]] <- data.table::data.table(
            year = year, n_records = nrow(d), n_complete = sum(d$polyuse_complete),
            n_incomplete = sum(!d$polyuse_complete),
            weighted_complete_pct = 100 * weighted.mean(d$polyuse_complete, d$WTFA_A),
            n_unknown_sex = sum(is.na(d$sex)), n_unknown_age = sum(is.na(d$age_group)),
            source_file = input_file, source_object = object,
            smoking_definition = if (year <= 2023) "cigarettes_cigars_pipes_hookah" else
                "cigarettes_cigars_only")
    }
    result <- data.table::rbindlist(results)
    validate_polyuse_results(result)
    display <- data.table::copy(result[, .(year, table, outcome, indicator, grouping,
        sex, age_group, n_valid, n_users, n_missing, status, small_cell)])
    display[, prevalence_ci95 := ifelse(is.na(result$ci95_lower_pct),
        sprintf("%.2f (NA)", result$prevalence_pct),
        sprintf("%.2f (%.2f–%.2f)", result$prevalence_pct,
                result$ci95_lower_pct, result$ci95_upper_pct))]
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(result, file.path(output_dir, "nhis-polyuse-prevalence-2019-2025.csv"), na = "NA")
    data.table::fwrite(display, file.path(output_dir, "nhis-polyuse-prevalence-formatted.csv"), na = "NA")
    data.table::fwrite(data.table::rbindlist(availability),
                      file.path(output_dir, "nhis-polyuse-input-status.csv"), na = "NA")
    data.table::fwrite(definitions, file.path(output_dir, "nhis-polyuse-definitions.csv"))
    writeLines(c(
        "NHIS 2019–2025: concurrent use of three product categories (adults 18+).",
        "Categories: smoked tobacco, e-cigarettes, smokeless products.",
        "Smoked tobacco = cigarettes OR cigars OR pipes (including hookah).",
        "From 2024 there are no pipe questions: the category covers cigarettes and cigars only.",
        "Pipes not being measured does not mean reported non-use. This limits comparability.",
        "Smokeless products were treated as a single category throughout the period.",
        "From 2024 the smokeless products question also mentions nicotine pouches.",
        "Poly use = at least 2 of 3 categories; dual = exactly 2; triple = exactly 3.",
        "Smoking both cigarettes and cigars counts as one category.",
        "Current: each category used every day or on some days.",
        "Daily: each category used every day. Daily poly use requires >=2 categories used daily.",
        "Single daily use does not exclude occasional use of other categories.",
        "Patterns are mutually exclusive within a given frequency: daily or current.",
        "Concurrent use means use in the same period, not during the same session.",
        "Cigarettes keep the NHIS definition (>=100 lifetime cigarettes and current smoking).",
        "Denominator: all adults with known status of the three categories for daily and current.",
        "Percentages are not computed among users only. One common denominator for all patterns.",
        "Smoked tobacco OR=1 when at least one component=1, even if others are missing.",
        "OR=0 only when all measured components=0; NA otherwise.",
        "Unclassifiable cases were excluded from the denominator, keeping the full sample design.",
        "Each year analysed separately: WTFA_A, PSTRAT, PPSU, nest=TRUE; Taylor linearisation.",
        "Domains: total, sex, age 18–24/25–44/45–64/65+, optionally sex × age.",
        "Unknown sex/age does not exclude from the total; it excludes from the relevant breakdown.",
        "Crude estimates, not age-standardised. 95% CI: logit with t distribution (domain df).",
        "For p=0/1 the logit CI is unavailable (NA), with an explicit status.",
        "small_cell: n_valid<50 or n_users<10 or n_nonusers<10; auxiliary flag, not an NCHS rule.",
        "category_count: no/single/dual/triple sum to 100%; any and poly are aggregates.",
        "exclusive_pattern: the eight mutually exclusive patterns sum to 100%.",
        "n_group/n_valid/n_missing/n_users are unweighted counts; weighted_* are sums of weights."
    ), file.path(output_dir, "analysis-notes.txt"))
    capture.output(sessionInfo(), file = file.path(output_dir, "session-info.txt"))
    message("Saved ", nrow(result), " estimates to: ", output_dir)
    print(display[grouping == "total" & table == "category_count"])
    invisible(result)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    nhis_polyuse_prevalence <- run_polyuse_prevalence(
        input_file = if (length(args) >= 1L) args[1] else "data/nhis1925.RData",
        output_dir = if (length(args) >= 2L) args[2] else "results/polyuse-prevalence")
}
