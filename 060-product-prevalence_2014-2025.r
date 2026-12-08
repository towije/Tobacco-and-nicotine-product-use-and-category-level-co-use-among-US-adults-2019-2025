# NHIS 2014–2025: daily/current, total, sex, age and sex × age.
# Rscript 060-product-prevalence_2014-2025.r [historical.RData] [recent.RData] [output_dir]
# In R: source("060-product-prevalence_2014-2025.r"); run_extended_prevalence()
# Run from the project directory. Requires 030-product-prevalence.r, data.table, survey.
# Does not modify the input data or existing results.
# 2015: d15 + d15c (Cancer Supplement), linked by SRVY_YR/HHX/FMX/FPX.
# 2014: no separate cigars/pipes; other_smoked = all other smoked tobacco combined.
# 2014 current for other_smoked/smokeless: every day + some days;
# a separate sensitivity file contains current including "rarely".
# Comparability breaks: 2014 response scale, 2019 redesign, products from 2024.

load_extended_helpers <- function(path) {
    e <- new.env(parent = globalenv())
    sys.source(path, envir = e)
    e
}

normalize_nhis <- function(raw) {
    d <- as.data.frame(raw)
    names(d) <- toupper(names(d))
    if (anyDuplicated(names(d))) stop("Duplicated variable names")
    d[] <- lapply(d, function(x) {
        if (is.factor(x)) stop("Data contain a factor; original numeric codes are required")
        if (is.numeric(x)) as.numeric(x) else x
    })
    d
}

require_columns <- function(d, columns) {
    missing <- setdiff(columns, names(d))
    if (length(missing)) stop("Missing variables: ", paste(missing, collapse = ", "))
}

historical_product_map <- function(year) {
    if (year == 2014) return(list(ecigarettes = c("ECIGEV", "ECIGED"),
        smokeless = c("SMKLESEV", "SMKLESED"), other_smoked = c("OTHCIGEV", "OTHCIGED")))
    if (year == 2015) return(list(ecigarettes = c("ECIGEV1", "ECIGCUR1"),
        cigars = c("CIGAREV", "CIGCUR1"), smokeless = c("SMKLSTOB", "SMKLSCUR"),
        pipes_hookah = c("PIPEV1", "PIPECUR1")))
    list(ecigarettes = c("ECIGEV2", "ECIGCUR2"), cigars = c("CIGAREV2", "CIGCUR2"),
         smokeless = c("SMKLSTB1", "SMKLSCR2"), pipes_hookah = c("PIPEV2", "PIPECUR2"))
}

join_cancer_2015 <- function(adult, cancer) {
    keys <- c("SRVY_YR", "HHX", "FMX", "FPX")
    key <- function(d) {
        require_columns(d, keys)
        values <- lapply(d[keys], function(x) {
            text <- trimws(as.character(x))
            if (anyNA(text) || any(!grepl("^[0-9]+$", text))) stop("Invalid respondent key")
            as.integer(text) # normalises leading zeros after SAV/CSV import
        })
        if (anyNA(values[[1]]) || any(values[[1]] != 2015)) stop("Invalid supplement year")
        result <- do.call(paste, c(values, sep = ":"))
        if (anyDuplicated(result)) stop("Non-unique respondent keys")
        result
    }
    a <- key(adult); c <- key(cancer)
    index <- match(a, c)
    if (anyNA(index) || length(setdiff(c, a))) stop("Respondent sets of d15/d15c do not match")
    for (v in c("WTFA_SA", "STRAT_P", "PSU_P")) {
        require_columns(adult, v); require_columns(cancer, v)
        if (!isTRUE(all.equal(adult[[v]], cancer[[v]][index], check.attributes = FALSE)))
            stop("Adult/cancer mismatch: ", v)
    }
    variables <- unlist(historical_product_map(2015), use.names = FALSE)
    require_columns(cancer, variables)
    if (length(intersect(variables, names(adult)))) stop("Supplement variables already present in d15")
    adult[variables] <- cancer[index, variables, drop = FALSE]
    adult
}

recode_rarely_2014 <- function(ever, now, h, include_rarely = FALSE) {
    h$check_codes(ever, c(1, 2, 7:9), "ever 2014")
    h$check_codes(now, c(1:4, 7:9), "now 2014")
    if (any(ever %in% 2 & now %in% 1:3)) stop("Contradictory ever/now 2014")
    daily <- current <- rep(NA_real_, length(ever))
    never <- ever %in% 2; known <- ever %in% 1 & now %in% 1:4
    daily[never] <- current[never] <- 0
    daily[known] <- as.numeric(now[known] == 1)
    current[known] <- as.numeric(now[known] %in% if (include_rarely) 1:3 else 1:2)
    list(daily = daily, current = current)
}

prepare_historical <- function(raw, year, h, cancer = NULL) {
    d <- normalize_nhis(raw)
    if (year == 2015) {
        if (is.null(cancer)) stop("Object d15c not found")
        d <- join_cancer_2015(d, normalize_nhis(cancer))
    }
    strata <- if (year <= 2015) "STRAT_P" else "PSTRAT"
    psu <- if (year <= 2015) "PSU_P" else "PPSU"
    mapping <- historical_product_map(year)
    require_columns(d, c("SRVY_YR", "WTFA_SA", strata, psu, "SEX", "AGE_P", "SMKSTAT2",
                         unlist(mapping)))
    if (anyNA(d$SRVY_YR) || any(d$SRVY_YR != year)) stop("Survey year mismatch")
    d$WTFA_A <- d$WTFA_SA; d$PSTRAT <- d[[strata]]; d$PPSU <- d[[psu]]
    if (anyNA(d[c("WTFA_A", "PSTRAT", "PPSU")]) ||
        any(!is.finite(d$WTFA_A) | d$WTFA_A <= 0)) stop("Invalid weights/design")
    h$check_codes(d$SEX, c(1, 2, 7:9), "SEX")
    h$check_codes(d$AGE_P, c(18:85, 97:99), "AGE_P")
    h$check_codes(d$SMKSTAT2, c(1:5, 9), "SMKSTAT2")
    d$sex <- factor(ifelse(d$SEX %in% 1:2, d$SEX, NA), levels = 1:2,
                    labels = c("male", "female"))
    d$age_group <- cut(ifelse(d$AGE_P %in% 18:85, d$AGE_P, NA),
        c(18, 25, 45, 65, Inf), right = FALSE, labels = c("18-24", "25-44", "45-64", "65+"))
    known <- d$SMKSTAT2 %in% 1:4
    d$cigarettes_daily <- ifelse(known, as.numeric(d$SMKSTAT2 == 1), NA_real_)
    d$cigarettes_current <- ifelse(known, as.numeric(d$SMKSTAT2 %in% 1:2), NA_real_)
    for (p in names(mapping)) {
        v <- mapping[[p]]
        x <- if (year == 2014 && p %in% c("smokeless", "other_smoked"))
            recode_rarely_2014(d[[v[1]]], d[[v[2]]], h) else
            h$recode_product(d[[v[1]]], d[[v[2]]], p)
        for (i in names(x)) d[[paste(p, i, sep = "_")]] <- x[[i]]
    }
    list(data = d, products = c("cigarettes", names(mapping)))
}

run_extended_prevalence <- function(historical_file = "data/nhis0418.RData",
    recent_file = "data/nhis1925.RData", output_dir = "results/product-prevalence-2014-2025",
    years = 2014:2025, include_sex_age = TRUE, helper_file = "030-product-prevalence.r") {
    if (!length(years) || anyNA(years) || any(!years %in% 2014:2025) || anyDuplicated(years))
        stop("years must contain unique years 2014–2025")
    h <- load_extended_helpers(helper_file)
    old <- options(survey.lonely.psu = "fail", survey.adjust.domain.lonely = FALSE)
    on.exit(options(old))
    historical <- new.env(); recent <- new.env()
    load(historical_file, historical); load(recent_file, recent)
    results <- sensitivity <- availability <- list()
    for (year in years) {
        message("NHIS ", year)
        object <- sprintf("d%02d", year %% 100)
        input <- if (year <= 2018) historical else recent
        if (!exists(object, input, inherits = FALSE)) stop("Object not found: ", object)
        prepared <- if (year <= 2018) prepare_historical(input[[object]], year, h,
            cancer = if (year == 2015) input[["d15c"]] else NULL) else
            h$prepare_year(normalize_nhis(input[[object]]), year)
        d <- prepared$data
        # Only analysis columns in the design: faster domain subsetting.
        columns <- c("WTFA_A", "PSTRAT", "PPSU", "sex", "age_group",
            as.vector(outer(prepared$products, c("daily", "current"), paste, sep = "_")))
        analysis <- d[columns]
        design <- survey::svydesign(ids = ~PPSU, strata = ~PSTRAT, weights = ~WTFA_A,
                                    nest = TRUE, data = analysis)
        domains <- h$make_domains(analysis, include_sex_age)
        for (p in prepared$products) {
            daily <- analysis[[paste0(p, "_daily")]]; current <- analysis[[paste0(p, "_current")]]
            stopifnot(identical(is.na(daily), is.na(current)), all(daily <= current, na.rm = TRUE))
            for (g in domains) for (i in c("daily", "current")) {
                row <- h$estimate_cell(design, analysis, g, p, i, year)
                row[, `:=`(frequency_scale = if (year == 2014 && p %in% c("smokeless", "other_smoked"))
                    "every_day_some_days_rarely_not_at_all" else "every_day_some_days_not_at_all",
                    current_definition = "every_day_or_some_days",
                    survey_period = if (year < 2019) "pre_redesign" else "post_redesign",
                    source_object = if (year == 2015 && p != "cigarettes") "d15+d15c" else object)]
                results[[length(results) + 1L]] <- row
            }
        }
        if (year == 2014) for (p in c("smokeless", "other_smoked")) {
            v <- historical_product_map(year)[[p]]
            broad <- recode_rarely_2014(d[[v[1]]], d[[v[2]]], h, include_rarely = TRUE)$current
            broad_data <- analysis; broad_data[[paste0(p, "_current")]] <- broad
            broad_design <- design
            broad_design$variables[[paste0(p, "_current")]] <- broad
            for (g in domains) {
                row <- h$estimate_cell(broad_design, broad_data, g, p, "current", year)
                row[, current_definition := "every_day_some_days_or_rarely"]
                sensitivity[[length(sensitivity) + 1L]] <- row
            }
        }
        all_products <- c("cigarettes", "ecigarettes", "cigars", "smokeless", "pipes_hookah", "other_smoked")
        for (p in all_products) availability[[length(availability) + 1L]] <- data.table::data.table(
            year, product = p, available = p %in% prepared$products, n_records = nrow(d),
            n_unknown_sex = sum(is.na(d$sex)), n_unknown_age = sum(is.na(d$age_group)),
            n_strata = length(unique(d$PSTRAT)), design_df = survey::degf(design),
            source_file = if (year <= 2018) historical_file else recent_file,
            source_object = if (year == 2015) "d15+d15c" else object)
    }
    result <- data.table::rbindlist(results)
    keys <- c("year", "product", "indicator", "grouping", "sex", "age_group")
    stopifnot(!anyDuplicated(result[, keys, with = FALSE]),
        all(result$n_group == result$n_valid + result$n_missing),
        all(result$n_users <= result$n_valid),
        all(result[status == "ok", ci95_lower_pct <= prevalence_pct & prevalence_pct <= ci95_upper_pct]))
    display <- data.table::copy(result)
    display[, prevalence_ci95 := ifelse(is.na(ci95_lower_pct), sprintf("%.2f (NA)", prevalence_pct),
        sprintf("%.2f (%.2f–%.2f)", prevalence_pct, ci95_lower_pct, ci95_upper_pct))]
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(result, file.path(output_dir, "nhis-product-prevalence-2014-2025.csv"), na = "NA")
    data.table::fwrite(display, file.path(output_dir, "nhis-product-prevalence-formatted.csv"), na = "NA")
    data.table::fwrite(data.table::rbindlist(availability), file.path(output_dir, "nhis-product-input-status.csv"))
    # Empty table with headers even when 2014 is omitted from the years argument.
    sens <- if (length(sensitivity)) data.table::rbindlist(sensitivity) else
        result[0, setdiff(names(result), c("frequency_scale", "survey_period", "source_object")), with = FALSE]
    data.table::fwrite(sens, file.path(output_dir, "nhis-2014-rarely-sensitivity.csv"), na = "NA")
    writeLines(c(
        "NHIS 2014–2025, adults 18+. Each year estimated separately, not age-standardised.",
        "Daily = every day; current = every day or some days. Cigarettes: >=100 lifetime threshold.",
        "Weights: WTFA_SA (2014–2018), WTFA_A (2019–2025).",
        "Strata/PSU: STRAT_P/PSU_P (2014–2015), PSTRAT/PPSU (2016–2025).",
        "Full design before domains; Taylor SE, 95% CI logit-t, domain df.",
        "Unknown status excluded from the denominator; structural NA with ever=No gives 0.",
        "Daily and current share a denominator within a product and domain, not across products.",
        "2015: verified d15+d15c linkage by SRVY_YR/HHX/FMX/FPX; weights and design consistent.",
        "Non-response in the 2015 supplement remains missing, not non-use.",
        "2014: other_smoked is a combined category of other smoked products, not cigars alone.",
        "2014: smokeless/other_smoked have code 3=rarely, 4=not at all; rarely=0 in the main current.",
        "A separate sensitivity table includes rarely in current; this does not remove the measurement difference.",
        "2014: no separate cigar and pipe estimates. 2024–2025: pipes not measured, not zero.",
        "2015–2023: pipes_hookah covers pipes and hookah. From 2024 smokeless explicitly includes nicotine pouches.",
        "2019: questionnaire and weighting redesign; mark the methodological break in figures.",
        "Age 85 means 85+. Domains: total, sex, age 18–24/25–44/45–64/65+, optionally sex × age.",
        "p=0/1: logit CI unavailable. small_cell is an auxiliary flag, not a formal NCHS criterion.",
        paste("Years in this run:", paste(years, collapse = ", "))
    ), file.path(output_dir, "analysis-notes.txt"))
    capture.output(sessionInfo(), file = file.path(output_dir, "session-info.txt"))
    message("Saved ", nrow(result), " estimates and ", nrow(sens), " sensitivity estimates to: ", output_dir)
    print(result[grouping == "total", .(year, product, indicator, prevalence_pct, n_missing, status)])
    invisible(result)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    nhis_extended_prevalence <- run_extended_prevalence(
        historical_file = if (length(args) >= 1L) args[1] else "data/nhis0418.RData",
        recent_file = if (length(args) >= 2L) args[2] else "data/nhis1925.RData",
        output_dir = if (length(args) >= 3L) args[3] else "results/product-prevalence-2014-2025")
}
