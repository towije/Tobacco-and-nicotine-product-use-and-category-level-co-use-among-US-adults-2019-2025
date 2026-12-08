# NHIS 2019–2025: daily and current use of products, adults 18+.
# Run from the project directory:
#   Rscript 030-product-prevalence.r
# Optionally: Rscript 030-product-prevalence.r input.RData output_dir
# In R: source("030-product-prevalence.r")
# Requires: install.packages(c("data.table", "survey"))
# Does not modify the source RData or the d19–d25 objects in the user's environment.
#
# Method: each year separately; WTFA_A, PSTRAT, PPSU; Taylor linearisation.
# 95% CI: survey::svyciprop(method="logit"), t distribution, domain df.
# Crude estimates (not age-standardised). Domains are subset from the full
# sample design rather than by building separate designs for subgroups.
# For p=0 or p=1 the logit CI is undefined: NA + explicit status.
#
# Cigarettes: SMKCIGST_A=1 daily; 1/2 current; 3/4 not current.
# The cigarette definition includes the >=100 lifetime cigarettes threshold.
# Other products: ever=2 -> 0; ever=1 and now=1/2/3 -> daily/current.
# Refused, unknown and unclassifiable responses -> NA, excluded from the denominator.
# Structural NA among never-users -> 0, based on the ever question.
# Both indicators share a denominator of persons with known use status.
# 2019–2023: pipe also includes water pipe/hookah, combined.
# 2024–2025: pipes not measured (no zero estimates are created);
# the smokeless product description also includes nicotine pouches.

for (pkg in c("data.table", "survey")) {
    if (!requireNamespace(pkg, quietly = TRUE))
        stop("Package missing: ", pkg, ". Install it with install.packages().")
}

check_codes <- function(x, allowed, name) {
    bad <- setdiff(unique(x[!is.na(x)]), allowed)
    if (length(bad)) stop(name, ": unexpected codes: ", paste(bad, collapse = ", "))
}

recode_product <- function(ever, now, name) {
    check_codes(ever, c(1, 2, 7, 8, 9), paste(name, "ever"))
    check_codes(now, c(1:3, 7:9), paste(name, "now"))
    if (any(ever %in% 2 & now %in% 1:2))
        stop(name, ": contradictory ever/now responses")
    daily <- current <- rep(NA_real_, length(ever))
    never <- ever %in% 2
    known <- ever %in% 1 & now %in% 1:3
    daily[never] <- current[never] <- 0
    daily[known] <- as.numeric(now[known] == 1)
    current[known] <- as.numeric(now[known] %in% 1:2)
    list(daily = daily, current = current)
}

prepare_year <- function(raw, year) {
    d <- as.data.frame(raw)
    required <- c("SRVY_YR", "WTFA_A", "PSTRAT", "PPSU", "SEX_A", "AGEP_A",
                  "SMKCIGST_A", "ECIGEV_A", "ECIGNOW_A", "CIGAREV_A", "CIGARCUR_A")
    smokeless <- if (year <= 2023) c("SMOKELSEV_A", "SMOKELSCUR_A") else
        c("SMOKELSEV1_A", "SMOKELSCR1_A")
    required <- c(required, smokeless,
                  if (year <= 2023) c("PIPEEV_A", "PIPECUR_A"))
    missing <- setdiff(required, names(d))
    if (length(missing)) stop(year, ": missing variables: ", paste(missing, collapse = ", "))
    if (anyNA(d$SRVY_YR) || any(d$SRVY_YR != year)) stop("Survey year mismatch: ", year)
    if (anyNA(d[c("WTFA_A", "PSTRAT", "PPSU")]) ||
        any(!is.finite(d$WTFA_A) | d$WTFA_A <= 0)) stop(year, ": invalid weights/design")
    check_codes(d$SEX_A, c(1, 2, 7:9), "SEX_A")
    check_codes(d$AGEP_A, c(18:85, 97:99), "AGEP_A")
    check_codes(d$SMKCIGST_A, c(1:5, 9), "SMKCIGST_A")
    d$sex <- factor(ifelse(d$SEX_A %in% 1:2, d$SEX_A, NA),
                    levels = 1:2, labels = c("male", "female"))
    age <- ifelse(d$AGEP_A %in% 18:85, d$AGEP_A, NA_real_)
    d$age_group <- cut(age, breaks = c(18, 25, 45, 65, Inf), right = FALSE,
                       labels = c("18-24", "25-44", "45-64", "65+"))
    # Age 85 in the public-use data means 85 years or older.
    cig_known <- d$SMKCIGST_A %in% 1:4
    d$cigarettes_daily <- ifelse(cig_known, as.numeric(d$SMKCIGST_A == 1), NA_real_)
    d$cigarettes_current <- ifelse(cig_known, as.numeric(d$SMKCIGST_A %in% 1:2), NA_real_)
    products <- list(ecigarettes = c("ECIGEV_A", "ECIGNOW_A"),
                     cigars = c("CIGAREV_A", "CIGARCUR_A"), smokeless = smokeless)
    if (year <= 2023) products$pipes_hookah <- c("PIPEEV_A", "PIPECUR_A")
    for (product in names(products)) {
        v <- products[[product]]
        indicators <- recode_product(d[[v[1]]], d[[v[2]]], product)
        for (indicator in names(indicators))
            d[[paste(product, indicator, sep = "_")]] <- indicators[[indicator]]
    }
    list(data = d, products = c("cigarettes", names(products)))
}

make_domains <- function(d, include_sex_age = TRUE) {
    domains <- list(list(grouping = "total", sex = "all", age_group = "all",
                         keep = rep(TRUE, nrow(d))))
    for (s in levels(d$sex)) domains[[length(domains) + 1L]] <-
        list(grouping = "sex", sex = s, age_group = "all", keep = d$sex %in% s)
    for (a in levels(d$age_group)) domains[[length(domains) + 1L]] <-
        list(grouping = "age", sex = "all", age_group = a, keep = d$age_group %in% a)
    if (include_sex_age) for (s in levels(d$sex)) for (a in levels(d$age_group))
        domains[[length(domains) + 1L]] <- list(grouping = "sex_age", sex = s,
            age_group = a, keep = d$sex %in% s & d$age_group %in% a)
    domains
}

estimate_cell <- function(design, d, group, product, indicator, year) {
    variable <- paste(product, indicator, sep = "_")
    valid <- group$keep & !is.na(d[[variable]])
    x <- d[[variable]][valid]
    w <- d$WTFA_A[valid]
    p <- se <- lower <- upper <- df <- NA_real_
    status <- "no_valid_data"
    if (length(x)) {
        domain <- design[valid, ]
        df <- survey::degf(domain)
        fit_mean <- survey::svymean(reformulate(variable), domain)
        p <- as.numeric(coef(fit_mean))
        se <- as.numeric(survey::SE(fit_mean))
        stopifnot(abs(p - weighted.mean(x, w)) < 1e-8)
        if (p <= 0 || p >= 1) {
            status <- "boundary_no_logit_ci"
        } else if (df <= 0) {
            status <- "insufficient_design_df"
        } else {
            fit <- survey::svyciprop(reformulate(variable), domain,
                                     method = "logit", level = 0.95, df = df)
            ci <- as.numeric(confint(fit))
            if (length(ci) != 2L || any(!is.finite(ci))) stop("Invalid CI: ", variable)
            lower <- ci[1]; upper <- ci[2]
            status <- "ok"
        }
    }
    data.table::data.table(
        year = year, product = product, indicator = indicator,
        grouping = group$grouping, sex = group$sex, age_group = group$age_group,
        prevalence_pct = 100 * p, se_pct = 100 * se,
        ci95_lower_pct = 100 * lower, ci95_upper_pct = 100 * upper,
        n_group = sum(group$keep), n_valid = length(x),
        n_missing = sum(group$keep) - length(x), n_users = sum(x),
        weighted_denominator = sum(w), weighted_users = sum(w * x),
        design_df = df, ci_method = "logit_t", status = status,
        small_cell = length(x) < 50 || sum(x) < 10 || sum(1 - x) < 10,
        smokeless_definition = if (product != "smokeless") NA_character_ else
            if (year <= 2023) "without_explicit_nicotine_pouches" else "includes_nicotine_pouches"
    )
}

run_product_prevalence <- function(input_file = "data/nhis1925.RData",
                                   output_dir = "results/product-prevalence",
                                   years = 2019:2025, include_sex_age = TRUE) {
    old <- options(survey.lonely.psu = "fail", survey.adjust.domain.lonely = FALSE)
    on.exit(options(old))
    input <- new.env(parent = emptyenv())
    load(input_file, envir = input)
    results <- availability <- list()
    for (year in years) {
        message("NHIS ", year)
        object <- paste0("d", substr(year, 3, 4))
        if (!exists(object, envir = input, inherits = FALSE)) stop("Object not found: ", object)
        prepared <- prepare_year(input[[object]], year)
        d <- prepared$data
        design <- survey::svydesign(ids = ~PPSU, strata = ~PSTRAT,
                                    weights = ~WTFA_A, nest = TRUE, data = d)
        domains <- make_domains(d, include_sex_age)
        for (product in prepared$products) {
            daily <- d[[paste0(product, "_daily")]]
            current <- d[[paste0(product, "_current")]]
            stopifnot(identical(is.na(daily), is.na(current)),
                      all(daily <= current, na.rm = TRUE))
            for (group in domains) for (indicator in c("daily", "current"))
                results[[length(results) + 1L]] <-
                    estimate_cell(design, d, group, product, indicator, year)
        }
        availability[[as.character(year)]] <- data.table::data.table(
            year = year, n_records = nrow(d), products = paste(prepared$products, collapse = ";"),
            n_unknown_sex = sum(is.na(d$sex)), n_unknown_age = sum(is.na(d$age_group)),
            n_strata = length(unique(d$PSTRAT)), design_df = survey::degf(design))
    }
    result <- data.table::rbindlist(results)
    # small_cell is an auxiliary descriptive flag, not a formal NCHS publication criterion.
    display <- data.table::copy(result[, c("year", "product", "indicator", "grouping",
        "sex", "age_group", "n_valid", "n_users", "status", "small_cell"), with = FALSE])
    display[, `:=`(prevalence_ci95 = ifelse(is.na(result$ci95_lower_pct),
        sprintf("%.2f (NA)", result$prevalence_pct),
        sprintf("%.2f (%.2f–%.2f)", result$prevalence_pct,
                result$ci95_lower_pct, result$ci95_upper_pct)))]
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(result, file.path(output_dir, "nhis-product-prevalence-2019-2025.csv"), na = "NA")
    data.table::fwrite(display, file.path(output_dir, "nhis-product-prevalence-formatted.csv"), na = "NA")
    data.table::fwrite(data.table::rbindlist(availability),
                      file.path(output_dir, "nhis-product-input-status.csv"), na = "NA")
    capture.output(sessionInfo(), file = file.path(output_dir, "session-info.txt"))
    message("Saved ", nrow(result), " estimates to: ", output_dir)
    print(display[grouping == "total"])
    invisible(result)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    nhis_product_prevalence <- run_product_prevalence(
        input_file = if (length(args) >= 1L) args[1] else "data/nhis1925.RData",
        output_dir = if (length(args) >= 2L) args[2] else "results/product-prevalence")
}
